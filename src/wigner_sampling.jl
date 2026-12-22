# wigner_sampling.jl
# Wigner sampling of initial conditions from an ORCA .hess file.

module WignerSampling

using LinearAlgebra
using Printf
using Random
using ..PhysicalConstants: AMU_TO_AU, BOLTZMANN_AU, BOHR_TO_ANGSTROM, velocity_au_to_angfs

export OrcaHess, read_orca_hess, mass_weighted_modes, sample_wigner, sample_wigner_from_hess,
       write_md_initial_conditions, CM1_TO_HARTREE

const CM1_TO_HARTREE = 4.556335252912e-6   # 1 cm^-1 in Hartree, i.e. ω in a.u. with ħ = 1

"""Contents of an ORCA `.hess` file used for sampling."""
struct OrcaHess
    symbols::Vector{String}
    masses_amu::Vector{Float64}     # the masses ORCA used for the frequencies
    coords_bohr::Matrix{Float64}    # 3 x N, the geometry of the Hessian
    hessian::Matrix{Float64}        # 3N x 3N, Eh/bohr^2
    frequencies::Vector{Float64}    # cm^-1; imaginary modes are negative
    normal_modes::Matrix{Float64}   # 3N x 3N, columns as stored by ORCA (Cartesian displacements)
end

"""
    read_orca_hess(path) -> OrcaHess

Reads `\$atoms`, `\$hessian`, `\$vibrational_frequencies` and `\$normal_modes`.
Every data row in these blocks starts with its row index, and matrices come in
column blocks headed by their column indices.
"""
function read_orca_hess(path::AbstractString)
    lines = readlines(path)
    function find_block(key)
        i = findfirst(l -> strip(l) == key, lines)
        i === nothing && error("$path: no $key block")
        return i
    end

    ia = find_block("\$atoms")
    n = parse(Int, strip(lines[ia+1]))
    symbols = Vector{String}(undef, n)
    masses = Vector{Float64}(undef, n)
    coords = Matrix{Float64}(undef, 3, n)
    for i in 1:n
        p = split(lines[ia+1+i])
        symbols[i] = p[1]
        masses[i] = parse(Float64, p[2])
        coords[:, i] = parse.(Float64, p[3:5])
    end

    iv = find_block("\$vibrational_frequencies")
    nf = parse(Int, strip(lines[iv+1]))
    nf == 3n || error("$path: $nf frequencies for $n atoms")
    freqs = [parse(Float64, split(lines[iv+1+k])[2]) for k in 1:nf]

    hessian = read_matrix_block(lines, find_block("\$hessian"), path)
    modes = read_matrix_block(lines, find_block("\$normal_modes"), path)
    size(hessian) == (3n, 3n) && size(modes) == (3n, 3n) || error("$path: matrix sizes do not match $n atoms")
    return OrcaHess(symbols, masses, coords, hessian, freqs, modes)
end

function read_matrix_block(lines, i0, path)
    dims = parse.(Int, split(lines[i0+1]))
    nrow, ncol = dims[1], length(dims) > 1 ? dims[2] : dims[1]
    M = zeros(nrow, ncol)
    j, done = i0 + 2, 0
    while done < ncol
        cols = parse.(Int, split(lines[j])) .+ 1
        for r in 1:nrow
            p = split(lines[j+r])
            row = parse(Int, p[1]) + 1
            length(p) == length(cols) + 1 || error("$path: malformed matrix row at line $(j + r)")
            for (c, v) in zip(cols, @view p[2:end])
                M[row, c] = parse(Float64, v)
            end
        end
        done += length(cols)
        j += nrow + 1
    end
    return M
end

"""
    mass_weighted_modes(h::OrcaHess) -> Matrix

ORCA stores each normal mode as a Cartesian displacement M^(-1/2) l, normalised.
Multiplying by M^(1/2) and normalising again recovers the orthonormal eigenvectors l
of the mass-weighted Hessian.
"""
function mass_weighted_modes(h::OrcaHess)
    L = sqrt.(repeat(h.masses_amu, inner=3)) .* h.normal_modes
    for k in axes(L, 2)
        nk = norm(view(L, :, k))
        nk > 0 && (L[:, k] ./= nk)
    end
    return L
end

"""
    sample_wigner(h::OrcaHess, T_K, n_samples; rng, min_freq_cm1=10.0)
        -> (symbols, positions_bohr, velocities_au, masses_amu)

Samples the harmonic Wigner distribution at temperature `T_K` (0 K gives the ground
state): in each mode Q ~ N(0, coth(ω/2kT)/(2ω)) and P ~ N(0, coth(ω/2kT) ω/2) in
mass-weighted atomic units. Modes at or below `min_freq_cm1` (translations, rotations)
and imaginary modes are left out. Returns arrays of shape [3, N, n_samples].
"""
function sample_wigner(h::OrcaHess, T_K::Real, n_samples::Integer;
                       rng::AbstractRNG=Random.default_rng(), min_freq_cm1::Real=10.0)
    T_K >= 0 || error("temperature must be >= 0 K")
    n = length(h.symbols)
    vib = findall(>(min_freq_cm1), h.frequencies)
    n_imag = count(<(-min_freq_cm1), h.frequencies)
    n_imag > 0 && @warn "$n_imag imaginary mode(s) left out of the sampling"
    n_low = length(h.frequencies) - length(vib) - n_imag
    n_low in (5, 6) ||
        @warn "Expected 5 or 6 translational/rotational modes below $min_freq_cm1 cm^-1, found $n_low"

    L = mass_weighted_modes(h)
    inv_sqrt_m = 1 ./ sqrt.(repeat(h.masses_amu .* AMU_TO_AU, inner=3))
    positions = Array{Float64}(undef, 3, n, n_samples)
    velocities = Array{Float64}(undef, 3, n, n_samples)
    dq = zeros(3n)
    dp = zeros(3n)
    for s in 1:n_samples
        fill!(dq, 0.0)
        fill!(dp, 0.0)
        for k in vib
            ω = h.frequencies[k] * CM1_TO_HARTREE
            f = T_K > 0 ? coth(ω / (2 * BOLTZMANN_AU * T_K)) : 1.0
            Q = randn(rng) * sqrt(f / (2ω))
            P = randn(rng) * sqrt(f * ω / 2)
            dq .+= Q .* view(L, :, k)
            dp .+= P .* view(L, :, k)
        end
        positions[:, :, s] = h.coords_bohr .+ reshape(dq .* inv_sqrt_m, 3, n)
        velocities[:, :, s] = reshape(dp .* inv_sqrt_m, 3, n)
    end
    return (symbols=h.symbols, positions_bohr=positions, velocities_au=velocities, masses_amu=h.masses_amu)
end

"""
    sample_wigner_from_hess(hess_file, T_K, n_samples; kwargs...)

`sample_wigner(read_orca_hess(hess_file), T_K, n_samples; kwargs...)`. The equilibrium
geometry is the one in the `.hess` file, so it is in the same frame as the normal modes.
"""
sample_wigner_from_hess(hess_file::AbstractString, T_K::Real, n_samples::Integer; kwargs...) =
    sample_wigner(read_orca_hess(hess_file), T_K, n_samples; kwargs...)

"""
    write_md_initial_conditions(atom_symbols, positions_bohr, velocities_au, sample_idx,
                                positions_file, velocities_file)

Writes one sample as an XYZ geometry (Angstrom) and a velocity file (Angstrom/fs) that
`[system] geometry` and `[system] velocities` of an MD input read directly.
"""
function write_md_initial_conditions(atom_symbols::AbstractVector{<:AbstractString}, positions::Array{Float64,3},
                                     velocities::Array{Float64,3}, sample_idx::Integer,
                                     positions_file::AbstractString, velocities_file::AbstractString)
    n_atoms = length(atom_symbols)
    open(positions_file, "w") do f
        println(f, n_atoms)
        println(f, "Wigner sample $sample_idx, positions in Angstrom")
        for i in 1:n_atoms
            x, y, z = (positions[k, i, sample_idx] * BOHR_TO_ANGSTROM for k in 1:3)
            @printf(f, "%-2s %16.10f %16.10f %16.10f\n", atom_symbols[i], x, y, z)
        end
    end
    open(velocities_file, "w") do f
        println(f, n_atoms)
        println(f, "Wigner sample $sample_idx, velocities in Angstrom/fs")
        for i in 1:n_atoms
            vx, vy, vz = (velocity_au_to_angfs(velocities[k, i, sample_idx]) for k in 1:3)
            @printf(f, "%-2s %18.10e %18.10e %18.10e\n", atom_symbols[i], vx, vy, vz)
        end
    end
    return positions_file, velocities_file
end

end  # module WignerSampling
