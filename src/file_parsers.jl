# file_parsers.jl
module FileParsers

using Printf

export read_xyz, read_velocities, parse_comment_line

"""
Parses the second line (comment/title) of an XYZ/DAT file
expecting a format like:
'# ORCA AIMD Velocity Step X, t=Y fs, E_Pot=Z Hartree, Unit is ...'
Returns a dictionary with parsed values or defaults if parsing fails.
"""
function parse_comment_line(line::String)
    metadata = Dict{Symbol, Any}(:time_fs => nothing, :E_pot_Hartree => nothing)
    try
        # Regex to find t=VALUE fs and E_Pot=VALUE Hartree
        m_time = match(r"t=([\d\.\-eE]+)\s*fs", line)
        m_epot = match(r"E_Pot=([\d\.\-eE]+)\s*Hartree", line)

        if !isnothing(m_time)
            metadata[:time_fs] = parse(Float64, m_time.captures[1])
        end
        if !isnothing(m_epot)
            metadata[:E_pot_Hartree] = parse(Float64, m_epot.captures[1])
        end
    catch e
        @warn "Could not parse metadata from comment line: '$line'. Error: $e"
    end
    return metadata
end

"""
    read_xyz(filename) -> (atom_symbols, coordinates)

Reads atom symbols and coordinates from a standard XYZ file.
Returns atom_symbols (Vector{String}) and coordinates (Matrix{Float64}, 3xN, file units).
"""
function read_xyz(filename::AbstractString)
    symbols, coords = read_xyz_block(filename, "XYZ file")
    return symbols, coords
end

"""
    read_velocities(filename, atom_symbols) -> Matrix{Float64} (3xN, file units)

Reads a velocity file in XYZ layout (symbol vx vy vz). The atom count and the symbol
of every atom must match `atom_symbols` (the geometry), so a velocity file written for
another geometry or atom order is rejected.
"""
function read_velocities(filename::AbstractString, atom_symbols::AbstractVector{<:AbstractString})
    symbols, velocities = read_xyz_block(filename, "Velocity file")
    if length(symbols) != length(atom_symbols)
        error("Velocity file '$filename' has $(length(symbols)) atoms, geometry has $(length(atom_symbols)).")
    end
    for (i, (a, b)) in enumerate(zip(symbols, atom_symbols))
        lowercase(a) == lowercase(b) ||
            error("Velocity file '$filename': atom $i is '$a' but the geometry has '$b'.")
    end
    return velocities
end

function read_xyz_block(filename::AbstractString, what::String)
    lines = readlines(filename)
    length(lines) >= 3 || error("$what '$filename' is too short.")
    n_atoms = tryparse(Int, strip(lines[1]))
    n_atoms === nothing && error("$what '$filename': first line must be the atom count, got '$(lines[1])'.")
    length(lines) >= n_atoms + 2 ||
        error("$what '$filename' declares $n_atoms atoms but has only $(length(lines) - 2) atom lines.")

    extra = findfirst(!isempty ∘ strip, @view lines[n_atoms+3:end])
    extra === nothing ||
        error("$what '$filename' holds more than one frame (line $(n_atoms + 2 + extra) follows the first). " *
              "Copy the frame you want into a file of its own.")

    symbols = Vector{String}(undef, n_atoms)
    values = Matrix{Float64}(undef, 3, n_atoms)
    for i in 1:n_atoms
        parts = split(strip(lines[i+2]))
        length(parts) >= 4 || error("$what '$filename', line $(i+2): expected 'Atom X Y Z', got '$(lines[i+2])'.")
        symbols[i] = parts[1]
        for k in 1:3
            v = tryparse(Float64, parts[k+1])
            v === nothing && error("$what '$filename', line $(i+2): '$(parts[k+1])' is not a number.")
            values[k, i] = v
        end
    end
    return symbols, values
end

end # module FileParsers
