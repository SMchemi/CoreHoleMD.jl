# sample_wigner.jl -- initial conditions from an ORCA frequency calculation
#
#   julia --project=<CoreHoleMD dir> <CoreHoleMD dir>/sample_wigner.jl <file.hess> <T_K> <n_samples> <outdir> [seed]
#
# Writes <outdir>/wigner_0001.xyz (Angstrom) and <outdir>/wigner_0001.dat (Angstrom/fs), ...,
# which [system] geometry and [system] velocities of an MD input read directly.

using CoreHoleMD
using Random

function sample_main(args)
    if !(length(args) in (4, 5))
        println("usage: julia --project=<CoreHoleMD dir> sample_wigner.jl <file.hess> <T_K> <n_samples> <outdir> [seed]")
        return 2
    end
    hess, T_K, n, outdir = args[1], parse(Float64, args[2]), parse(Int, args[3]), args[4]
    rng = length(args) == 5 ? Xoshiro(parse(Int, args[5])) : Random.default_rng()
    s = sample_wigner_from_hess(hess, T_K, n; rng=rng)
    mkpath(outdir)
    width = max(4, ndigits(n))
    for i in 1:n
        stem = joinpath(outdir, "wigner_" * lpad(i, width, '0'))
        write_md_initial_conditions(s.symbols, s.positions_bohr, s.velocities_au, i, stem * ".xyz", stem * ".dat")
    end
    println("Wrote $n samples at $T_K K to $(abspath(outdir))")
    per_element = unique(zip(s.symbols, s.masses_amu))
    println("The samples use the masses of the .hess file. For the same masses in the MD, put in [system]:")
    println("  masses = { ", join(("$el = $m" for (el, m) in per_element), ", "), " }")
    return 0
end

exit(sample_main(ARGS))
