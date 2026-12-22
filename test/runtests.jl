# runtests.jl -- julia --project=<CoreHoleMD dir> test/runtests.jl   (or Pkg.test())
#
# Everything here runs without ORCA. Set AIMD_TEST_ORCA=/path/to/orca to add a short
# real ORCA trajectory (test/orca_smoke.jl); run that one through Slurm.

using Test
using CoreHoleMD
using CoreHoleMD.PhysicalConstants
using CoreHoleMD.WignerSampling: CM1_TO_HARTREE
using LinearAlgebra
using Printf
using Random

const FIX = joinpath(@__DIR__, "fixtures")

# Kinetic energy of 1 amu moving at 1 Angstrom/fs, in Hartree, from SI values only:
# 1.66053906660e-27 kg * (1e5 m/s)^2 / 4.3597447222071e-18 J.
const AMU_ANGFS2_TO_HARTREE = 1.66053906660e-17 / 4.3597447222071e-18

"""Analytic test engine: E = k/2 |R - R0|^2, atomic units."""
struct Harmonic
    k::Float64
    R0::Matrix{Float64}
end
CoreHoleMD.energy_and_forces(h::Harmonic, R, symbols, step) = (0.5 * h.k * sum(abs2, R .- h.R0), -h.k .* (R .- h.R0))

function write_file(path, text)
    mkpath(dirname(path))
    write(path, text)
    return path
end

function write_velocities(path, symbols, V_angfs)
    open(path, "w") do io
        println(io, length(symbols))
        println(io, "test velocities, Angstrom/fs")
        for i in eachindex(symbols)
            @printf(io, "%s %.12f %.12f %.12f\n", symbols[i], V_angfs[1, i], V_angfs[2, i], V_angfs[3, i])
        end
    end
    return path
end

"""Last frame of a trajectory-style file, as a 3xN matrix."""
function last_frame(path, n_atoms)
    rows = readlines(path)[end-n_atoms+1:end]
    return reduce(hcat, [parse.(Float64, split(r)[2:4]) for r in rows])
end

mean(x) = sum(x) / length(x)

"""Kinetic energy (Hartree) of velocities in Angstrom/fs, by the SI route."""
ekin_si(masses_amu, V_angfs) = 0.5 * sum(masses_amu .* vec(sum(abs2, V_angfs; dims=1))) * AMU_ANGFS2_TO_HARTREE

@testset "CoreHoleMD" begin

@testset "unit conversions" begin
    @test velocity_au_to_angfs(velocity_angfs_to_au(0.0123)) ≈ 0.0123
    # 1 bohr per atomic time unit = 2.18769126364e6 m/s = 21.8769126364 Angstrom/fs
    @test velocity_au_to_angfs(1.0) ≈ 21.8769126364 rtol = 1e-7
    @test 0.5 * AMU_TO_AU * velocity_angfs_to_au(1.0)^2 ≈ 0.5 * AMU_ANGFS2_TO_HARTREE rtol = 1e-6
end

@testset "input file" begin
    mktempdir() do dir
        cp(joinpath(FIX, "h2o.xyz"), joinpath(mkpath(joinpath(dir, "ic")), "h2o.xyz"))
        path = write_file(joinpath(dir, "md.toml"), """
            [system]
            geometry = "ic/h2o.xyz"
            masses = { H = 2.014101778 }
            [md]
            dt_fs = 0.5
            n_steps = 3
            [output]
            dir = "out"
            """)
        inp = load_input(path)
        # Relative paths follow the input file, not the working directory.
        inp_elsewhere = cd(() -> load_input(path), mktempdir())
        @test inp_elsewhere.geometry == inp.geometry
        @test samefile(inp.geometry, joinpath(dir, "ic", "h2o.xyz"))
        @test inp.output_dir == joinpath(dirname(inp.source), "out")
        @test inp.velocities === nothing && inp.orca === nothing
        @test (inp.charge, inp.multiplicity, inp.save_every) == (0, 1, 1)
        @test resolve_masses(["O", "H", "H"], inp.masses) == [15.99491462, 2.014101778, 2.014101778]
        @test resolve_masses(["O", "h"], nothing) == [15.99491462, 1.00782503]
        @test_throws "3 atoms" resolve_masses(["O", "H", "H"], [16.0, 1.0])
        @test_throws "No default mass" resolve_masses(["Xx"], nothing)
        @test_throws "sets D, which the geometry does not contain" resolve_masses(["O", "H", "H"], Dict("D" => 2.014))

        bad(text) = load_input(write_file(joinpath(dir, "bad.toml"), text))
        base = "[system]\ngeometry = \"ic/h2o.xyz\"\n[md]\ndt_fs = 0.5\n"
        @test_throws "unknown key(s) n_step" bad(base * "n_step = 3\n")
        @test_throws "missing 'n_steps'" bad(base)
        @test_throws "must be an integer" bad(base * "n_steps = 2.5\n")
        @test_throws "must be true or false" bad(base * "n_steps = 3\n[output]\noverwrite = 1\n")
        @test_throws "dt_fs must be > 0" bad(replace(base, "0.5" => "0") * "n_steps = 3\n")
        @test_throws "may not set 'charge'" bad(base * "n_steps = 3\n[orca]\nexecutable = \"/bin/true\"\n" *
                                                "template = \"t.inp\"\n[orca.vars]\ncharge = 1\n")
        @test_throws "not on PATH" bad(base * "n_steps = 3\n[orca]\nexecutable = \"no-such-orca\"\ntemplate = \"t.inp\"\n")
    end
end

@testset "time step in fs or atomic units" begin
    mktempdir() do dir
        cp(joinpath(FIX, "h2o.xyz"), joinpath(dir, "h2o.xyz"))
        md(lines) = load_input(write_file(joinpath(dir, "md.toml"),
                                          "[system]\ngeometry = \"h2o.xyz\"\n[md]\nn_steps = 4\n$lines\n"))
        fs = md("dt_fs = 0.5")
        @test fs.dt_au ≈ 0.5 * FS_TO_AU && fs.dt_unit === :fs
        au = md("dt_au = 20")
        @test au.dt_au == 20.0 && au.dt_unit === :au
        @test md("dt_au = 41.341374575751").dt_au ≈ md("dt_fs = 1").dt_au
        @test_throws "gives both dt_fs and dt_au; give exactly one" md("dt_fs = 0.5\ndt_au = 20.67")
        @test_throws "has no time step; give exactly one: dt_fs" md("")
        @test_throws "dt_au must be > 0" md("dt_au = -1")
        @test_throws "'dt_au' in [md] must be a number" md("dt_au = \"20\"")
        @test fs_and_au(0.5 * FS_TO_AU) == "0.5 fs = 20.6707 a.u."
    end
end

@testset "ORCA input rendering" begin
    mktempdir() do dir
        cp(joinpath(FIX, "h2o.xyz"), joinpath(dir, "h2o.xyz"))
        exe = write_file(joinpath(dir, "fake_orca"), "#!/bin/sh\nexit 1\n")
        chmod(exe, 0o755)
        function engine(template; system="", vars="iroot = 18\nnroots = 30\n")
            write_file(joinpath(dir, "t.inp"), template)
            path = write_file(joinpath(dir, "md.toml"), """
                [system]
                geometry = "h2o.xyz"
                $system
                [md]
                dt_fs = 0.5
                n_steps = 1500
                [orca]
                executable = "./fake_orca"
                template = "t.inp"
                nprocs = 2
                [orca.vars]
                $vars
                """)
            return OrcaEngine(load_input(path))
        end
        tmpl = "%pal nprocs {{nprocs}} end\n! B3LYP def2-SVP EnGrad\n%tddft nroots {{ nroots }} iroot {{iroot}} end\n" *
               "* xyz {{charge}} {{multiplicity}}\n{{coords}}\n*\n"
        e = engine(tmpl)
        @test e.pad == 4                           # 1500 steps -> orca_calc_step_0000
        symbols, R = read_xyz(joinpath(dir, "h2o.xyz"))
        text = render_orca_input(e, symbols, R .* ANGSTROM_TO_BOHR)
        @test occursin("nprocs 2 end", text)
        @test occursin("nroots 30 iroot 18", text)
        @test occursin("* xyz 0 1\nO ", text)
        @test occursin(@sprintf("%16.10f", 0.763239), text)   # coordinates go back out in Angstrom
        @test !occursin("{{", text)

        commented = engine("# {{name}} and {{coords}} in a comment; EnGrad, * xyz 0 1\n" * tmpl * "%maxcore 10 # {{nothing}}\n")
        ctext = render_orca_input(commented, symbols, R .* ANGSTROM_TO_BOHR)
        @test !occursin("#", ctext) && occursin("%maxcore 10\n", ctext)
        @test_throws "does not request a gradient" engine("# EnGrad\n! B3LYP\n* xyz 0 1\n{{coords}}\n*\n")
        @test occursin("H ", render_orca_input(engine("! EnGrad\n* xyz +0 01\n{{coords}}\n*\n"),
                                               symbols, R .* ANGSTROM_TO_BOHR))

        listed = engine("! EnGrad\n%tddft xasloc[0] = {{xasloc}} end\n* xyz 0 1\n{{coords}}\n*\n";
                        vars="xasloc = [0, 11]")
        @test occursin("xasloc[0] = 0,11 end", render_orca_input(listed, symbols, R .* ANGSTROM_TO_BOHR))

        legacy = engine("! B3LYP def2-SVP EnGrad\n* xyz 0 1\n%coords%\n*\n")
        @test occursin("H ", render_orca_input(legacy, symbols, R .* ANGSTROM_TO_BOHR))

        @test_throws "{{basis}}" engine(replace(tmpl, "def2-SVP" => "{{basis}}"))
        @test_throws "no coordinate placeholder" engine(replace(tmpl, "{{coords}}" => ""))
        @test_throws "does not request a gradient" engine(replace(tmpl, "EnGrad" => ""))
        @test_throws "sets charge 0 and multiplicity 1" engine("! EnGrad\n* xyz 0 1\n{{coords}}\n*\n";
                                                              system="charge = 1\nmultiplicity = 2")
        @test_throws "ORCA executable not found" begin
            rm(exe)
            engine(tmpl)
        end
    end
end

@testset "shipped example renders" begin
    ex = load_input(joinpath(@__DIR__, "..", "examples", "h2o12_core_tddft", "md.toml"))
    symbols, R = read_xyz(ex.geometry)
    @test size(read_velocities(ex.velocities, symbols)) == (3, 36)
    @test resolve_masses(symbols, ex.masses)[1:3] == [15.99491, 1.00784, 1.00784]
    # Built directly so the check does not need ORCA on this machine.
    e = OrcaEngine(ex.orca, read(ex.orca.template, String), ex.charge, ex.multiplicity, ex.output_dir, 3)
    text = render_orca_input(e, symbols, R .* ANGSTROM_TO_BOHR)
    @test occursin("! LibXC(B3LYP) D3 DKH2 def2-TZVPD TightSCF EnGrad", text)
    @test occursin("nroots 30", text) && occursin("iroot 18", text) && occursin("%maxcore 3500", text)
    @test occursin("xasloc[0] = -1,-1\n", text) && occursin("orbwin[0] = 0,0,-1,-1", text)
    @test ex.orca.executable == "/path/to/orca" && ex.orca.mpi_prefix === nothing
    @test occursin("* xyz 0 1\n", text) && count(==('\n'), text) > 36 && !occursin("#", text)
end

@testset "water dimer example renders" begin
    ex = load_input(joinpath(@__DIR__, "..", "examples", "water_dimer_core_tddft", "md.toml"))
    symbols, R = read_xyz(ex.geometry)
    @test symbols == ["O", "H", "H", "O", "H", "H"] && ex.velocities === nothing
    @test ex.dt_au ≈ 0.25 * FS_TO_AU && ex.n_steps == 40
    e = OrcaEngine(ex.orca, read(ex.orca.template, String), ex.charge, ex.multiplicity, ex.output_dir, 3)
    text = render_orca_input(e, symbols, R .* ANGSTROM_TO_BOHR)
    @test occursin("! LibXC(B3LYP) D3 DKH2 def2-TZVPD VeryTightSCF EnGrad", text)
    @test occursin("nroots 5", text) && occursin("iroot 1\n", text) && occursin("xasloc[0] = -1,-1\n", text)
    @test occursin("etol 1e-9", text) && occursin("rtol 1e-7", text) && !occursin("#", text)
end

@testset "engrad parser" begin
    E, G = parse_orca_engrad(joinpath(FIX, "h2o.engrad"))
    @test E == -76.321241482133
    @test size(G) == (3, 3)
    @test G[:, 2] == [-0.000000003707, 0.002603056570, -0.000111500844]
    @test norm(sum(G; dims=2)) < 1e-6                  # no net force
    mktempdir() do dir
        broken = write_file(joinpath(dir, "x.engrad"), join(readlines(joinpath(FIX, "h2o.engrad"))[1:15], "\n"))
        @test_throws "truncated" parse_orca_engrad(broken)
    end
end

@testset "velocity file checks" begin
    mktempdir() do dir
        v = write_velocities(joinpath(dir, "v.dat"), ["O", "H", "O"], zeros(3, 3))
        @test_throws "atom 3 is 'O'" read_velocities(v, ["O", "H", "H"])
        @test_throws "has 3 atoms" read_velocities(v, ["O", "H"])
    end
end

@testset "MD driver against the exact harmonic oscillator" begin
    mktempdir() do dir
        cp(joinpath(FIX, "h2o.xyz"), joinpath(dir, "h2o.xyz"))
        symbols, R_ang = read_xyz(joinpath(dir, "h2o.xyz"))
        V_angfs = [0.0 0.01 -0.01; 0.002 0.0 0.003; -0.001 0.004 0.0]
        write_velocities(joinpath(dir, "h2o.dat"), symbols, V_angfs)
        toml(overwrite) = write_file(joinpath(dir, "md.toml"), """
            [system]
            geometry = "h2o.xyz"
            velocities = "h2o.dat"
            [md]
            dt_fs = 0.05
            n_steps = 400
            save_every = 50
            print_every = 100
            [output]
            dir = "."
            overwrite = $overwrite
            """)
        inp = load_input(toml(false))
        R0 = R_ang .* ANGSTROM_TO_BOHR .+ 0.05
        k = 0.5
        res = run_md(inp; engine=Harmonic(k, R0))

        masses_amu = resolve_masses(symbols, nothing)
        @test res.e_kin[1] ≈ ekin_si(masses_amu, V_angfs) rtol = 1e-6
        @test res.step == collect(0:50:400)

        # Each coordinate is an independent oscillator: u(t) = u0 cos wt + (v0/w) sin wt.
        m = masses_amu .* AMU_TO_AU
        w = sqrt.(k ./ m)'
        t = 400 * 0.05 * FS_TO_AU
        u0 = R_ang .* ANGSTROM_TO_BOHR .- R0
        v0 = velocity_angfs_to_au.(V_angfs)
        u_exact = u0 .* cos.(w .* t) .+ (v0 ./ w) .* sin.(w .* t)
        v_exact = -u0 .* w .* sin.(w .* t) .+ v0 .* cos.(w .* t)
        @test res.positions_bohr .- R0 ≈ u_exact rtol = 2e-3
        @test res.velocities_au ≈ v_exact rtol = 2e-3
        @test maximum(abs, res.e_tot .- res.e_tot[1]) < 1e-3 * res.e_tot[1]   # (ω dt)^2/8 ≈ 1.5e-4 for H

        # Files: frames, velocity units and precision, input copy, plot.
        @test count(==("3"), readlines(res.files.trajectory)) == 9
        @test last_frame(res.files.velocity, 3) ≈ velocity_au_to_angfs.(res.velocities_au) rtol = 1e-9
        @test last_frame(res.files.trajectory, 3) ≈ res.positions_bohr .* BOHR_TO_ANGSTROM atol = 5e-8
        @test isfile(res.files.input) && isfile(res.files.plot)
        @test occursin("Velocities: $(joinpath(dirname(inp.source), "h2o.dat"))", read(res.files.log, String))

        # A finished run is not overwritten unless the input says so; overwriting an output
        # directory that also holds the inputs (dir = ".") must leave the inputs alone.
        @test_throws "already holds an earlier run" run_md(inp; engine=Harmonic(k, R0))
        res2 = run_md(load_input(toml(true)); engine=Harmonic(k, R0))
        @test res2.e_tot ≈ res.e_tot
        @test isfile(joinpath(dir, "h2o.xyz")) && isfile(joinpath(dir, "h2o.dat")) && isfile(joinpath(dir, "md.toml"))

        # Multi-frame files are refused as initial conditions; the last frame on its own
        # restarts at the energy the run ended with.
        @test_throws "more than one frame" read_xyz(res.files.trajectory)
        write_file(joinpath(dir, "last.xyz"), "3\n\n" * join(readlines(res.files.trajectory)[end-2:end], "\n") * "\n")
        write_file(joinpath(dir, "last.dat"), "3\n\n" * join(readlines(res.files.velocity)[end-2:end], "\n") * "\n")
        cont = write_file(joinpath(dir, "cont.toml"), """
            [system]
            geometry = "last.xyz"
            velocities = "last.dat"
            [md]
            dt_fs = 0.05
            n_steps = 0
            [output]
            dir = "cont"
            """)
        res3 = run_md(cont; engine=Harmonic(k, R0))
        @test res3.e_tot[1] ≈ res.e_tot[end] rtol = 1e-6
    end
end

@testset "both time units in every output" begin
    mktempdir() do dir
        cp(joinpath(FIX, "h2o.xyz"), joinpath(dir, "h2o.xyz"))
        symbols, R_ang = read_xyz(joinpath(dir, "h2o.xyz"))
        R0 = R_ang .* ANGSTROM_TO_BOHR .+ 0.05
        function md_run(dt_line, name)
            path = write_file(joinpath(dir, "$name.toml"), """
                [system]
                geometry = "h2o.xyz"
                [md]
                $dt_line
                n_steps = 40
                print_every = 20
                [output]
                dir = "$name"
                """)
            console = joinpath(dir, "$name.console")
            res = open(io -> redirect_stdout(() -> run_md(path; engine=Harmonic(0.5, R0)), io), console, "w")
            return res, read(console, String), read(res.files.log, String)
        end
        fs, _, log_fs = md_run("dt_fs = 0.5", "fs")
        au, console, log = md_run("dt_au = $(0.5 * FS_TO_AU)", "au")     # the same step in atomic units
        @test au.e_tot ≈ fs.e_tot rtol = 1e-12
        @test au.positions_bohr ≈ fs.positions_bohr rtol = 1e-12

        # 40 steps of 0.5 fs = 20.6707 a.u.: 20 fs = 826.827 a.u.
        @test occursin("Time step: 0.5 fs = 20.6707 a.u. (given as dt_au); 40 steps = 20 fs = 826.827 a.u.", console)
        @test occursin("Step: 40 / 40 | Time: 20.0000 fs (826.83 a.u.)", console)
        @test occursin("Simulated time: 20 fs = 826.827 a.u. (40 steps of 0.5 fs = 20.6707 a.u.)", console)
        @test occursin("Time step: 0.5 fs = 20.6707 a.u. (given as dt_fs)", log_fs)
        header, summary = split(log, "Simulation Summary")
        @test occursin("Time step: 0.5 fs = 20.6707 a.u. (given as dt_au)", header)
        @test occursin("Simulated time: 20 fs = 826.827 a.u.", header)
        @test occursin("Time(a.u.)  Time(fs)", header)
        @test occursin(r"^40\s+826\.8275\s+20\.0000\s"m, header)                # log rows: a.u. and fs
        @test occursin("Time step: 0.5 fs = 20.6707 a.u.\nSimulated time: 20 fs = 826.827 a.u.\n", summary)
        for f in (au.files.trajectory, au.files.velocity)
            @test occursin("Frame: 40, Time: 826.8275 a.u. (20.0000 fs)", read(f, String))
        end

        # Energy plot: fs on the bottom axis, a.u. on the top one, over the same interval.
        p = CoreHoleMD.Analysis.plot_energies(au.time_au, au.e_pot, au.e_kin, au.e_tot; filename=joinpath(dir, "e.png"))
        @test isfile(joinpath(dir, "e.png"))
        @test p[1][:xaxis][:guide] == "Time (fs)" && p[2][:xaxis][:guide] == "Time (a.u.)"
        @test collect(p[1][:xaxis][:lims]) ≈ [0.0, 20.0]
        @test collect(p[2][:xaxis][:lims]) ≈ [0.0, 40 * 0.5 * FS_TO_AU]
    end
end

@testset "Wigner sampling from an ORCA .hess" begin
    h = read_orca_hess(joinpath(FIX, "h2o.hess"))
    @test h.symbols == ["O", "H", "H"]
    @test h.masses_amu == [15.999, 1.008, 1.008]
    vib = 7:9
    @test h.frequencies[vib] ≈ [1637.8569613165034, 3787.4994184922489, 3882.1899565115896]
    @test all(iszero, h.frequencies[1:6])

    # Mass-weighted modes: orthonormal, and they diagonalise the mass-weighted Hessian
    # with eigenvalues ω^2 (ω in a.u. from the frequencies in cm^-1).
    L = mass_weighted_modes(h)[:, vib]
    @test L' * L ≈ I atol = 1e-6
    m3 = repeat(h.masses_amu .* AMU_TO_AU, inner=3)
    Hmw = h.hessian ./ sqrt.(m3 * m3')
    ω = h.frequencies[vib] .* CM1_TO_HARTREE
    @test L' * Hmw * L ≈ Diagonal(ω .^ 2) rtol = 1e-3

    n = 20_000
    m = h.masses_amu .* AMU_TO_AU
    for T in (0.0, 2000.0)
        s = sample_wigner(h, T, n; rng=Xoshiro(20261220))
        f = T > 0 ? coth.(ω ./ (2 * BOLTZMANN_AU * T)) : ones(3)
        target = sum(ω .* f) / 4                      # <K> = <V> = sum_k (ω_k/4) coth(ω_k/2kT)
        K = [0.5 * sum(m' .* sum(abs2, s.velocities_au[:, :, i]; dims=1)) for i in 1:n]
        V = map(1:n) do i
            d = vec(s.positions_bohr[:, :, i] .- h.coords_bohr)
            0.5 * dot(d, h.hessian, d)
        end
        @test mean(K) ≈ target rtol = 0.02
        @test mean(V) ≈ target rtol = 0.02
        p = [norm(sum(m' .* s.velocities_au[:, :, i]; dims=2)) for i in 1:n]
        @test maximum(p) < 1e-5 * sqrt(2 * mean(K) * sum(m))    # no centre-of-mass motion
    end

    mktempdir() do dir
        s = sample_wigner(h, 0.0, 2; rng=Xoshiro(1))
        xyz, dat = write_md_initial_conditions(s.symbols, s.positions_bohr, s.velocities_au, 2,
                                               joinpath(dir, "w.xyz"), joinpath(dir, "w.dat"))
        symbols, R = read_xyz(xyz)
        @test symbols == ["O", "H", "H"]
        @test R .* ANGSTROM_TO_BOHR ≈ s.positions_bohr[:, :, 2] atol = 1e-9
        @test velocity_angfs_to_au.(read_velocities(dat, symbols)) ≈ s.velocities_au[:, :, 2] rtol = 1e-9
    end
end

if haskey(ENV, "AIMD_TEST_ORCA")
    include("orca_smoke.jl")
else
    @info "AIMD_TEST_ORCA is not set: skipping the ORCA smoke run"
end

end # @testset "CoreHoleMD"
