# orca_smoke.jl -- short real ORCA trajectories (included by runtests.jl when AIMD_TEST_ORCA is set)
#
# Water from a 300 K Wigner sample, B3LYP-D3/def2-SVP:
#  - ground state, 5 fs at dt = 0.5 and 0.25 fs: the energy drift must fall as dt^2, which
#    tests units, forces and integrator together (started from an unrelated working directory);
#  - S1 (TD-DFT, LibXC(B3LYP)), 2 steps with keep_files = "essential": the {{iroot}} template path.
# The S1 template needs LibXC(B3LYP): ORCA 6.1.1 and 7.0.0 refuse the TD-DFT gradient with the
# native B3LYP, and ORCA 6.0.1's native-B3LYP S1 force was 1.2% off -dE/dR
# (README, "Energy conservation with TD-DFT forces").
# Output goes to AIMD_TEST_OUTDIR if set (only its run/ and elsewhere/ are replaced).

@testset "ORCA smoke run" begin
    orca = ENV["AIMD_TEST_ORCA"]
    root = get(ENV, "AIMD_TEST_OUTDIR", mktempdir())
    rundir, elsewhere = joinpath(root, "run"), joinpath(root, "elsewhere")
    rm(rundir; force=true, recursive=true)
    rm(elsewhere; force=true, recursive=true)
    mkpath(joinpath(rundir, "ic"))
    mkpath(elsewhere)

    s = sample_wigner_from_hess(joinpath(FIX, "h2o.hess"), 300.0, 1; rng=Xoshiro(42))
    write_md_initial_conditions(s.symbols, s.positions_bohr, s.velocities_au, 1,
                                joinpath(rundir, "ic", "w.xyz"), joinpath(rundir, "ic", "w.dat"))
    cp(joinpath(FIX, "h2o_s0.inp"), joinpath(rundir, "s0.inp"))
    cp(joinpath(FIX, "h2o_tddft.inp"), joinpath(rundir, "s1.inp"))
    function input(name; template, dt, n_steps, keep="all", vars="")
        write_file(joinpath(rundir, name * ".toml"), """
            [system]
            geometry = "ic/w.xyz"
            velocities = "ic/w.dat"
            masses = { O = 15.999, H = 1.008 }   # the .hess masses the sample was drawn with

            [md]
            dt_fs = $dt
            n_steps = $n_steps

            [orca]
            executable = "$orca"
            template = "$template"
            nprocs = 1
            keep_files = "$keep"

            [orca.vars]
            $vars

            [output]
            dir = "out_$name"
            """)
    end
    input("s0_dt050"; template="s0.inp", dt=0.5, n_steps=10)
    input("s0_dt025"; template="s0.inp", dt=0.25, n_steps=20)
    input("s1"; template="s1.inp", dt=0.5, n_steps=2, keep="essential", vars="nroots = 3\niroot = 1")

    a = cd(() -> run_md("../run/s0_dt050.toml"), elsewhere)
    @test isempty(readdir(elsewhere))                    # nothing written relative to the cwd
    b = run_md(joinpath(rundir, "s0_dt025.toml"))

    symbols, _ = read_xyz(joinpath(rundir, "ic", "w.xyz"))
    V_angfs = read_velocities(joinpath(rundir, "ic", "w.dat"), symbols)
    @test a.e_kin[1] ≈ ekin_si([15.999, 1.008, 1.008], V_angfs) rtol = 1e-6
    @test 0.001 < a.e_kin[1] < 0.05                      # a 300 K water sample, not 1709x off
    @test -76.5 < a.e_pot[1] < -76.0
    @test a.step == collect(0:10) && b.step == collect(0:20)
    drift_a = maximum(abs, a.e_tot .- a.e_tot[1])
    drift_b = maximum(abs, b.e_tot .- b.e_tot[1])
    @info @sprintf("ORCA S0: max |E_tot - E_tot(0)| over 5 fs = %.2e Ha (dt 0.5 fs), %.2e Ha (dt 0.25 fs), ratio %.2f",
                   drift_a, drift_b, drift_a / drift_b)
    @test drift_a < 1e-3
    @test 3 < drift_a / drift_b < 5                      # Velocity Verlet: drift ∝ dt^2

    out = joinpath(rundir, "out_s0_dt050")
    for step in 0:10
        stem = joinpath(out, @sprintf("orca_calc_step_%03d", step), @sprintf("orca_calc_step_%03d", step))
        text = read(stem * ".out", String)
        @test occursin("ORCA TERMINATED NORMALLY", text)
        # From step 1 on, the previous step's orbitals (copied to <basename>.gbw) are the guess.
        name = basename(stem)
        @test step == 0 || (occursin("The File: $name.gbw exists", text) && occursin("INITIAL GUESS: MOREAD", text))
        inp = read(stem * ".inp", String)
        @test occursin("* xyz 0 1", inp) && occursin("nprocs 1 end", inp) && !occursin("{{", inp)
    end
    @test isfile(joinpath(out, "md_run_input.toml")) && isfile(joinpath(out, "md_run_template.inp"))

    c = run_md(joinpath(rundir, "s1.toml"))
    @test c.e_pot[1] - a.e_pot[1] > 0.1                  # an excited state, ~7 eV above S0
    step1 = joinpath(rundir, "out_s1", "orca_calc_step_001")
    @test occursin("iroot 1", read(joinpath(step1, "orca_calc_step_001.inp"), String))
    left = Set(splitext(f)[2] for f in readdir(step1))
    @test issubset(left, Set([".inp", ".engrad", ".gbw", ".out", ".err"]))
end
