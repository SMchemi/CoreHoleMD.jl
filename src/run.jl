# run.jl -- the MD driver (Velocity Verlet, atomic units inside)

"""
    run_md(input_file::AbstractString; engine=nothing)
    run_md(input::MDInput; engine=nothing)

Runs one MD trajectory described by a TOML input (see `load_input`). Geometry and
velocities are read in Angstrom and Angstrom/fs and integrated in atomic units.
Everything is written to `[output] dir`: the trajectory, the velocities, the log, the
energy plot, a copy of the input and template, and one `orca_calc_step_NNN/` per step.

`engine` supplies energies and forces through `energy_and_forces`; by default it is
`OrcaEngine(input)`, which checks ORCA and the template before anything is written.
Returns a NamedTuple with the saved energies and the final state.
"""
run_md(path::AbstractString; kwargs...) = run_md(load_input(path); kwargs...)

function run_md(input::MDInput; engine=nothing)
    println("--- Initializing MD Simulation ---")
    println("Input file: $(input.source)")
    symbols, R_ang = read_xyz(input.geometry)
    n_atoms = length(symbols)
    masses_amu = resolve_masses(symbols, input.masses)
    V_angfs = input.velocities === nothing ? zeros(3, n_atoms) : read_velocities(input.velocities, symbols)
    engine = engine === nothing ? OrcaEngine(input) : engine
    files = prepare_output(input)
    println("Output directory: $(input.output_dir)")

    # Atomic units from here on: Bohr, Bohr/(a.u. time), electron masses, a.u. time.
    R = R_ang .* ANGSTROM_TO_BOHR
    V = velocity_angfs_to_au.(V_angfs)
    m = masses_amu .* AMU_TO_AU
    dt = input.dt_au
    n_steps = input.n_steps
    println("Time step: $(fs_and_au(dt)) (given as dt_$(input.dt_unit)); " *
            "$n_steps steps = $(fs_and_au(n_steps * dt))")

    initialize_md_log(files.log, log_settings(input), symbols, masses_amu)
    initialize_trajectory_file(files.trajectory)
    initialize_trajectory_file(files.velocity)

    start_time = time_ns()
    E_pot, F = checked_energy_and_forces(engine, R, symbols, 0)
    E_kin = calculate_kinetic_energy(m, V)
    E0 = E_pot + E_kin
    saved = (step=Int[], time_au=Float64[], e_pot=Float64[], e_kin=Float64[], e_tot=Float64[])

    function record!(step, t)
        push!(saved.step, step); push!(saved.time_au, t)
        push!(saved.e_pot, E_pot); push!(saved.e_kin, E_kin); push!(saved.e_tot, E_pot + E_kin)
        append_trajectory_xyz(files.trajectory, symbols, R, step, t, E_pot + E_kin, E_kin)
        append_trajectory_vel(files.velocity, symbols, V, step, t, E_pot + E_kin, E_kin)
    end

    record!(0, 0.0)
    append_md_log(files.log, 0, 0.0, E_pot, E_kin, E0, E0, n_atoms, "Initial configuration")
    @printf("Initial state: E_pot %.8f  E_kin %.8f  E_tot %.8f Ha\n", E_pot, E_kin, E0)
    println("--- Starting MD Loop ---")

    for step in 1:n_steps
        velocity_verlet_step!(R, V, F, m, dt)                 # v(t+dt/2), r(t+dt)
        E_pot, F = checked_energy_and_forces(engine, R, symbols, step)
        half_kick!(V, F, m, dt)                               # v(t+dt)
        E_kin = calculate_kinetic_energy(m, V)
        t = step * dt

        if step % input.save_every == 0 || step == n_steps
            record!(step, t)
        end
        if step % input.print_every == 0 || step == n_steps
            @printf("Step: %d / %d | Time: %.4f fs (%.2f a.u.) | E_pot: %.8f | E_kin: %.8f | E_tot: %.8f Ha\n",
                    step, n_steps, t * AU_TO_FS, t, E_pot, E_kin, E_pot + E_kin)
            append_md_log(files.log, step, t, E_pot, E_kin, E_pot + E_kin, E0, n_atoms)
        end
    end

    println("--- MD Loop Finished ---")
    elapsed = (time_ns() - start_time) / 1e9
    println("Simulated time: $(fs_and_au(n_steps * dt)) ($n_steps steps of $(fs_and_au(dt)))")
    finalize_md_log(files.log, n_steps, dt, elapsed, E_pot + E_kin, E0)
    plot_energies(saved.time_au, saved.e_pot, saved.e_kin, saved.e_tot; filename=files.plot)
    println("--- Simulation Complete ---")
    println("Output files saved in: $(input.output_dir)")
    return (; saved..., symbols, masses_amu, positions_bohr=R, velocities_au=V, files)
end

function checked_energy_and_forces(engine, R, symbols, step)
    E, F = energy_and_forces(engine, R, symbols, step)
    size(F) == size(R) || error("step $step: forces have size $(size(F)), positions $(size(R))")
    isfinite(E) && all(isfinite, F) || error("step $step: the engine returned a non-finite energy or force")
    return E, F
end

function log_settings(input::MDInput)
    dt = input.dt_au
    s = Pair{String,Any}[
        "Input file" => input.source,
        "Geometry" => input.geometry,
        "Velocities" => something(input.velocities, "none (start at rest)"),
        "Charge / multiplicity" => "$(input.charge) / $(input.multiplicity)",
        "Time step" => "$(fs_and_au(dt)) (given as dt_$(input.dt_unit))",
        "Number of steps" => input.n_steps,
        "Simulated time" => fs_and_au(input.n_steps * dt),
        "Save frequency" => "every $(input.save_every) steps",
    ]
    if input.orca !== nothing
        o = input.orca
        push!(s, "ORCA executable" => o.executable, "ORCA template" => o.template,
              "ORCA nprocs" => o.nprocs,
              "ORCA vars" => join(("$k = $(o.vars[k])" for k in sort(collect(keys(o.vars)))), ", "))
    end
    return s
end

"""
Output file names for `input`, after making sure `[output] dir` does not hold an earlier
run (or clearing it when `[output] overwrite = true`). Copies the input and template there.
"""
function prepare_output(input::MDInput)
    dir, p = input.output_dir, input.output_prefix
    files = (trajectory=joinpath(dir, "$(p)_trajectory.xyz"), velocity=joinpath(dir, "$(p)_velocity.dat"),
             log=joinpath(dir, "$(p)_md.log"), plot=joinpath(dir, "$(p)_energies.png"),
             input=joinpath(dir, "$(p)_input.toml"), template=joinpath(dir, "$(p)_template.inp"))
    template = input.orca === nothing ? nothing : input.orca.template
    protected = filter(!isnothing, [input.source, template, input.geometry, input.velocities])

    if isdir(dir)
        own = Set(basename.(values(files)))
        previous = filter(readdir(dir)) do f
            joinpath(dir, f) in protected && return false
            return f in own || startswith(f, "orca_calc_step_")
        end
        if !isempty(previous)
            input.overwrite || error("$dir already holds an earlier run ($(first(sort(previous))) and others). " *
                                     "Choose another [output] dir, or set [output] overwrite = true to replace it.")
            println("overwrite = true: removing $(length(previous)) entries of the earlier run in $dir")
            foreach(f -> rm(joinpath(dir, f); recursive=true), previous)
        end
    end
    mkpath(dir)
    input.source == files.input || cp(input.source, files.input; force=true)
    if template !== nothing && template != files.template
        cp(template, files.template; force=true)
    end
    return files
end

const USAGE = """
usage: julia --project=<CoreHoleMD dir> <CoreHoleMD dir>/run_md.jl <input.toml>

Paths in <input.toml> are relative to the file itself. See README.md and examples/.
"""

"""Command-line entry point: `main(["md.toml"])` runs that input. Returns an exit code."""
function main(args=ARGS)
    if length(args) != 1 || args[1] in ("-h", "--help")
        print(USAGE)
        return length(args) == 1 ? 0 : 2
    end
    run_md(args[1])
    return 0
end
