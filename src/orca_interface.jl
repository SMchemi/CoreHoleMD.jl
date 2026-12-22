# orca_interface.jl
module OrcaInterface

using Printf
using ..PhysicalConstants: BOHR_TO_ANGSTROM
using ..Input: MDInput, OrcaSettings

export OrcaEngine, energy_and_forces, render_orca_input, parse_orca_engrad, step_paths, format_coords_for_orca

"""
    energy_and_forces(engine, positions_bohr, atom_symbols, step) -> (E_pot, forces)

The force provider interface used by `run_md`: energy in Hartree and forces (= -gradient)
in Hartree/Bohr as a [3 x N_atoms] matrix. `OrcaEngine` implements it; tests add methods
for analytic potentials.
"""
function energy_and_forces end

const STEP_PREFIX = "orca_calc_step"
const PLACEHOLDER = r"\{\{\s*([A-Za-z_][A-Za-z0-9_]*)\s*\}\}"

"""
Runs ORCA once per MD step in `<output dir>/orca_calc_step_NNN/` and reads the `.engrad`.
Build it with `OrcaEngine(input::MDInput)`, which checks the executable and the template
before the first step.
"""
struct OrcaEngine
    settings::OrcaSettings
    template::String
    charge::Int
    multiplicity::Int
    workdir::String
    pad::Int
end

function OrcaEngine(input::MDInput)
    o = input.orca
    o === nothing && error("$(input.source) has no [orca] section")
    isfile(o.executable) || error("ORCA executable not found: $(o.executable)")
    Sys.isexecutable(o.executable) || error("ORCA executable is not executable: $(o.executable)")
    if o.mpi_prefix !== nothing
        isdir(o.mpi_prefix) || error("[orca] mpi_prefix is not a directory: $(o.mpi_prefix)")
    end
    isfile(o.template) || error("ORCA template not found: $(o.template)")
    engine = OrcaEngine(o, read(o.template, String), input.charge, input.multiplicity,
                        input.output_dir, max(3, ndigits(input.n_steps)))
    # Render once so a template error stops the run before ORCA is started.
    render_orca_input(engine, ["H"], zeros(3, 1))
    return engine
end

step_label(step::Int, pad::Int) = "$(STEP_PREFIX)_$(lpad(step, pad, '0'))"

"""Absolute paths of the files of one ORCA step."""
function step_paths(workdir::AbstractString, step::Int, pad::Int)
    label = step_label(step, pad)
    dir = joinpath(workdir, label)
    return (step=step, dir=dir, basename=label,
            inp=joinpath(dir, label * ".inp"), engrad=joinpath(dir, label * ".engrad"),
            gbw=joinpath(dir, label * ".gbw"), out=joinpath(dir, label * ".out"),
            err=joinpath(dir, label * ".err"))
end

"""
Formats coordinates (Bohr) into ORCA's XYZ format string (Angstrom).
"""
function format_coords_for_orca(atom_symbols::AbstractVector{<:AbstractString}, positions_bohr::AbstractMatrix{Float64})
    lines = String[]
    for i in eachindex(atom_symbols)
        x, y, z = (positions_bohr[k, i] * BOHR_TO_ANGSTROM for k in 1:3)
        push!(lines, @sprintf("%-3s %16.10f %16.10f %16.10f", atom_symbols[i], x, y, z))
    end
    return join(lines, "\n")
end

"""
    strip_comments(text) -> String

Removes ORCA comments (`#` to the end of the line, outside double quotes), so that
placeholders and keywords written in comments are neither filled in nor checked.
"""
function strip_comments(text::AbstractString)
    out = IOBuffer()
    for line in eachsplit(text, '\n'; keepempty=true)
        in_quotes = false
        cut = lastindex(line) + 1
        for i in eachindex(line)
            c = line[i]
            c == '"' && (in_quotes = !in_quotes)
            if c == '#' && !in_quotes
                cut = i
                break
            end
        end
        kept = rstrip(SubString(line, firstindex(line), prevind(line, cut)))
        # Drop lines that were only a comment; keep genuinely empty lines.
        (isempty(kept) && cut <= lastindex(line)) || println(out, kept)
    end
    return String(take!(out))
end

"""
    render_orca_input(template, vars) -> String

Removes comments, then substitutes `{{name}}` placeholders from `vars` (and the legacy
`%coords%`). A placeholder without a value is an error.
"""
function render_orca_input(template::AbstractString, vars::AbstractDict{String,String})
    template = strip_comments(template)
    occursin("%coords%", template) || occursin(r"\{\{\s*coords\s*\}\}", template) ||
        error("ORCA template has no coordinate placeholder: put {{coords}} (or %coords%) between '* xyz' and '*'")
    text = replace(template, "%coords%" => vars["coords"])
    unresolved = String[]
    text = replace(text, PLACEHOLDER => function (s)
        name = match(PLACEHOLDER, s)[1]
        haskey(vars, name) && return vars[name]
        push!(unresolved, name)
        return s
    end)
    isempty(unresolved) ||
        error("ORCA template uses {{$(join(unique(unresolved), "}}, {{"))}} but no value is given; " *
              "set it in [orca.vars] (available: $(join(sort(collect(keys(vars))), ", ")))")
    return text
end

"""
    render_orca_input(engine, atom_symbols, positions_bohr) -> String

Renders the engine's template for one geometry and checks that the result asks for a
gradient and that its `* xyz <charge> <multiplicity>` line matches `[system]`.
"""
function render_orca_input(e::OrcaEngine, atom_symbols, positions_bohr)
    vars = copy(e.settings.vars)
    vars["coords"] = format_coords_for_orca(atom_symbols, positions_bohr)
    vars["charge"] = string(e.charge)
    vars["multiplicity"] = string(e.multiplicity)
    vars["nprocs"] = string(e.settings.nprocs)
    text = render_orca_input(e.template, vars)

    occursin(r"\bengrad\b"i, text) || occursin(r"runtyp\s+gradient"i, text) ||
        error("ORCA template $(e.settings.template) does not request a gradient (add EnGrad to the ! line)")
    m = match(r"^\s*\*\s*xyz\s+(\S+)\s+(\S+)"mi, text)
    m === nothing && error("ORCA template $(e.settings.template) has no '* xyz <charge> <multiplicity>' line")
    if tryparse(Int, m[1]) != e.charge || tryparse(Int, m[2]) != e.multiplicity
        error("ORCA template $(e.settings.template) sets charge $(m[1]) and multiplicity $(m[2]), " *
              "but [system] has charge $(e.charge) and multiplicity $(e.multiplicity); " *
              "write '* xyz {{charge}} {{multiplicity}}' in the template")
    end
    return text
end

function validate_orca_run(paths::NamedTuple; step::Int, engrad_min_bytes::Int=64)
    diagnostics = String[]
    if !isfile(paths.engrad)
        push!(diagnostics, "Missing gradient file: $(paths.engrad)")
    elseif filesize(paths.engrad) < engrad_min_bytes
        push!(diagnostics, "Gradient file too small ($(filesize(paths.engrad)) bytes): $(paths.engrad)")
    end
    if !isfile(paths.out)
        push!(diagnostics, "Missing ORCA stdout file: $(paths.out)")
    elseif !occursin("ORCA TERMINATED NORMALLY", file_tail(paths.out, 8192))
        push!(diagnostics, "Missing normal termination marker in output: $(paths.out)")
    end
    isempty(diagnostics) && return nothing
    error("ORCA run validation failed at step $step:\n  - $(join(diagnostics, "\n  - "))" *
          "\nLast lines of $(paths.out):\n$(last_lines(paths.out, 15))")
end

function file_tail(path::AbstractString, nbytes::Int)
    isfile(path) || return ""
    open(path, "r") do io
        seekend(io)
        seek(io, max(0, position(io) - nbytes))
        read(io, String)
    end
end

last_lines(path, n) = join(last(split(rstrip(file_tail(path, 16384)), '\n'), n), '\n')

"""
Parses ORCA .engrad file for energy and gradient.
Returns: potential_energy (Float64, Hartree), gradient (Matrix{Float64}, 3xN, Hartree/Bohr)
"""
function parse_orca_engrad(engrad_file::AbstractString; step::Union{Int,Nothing}=nothing)
    ctx = step === nothing ? "" : " (step $step)"
    isfile(engrad_file) || error("Cannot parse .engrad file$ctx: file not found at $engrad_file")
    lines = readlines(engrad_file)

    # Each block is a '#' header line, a '#'-only line, then the values.
    function block_start(header)
        i = findfirst(l -> occursin(header, l), lines)
        i === nothing && error("'$engrad_file'$ctx: no '$header' block")
        j = i + 1
        while j <= length(lines) && startswith(strip(lines[j]), "#")
            j += 1
        end
        j <= length(lines) || error("'$engrad_file'$ctx: '$header' block is empty")
        return j
    end

    n_atoms = parse(Int, strip(lines[block_start("# Number of atoms")]))
    n_atoms > 0 || error("'$engrad_file'$ctx: invalid number of atoms $n_atoms")
    energy = parse(Float64, strip(lines[block_start("# The current total energy in Eh")]))

    g0 = block_start("# The current gradient in Eh/bohr")
    stop = g0 + 3n_atoms - 1
    stop <= length(lines) || error("'$engrad_file'$ctx: gradient block is truncated")
    gradient = Matrix{Float64}(undef, 3, n_atoms)
    for (k, line) in enumerate(lines[g0:stop])
        v = tryparse(Float64, strip(line))
        v === nothing && error("'$engrad_file'$ctx: gradient component $k is not a number: '$line'")
        gradient[k] = v
    end
    return energy, gradient # Gradient G (Hartree/Bohr)
end

const ESSENTIAL_EXTENSIONS = (".inp", ".engrad", ".gbw", ".out", ".err")

function energy_and_forces(e::OrcaEngine, positions_bohr::Matrix{Float64},
                           atom_symbols::Vector{String}, step::Int)
    paths = step_paths(e.workdir, step, e.pad)
    mkpath(paths.dir)

    # Previous step's orbitals as the guess: ORCA picks up <basename>.gbw by itself.
    if step > 0
        prev = step_paths(e.workdir, step - 1, e.pad).gbw
        if isfile(prev)
            cp(prev, paths.gbw; force=true)
        else
            @warn "No orbitals from step $(step - 1) at $prev; ORCA starts from its own guess."
        end
    end

    write(paths.inp, render_orca_input(e, atom_symbols, positions_bohr))

    cmd = Cmd(`$(e.settings.executable) $(basename(paths.inp))`; dir=paths.dir)
    if e.settings.mpi_prefix !== nothing
        p = e.settings.mpi_prefix
        # Prepend without leaving an empty entry (which would mean the working directory).
        prepend(dir, var) = join(filter(!isempty, [dir, get(ENV, var, "")]), ":")
        cmd = addenv(cmd, "PATH" => prepend(joinpath(p, "bin"), "PATH"),
                          "LD_LIBRARY_PATH" => prepend(joinpath(p, "lib"), "LD_LIBRARY_PATH"))
    end
    try
        run(pipeline(cmd; stdout=paths.out, stderr=paths.err))
    catch err
        err isa ProcessFailedException || rethrow()
        error("ORCA failed at step $step (see $(paths.out) and $(paths.err)).\n" *
              "Last lines of $(paths.out):\n$(last_lines(paths.out, 15))")
    end

    validate_orca_run(paths; step=step)
    energy, gradient = parse_orca_engrad(paths.engrad; step=step)
    size(gradient, 2) == length(atom_symbols) ||
        error("$(paths.engrad) has $(size(gradient, 2)) atoms, the MD geometry has $(length(atom_symbols))")

    if e.settings.keep_files === :essential
        for f in readdir(paths.dir; join=true)
            isfile(f) && !any(endswith(f, ext) for ext in ESSENTIAL_EXTENSIONS) && rm(f)
        end
    end
    return energy, -gradient # F = -G (Units: Hartree/Bohr)
end

end # module OrcaInterface
