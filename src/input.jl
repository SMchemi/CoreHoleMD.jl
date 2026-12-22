# input.jl
"""
Run input: one TOML file per MD run.

Every relative path in the file is resolved against the directory that holds the file,
so a run directory (input, geometry, velocities, template) can live anywhere and the
code directory is never edited for a run.
"""
module Input

using TOML
using ..PhysicalConstants: FS_TO_AU

export MDInput, OrcaSettings, load_input, resolve_masses, element_symbol, ISOTOPE_MASSES

"""ORCA settings from the `[orca]` table; all paths are absolute."""
Base.@kwdef struct OrcaSettings
    executable::String
    template::String
    vars::Dict{String,String} = Dict{String,String}()  # {{name}} => value, from [orca.vars]
    nprocs::Int = 1                                     # value of {{nprocs}}
    mpi_prefix::Union{Nothing,String} = nothing         # prepends <prefix>/bin and <prefix>/lib for ORCA
    keep_files::Symbol = :all                           # :all or :essential
end

"""One MD run, read from a TOML input; all paths are absolute."""
Base.@kwdef struct MDInput
    source::String                                       # the TOML file itself
    geometry::String                                     # XYZ, Angstrom
    velocities::Union{Nothing,String} = nothing          # XYZ-like, Angstrom/fs; nothing = start at rest
    charge::Int = 0
    multiplicity::Int = 1
    masses::Union{Nothing,Vector{Float64},Dict{String,Float64}} = nothing  # amu: per atom or per element
    dt_au::Float64                                       # time step, atomic units of time
    dt_unit::Symbol = :fs                                # unit the input gave it in: :fs (dt_fs) or :au (dt_au)
    n_steps::Int
    save_every::Int = 1
    print_every::Int = 1
    output_dir::String
    output_prefix::String = "md_run"
    overwrite::Bool = false
    orca::Union{Nothing,OrcaSettings} = nothing
end

# Names the template engine provides itself; [orca.vars] may not redefine them.
const BUILTIN_VARS = ("coords", "charge", "multiplicity", "nprocs")

const KNOWN_KEYS = Dict(
    "" => ("system", "md", "orca", "output"),
    "system" => ("geometry", "velocities", "charge", "multiplicity", "masses"),
    "md" => ("dt_fs", "dt_au", "n_steps", "save_every", "print_every"),
    "orca" => ("executable", "template", "vars", "nprocs", "mpi_prefix", "keep_files"),
    "output" => ("dir", "prefix", "overwrite"),
)

function check_keys(table::AbstractDict, section::String, file::String)
    allowed = KNOWN_KEYS[section]
    unknown = setdiff(collect(keys(table)), allowed)
    isempty(unknown) && return nothing
    where = isempty(section) ? "top level" : "[$section]"
    error("$file: unknown key(s) $(join(sort(unknown), ", ")) in $where; allowed: $(join(allowed, ", "))")
end

function get_section(raw::AbstractDict, name::String, file::String; required::Bool)
    haskey(raw, name) || (required ? error("$file: missing [$name] section") : return nothing)
    sec = raw[name]
    sec isa AbstractDict || error("$file: '$name' must be a table ([$name])")
    check_keys(sec, name, file)
    return sec
end

function get_value(sec::AbstractDict, key::String, ::Type{T}, file::String, section::String;
                   default=nothing) where {T}
    if !haskey(sec, key)
        default === nothing && error("$file: missing '$key' in [$section]")
        return T(default)
    end
    v = sec[key]
    T === Float64 && v isa Real && !(v isa Bool) && return Float64(v)
    T === Int && v isa Integer && !(v isa Bool) && return Int(v)
    v isa T || error("$file: '$key' in [$section] must be $(T === Float64 ? "a number" : T === Int ? "an integer" :
                                                          T === Bool ? "true or false" : "a string"), got $(repr(v))")
    return v
end

"""
    time_step(md, file) -> (dt_au, unit)

The time step of `[md]`, given as exactly one of `dt_fs` (femtoseconds) or `dt_au` (atomic
units of time); returned in atomic units with the unit it was given in (`:fs` or `:au`).
"""
function time_step(md::AbstractDict, file::String)
    given = filter(k -> haskey(md, k), ["dt_fs", "dt_au"])
    if length(given) != 1
        what = isempty(given) ? "has no time step" : "gives both dt_fs and dt_au"
        error("$file: [md] $what; give exactly one: dt_fs = 0.5 (femtoseconds) or " *
              "dt_au = 20.67 (atomic units of time; 1 fs = $(round(FS_TO_AU; digits=4)) a.u.)")
    end
    key = only(given)
    dt = get_value(md, key, Float64, file, "md")
    dt > 0 || error("$file: [md] $key must be > 0")
    return key == "dt_fs" ? (dt * FS_TO_AU, :fs) : (dt, :au)
end

resolve_path(base::String, p::AbstractString) = normpath(joinpath(base, expanduser(p)))

function resolve_executable(base::String, exe::AbstractString, file::String)
    occursin('/', exe) && return resolve_path(base, exe)
    found = Sys.which(exe)
    found === nothing && error("$file: ORCA executable '$exe' is not on PATH; give its full path")
    return found
end

"""
    load_input(path) -> MDInput

Read a TOML run input. Relative paths inside it are resolved against `dirname(path)`.
Unknown keys are errors, so a misspelt key is not silently ignored.
"""
function load_input(path::AbstractString)
    file = abspath(expanduser(path))
    isfile(file) || error("Input file not found: $file")
    raw = TOML.parsefile(file)
    base = dirname(file)
    check_keys(raw, "", file)

    sys = get_section(raw, "system", file; required=true)
    md = get_section(raw, "md", file; required=true)
    out = something(get_section(raw, "output", file; required=false), Dict{String,Any}())
    orca_sec = get_section(raw, "orca", file; required=false)

    masses = nothing
    if haskey(sys, "masses")
        m = sys["masses"]
        if m isa AbstractVector
            all(x -> x isa Real, m) || error("$file: [system] masses must be numbers (amu)")
            masses = Float64.(m)
        elseif m isa AbstractDict
            all(x -> x isa Real, values(m)) || error("$file: [system] masses must be numbers (amu)")
            masses = Dict{String,Float64}(element_symbol(k) => Float64(v) for (k, v) in m)
        else
            error("$file: [system] masses must be a list (per atom) or a table (per element), in amu")
        end
    end

    orca = nothing
    if orca_sec !== nothing
        vars = Dict{String,String}()
        if haskey(orca_sec, "vars")
            orca_sec["vars"] isa AbstractDict || error("$file: [orca.vars] must be a table")
            for (k, v) in orca_sec["vars"]
                k in BUILTIN_VARS && error("$file: [orca.vars] may not set '$k'; it comes from " *
                                           (k == "nprocs" ? "[orca] nprocs" : "[system]"))
                v isa AbstractDict && error("$file: [orca.vars] '$k' must be a single value or a list")
                vars[k] = v isa AbstractVector ? join(v, ",") : string(v)   # [0, 11] -> "0,11"
            end
        end
        keep = get_value(orca_sec, "keep_files", String, file, "orca"; default="all")
        keep in ("all", "essential") || error("$file: [orca] keep_files must be \"all\" or \"essential\"")
        mpi = haskey(orca_sec, "mpi_prefix") ?
              resolve_path(base, get_value(orca_sec, "mpi_prefix", String, file, "orca")) : nothing
        default_nprocs = parse(Int, get(ENV, "SLURM_NTASKS", "1"))
        orca = OrcaSettings(
            executable=resolve_executable(base, get_value(orca_sec, "executable", String, file, "orca"), file),
            template=resolve_path(base, get_value(orca_sec, "template", String, file, "orca")),
            vars=vars,
            nprocs=get_value(orca_sec, "nprocs", Int, file, "orca"; default=default_nprocs),
            mpi_prefix=mpi,
            keep_files=Symbol(keep),
        )
        orca.nprocs >= 1 || error("$file: [orca] nprocs must be >= 1")
    end

    dt_au, dt_unit = time_step(md, file)
    input = MDInput(
        source=file,
        geometry=resolve_path(base, get_value(sys, "geometry", String, file, "system")),
        velocities=haskey(sys, "velocities") ?
                   resolve_path(base, get_value(sys, "velocities", String, file, "system")) : nothing,
        charge=get_value(sys, "charge", Int, file, "system"; default=0),
        multiplicity=get_value(sys, "multiplicity", Int, file, "system"; default=1),
        masses=masses,
        dt_au=dt_au,
        dt_unit=dt_unit,
        n_steps=get_value(md, "n_steps", Int, file, "md"),
        save_every=get_value(md, "save_every", Int, file, "md"; default=1),
        print_every=get_value(md, "print_every", Int, file, "md"; default=1),
        output_dir=resolve_path(base, get_value(out, "dir", String, file, "output"; default="md_output")),
        output_prefix=get_value(out, "prefix", String, file, "output"; default="md_run"),
        overwrite=get_value(out, "overwrite", Bool, file, "output"; default=false),
        orca=orca,
    )

    input.n_steps >= 0 || error("$file: [md] n_steps must be >= 0")
    input.save_every >= 1 || error("$file: [md] save_every must be >= 1")
    input.print_every >= 1 || error("$file: [md] print_every must be >= 1")
    input.multiplicity >= 1 || error("$file: [system] multiplicity must be >= 1")
    return input
end

# Mass of the most abundant isotope, amu (NIST Atomic Weights and Isotopic Compositions).
const ISOTOPE_MASSES = Dict{String,Float64}(
    "H" => 1.00782503, "He" => 4.00260325, "Li" => 7.01600344, "Be" => 9.0121831,
    "B" => 11.00930536, "C" => 12.0, "N" => 14.00307400, "O" => 15.99491462,
    "F" => 18.99840316, "Ne" => 19.99244018, "Na" => 22.98976928, "Mg" => 23.98504170,
    "Al" => 26.98153853, "Si" => 27.97692653, "P" => 30.97376200, "S" => 31.97207117,
    "Cl" => 34.96885268, "Ar" => 39.96238312, "K" => 38.96370649, "Ca" => 39.96259086,
    "Sc" => 44.95590828, "Ti" => 47.94794198, "V" => 50.94395704, "Cr" => 51.94050623,
    "Mn" => 54.93804391, "Fe" => 55.93493633, "Co" => 58.93319429, "Ni" => 57.93534241,
    "Cu" => 62.92959772, "Zn" => 63.92914201, "Ga" => 68.9255735, "Ge" => 73.92117776,
    "As" => 74.92159457, "Se" => 79.9165218, "Br" => 78.9183376, "Kr" => 83.9114977,
)

"""Normalise an atom label to an element symbol: "o" -> "O", "CL" -> "Cl"."""
element_symbol(label::AbstractString) = uppercasefirst(lowercase(strip(label)))

"""
    resolve_masses(symbols, spec) -> Vector{Float64} (amu)

`spec` is `nothing` (isotope masses from `ISOTOPE_MASSES`), a per-atom vector, or a
per-element Dict that overrides the table for the elements it names.
"""
function resolve_masses(symbols::AbstractVector{<:AbstractString}, spec)
    if spec isa AbstractVector
        length(spec) == length(symbols) ||
            error("[system] masses has $(length(spec)) entries but the geometry has $(length(symbols)) atoms")
        return Float64.(spec)
    end
    overrides = spec === nothing ? Dict{String,Float64}() : spec
    present = Set(element_symbol.(symbols))
    unused = sort([el for el in keys(overrides) if !(el in present)])
    isempty(unused) ||
        error("[system] masses sets $(join(unused, ", ")), which the geometry does not contain " *
              "(elements present: $(join(sort(collect(present)), ", ")))")
    map(symbols) do s
        el = element_symbol(s)
        haskey(overrides, el) && return overrides[el]
        haskey(ISOTOPE_MASSES, el) && return ISOTOPE_MASSES[el]
        error("No default mass for atom '$s'; set it in [system] masses, e.g. masses = { $el = ... }")
    end
end

end # module Input
