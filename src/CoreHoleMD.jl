"""
CoreHoleMD: ab initio molecular dynamics driven by ORCA energies and gradients.

One TOML input describes one run; see `run_md` and `load_input`.
"""
module CoreHoleMD

using Printf

include("constants.jl")
include("input.jl")
include("file_parsers.jl")
include("md_integrators.jl")
include("orca_interface.jl")
include("analysis.jl")
include("wigner_sampling.jl")

using .PhysicalConstants
using .Input
using .FileParsers
using .MDIntegrators
using .OrcaInterface
using .Analysis
using .WignerSampling

include("run.jl")

export run_md, load_input, MDInput, OrcaSettings, resolve_masses
export OrcaEngine, energy_and_forces, render_orca_input, parse_orca_engrad
export read_xyz, read_velocities
export OrcaHess, read_orca_hess, mass_weighted_modes, sample_wigner, sample_wigner_from_hess,
       write_md_initial_conditions

end # module CoreHoleMD
