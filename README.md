# CoreHoleMD.jl

Born–Oppenheimer molecular dynamics on core-excited potential energy surfaces, in Julia:
Velocity Verlet on ORCA TD-DFT energies and gradients of an O 1s (or other core) excited state,
with the force and energy-conservation checks that core-hole states need. Ground states and
valence excited states run the same way. Initial conditions come from Wigner sampling of an ORCA
frequency calculation.

A run follows one state, the root chosen with `iroot`. There is no surface hopping, nonadiabatic
coupling or state tracking.

One run is one directory with one TOML input. Every relative path in the input is
resolved against the input file, so nothing in the code directory is edited for a run
and the job can be started from anywhere.

## Setup

Julia 1.10 or newer and ORCA (tested with ORCA 7.0.0). ORCA's parallel (`%pal`) runs need the
OpenMPI version ORCA was built with (4.1.8 for ORCA 7.0.0). If that OpenMPI is not on `PATH`, give
its install prefix as `[orca] mpi_prefix`.

```bash
cd /path/to/CoreHoleMD.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## A run

```
my_run/
├── md.toml          the input
├── core_tddft.inp   ORCA template
├── start.xyz        geometry, Angstrom
└── start.dat        velocities, Angstrom/fs (optional)
```

```toml
[system]
geometry = "start.xyz"
velocities = "start.dat"        # leave out to start at rest
charge = 0
multiplicity = 1
# masses = { H = 1.00784 }      # amu; per element, or a list per atom.
                                # Default: most abundant isotope of each element.
[md]
dt_fs = 0.5                     # time step in fs, or dt_au = 20.67 in atomic units: give one
n_steps = 40
save_every = 1                  # trajectory frames
print_every = 1                 # log lines

[orca]
executable = "/path/to/orca"      # or "orca" if it is on PATH
template = "core_tddft.inp"
# mpi_prefix = "/path/to/openmpi"  # optional: puts its bin/ and lib/ on ORCA's PATH
# nprocs = 4                    # value of {{nprocs}}; default: the Slurm task count, else 1
keep_files = "all"              # or "essential": keep only .inp .out .err .engrad .gbw

[orca.vars]                     # {{name}} placeholders in the template
basis = "def2-TZVPD"
nroots = 30
iroot = 18
maxcore = 3500
xasloc = "-1,-1"                # XASLoc off; see "Core excitations" below

[output]
dir = "md_output"               # relative to md.toml, or absolute
prefix = "md_run"
# overwrite = true              # replace an earlier run in dir (it is refused otherwise)
```

`[md]` keys:

| key | value |
|---|---|
| `dt_fs` | time step in femtoseconds |
| `dt_au` | time step in atomic units of time (1 fs = 41.3414 a.u., 1 a.u. = 0.0241888 fs) |
| `n_steps` | number of steps; the run covers `n_steps` × dt |
| `save_every` | write a trajectory and velocity frame every this many steps (default 1) |
| `print_every` | write a log line every this many steps (default 1) |

Give the time step exactly once, as `dt_fs` or as `dt_au`; both or neither is an error.
Every output shows times in both units.

A misspelt key is an error, not a silent default.

### Examples

Set `[orca] executable` (and `mpi_prefix` for `%pal` runs) before running either.

| directory | run | what it shows |
|---|---|---|
| `examples/water_dimer_core_tddft/` | water dimer, O 1s core-excited state, 0.25 fs × 40 steps from rest, about 13 s per step on one core | start here: E_tot is conserved, max\|E_tot − E_tot(0)\| = 1.9e-5 Ha over 10 fs while E_kin grows to 4.2e-3 Ha |
| `examples/h2o12_core_tddft/` | (H2O)12, O 1s core-excited state (iroot 18), 0.5 fs × 40 steps, about 16 min per step on one core | a known failure: the core hole moves between near-degenerate O 1s levels and E_tot jumps (Known issues) |

### Run it

Through Slurm (the job runs in the input's directory):

```bash
/path/to/CoreHoleMD.jl/slurm/submit_md.sh <partition> 4 my_run/md.toml
```

The arguments are partition, number of CPUs for ORCA, and the input; any further
arguments go to `sbatch` (e.g. `--time=12:00:00`).

Directly, inside an allocation:

```bash
julia --project=/path/to/CoreHoleMD.jl /path/to/CoreHoleMD.jl/run_md.jl my_run/md.toml
```

From Julia: `using CoreHoleMD; run_md("my_run/md.toml")`.

### ORCA template

A normal ORCA input with placeholders:

| placeholder | value |
|---|---|
| `{{coords}}` (or the older `%coords%`) | the current geometry, Angstrom |
| `{{charge}}`, `{{multiplicity}}` | `[system]` |
| `{{nprocs}}` | `[orca] nprocs`, default `$SLURM_NTASKS`, else 1 |
| `{{anything}}` | `[orca.vars] anything`; a list such as `[0, 11]` is written `0,11` |

```
%pal nprocs {{nprocs}} end
! LibXC(B3LYP) D3 DKH2 {{basis}} TightSCF EnGrad
%tddft
  nroots {{nroots}}
  iroot {{iroot}}
end
* xyz {{charge}} {{multiplicity}}
{{coords}}
*
```

Comments (`#` to the end of the line) are removed before anything else, so placeholders in comments are ignored. The template is checked before the first ORCA call. These are errors: a placeholder
without a value, no coordinate placeholder, no gradient request (`EnGrad`), or a
`* xyz` line whose charge and multiplicity differ from `[system]`. One template therefore
covers every root and basis set; only `[orca.vars]` changes between runs.

### Core excitations: `orbwin` and XASLoc

The example template restricts the TD-DFT donors to MO 0 (`orbwin[0] = 0,0,-1,-1`) and has
`xasloc[0] = {{xasloc}}` in its `%tddft` block:

| `xasloc` in `[orca.vars]` | what ORCA does | donor orbital (MO 0) |
|---|---|---|
| `"-1,-1"` | XASLoc off (ORCA's default) | the lowest canonical MO: the deepest O 1s, on whichever O that is at this geometry |
| `"0,11"` (or `[0, 11]`) | Pipek-Mezey localisation of MOs 0–11 (the 12 O 1s of (H2O)12) before TD-DFT | the localised 1s of the first O in the geometry |

ORCA orders the localised orbitals by atom index, so with XASLoc the core hole stays on the
first O for the whole trajectory. Without XASLoc, MO 0 can move to another O when two O 1s levels
cross. The two settings give different states, so `iroot` has to be chosen again when XASLoc is
switched.

**Keep XASLoc off for AIMD with ORCA 7.0.0.** With XASLoc on, ORCA's forces are those of the
localised-hole state. Its energy, however, carries the canonical orbital energy of MO 0 in place of
that of the localised 1s. E_pot and E_tot are then off by a geometry-dependent ε_loc − ε_MO0, and
energy conservation cannot be checked. Only symmetry-equivalent atoms (degenerate 1s levels, as in the
manual's TiCl4 example) are unaffected. The measurements are in "Energy conservation with TD-DFT
forces" below.

### Output

In `[output] dir`:

| file | content |
|---|---|
| `md_run_trajectory.xyz` | positions, Angstrom; header has time (a.u. and fs), E_tot, T |
| `md_run_velocity.dat` | velocities, Angstrom/fs, same layout, full precision |
| `md_run_md.log` | settings (time step and simulated time in fs and a.u.), per-step energies with time in a.u. and fs, drift, temperature; summary with the simulated time and wall time per gradient |
| `md_run_energies.png` | E_pot, E_kin, E_tot vs time: fs on the bottom axis, a.u. on the top axis |
| `md_run_input.toml`, `md_run_template.inp` | copies of the input and template |
| `orca_calc_step_NNN/` | ORCA input, output, `.engrad`, `.gbw` of each step |

Each step starts from the previous step's orbitals (`.gbw`). The last frames of the
trajectory and velocity files can be used directly as `geometry` and `velocities` of a
new input to continue a run.

## Initial conditions: Wigner sampling

From an ORCA frequency calculation (`.hess`):

```bash
julia --project=/path/to/CoreHoleMD.jl /path/to/CoreHoleMD.jl/sample_wigner.jl water.hess 0 100 ic/ [seed]
```

This writes `ic/wigner_0001.xyz` (Angstrom) and `ic/wigner_0001.dat` (Angstrom/fs), and
so on, sampled at 0 K. Modes at or below 10 cm^-1 (translations and rotations) and
imaginary modes are not sampled. The samples use the masses in the `.hess` file. Set
the same masses in `[system] masses` if the MD should use them too.

## Energy conservation with TD-DFT forces

Measured with ORCA 7.0.0 on 1 core. The force error is (|F| − FD)/FD, where FD is a central
difference of the energy along the force direction, extrapolated to h → 0 from two step sizes.

| system, state | setting | force error | max\|E_tot − E_tot(0)\| over 3 fs, dt 0.5 / 0.25 / 0.125 fs | s/step |
|---|---|---|---|---|
| water, S0 (smoke test, 5 fs) | native B3LYP | < 1e-3 | 2.0e-4 / 6.0e-5 / – | 1 |
| water, valence S1 | `LibXC(B3LYP)` | < 1e-3 | 7.6e-4 / 1.7e-4 / 3.0e-5 | 2 |
| water, O 1s core | (H2O)12 template (TightSCF), XASLoc off | 5e-5 | 1.0e-4 / 3.0e-5 / 1.5e-5 | 4–6 |
| water dimer, O 1s core | dimer example: VeryTightSCF, XASLoc off | ≤ 0.8% | 7.8e-5 / 1.9e-5 / 7.2e-6 | 14–16 |
| water dimer, O 1s core | TightSCF, XASLoc on | −274% | 1.8e-2 / 1.8e-2 / 1.8e-2 | 16–18 |
| (H2O)12, O 1s core, iroot 18 | (H2O)12 example, XASLoc off | +1760% (h = 0.01, at a 1s crossing) | over 2 fs: 2.7e-3 / 0.31 / – | 950 |
| (H2O)12, O 1s core | XASLoc on (`0,11`) | −630% (h = 0.01) | not run | 1150–1260 |

- **TD-DFT gradients need `LibXC(B3LYP)`.**
  - ORCA 6.1.1 and 7.0.0 refuse the native `B3LYP` for them.
  - ORCA 6.0.1 accepted it, and its force was 1.2% off −dE/dR. That gave a drift of about 8e-4 Ha
    which did not fall with dt (1.3e-3 / 8.8e-4 / 7.7e-4 Ha on water S1).
  - With `LibXC(B3LYP)` the same check gives < 1e-3 in both versions, as for S0, and the S1
    drift falls with dt.
- **XASLoc breaks energy conservation in ORCA 7.0.0** unless the localised 1s orbitals are
  symmetry-equivalent.
  - ORCA puts the localised 1s on the hole but keeps the canonical orbital energy of MO 0, so the
    reported energy is off by ε_loc − ε_MO0 (0.078 Ha in the dimer).
  - The gradient lacks that term. It is the correct gradient of the localised-hole state, so the
    trajectory itself follows the right forces, but E_pot and E_tot in the log are wrong.
  - XASLoc is only safe for symmetry-equivalent atoms (degenerate core levels), the case the ORCA
    manual uses it for. Keep `xasloc = "-1,-1"` for AIMD.
- **TightSCF leaves noise.** It stops on an energy check with density changes still near 1e-5,
  which leaves 1–4e-5 Ha of noise in TD-DFT core-excitation energies. The noise shows as single-step
  outliers and as a drift floor near 1e-5 Ha.
  - VeryTightSCF with `%tddft etol 1e-9 rtol 1e-7` removes it at little cost (dimer: 3.4e-5 → 1.9e-5
    Ha at dt 0.25 fs).
  - Use it when energy conservation is the quantity being judged.

## Known issues

**The (H2O)12 example does not conserve energy, with XASLoc off or on.** It is kept as the case a
better core-hole definition has to fix.
- Its O 1s levels lie within 1e-4 to 4e-4 Ha of each other. With `orbwin 0,0` and XASLoc off, the
  hole moves to another O whenever two levels cross.
- At each crossing the force spikes: |G| reaches 0.3–4 Ha/bohr against 0.1 otherwise. E_tot then
  jumps: +2.2e-3 Ha at the first step from rest, and 0.31 Ha at 1.25 fs in a run at dt 0.25 fs.
  A smaller dt does not help.
- An earlier production run with ORCA 6.0.1 shows the same jumps; ORCA 7.0.0 reproduces its first
  steps to 5e-5 Ha.
- With XASLoc on, the hole stays on one O and the forces are smooth, but the logged energy has the
  ε_loc − ε_MO0 offset described above.
- The water dimer has no such problem: its two O 1s levels are 0.078 Ha apart.

## Units

Inputs: Angstrom, Angstrom/fs, amu; the time step in fs (`dt_fs`) or atomic units (`dt_au`).
Outputs give every time in both fs and a.u. Inside: atomic units (bohr, bohr/a.u. time,
electron masses, Hartree). Conversions are in `src/constants.jl`.

## Tests

```bash
julia --project=. test/runtests.jl
```

These tests need no ORCA. They cover:
- unit conversions;
- input parsing and its errors;
- template checks;
- the `.engrad` parser;
- the MD driver against the exact harmonic oscillator;
- Wigner statistics.

`AIMD_TEST_ORCA=/path/to/orca` adds short ORCA water trajectories (ground state and TD-DFT,
about 35 small ORCA calls); run it through your batch system. `test/README_TEST.md` has the
details.

## Changes from `config.jl`

| old `config.jl` key | new input |
|---|---|
| `:position_file`, `:velocity_file` | `[system] geometry`, `velocities` (relative to the input) |
| `:orca_template_file` | `[orca] template` |
| `:output_dir`, `:use_work_dir`, `:work_root`, `:work_subdir` | `[output] dir` (relative to the input, or absolute) |
| `:masses` (36 numbers in a.u.) | default isotope masses, or `[system] masses` in amu |
| `:dt_fs`, `:dt` | `[md] dt_fs` (fs) or `dt_au` (a.u.) |
| `:target_state_index` | `iroot` in `[orca.vars]`, used as `{{iroot}}` |
| `:charge`, `:multiplicity` (were unused) | `[system]`, checked against the template |
| `:orca_executable` | `[orca] executable` |
| hard-coded `/opt/openmpi-4.1.6` | `[orca] mpi_prefix` |
| `:cleanup_step_files` | `[orca] keep_files` |
| `:save_freq`, `:print_freq` | `[md] save_every`, `print_every` |
