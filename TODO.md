# CoreHoleMD.jl TODO

Status as of 2026-12-20 (branch `refactor/portable-input`).

## Done

- [x] Package layout (`src/CoreHoleMD.jl`, `Project.toml`); `run_md.jl` and `sample_wigner.jl` are thin CLIs.
- [x] One TOML input per run; paths relative to the input file; unknown keys are errors.
- [x] No hard-coded paths in the code; no `cd`; ORCA runs with `Cmd(dir=...)`.
- [x] OpenMPI location is `[orca] mpi_prefix`, applied to the ORCA command only (not to `ENV`).
- [x] One ORCA template for every root and basis: `{{name}}` placeholders from `[orca.vars]`,
      `{{charge}}`/`{{multiplicity}}` from `[system]`, `{{nprocs}}` from Slurm.
- [x] Pre-flight checks before the first ORCA call: executable, template placeholders, `EnGrad`,
      `* xyz` charge/multiplicity against `[system]`.
- [x] ORCA step validation (normal termination, `.engrad` size) with the tail of the output in the error.
- [x] Masses from element symbols (isotope masses), per-element or per-atom override in amu.
- [x] Velocity units: Angstrom/fs ↔ bohr/a.u. conversion fixed (it was off by 41.34^2 ≈ 1709).
- [x] Velocity file: symbols checked against the geometry; written with 11 significant digits.
- [x] NaN/Inf energies or forces stop the run.
- [x] An existing run is not overwritten unless `[output] overwrite = true`.
- [x] Input and template copied into the output directory.
- [x] Wigner sampling: `.hess` parser fixed (it read row indices as values), masses converted
      to a.u., ORCA's Cartesian modes converted back to mass-weighted ones, 0 K works.
- [x] Tests without ORCA (`test/runtests.jl`) and an ORCA smoke run (`test/orca_smoke.jl`).
- [x] Slurm submission script (`slurm/submit_md.sh`).
- [x] ORCA 7.0.0 is the default (example, tests); `%pal` runs need the OpenMPI ORCA was built with (4.1.8).
      The TD-DFT test template uses `LibXC(B3LYP)`, because ORCA 7 refuses native-B3LYP TD-DFT gradients.
- [x] Time step as `[md] dt_fs` or `dt_au` (exactly one). Console, md.log (header, rows, summary
      with simulated time), trajectory/velocity headers and the energy plot show fs and a.u.
- [x] XASLoc switch: `xasloc[0] = {{xasloc}}` in the example template. Evaluated: keep it off for
      MD with ORCA 7.0.0, because its energy is offset by ε_loc − ε_MO0 and the gradient lacks that term.
- [x] Public release: `Manifest.toml` is not shipped (Julia 1.10–1.13 resolve their own); no personal
      paths or cluster names; water dimer O 1s example (energy conserved) ahead of the (H2O)12 one
      (known issue); package renamed `CoreHoleMD`.

## Next

- [ ] (H2O)12 example: define the core hole so that E_tot is conserved. With `orbwin 0,0` the hole
      moves between near-degenerate O 1s levels, the force spikes at each crossing, and E_tot jumps
      (README, "Energy conservation with TD-DFT forces"). Candidate: XASLoc on with the target O first
      in the geometry, plus E_pot − (ε_loc − ε_MO0) computed from the LMO and the canonical orbitals.

- [ ] Restart: continue a run in place from its last frame and `.gbw` (today: new input from the last frame).
- [ ] Energy-drift summary per atom instead of percent of the total energy.
- [ ] Temperature with 3N-6 (or 3N-3) degrees of freedom.
- [ ] Dipole parsing from ORCA output (feature-gated).
- [ ] Thermostat (`:thermostat` existed in the old config but was never implemented).
- [ ] OpenMolcas engine: a second `energy_and_forces` method next to `OrcaEngine`.
