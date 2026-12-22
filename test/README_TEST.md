# Tests

```bash
julia --project=. test/runtests.jl          # no ORCA needed
```

| testset | checks |
|---|---|
| unit conversions | Angstrom/fs ↔ bohr/a.u. against the SI value of 1 bohr/a.u. = 21.8769 Angstrom/fs |
| input file | paths resolve against the input file from any working directory; defaults; misspelt or missing keys are errors |
| time step in fs or atomic units | `dt_fs` and `dt_au` give the same step; both, neither, a non-positive or a non-numeric step are errors |
| ORCA input rendering | placeholders, list values (`xasloc = [0, 11]` → `0,11`), legacy `%coords%`, comments ignored, and the errors for a missing value, a missing coordinate placeholder, no `EnGrad`, a charge/multiplicity mismatch, a missing executable |
| example inputs render | `examples/h2o12_core_tddft` and `examples/water_dimer_core_tddft` load and render without ORCA: template keywords, `[orca.vars]`, the `/path/to/orca` placeholder |
| engrad parser | values of `fixtures/h2o.engrad`, truncated file |
| velocity file checks | atom count and symbols must match the geometry |
| MD driver | 400 steps on a harmonic potential against the exact solution, plus initial E_kin by the SI route, output files, overwrite protection (inputs in the output dir survive), multi-frame files refused, restart from the last frame |
| both time units in every output | a run given `dt_au` matches the same run given `dt_fs`; console, md.log header, rows and summary (simulated time), trajectory and velocity headers, and the energy plot (fs bottom axis, a.u. top axis) all show fs and a.u. |
| Wigner sampling | `fixtures/h2o.hess`: modes diagonalise the mass-weighted Hessian; ⟨K⟩ = ⟨V⟩ = Σ (ω/4) coth(ω/2kT) at 0 K and 2000 K; no centre-of-mass motion; files read back |

## ORCA smoke run

`test/orca_smoke.jl` runs when `AIMD_TEST_ORCA` points to an ORCA executable. Water starts
from a 300 K Wigner sample.

- Ground state, 5 fs at dt = 0.5 and 0.25 fs, the first started from an unrelated working
  directory. The energy drift must fall about 4x when dt is halved (Velocity Verlet,
  drift ∝ dt²). This tests units, forces and integrator together. Measured with ORCA
  7.0.0: 2.04e-4 → 6.0e-5 Ha (ratio 3.4; ORCA 6.0.1 gave 2.0e-4 → 5.0e-5). Every step after the first must read the previous step's orbitals as its
  guess (`The File: <step>.gbw exists`, `INITIAL GUESS: MOREAD` in the ORCA output).
- S1 TD-DFT (LibXC(B3LYP)), 2 steps with `keep_files = "essential"`, for the `{{iroot}}` template
  path. ORCA 6.1.1 and 7.0.0 refuse the TD-DFT gradient with the native `B3LYP`, so the
  fixture uses `LibXC(B3LYP)`.

The S1 run only checks the template path; its drift is not tested.
- With ORCA 7.0.0 and LibXC(B3LYP), the S1 drift falls with dt: 7.6e-4, 1.7e-4 and 3.0e-5 Ha over
  3 fs at dt = 0.5, 0.25 and 0.125 fs. Testing it would take 42 more TD-DFT gradients.
- The 1% S1 force error and the drift floor found earlier came from the native-B3LYP gradient of
  ORCA 6.0.1 (README, "Energy conservation with TD-DFT forces").

Run it through your batch system, for example Slurm:

```bash
sbatch -p <partition> -n 1 --wrap \
  'AIMD_TEST_ORCA=/path/to/orca AIMD_TEST_OUTDIR=$PWD/logs/orca_smoke julia --project=. test/runtests.jl'
```

`AIMD_TEST_OUTDIR` keeps the trajectory for inspection; without it a temporary
directory is used.
