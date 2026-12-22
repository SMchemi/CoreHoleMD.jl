# constants.jl
"""
Physical constants and unit conversions for MD simulations.
All values in atomic units (Hartree, Bohr, electron mass = 1).

References:
- CODATA 2018 recommended values
- NIST Physical Constants Database
"""
module PhysicalConstants

using Printf

export BOHR_TO_ANGSTROM, ANGSTROM_TO_BOHR
export FS_TO_AU, AU_TO_FS
export HARTREE_TO_EV, EV_TO_HARTREE
export HARTREE_TO_KCALMOL, KCALMOL_TO_HARTREE
export AU_TO_DEBYE, DEBYE_TO_AU
export BOLTZMANN_AU, AMU_TO_AU
export velocity_angfs_to_au, velocity_au_to_angfs, temperature_from_ekin, fs_and_au

# === Length ===
const BOHR_TO_ANGSTROM = 0.529177210903      # CODATA 2018: 1 Bohr = 0.529... Angstrom
const ANGSTROM_TO_BOHR = 1.0 / BOHR_TO_ANGSTROM

# === Time ===
const FS_TO_AU = 41.341374575751             # 1 fs = 41.34... a.u. time
const AU_TO_FS = 1.0 / FS_TO_AU              # 1 a.u. time = 0.0242 fs

# === Energy ===
const HARTREE_TO_EV = 27.211386245988        # CODATA 2018: 1 Hartree = 27.21... eV
const EV_TO_HARTREE = 1.0 / HARTREE_TO_EV
const HARTREE_TO_KCALMOL = 627.509474063     # 1 Hartree = 627.51... kcal/mol
const KCALMOL_TO_HARTREE = 1.0 / HARTREE_TO_KCALMOL

# === Dipole Moment ===
const AU_TO_DEBYE = 2.541746473              # e*Bohr to Debye
const DEBYE_TO_AU = 1.0 / AU_TO_DEBYE

# === Temperature ===
const BOLTZMANN_AU = 3.1668114e-6            # k_B in Hartree/Kelvin

# === Mass ===
const AMU_TO_AU = 1822.888486                # 1 amu in electron masses (m_e = 1)

# === Derived Conversion Functions ===

"""
    velocity_angfs_to_au(v_angfs)

Convert velocity from Angstrom/fs to Bohr/(a.u. time):
1 Å/fs = ANGSTROM_TO_BOHR bohr per FS_TO_AU a.u. of time ≈ 0.0457102 bohr/a.u.
"""
velocity_angfs_to_au(v_angfs) = v_angfs * ANGSTROM_TO_BOHR * AU_TO_FS

"""
    velocity_au_to_angfs(v_au)

Convert velocity from Bohr/(a.u. time) to Angstrom/fs:
1 bohr/a.u. = BOHR_TO_ANGSTROM Å per AU_TO_FS fs ≈ 21.8769 Å/fs.
"""
velocity_au_to_angfs(v_au) = v_au * BOHR_TO_ANGSTROM * FS_TO_AU

"""
    temperature_from_ekin(E_kin_au, n_atoms)

Calculate temperature (K) from kinetic energy (Hartree).
Uses: T = 2*E_kin / (3*N*k_B)
"""
temperature_from_ekin(E_kin_au, n_atoms) = 2.0 * E_kin_au / (3.0 * n_atoms * BOLTZMANN_AU)

"""
    fs_and_au(t_au) -> String

A time (atomic units) written in both units: `fs_and_au(20.670687)` is "0.5 fs = 20.6707 a.u.".
"""
fs_and_au(t_au::Real) = @sprintf("%.6g fs = %.6g a.u.", t_au * AU_TO_FS, t_au)

end # module PhysicalConstants
