# analysis.jl
module Analysis

using Plots
using Dates
using Printf

using ..PhysicalConstants: BOHR_TO_ANGSTROM, AU_TO_FS, velocity_au_to_angfs, temperature_from_ekin, fs_and_au

export plot_energies, initialize_trajectory_file, append_trajectory_xyz, append_trajectory_vel,
       initialize_md_log, append_md_log, finalize_md_log

"""
    plot_energies(times_au, Es_pot, Es_kin, Es_tot; filename="energies.png") -> plot

Plots potential, kinetic and total energy against time, saves the plot to `filename` and
returns it. Times are given in atomic units; the bottom axis is in fs, the top axis in a.u.
"""
function plot_energies(times_au, Es_pot, Es_kin, Es_tot; filename="energies.png")
    if isempty(times_au) || isempty(Es_pot) || isempty(Es_kin) || isempty(Es_tot)
        @warn "No energy data to plot."
        return nothing
    end
    # GR needs no display when it writes files only (batch nodes have none).
    haskey(ENV, "GKSwstype") || (ENV["GKSwstype"] = "100")
    times_fs = times_au .* AU_TO_FS
    # Equal limits on both axes keep the fs and a.u. ticks aligned (one point: automatic limits).
    span(t) = first(t) < last(t) ? (; xlims=(first(t), last(t))) : (;)
    # No title: it would sit on the top (a.u.) axis label.
    p = plot(times_fs, Es_pot; label="Potential Energy", xlabel="Time (fs)", ylabel="Energy (Hartree)",
             span(times_fs)...)
    plot!(p, times_fs, Es_kin; label="Kinetic Energy")
    plot!(p, times_fs, Es_tot; label="Total Energy", linewidth=2)
    plot!(twiny(p), times_au, Es_tot; label="", alpha=0, xlabel="Time (a.u.)", span(times_au)...)
    savefig(p, filename)
    println("Energy plot saved to $filename")
    return p
end

"""
    initialize_trajectory_file(filepath::String)
Creates a new (empty) trajectory file at the start of the MD simulation.
"""
function initialize_trajectory_file(filepath::String)
    open(filepath, "w") do io
    end
    println("Initialized trajectory file: $filepath")
end

function frame_header(io, step, time_au, e_tot, e_kin, n_atoms)
    time_fs = time_au * AU_TO_FS
    if !isnan(e_tot) && !isnan(e_kin)
        @printf(io, "Frame: %d, Time: %.4f a.u. (%.4f fs), E_tot: %.8f Ha, T: %.2f K\n",
                step, time_au, time_fs, e_tot, temperature_from_ekin(e_kin, n_atoms))
    else
        @printf(io, "Frame: %d, Time: %.4f a.u. (%.4f fs)\n", step, time_au, time_fs)
    end
end

"""
    append_trajectory_xyz(filepath, atom_symbols, positions_bohr, step, time_au, e_tot=NaN, e_kin=NaN)
Appends one frame to an XYZ file. Positions are given in Bohr and written in Angstrom.
"""
function append_trajectory_xyz(filepath::String, atom_symbols::Vector{String}, positions::Matrix{Float64},
                               step::Int, time_au::Float64, e_tot::Float64=NaN, e_kin::Float64=NaN)
    open(filepath, "a") do io
        println(io, length(atom_symbols))
        frame_header(io, step, time_au, e_tot, e_kin, length(atom_symbols))
        for j in eachindex(atom_symbols)
            @printf(io, "%-3s %15.8f %15.8f %15.8f\n", atom_symbols[j],
                    positions[1, j] * BOHR_TO_ANGSTROM, positions[2, j] * BOHR_TO_ANGSTROM,
                    positions[3, j] * BOHR_TO_ANGSTROM)
        end
    end
end

"""
    append_trajectory_vel(filepath, atom_symbols, velocities_au, step, time_au, e_tot=NaN, e_kin=NaN)
Appends one frame of velocities. Given in Bohr/(a.u. time), written in Angstrom/fs, in the
layout `read_velocities` reads: a frame copied into a file of its own can start a new run.
"""
function append_trajectory_vel(filepath::String, atom_symbols::Vector{String}, velocities::Matrix{Float64},
                               step::Int, time_au::Float64, e_tot::Float64=NaN, e_kin::Float64=NaN)
    open(filepath, "a") do io
        println(io, length(atom_symbols))
        frame_header(io, step, time_au, e_tot, e_kin, length(atom_symbols))
        for j in eachindex(atom_symbols)
            @printf(io, "%-3s %18.10e %18.10e %18.10e\n", atom_symbols[j],
                    velocity_au_to_angfs(velocities[1, j]), velocity_au_to_angfs(velocities[2, j]),
                    velocity_au_to_angfs(velocities[3, j]))
        end
    end
end

"""
    initialize_md_log(filepath, settings, atom_symbols, masses_amu)
Creates a new MD log file. `settings` is a list of `"label" => value` pairs printed in the header.
"""
function initialize_md_log(filepath::String, settings, atom_symbols::Vector{String}, masses_amu::Vector{Float64})
    open(filepath, "w") do io
        println(io, "===============================================")
        println(io, "  Molecular Dynamics Simulation Log")
        println(io, "===============================================")
        println(io, "Date: ", Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS"))
        println(io, "")
        println(io, "Simulation Parameters:")
        println(io, "---------------------")
        for (label, value) in settings
            println(io, "$label: $value")
        end
        println(io, "")
        println(io, "System Information:")
        println(io, "------------------")
        println(io, "Number of atoms: $(length(atom_symbols))")
        println(io, "Atoms: $(join(atom_symbols, ", "))")
        println(io, "Masses (amu): $(join((@sprintf("%.6f", m) for m in masses_amu), ", "))")
        println(io, "")
        println(io, "===============================================")
        println(io, "            Simulation Progress")
        println(io, "===============================================")
        println(io, "Step      Time(a.u.)  Time(fs)    E_pot(Ha)     E_kin(Ha)     E_tot(Ha)     ΔE(Ha)      ΔE(%)      T(K)")
        println(io, "---------------------------------------------------------------------------------------------------------------")
    end
    println("MD log file initialized: $filepath")
end

"""
    append_md_log(filepath, step, time_au, e_pot, e_kin, e_tot, initial_etot, n_atoms, notes="")
Appends a line to the MD log file with current simulation data (time in atomic units).
"""
function append_md_log(filepath::String, step::Int, time_au::Float64, e_pot::Float64, e_kin::Float64, e_tot::Float64,
                       initial_etot::Float64, n_atoms::Int, notes::String="")
    temperature = temperature_from_ekin(e_kin, n_atoms)
    energy_drift = e_tot - initial_etot
    energy_drift_pct = 100.0 * energy_drift / abs(initial_etot)
    time_fs = time_au * AU_TO_FS

    open(filepath, "a") do io
        @printf(io, "%-8d  %10.4f  %10.4f  %13.8f  %13.8f  %13.8f  %+10.2e  %+9.6f  %8.2f",
                step, time_au, time_fs, e_pot, e_kin, e_tot, energy_drift, energy_drift_pct, temperature)
        isempty(notes) || print(io, "  # $notes")
        println(io)
        if step > 0 && step % 1000 == 0
            println(io, "  -- 1000-step milestone reached --")
        end
    end
end

"""
    finalize_md_log(filepath, total_steps, dt_au, elapsed_time, final_etot, initial_etot)
Writes the summary to the MD log file: steps, time step and simulated time (fs and a.u.),
wall time, and the energy drift.
"""
function finalize_md_log(filepath::String, total_steps::Int, dt_au::Float64, elapsed_time::Float64,
                         final_etot::Float64, initial_etot::Float64)
    energy_drift = final_etot - initial_etot
    energy_drift_pct = 100.0 * energy_drift / abs(initial_etot)

    open(filepath, "a") do io
        println(io, "")
        println(io, "===============================================")
        println(io, "            Simulation Summary")
        println(io, "===============================================")
        println(io, "Total steps completed: $total_steps")
        println(io, "Time step: $(fs_and_au(dt_au))")
        println(io, "Simulated time: $(fs_and_au(total_steps * dt_au))")
        @printf(io, "Wall clock time: %.1f s (%.1f s per energy and gradient)\n",
                elapsed_time, elapsed_time / (total_steps + 1))
        @printf(io, "Initial total energy: %.8f Hartree\n", initial_etot)
        @printf(io, "Final total energy: %.8f Hartree\n", final_etot)
        @printf(io, "Energy drift: %.8f Hartree (%.6f%%)\n", energy_drift, energy_drift_pct)

        # Energy conservation assessment
        if abs(energy_drift_pct) < 0.001
            println(io, "Energy conservation: EXCELLENT")
        elseif abs(energy_drift_pct) < 0.01
            println(io, "Energy conservation: GOOD")
        elseif abs(energy_drift_pct) < 0.1
            println(io, "Energy conservation: ACCEPTABLE")
        else
            println(io, "Energy conservation: POOR - Check time step or integration method")
        end

        println(io, "")
        println(io, "Simulation completed at: ", Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS"))
        println(io, "===============================================")
    end
    println("MD log finalized: $filepath")
end

end # module Analysis
