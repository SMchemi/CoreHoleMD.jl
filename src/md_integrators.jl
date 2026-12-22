# md_integrators.jl
module MDIntegrators

export velocity_verlet_step!, half_kick!, calculate_kinetic_energy

"""
    half_kick!(velocities, forces, masses, dt)

v ← v + (dt/2) F/m. Atomic units; velocities and forces are [3 x N_atoms], masses [N_atoms].
"""
function half_kick!(velocities::Matrix{Float64}, forces::Matrix{Float64},
                    masses::Vector{Float64}, dt::Float64)
    velocities .+= (0.5 * dt) .* forces ./ reshape(masses, 1, :)
    return velocities
end

"""
    velocity_verlet_step!(positions, velocities, forces, masses, dt)

First part of a Velocity Verlet step: v(t+dt/2) = v(t) + (dt/2) a(t), then
r(t+dt) = r(t) + dt v(t+dt/2). Updates positions and velocities in place.
The step is completed with `half_kick!` once the forces at r(t+dt) are known.
"""
function velocity_verlet_step!(positions::Matrix{Float64},
                               velocities::Matrix{Float64},
                               forces::Matrix{Float64},
                               masses::Vector{Float64},
                               dt::Float64)
    half_kick!(velocities, forces, masses, dt)
    positions .+= velocities .* dt
    return positions, velocities
end

"""
    calculate_kinetic_energy(masses::Vector{Float64}, velocities::Matrix{Float64})

Calculates the total kinetic energy. Assumes atomic units.
Velocities [3 x N_atoms], masses [N_atoms]. Returns scalar energy in Hartree.
"""
function calculate_kinetic_energy(masses::Vector{Float64}, velocities::Matrix{Float64})
    return 0.5 * sum(masses[i] * (velocities[1, i]^2 + velocities[2, i]^2 + velocities[3, i]^2)
                     for i in eachindex(masses))
end

end # module MDIntegrators
