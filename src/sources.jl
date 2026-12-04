"""Advance the physical altitude cells through the Mars neutral source step.

Temperatures in this function use the upstream internal energy-like variable
Temperature (physical kelvin = Temperature * TempUnit). Rates from lower
atmosphere radiation and gravity waves use K/s. Conduction, viscous increments,
chemical heating, and neutral friction already include their timestep upstream.
"""
function apply_column_sources!(temp, velocity, species_w, nmajor, mass, scale, dt,
                               thermal, ion_drag, gravity_wave_drag, viscosity,
                               vertical_ion_drag, neutral_friction, bottom_ghost)
    nz, ns = size(nmajor)
    size(thermal) == (nz, 8) || throw(DimensionMismatch("thermal source dimensions"))
    size(velocity) == (nz, 3) && size(species_w) == (nz, ns) ||
        throw(DimensionMismatch("velocity dimensions"))
    for k in 1:nz
        heating = thermal[k,1] / scale[k] - thermal[k,2] + thermal[k,3] +
                  thermal[k,4] + thermal[k,5] + thermal[k,6] / scale[k]
        temp[k] = temp[k] + dt * heating + thermal[k,7] + thermal[k,8]
        if temp[k] < 0
            k == 1 && bottom_ghost > 0 || error("negative temperature in the source step at level $k")
            temp[k] = bottom_ghost
        end
    end
    @. velocity = velocity + dt * (ion_drag + gravity_wave_drag) + viscosity
    @. species_w = species_w + dt * vertical_ion_drag + neutral_friction
    rho = similar(temp)
    density = similar(temp)
    for k in 1:nz
        rho[k] = sum(mass[s] * nmajor[k,s] for s in 1:ns)
        density[k] = sum(view(nmajor, k, :))
        rho[k] > 0 || error("nonpositive mass density at level $k")
        velocity[k,3] = sum(species_w[k,s] * mass[s] * nmajor[k,s] / rho[k] for s in 1:ns)
    end
    return (; rho, density)
end
