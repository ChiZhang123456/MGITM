"""Mixture heat capacity used by MGITM and the ratio of specific heats.

Inputs are the eight major-species number densities, molecular masses, vibration
parameters and the Boltzmann constant from the same planetary configuration.
"""
function mixture_thermodynamics(n, vibration, mass, kb)
    nz, ns = size(n)
    length(vibration) == length(mass) == ns || throw(DimensionMismatch("mixture species"))
    heat_capacity = zeros(nz)
    gamma = zeros(nz)
    for z in 1:nz
        total = 0.0
        for s in 1:ns
            total += n[z,s]
            heat_capacity[z] += (vibration[s]-2) * n[z,s] * (kb/mass[s])
            gamma[z] += n[z,s] / (vibration[s]-2)
        end
        heat_capacity[z] /= 2 * total
        gamma[z] = gamma[z] * 2 / total + 1
    end
    return (; heat_capacity, gamma)
end

function handle_mixture!(io)
    n, ns = read!(io, zeros(Int32,2))
    0 < n <= 10000 && ns == 8 || error("invalid neutral mixture dimensions")
    kb = read(io, Float64)
    vibration, mass = read!(io, zeros(ns)), read!(io, zeros(ns))
    density = read!(io, zeros(n,ns))
    cp, gamma = mixture_thermodynamics(density, vibration, mass, kb)
    write(io, vcat(cp,gamma))
    flush(io)
end
