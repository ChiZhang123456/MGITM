"""Vertical signal speed and CFL step on the physical cells of a single Mars column.

Sound speed uses the upstream internal neutral-temperature variable in m² s⁻².
The signal-speed output includes one ghost level on each side.
"""
function column_timestep(temperature, gamma, species_w, ion_w, dz, cfl, remaining, ion_advection)
    n = length(dz)
    length(temperature) == length(gamma) == size(species_w,1) == n + 2 ||
        throw(DimensionMismatch("CFL column dimensions"))
    remaining > 0 && cfl > 0 && all(>(0), dz) || throw(ArgumentError("invalid CFL inputs"))
    cs = sqrt.(gamma .* temperature)
    signal = [maximum(abs, view(species_w, i, :)) + cs[i] for i in eachindex(cs)]
    dt = min(remaining, cfl / maximum(view(signal, 2:n+1) ./ dz))
    if ion_advection
        dt = min(dt, cfl / maximum((abs.(ion_w) .+ view(cs, 2:n+1)) ./ dz))
    end
    dt < cfl/100 && dt < 0.99 * remaining && error("vertical CFL step is too small")
    return (; signal, dt)
end

function handle_timestep!(io)
    n, ns, use_ions = read!(io, Vector{Int32}(undef, 3))
    cfl, remaining = read!(io, zeros(2))
    arr(dims...) = read!(io, Array{Float64}(undef, dims...))
    temp, gamma, species_w = arr(n+2), arr(n+2), arr(n+2,ns)
    ion_w, dz = arr(n), arr(n)
    signal, dt = column_timestep(temp, gamma, species_w, ion_w, dz, cfl, remaining, use_ions != 0)
    write(io, vcat(signal, dt))
    flush(io)
end

# The state machine advances the same operators in the order in advance.f90.
# Control passes back here after each backend operation. Timestepping and
# continuation are decided from live model time, including an external stop.
function next_column_action(phase, elapsed, start_time, current, end_time, dt)
    if phase == 0
        return current < end_time ? 1 : 0, elapsed, current
    elseif phase == 1
        return 2, elapsed, current
    elseif phase == 2
        isfinite(dt) && dt > 0 || error("invalid time step $dt")
        elapsed += dt
        return 3, elapsed, start_time + elapsed
    end
    error("unknown column phase $phase")
end
