"""Eddy diffusivity in m²/s at cell centers, including two ghost cells at either end."""
function mars_eddy_diffusivity(pressure, number_density, minimum, maximum, method::Symbol)
    length(pressure) == length(number_density) || throw(DimensionMismatch("eddy profiles"))
    if method == :minmax
        crossing = findfirst(p -> p <= 1.26e-4, @view pressure[3:end-2])
        isnothing(crossing) && throw(ArgumentError("column does not cross the upstream 1.26e-4 Pa reference pressure"))
        reference_density = number_density[crossing + 2]
        return [max(minimum, min(maximum, maximum * sqrt(reference_density / n))) for n in number_density]
    elseif method == :yoshida
        return min.(maximum, 8.0e9 ./ sqrt.(number_density))
    elseif method == :constant
        return fill(maximum, length(pressure))
    end
    throw(ArgumentError("unknown eddy diffusivity method $method"))
end

"""Atomic oxygen fine-structure cooling in upstream internal temperature units per second."""
function mars_oxygen_cooling(temperature, temperature_unit, oxygen_density, mass_density, heat_capacity)
    t228 = exp.(-228.0 ./ temperature)
    t326 = exp.(-326.0 ./ temperature)
    rate = @. 0.5 * (1.69e-18 * t228 + 4.59e-20 * t326) * (oxygen_density / 1.0e6) /
              (1.0 + 0.6 * t228 + 0.2 * t326)
    return @. rate / 10.0 / temperature_unit / (mass_density * heat_capacity)
end

"""
    mars_gravity_waves(temperature, east_wind, north_wind, pressure, altitude,
                       heat_capacity, gravity, number_density, o, co, n2, co2, viscosity)

Column implementation of M-GITM's 30-harmonic gravity-wave scheme. Inputs are SI
with negative radial gravity. Output columns contain east and north acceleration,
irreversible, differential and net heating, and total, nonlinear and external
dissipation. The source is the fourth model level, following the Fortran model.
"""
function mars_gravity_waves(temperature, east_wind, north_wind, pressure, altitude,
                            heat_capacity, gravity, number_density, o, co, n2, co2, viscosity)
    nz = length(temperature)
    source = 4
    modes = 30
    nz > source || throw(ArgumentError("gravity-wave column requires five or more levels"))
    gas_co2 = 8.314e7 / 43.48 * 1e-4
    wavenumber = 2π / 300e3
    n = number_density .+ 1.0
    mass = @. (o/n)*16.0 + (co/n + n2/n)*28.0 + (co2/n)*44.0
    gas = gas_co2 .* 43.48 ./ mass
    rho = pressure ./ (gas .* temperature)
    theta = temperature .* (pressure[1] ./ pressure) .^ (gas ./ heat_capacity)
    scale_height = temperature .* gas ./ (-gravity)
    east = east_wind .+ 1e-4
    north = north_wind .+ 1e-4
    speed = sqrt(north[source]^2 + east[source]^2)
    speed = iszero(speed) ? 1.0 : speed
    x, y = east[source] / speed, north[source] / speed
    wind = zeros(nz)
    wind[source:end] .= north[source:end] .* y .+ east[source:end] .* x
    midpoint(v) = 0.5 .* (v[1:end-1] .+ v[2:end])
    wind_mid, rho_mid, scale_mid = midpoint(wind), midpoint(rho), midpoint(scale_height)
    dz = diff(altitude)
    rho_gradient = diff(rho) ./ dz
    kinematic_viscosity = viscosity[1:end-1] ./ rho_mid .+ 0.1
    brunt = sqrt.(abs.((-2.0 .* gravity[1:end-1] ./ (theta[1:end-1] .+ theta[2:end])) .* (diff(theta) ./ dz)))

    phase = zeros(modes)
    phase[1], phase[16] = -80.0, 2.0
    for i in 2:15
        phase[i] = phase[i-1] * 40.0^(-1.0/14.0)
    end
    for i in 17:30
        phase[i] = phase[i-1] * 40.0^(1.0/14.0)
    end
    intrinsic = zeros(nz, modes)
    intrinsic[source, :] .= phase .- wind_mid[source]
    momentum_flux = [sign(c) * 0.0025 * exp(-(c/35.0)^2) for c in intrinsic[source, :]]
    variance = zeros(nz, modes)
    for i in 1:modes
        c = abs(intrinsic[source, i])
        if c >= brunt[source] * 100.0
            variance[source, i] = abs(momentum_flux[i]) * brunt[source] / (wavenumber * c)
        end
    end
    filtered = falses(modes)
    beta = zeros(nz, modes)
    transmission = ones(nz, modes)
    drag = zeros(nz, modes)
    gwd, irreversible, differential = zeros(nz), zeros(nz), zeros(nz)
    beta_total, beta_nonlinear, beta_external = zeros(nz), zeros(nz), zeros(nz)
    for k in source+1:nz-1
        altitude[k] > 300e3 && continue
        intrinsic[k, :] .= phase .- wind_mid[k]
        for i in 1:modes
            filtered[i] && continue
            c, cprev = intrinsic[k, i], intrinsic[k-1, i]
            if c != 0.0 && sign(c) != (cprev == 0.0 ? 1.0 : sign(cprev))
                filtered[i] = true
                continue
            end
            external = 2.0 * brunt[k] * brunt[k] * brunt[k] / (wavenumber * c^4) * kinematic_viscosity[k]
            variance_sum = 0.0
            for j in 1:modes
                if abs(c) >= abs(intrinsic[k, j])
                    variance_sum += variance[k-1, j]
                end
            end
            instability, nonlinear = 0.0, 0.0
            if variance_sum >= 1e-36
                sigma = sqrt(variance_sum)
                instability = abs(c) / 1.4142136 / sigma
                if instability < 1e10
                    nonlinear = 2.5066283 * brunt[k] / sigma * exp(-instability * instability)
                end
            end
            beta_external[k] += external
            beta[k,i] = external + nonlinear
            beta_total[k] += beta[k,i]
            beta_nonlinear[k] += nonlinear
            transmission[k,i] = transmission[k-1,i] * exp(-dz[k] * (beta[k,i] + beta[k-1,i]) * 0.5)
            flux = momentum_flux[i] * rho[source] / rho[k] * transmission[k,i]
            variance[k,i] = abs(flux) * brunt[k] / wavenumber / abs(c)
            drag[k,i] = instability < 0.75 ? 0.0 : beta[k,i] * flux
            gwd[k] += drag[k,i]
            irreversible[k] += drag[k,i] * c / heat_capacity[k]
            differential[k] += (scale_mid[k] / 2.0 / gas[k] / rho_mid[k]) * (
                rho_gradient[k]*c*drag[k,i] + rho_mid[k]*((c-cprev)/dz[k])*drag[k,i] +
                rho_mid[k]*c*((drag[k,i]-drag[k-1,i])/dz[k]))
        end
    end
    # Both sweeps are deliberately ascending and use the updated lower neighbor.
    for k in 2:nz-1
        gwd[k] = 0.5 * (gwd[k] + gwd[k-1])
        irreversible[k] = 0.5 * (irreversible[k] + irreversible[k-1])
    end
    for v in (gwd, irreversible, differential)
        for k in 2:nz-1
            v[k] = (v[k-1] + 2.0*v[k] + v[k+1])*0.25
        end
    end
    gwd[nz] = gwd[nz-1]
    output = hcat(gwd .* x, gwd .* y, irreversible, differential,
                  differential .+ irreversible, beta_total, beta_nonlinear, beta_external)
    output[1:source-1, [1,2,5]] .= 0.0
    return output
end

function read_mars_forcing(io, op)
    nz, bits = (Int(read(io, Int32)) for _ in 1:2)
    bits == 64 && 0 < nz <= 10000 || error("invalid double-precision Mars forcing column")
    vector(n) = read!(io, Vector{Float64}(undef, n))
    if op == 7
        method = (:constant, :minmax, :yoshida)[Int(read(io, Int32))+1]
        minimum, maximum = read(io, Float64), read(io, Float64)
        return mars_eddy_diffusivity(vector(nz+4), vector(nz+4), minimum, maximum, method)
    elseif op == 8
        return mars_gravity_waves((vector(nz) for _ in 1:13)...)
    elseif op == 9
        return mars_oxygen_cooling((vector(nz) for _ in 1:5)...)
    end
    error("unknown Mars forcing opcode $op")
end

function handle_mars_forcing!(io, op)
    write(io, read_mars_forcing(io, op))
    flush(io)
end
