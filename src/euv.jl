"""
    chapman_column(radius, dz, temperature_K, gravity, density, mass, sza_rad, boltzmann)

Integrate species columns on the M-GITM altitude grid (m, K, kg, m⁻³).
Gravity is signed radial acceleration (negative). Returns slant columns in m⁻²
and the vertical column mass above each altitude in kg m⁻².
"""
function chapman_column(radius, dz, temperature_K, gravity, density, mass, sza_rad, boltzmann)
    nz, ns = size(density)
    all(v -> length(v) == nz, (radius, dz, temperature_K, gravity)) && length(mass) == ns ||
        throw(DimensionMismatch("Chapman column dimensions differ"))
    slant = zeros(nz, ns)
    column_mass = zeros(nz)
    column = zeros(nz)
    xp = zeros(nz)
    erfc_scaled = zeros(nz)
    abs_cos_sza = abs(cos(sza_rad))
    dayside = sza_rad < pi / 2 || sza_rad > 3pi / 2
    for s in 1:ns
        for k in nz:-1:1
            h = temperature_K[k] * boltzmann / (-gravity[k] * mass[s])
            column[k] = k == nz ? density[k,s] * h : column[k+1] + density[k,s] * dz[k]
            column_mass[k] += column[k] * mass[s]
            xp[k] = radius[k] / h
            y = sqrt(0.5 * xp[k]) * abs_cos_sza
            erfc_scaled[k] = if y < 8
                (1.06069630 + 0.55643831*y) / (1.06198960 + 1.72456090*y + y^2)
            else
                0.56498823 / (0.06651874 + y)
            end
        end
        for k in 1:nz
            if dayside
                slant[k,s] = column[k] * sqrt(0.5 * pi * xp[k]) * erfc_scaled[k]
                continue
            end
            tangent_radius = radius[k] * abs(cos(sza_rad - pi/2))
            if tangent_radius <= radius[1]
                slant[k,s] = 1e26
                continue
            end
            # Upstream brackets an exact grid point from below when k is the terminator.
            j = k
            while radius[j-1] > tangent_radius
                j -= 1
            end
            j -= 1
            offset = tangent_radius - radius[j]
            xg = xp[j] + offset * ((xp[j+1] - xp[j]) / dz[j+1])
            log_column = log(column[j])
            log_gradient = (log(column[j+1]) - log_column) / dz[j+1]
            tangent_column = exp(log_column + offset * log_gradient)
            slant[k,s] = sqrt(0.5 * pi * xg) * (2*tangent_column - column[k]*erfc_scaled[k])
        end
    end
    return (; slant, column_mass)
end

"""
    euv_column(slant, density, atmosphere, spectrum; use_w=false, solar_heating=true)

Attenuate the supplied top-of-atmosphere photon flux and compute photoionization,
photodissociation, secondary CO₂ ionization and heating. The input spectral arrays
are in photon m⁻² s⁻¹, joule and m². The neutral heating increment is normalized
by rho, specific heat and the M-GITM temperature unit. Electron heating stays in W m⁻³.
"""
function euv_column(slant, density, atmosphere, spectrum; use_w=false, solar_heating=true)
    nz, ns = size(density)
    size(slant) == (nz, ns) || throw(DimensionMismatch("slant column and density grids differ"))
    flux, energy, abs_cross, ion_cross, diss_cross, w_value = spectrum
    z, rho, cp, temp_unit, heat_eff, electron_eff = atmosphere
    nλ = length(flux)
    ion = zeros(nz, size(ion_cross, 2))
    diss = zeros(nz, size(diss_cross, 2))
    secondary = zeros(nz, nλ)
    neutral_heat = zeros(nz)
    electron_heat = zeros(nz)
    total_heat = zeros(nz)
    factor = use_w ? max.((energy ./ 1.6e-19 .- 13.77) ./ w_value .- 1, 0.0) : zeros(nλ)
    for k in 1:nz
        deposited = 0.0
        for λ in 1:nλ
            τ = 0.0
            for s in 1:ns
                τ += abs_cross[λ,s] * slant[k,s]
            end
            intensity = flux[λ] * exp(-τ)
            if use_w
                secondary[k,λ] = intensity * factor[λ] * ion_cross[λ,1]
            end
            for p in axes(ion, 2)
                ion[k,p] += intensity * ion_cross[λ,p]
            end
            for p in axes(diss, 2)
                diss[k,p] += intensity * diss_cross[λ,p]
            end
            for s in 1:ns
                deposited += intensity * energy[λ] * abs_cross[λ,s] * density[k,s]
            end
        end
        if use_w
            ion[k,1] += sum(@view secondary[k,:])
        end
        if z[k] >= 80_000
            electron_heat[k] = deposited * electron_eff[k]
            if solar_heating
                neutral_heat[k] = deposited * heat_eff[k] / rho[k] / cp[k] / temp_unit[k]
                total_heat[k] = neutral_heat[k] * temp_unit[k] / heat_eff[k]
            end
        end
    end
    return (; ion, diss, secondary, neutral_heat, electron_heat, total_heat)
end

function read_euv_column(io)
    nz, ns, nλ, nion, ndiss, use_w, solar = read!(io, Vector{Int32}(undef,7))
    0 < nz <= 10000 && ns == 8 && nλ == 59 && nion == 10 && ndiss == 6 ||
        error("invalid Mars EUV input dimensions")
    array(dims...) = read!(io, Array{Float64}(undef, dims...))
    sza, boltzmann, w_value = array(3)
    radius, dz, temp, gravity = (array(nz) for _ in 1:4)
    mass, density = array(ns), array(nz, ns)
    atmosphere = ntuple(_ -> array(nz), 6)
    spectrum = (array(nλ), array(nλ), array(nλ, ns), array(nλ, nion), array(nλ, ndiss), w_value)
    c = chapman_column(radius, dz, temp, gravity, density, mass, sza, boltzmann)
    e = euv_column(c.slant, density, atmosphere, spectrum; use_w=use_w!=0, solar_heating=solar!=0)
    return (; c, e)
end

function euv_reply_row(c, e, k)
    return vcat(view(c.slant,k,:), c.column_mass[k], view(e.ion,k,:), view(e.diss,k,:),
                view(e.secondary,k,:), e.neutral_heat[k], e.electron_heat[k], e.total_heat[k])
end

function handle_euv!(io)
    c, e = read_euv_column(io)
    for k in axes(c.slant, 1)
        write(io, euv_reply_row(c, e, k))
    end
    flush(io)
end
