"""Cooling-to-space heating tendency (K per Earth day) for the 626 fundamental band.

Inputs are the NLTE temperature in K, four constituent number densities in cm⁻³,
the band escape factor, the upstream heat-rate conversion, and total density.
"""
function co2_626_cooling_to_space(temperature, co2, nitrogen, carbon_monoxide,
                                  oxygen, escape_factor, conversion, total_density)
    wavenumber = 667.3801
    photon_energy = 6.6260755e-27 * 2.9979245e10 * wavenumber
    isotopes = (0.987, 0.00408, 0.0112, 0.000742)
    isotope_sum = isotopes[1] + isotopes[3] + isotopes[2] + isotopes[4]
    heating = similar(temperature)
    for i in eachindex(temperature)
        t = temperature[i]
        k_co2 = t <= 175.0 ? 3.3e-15 : 4.2e-12 * exp(-2988.0/t + 303930.0/t^2)
        k_n2 = t <= 175.0 ? 7.6e-16 : 2.1e-12 * exp(-2659.0/t + 223052.0/t^2)
        k_o = 3.0e-12
        co2t = co2[i] * isotope_sum
        n10 = co2[i] * isotopes[1]
        loss = k_co2*co2t + k_n2*nitrogen[i] + k_n2*carbon_monoxide[i] + k_o*oxygen[i]
        vib_factor = exp(-1.43876866*wavenumber/t)
        k_co2_up = k_co2 * 2.0 * vib_factor
        k_n2_up = k_n2 * 2.0 * vib_factor
        k_o_up = k_o * 2.0 * exp((-1.43876866/t)*wavenumber)
        excitation = (k_co2_up*co2t + k_n2_up*nitrogen[i] + k_n2_up*carbon_monoxide[i] +
                      k_o_up*oxygen[i]) * n10
        einstein = 1.3546 * 1.8 / 4.0 * escape_factor[i]
        n11 = excitation / (loss + einstein)
        heating[i] = -n11 * einstein * photon_energy * (conversion[i] / total_density[i])
    end
    return heating
end

"""Merge five middle-atmosphere bands with the 626 upper extension and return cooling in K/s."""
function co2_column_cooling(gcm_minus_log_pressure, radiation_minus_log_pressure, bands, upper,
                            lower_level, upper_level)
    nl, nc, n = size(bands, 1), length(upper), length(radiation_minus_log_pressure)
    2 <= nc <= n-nl+2 || throw(ArgumentError("invalid cooling-to-space grid length"))
    net = zeros(n)
    log_grid = radiation_minus_log_pressure
    for i in 1:nl
        net[i] = bands[i,1] + bands[i,2] + bands[i,3] + bands[i,4] + bands[i,5]
    end
    net[nl-1] = 0.5 * (net[nl-1]+upper[1])
    for i in 2:nc
        net[nl-2+i] = upper[i]
    end
    raw = zeros(length(gcm_minus_log_pressure))
    for i in lower_level:upper_level
        coordinate = gcm_minus_log_pressure[i]
        j = findfirst(k -> log_grid[k] <= coordinate < log_grid[k+1], 1:n-1)
        # interdp_limits uses the last grid segment when it finds no enclosing pair.
        k = isnothing(j) ? n-1 : j
        raw[i] = net[k] + (net[k+1]-net[k])*(coordinate-log_grid[k])/(log_grid[k+1]-log_grid[k])
    end
    smooth = similar(raw)
    smooth[1] = raw[1]
    smooth[end] = raw[end-1] + (raw[end-1]-raw[end-3])/2.0
    for i in 2:length(raw)-1
        if i == 2 || i == length(raw)-1
            smooth[i] = (raw[i+1]/2.0 + raw[i] + raw[i-1]/2.0)/2.0
        else
            smooth[i] = (raw[i+2]/4.0 + raw[i+1]/2.0 + 2.0*raw[i]/3.0 +
                         raw[i-1]/2.0 + raw[i-2]/4.0)*6.0/13.0
        end
    end
    return -smooth ./ 86400.0
end

function read_nlte(io)
    nalt, nl, nc, maxnc, firstlevel, lastlevel = (Int(read(io, Int32)) for _ in 1:6)
    5 <= nalt <= 10000 && 3 <= nl <= 1000 && 2 <= nc <= maxnc <= 1000 ||
        error("invalid NLTE geometry")
    vector(n) = read!(io, Vector{Float64}(undef, n))
    log_gcm, log_radiation = vector(nalt), vector(nl + maxnc - 2)
    bands = read!(io, Matrix{Float64}(undef, nl, 5))
    upper = co2_626_cooling_to_space((vector(nc) for _ in 1:8)...)
    cooling = co2_column_cooling(log_gcm, log_radiation, bands, upper, firstlevel, lastlevel)
    return upper, cooling
end

function handle_nlte!(io)
    upper, cooling = read_nlte(io)
    write(io, upper, cooling)
    flush(io)
end
