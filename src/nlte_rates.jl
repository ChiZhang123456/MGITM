const NLTE_FUNDAMENTAL = [667.3801, 662.3734, 648.4784, 664.7289]
const NLTE_WAVENUMBERS = [NLTE_FUNDAMENTAL; 1335.1317-667.3801]
const NLTE_ISOTOPES = [0.987, 0.00408, 0.0112, 0.000742]

"""Assemble vibrational excitation, radiative and inter-isotope coefficients on the NLTE grid."""
function nlte_band_coefficients(temperature, co2, nitrogen, co, oxygen, vibrational_temp,
                                escape_factor, ground_transmission)
    nz, nb = size(ground_transmission)
    nu = NLTE_WAVENUMBERS
    source, emission = zeros(nz,nb), zeros(nz,nb)
    coupling = zeros(nz,nb,nb)
    einstein = zeros(nz,nb-1)
    boundary = similar(source)
    for b in 1:nb
        boundary[:,b] .= ground_transmission[:,b] .* (1.191043934e-5 * nu[b]^3 / exp(1.43876866*nu[b]/temperature[1]))
    end
    iso = NLTE_ISOTOPES
    isotope_sum = iso[1]+iso[3]+iso[2]+iso[4]
    for j in 1:nz
        t, co2t = temperature[j], co2[j] * isotope_sum
        n = zeros(nb)
        n[1:4] = co2[j] .* iso
        kco2 = t <= 175.0 ? 3.3e-15 : 4.2e-12 * exp(-2988.0/t + 303930.0/t^2)
        kn2 = t <= 175.0 ? 7.6e-16 : 2.1e-12 * exp(-2659.0/t + 223052.0/t^2)
        ko, k21b, k21c = 3e-12, 2.49e-11, 2.49e-11/2
        deactivation = kco2*co2t + kn2*nitrogen[j] + kn2*co[j]
        loss = fill(deactivation + ko*oxygen[j], nb)
        production = zeros(nb)
        transitions = zeros(nb,nb)
        for b in 1:4
            bolt = exp(-1.43876866*nu[b]/t)
            upward = (kco2*2.0*bolt)*co2t + (kn2*2.0*bolt)*nitrogen[j] + (kn2*2.0*bolt)*co[j]
            production[b] = (upward + ko*2.0*exp((-1.43876866/t)*nu[b])*oxygen[j])*n[b]
        end
        for b in 2:4
            reverse_rate = k21c*exp((-1.43876866/t)*(nu[b]-nu[1]))
            loss[1] += reverse_rate*n[b]
            loss[b] += k21c*n[1]
            transitions[1,b] = k21c*n[1]
            transitions[b,1] = reverse_rate*n[b]
        end
        for b in 2:3, c in b+1:4
            reverse_rate = k21c*exp((-1.43876866/t)*(nu[b]-nu[c]))
            loss[b] += k21c*n[c]
            loss[c] += reverse_rate*n[b]
            transitions[b,c] = reverse_rate*n[b]
            transitions[c,b] = k21c*n[c]
        end
        if nb == 5
            excited = [n[b]*2.0*exp(-1.43876866*nu[b]/vibrational_temp[j,b]) for b in 1:4]
            n[5] = excited[1]
            k33 = k21b
            nminor = n[2] + n[3] + n[4]
            kbco2, kbn2 = 2.5*kco2, 2.5*kn2
            deactivation_hot = kbco2*co2t + kbn2*nitrogen[j] + kbn2*co[j]
            bolt = exp(-1.43876866*nu[5]/t)
            hot_upward = (kbco2*2.0*bolt)*co2t + (kbn2*2.0*bolt)*nitrogen[j] +
                         (kbn2*2.0*bolt)*co[j] + (2*ko*2.0*exp((-1.43876866/t)*nu[5]))*oxygen[j]
            k21bp = k21b * exp((-1.43876866/t)*(nu[5]-nu[1]))
            loss[5] = deactivation_hot + (2.0*ko)*oxygen[j] + k21b*n[1] + k33*nminor
            production[5] = k21bp*excited[1]*excited[1]
            transitions[5,1] = hot_upward
            transitions[1,5] = deactivation_hot + (2.0*ko)*oxygen[j] + 2.0*k21b*n[1] + k33*nminor
            loss[1] += hot_upward + 2.0*k21bp*excited[1]
            for b in 2:4
                k33_reverse = k33*exp((-1.43876866/t)*(nu[5]-nu[b]))
                loss[1] += k33_reverse*excited[b]
                loss[b] += k33_reverse*excited[1]
                transitions[5,b] = k33_reverse*excited[1]
                transitions[b,5] = k33*n[b]
            end
        end
        for b in 2:nb
            spontaneous = (1.3452, 1.1878, 1.2455, 4.35/3.0)[b-1]
            einstein[j,b-1] = spontaneous*1.8/4.0 * escape_factor[j,b-1]
            loss[b] += einstein[j,b-1]
        end
        for b in 1:nb
            loss[b] > 0.0 || error("nonpositive NLTE loss for band $b")
            source[j,b] = 1.191043934e-5*nu[b]^3*0.5*production[b] / (n[b]*loss[b])
            emission[j,b] = 2.0*2.9979245e10*nu[b]^2*0.5 / (n[b]*loss[b])
            for c in 1:nb
                if b != c
                    coupling[j,b,c] = (nu[b]/nu[c])^3 * n[c]/n[b] * transitions[b,c]/loss[b]
                end
            end
        end
    end
    return source, emission, boundary, einstein, coupling
end

"""Convert isotope radiances into band heating and the first-pass vibrational temperatures."""
function nlte_band_heating(co2, prior_vibration, radiance, boundary, einstein, first_heating, conversion)
    nz, nb = size(radiance)
    heat, vibrational = zeros(nz,5), zeros(nz,4)
    for j in 1:nz
        heat[j,1] = first_heating[j]
        for b in 1:nb
            nu = NLTE_WAVENUMBERS[b]
            n = b == 5 ? co2[j]*NLTE_ISOTOPES[1]*2.0*exp(-1.43876866*NLTE_FUNDAMENTAL[1]/prior_vibration[j]) :
                        co2[j]*NLTE_ISOTOPES[b]
            population = radiance[j,b]/(1.191043934e-5*nu^3*0.5/n)
            if b >= 2
                heat[j,b] = boundary[j,b] - 6.6260755e-27*2.9979245e10*nu*einstein[j,b-1]*population
            end
            if nb == 4
                vibrational[j,b] = -1.43876866*nu/log(abs(population)/(2.0*n))
            end
        end
        heat[j,:] .*= conversion[j]
    end
    return heat, vibrational
end

function read_nlte_coefficients(io)
    nz, nb, scheme = (Int(read(io,Int32)) for _ in 1:3)
    3 <= nz <= 1000 && nb in (4,5) && scheme == 13 || error("unsupported isotope rate configuration")
    array(dims...) = read!(io,Array{Float64}(undef,dims...))
    inputs = [array(nz) for _ in 1:5]
    vibrational = nb == 5 ? array(nz,4) : zeros(nz,4)
    escape, ground = array(nz,nb-1), array(nz,nb)
    return nlte_band_coefficients(inputs...,vibrational,escape,ground)
end

function read_nlte_heating(io)
    nz, nb, scheme = (Int(read(io,Int32)) for _ in 1:3)
    3 <= nz <= 1000 && nb in (4,5) && scheme == 13 || error("unsupported isotope heat configuration")
    array(dims...) = read!(io,Array{Float64}(undef,dims...))
    co2 = array(nz)
    prior = nb == 5 ? array(nz) : zeros(nz)
    return nlte_band_heating(co2,prior,array(nz,nb),array(nz,nb),array(nz,nb-1),array(nz),array(nz))
end

function handle_nlte_rates!(io, op)
    if op == 20
        source, emission, boundary, einstein, coupling = read_nlte_coefficients(io)
        write(io,source,emission,boundary,einstein)
        for b in axes(coupling,2), c in axes(coupling,3)
            b != c && write(io, coupling[:,b,c])
        end
    elseif op == 21
        heat, vibrational = read_nlte_heating(io)
        write(io,heat,vibrational)
    else
        error("invalid NLTE rate opcode $op")
    end
    flush(io)
end
