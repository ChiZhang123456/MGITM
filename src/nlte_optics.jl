"""Band equivalent width from Lorentz, Doppler and combined Voigt widths in M-GITM."""
function nlte_equivalent_width(y, pressure, lorentz, doppler)
    x = y/(6.28318531 * lorentz * pressure)
    wl = y/sqrt(1.0 + π*x/2.0)
    x = y/(doppler*1.77245385)
    if x < 5.0
        polynomial = (0.999998291698,-0.353508187098,0.0960267807976,-0.0204969011013,
                      0.00343927368627,-0.000427593051557,0.0000342209457833,-0.00000128380804108)
        argument, prefactor = x, doppler*x*1.77245385
    else
        polynomial = (1.99999898289,0.5774919878,-0.505367549898,0.821896973657,
                      -2.5222672453,6.1007027481,-8.51001627836,4.6535116765)
        argument, prefactor = 1/log(x), doppler*sqrt(log(x))
    end
    v, power = polynomial[1], 1.0
    for i in 2:8
        power *= argument
        v += polynomial[i]*power
    end
    wd = prefactor*v
    return sqrt(wl*wl + wd*wd - (wd*wl/y)*(wd*wl/y))
end

function nlte_temperature_bracket(histogram, t)
    lookup = abs(t-histogram[1]) <= 0.01 ? histogram[1] :
             abs(t-histogram[end]) <= 0.01 ? histogram[end] : clamp(t,histogram[1],histogram[end])
    i = clamp(searchsortedlast(histogram,lookup),1,length(histogram)-1)
    return i, 1.0/(histogram[i+1]-histogram[i])
end

function nlte_absorber(mode, band, coarse, fine, temperature, co2, density,
                       vibration, base_energy, lower_energy)
    mixing = co2 ./ density
    vib = similar(fine)
    for i in eachindex(fine)
        if mode == 1
            vib[i] = temperature[i]
        else
            k = clamp(searchsortedlast(coarse,fine[i]),1,length(coarse)-1)
            f = (fine[i]-coarse[k])/(coarse[k+1]-coarse[k])
            vib[i] = vibration[k]+(vibration[k+1]-vibration[k])*f
        end
    end
    con = @. (co2*0.987)*(1.0 - 2.0*exp(-1.43876866*base_energy/vib))
    con[end] > 0.0 || throw(DomainError(con[end],"nonpositive CO₂ absorber at upper boundary"))
    above = con[end-1] <= con[end] ? con[end] : con[end]/log(con[end-1]/con[end])
    if mode != 1
        for i in eachindex(fine)
            t0 = band in 2:4 ? vib[i] : temperature[i]
            lower = exp(1.43876866*lower_energy*(1/temperature[i]-1/t0))
            ratio = (1-exp(-1.43876866*667.3801/vib[i])) / (1-exp(-1.43876866*667.3801/temperature[i]))
            factor = lower*ratio^2
            con[i] *= factor
            i == lastindex(fine) && (above *= factor)
        end
    end
    return mixing,con,above
end

function nlte_minor_isotopes(pressure, table, tabulated)
    result = zeros(length(pressure),6)
    for i in eachindex(pressure)
        x = log(pressure[i]*1013.25*1.0e6)
        k = clamp(searchsortedlast(table,x;rev=table[end]<table[1]),1,length(table)-1)
        f = (x-table[k])/(table[k+1]-table[k])
        for b in 1:3
            result[i,b] = tabulated[k,b] + (tabulated[k+1,b]-tabulated[k,b])*f
            v, w = tabulated[k,b+3], tabulated[k+1,b+3]
            result[i,b+3] = exp(log(v) + log(w/v)*f)
        end
    end
    return result
end

"""Return transmission for the accumulated pressure-weighted and per-bin absorber columns."""
function nlte_transmission(accumulated, nbox, hist, count, lorentz, doppler, width)
    pp = accumulated[1]/(accumulated[2]*1e10)
    eqw = 0.0
    for r in 1:nbox
        amount = accumulated[2+r]
        t = accumulated[2+nbox+r]/amount
        k, factor = nlte_temperature_bracket(hist,t)
        left, right = hist[k+1]-t, t-hist[k]
        ls = (lorentz[k,r]*left + lorentz[k+1,r]*right)*factor
        ld = (doppler[k,r]*left + doppler[k+1,r]*right)*factor
        eqw += count[r]*nlte_equivalent_width(amount*1.8e5,pp,ls,ld)
    end
    return exp(-eqw/width)
end

"""Native histogram quadrature on NLTE isothermal layers, including optical coupling to space.

Modes represent the upper fundamental escape, fundamental Curtis matrix, a hot-band
escape contribution, and a hot-band ground-irradiance contribution, respectively.
The absorbing column and its top extension include the preceding population correction.
"""
function nlte_band_optics(mode,z,profile_z,pressure,temperature,mixing,absorber,absorber_top,
                          dz,width,hist,count,strength,lorentz,doppler)
    nl, nb = length(z), length(count)
    packed = zeros(2+2*nb,nl)
    top = zeros(2+2*nb)
    for i in 1:nl
        k = clamp(searchsortedlast(profile_z,z[i]),1,length(profile_z)-1)
        f = (z[i]-profile_z[k])/(profile_z[k+1]-profile_z[k])
        p = exp(log(pressure[k]) + log(pressure[k+1]/pressure[k])*f)
        c = exp(log(absorber[k]) + log(absorber[k+1]/absorber[k])*f)
        t = temperature[k] + (temperature[k+1]-temperature[k])*f
        mr = mixing[k] + (mixing[k+1]-mixing[k])*f
        h, scale = nlte_temperature_bracket(hist,t)
        total_strength = 0.0
        for r in 1:nb
            interpolation = strength[h,r]*(hist[h+1]-t) + strength[h+1,r]*(t-hist[h])
            box_strength = interpolation*scale
            total_strength += count[r]*interpolation*scale
            packed[2+r,i] = c*box_strength*dz
            packed[2+nb+r,i] = t*packed[2+r,i]
            if i == nl
                top[2+r] = absorber_top*box_strength
                top[2+nb+r] = t*top[2+r]
            end
        end
        packed[2,i] = c*total_strength*dz
        packed[1,i] = p*mr*(packed[2,i]*1e10)
        if i == nl
            top[2] = absorber_top*total_strength
            top[1] = p*absorber_top*mr*(total_strength*1e10)
        end
    end
    transmission(x) = nlte_transmission(x,nb,hist,count,lorentz,doppler,width)
    segment(left,right) = (packed[:,left] .+ packed[:,right])./2
    tau_space = zeros(nl)
    escape = zeros(nl)
    if mode != 4
        accumulated = copy(top)
        tau_space[nl] = transmission(accumulated)
        for i in nl-1:-1:1
            step = segment(i,i+1)
            accumulated .+= step
            tau_space[i] = transmission(accumulated)
            escape[i] = width*(tau_space[i+1]-tau_space[i])/(1.8e5*step[2])
        end
        if mode == 1
            escape[end] = escape[end-1]
            peak = maximum(escape)
            topmost = findlast(==(peak),escape)
            escape[topmost:end] .= peak
            return (escape./peak,)
        elseif mode == 3
            return (escape,tau_space)
        end
    end
    tau = zeros(nl,nl)
    if mode == 4
        tau[1,1] = 1.0
        accumulated = zeros(length(top))
        for j in 2:nl
            accumulated .+= segment(j-1,j)
            tau[j,1] = transmission(accumulated)
        end
        ground = zeros(nl)
        for i in 2:nl-1
            ground[i] = (π*width)/(2e5*dz)*(tau[i-1,1]-tau[i+1,1])
            ground[i]<0 && (ground[i]=ground[i-1])
        end
        return (ground,)
    end
    mode == 2 || error("invalid optical transfer mode")
    for i in 1:nl-1
        accumulated = zeros(length(top))
        tau[i,i] = 1.0
        for j in i+1:nl-1
            accumulated .+= segment(j-1,j)
            tau[i,j] = transmission(accumulated)
            tau[j,i] = tau[i,j]
        end
    end
    accumulated = zeros(length(top))
    for j in nl-1:-1:1
        accumulated .+= segment(j,j+1)
        tau[nl,j] = transmission(accumulated)
    end
    flux = zeros(nl,nl)
    for i in 1:nl
        for j in 2:nl-1
            flux[i,j] = (tau[i,j]-tau[i,j-1])*(π*width)
        end
        flux[i,nl] = (tau_space[i]-tau[i,nl-1])*(π*width)
    end
    curtis, ground = zeros(nl,nl), zeros(nl)
    inverse = 1/(2e5*dz)
    for i in 2:nl-1
        for j in 1:nl
            curtis[i,j] = inverse*flux[i-1,j] - inverse*flux[i+1,j]
        end
        ground[i] = (π*width)/(2e5*dz)*(tau[i-1,1]-tau[i+1,1])
        curtis[i,nl-2] -= curtis[i,nl]
        curtis[i,nl-1] += 2*curtis[i,nl]
    end
    return curtis,ground
end

function read_nlte_optics(io)
    mode, nl, nf, nh, nb = (Int(read(io,Int32)) for _ in 1:5)
    scalar() = read(io,Float64)
    array(dims...) = read!(io,Array{Float64}(undef,dims...))
    2 <= nl <= 100 && nl <= nf <= 1000 || error("invalid optical grid")
    if mode == 5
        return (nlte_minor_isotopes(array(nl),array(nf),array(nf,6)),)
    end
    mode in 1:4 && 2 <= nh <= 1000 && 1 <= nb <= 100 || error("invalid optical table dimensions")
    band = Int(read(io,Int32))
    dz, width, base_energy, lower_energy = scalar(), scalar(), scalar(), scalar()
    z, fine, p, t, co2, density = array(nl), (array(nf) for _ in 1:5)...
    vibration = mode == 1 ? Float64[] : array(nl)
    mr, absorber, top = nlte_absorber(mode,band,z,fine,t,co2,density,vibration,base_energy,lower_energy)
    hist, count = array(nh),array(nb)
    return nlte_band_optics(mode,z,fine,p,t,mr,absorber,top,dz,width,hist,count,
                            array(nh,nb),array(nh,nb),array(nh,nb))
end

function handle_nlte_optics!(io)
    for output in read_nlte_optics(io)
        write(io,output)
    end
    flush(io)
end
