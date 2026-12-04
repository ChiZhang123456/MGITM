function nlte_read_histogram(path)
    open(path) do io
        readline(io)
        readline(io)
        nt = parse(Int, first(split(readline(io))))
        readline(io)
        nb = parse(Int, first(split(readline(io))))
        readline(io)
        temperature, count = zeros(nt), zeros(nb)
        strength, lorentz, doppler = (zeros(nt, nb) for _ in 1:3)
        for j in nt:-1:1
            temperature[j] = parse(Float64, strip(readline(io)))
            for b in 1:nb
                row = parse.(Float64, split(readline(io)))
                count[b], strength[j,b], lorentz[j,b], doppler[j,b] = row[[1,2,3,5]]
            end
        end
        return (; temperature, count, strength, lorentz, doppler)
    end
end

"""Read original M-GITM 15 μm spectroscopic files from an NLTE or srcData directory."""
function native_nlte_tables(datadir=joinpath(@__DIR__, "..", "data", "physical_inputs", "nlte"))
    dir = isdir(joinpath(datadir, "nlte")) ? joinpath(datadir, "nlte") : datadir
    records(name) = filter(!isempty, strip.(readlines(joinpath(dir,name))[2:end]))
    isotopes = (26,28,36,27)
    function bands(prefix)
        return hcat([parse.(Float64, first(records(prefix*string(i)*".dat"),41)) for i in isotopes]...)
    end
    function bylevel(name)
        rows = [parse.(Float64, split(line)) for line in first(records(name),79)]
        return permutedims(hcat(rows...))
    end
    tstar = bylevel("parametp_Tstar_IAA1204.dat")
    trans = bylevel("parametp_VC_IAA1204.dat")
    hist = [nlte_read_histogram(joinpath(dir,"hid26-$b.dat")) for b in 1:4]
    return (; energy=bands("enelow"), width=bands("deltanu"), log_pressure=tstar[:,1],
            minor=hcat(tstar[:,3:5],trans[:,2:4]), hist)
end

function nlte_at_heights(target, z, values; logarithmic=false)
    return map(target) do x
        j = clamp(searchsortedlast(z,x),1,length(z)-1)
        f = (x-z[j])/(z[j+1]-z[j])
        a, b = values[j], values[j+1]
        logarithmic ? exp(log(a)+log(b/a)*f) : a + (b-a)*f
    end
end

function nlte_working_profile(grid,z,patm,tn,vmr,mm,cp; fine=false)
    interp(x) = nlte_at_heights(grid,z,x)
    p = nlte_at_heights(grid,z,patm; logarithmic=true)
    t = interp(tn)
    nt = @. 7.339e21*p/t
    co2 = nt .* interp(view(vmr,:,1))
    fine && return (; z=grid, p, t, nt, co2)
    co = nt .* interp(view(vmr,:,2))
    o = nt .* interp(view(vmr,:,3))
    n2 = nt .* interp(view(vmr,:,4))
    conv = (86400.0*6.02e23) ./ (interp(cp).*1e4.*interp(mm))
    return (; z=grid, p, t, nt, co2, co, o, n2, conv)
end

function nlte_working_optics(tables,mode,band,grid,fine,vibrational,dz)
    h = tables.hist[band]
    mr, absorber, top = nlte_absorber(mode,band,grid.z,fine.z,fine.t,fine.co2,fine.nt,
                                       vibrational,tables.energy[2,1],tables.energy[band,1])
    return nlte_band_optics(mode,grid.z,fine.z,fine.p,fine.t,mr,absorber,top,dz,
                            tables.width[band,1],h.temperature,h.count,h.strength,h.lorentz,h.doppler)
end

function nlte_isotope_pass(grid,curtis,escape,ground,prior)
    nz, nb = size(ground)
    transfer = zeros(nz,nz,nb)
    transfer[:,:,1] .= curtis
    source, emission, boundary, einstein, coupling = nlte_band_coefficients(
        grid.t,grid.co2,grid.n2,grid.co,grid.o,prior,escape,ground)
    radiance, first_heat, _ = nlte_band_radiances(NLTE_WAVENUMBERS,grid.t[1],source,emission,
                                                  boundary,transfer,coupling)
    return nlte_band_heating(grid.co2,view(prior,:,1),radiance,boundary,einstein,
                             first_heat,grid.conv./grid.nt)
end

# The reference vector logarithm combines an integer exponent term with a
# centered mantissa term in the final addition. The arithmetic order matters:
# interdp_limits tests an exact inequality at the lowest pressure knot.
function nlte_pressure_log(p)
    mantissa, exponent = frexp(p)
    if mantissa < sqrt(0.5)
        mantissa *= 2
        exponent -= 1
    end
    return exponent*log(2.0) + log(mantissa)
end

"""Evaluate the M-GITM CO₂ 15 μm non-LTE cooling (K/s, positive for cooling).

Pass physical levels in order of increasing altitude. Inputs are height (m), pressure
(Pa), neutral temperature (K), level-by-species neutral densities (m⁻³), mass density
(kg/m³) and specific heat (J/kg/K). The upstream closure uses pressure, composition
and specific heat for its mass conversion. Its first four species are CO₂, CO, O and
N₂. Supply the current model total as `total_density_m3` when it is stored separately.
"""
function native_nlte_cooling(tables,z_m,p_Pa,tn_K,neutral_m3,rho_kg_m3,cp;
                             total_density_m3=nothing)
    n = length(z_m)
    all(length(a)==n for a in (p_Pa,tn_K,rho_kg_m3,cp)) &&
        size(neutral_m3,1)==n || throw(DimensionMismatch("inconsistent NLTE profile heights"))
    total = isnothing(total_density_m3) ? vec(sum(view(neutral_m3,:,1:8),dims=2)) : total_density_m3
    z, p = z_m ./ 1000.0, p_Pa .* 9.869e-6
    # mnd in nlte_tcool includes the same one-particle-per-m³ offset.
    vmr = neutral_m3[:,1:4] ./ (total .+ 1.0)
    mm = @. vmr[:,3]*16.0 + (vmr[:,2]+vmr[:,4])*28.0 + vmr[:,1]*44.0
    lower = findfirst(<=(2e-5),p)
    isnothing(lower) && throw(DomainError(p[end],"column does not reach the NLTE lower pressure boundary"))
    top = something(findnext(<=(3e-10),p,lower),n)
    top > lower || throw(ArgumentError("column has zero NLTE grid extent"))
    nl, ncmax = 12, 10
    dz = (z[top]-z[lower])/(nl-1)
    dzfine = (z[top]-z[lower])/(4*(nl-1))
    grid(start,spacing,count) = [start+k*spacing for k in 0:count-1]
    work(alt; fine=false) = nlte_working_profile(alt,z,p,tn_K,vmr,mm,cp;fine)
    core = work(grid(z[lower],dz,nl))
    corefine = work(grid(z[lower],dzfine,4*(nl-1)+1);fine=true)
    zcts = filter(<=(z[end]),grid(core.z[end-1],dz,ncmax))
    nc = length(zcts)
    nc>=2 || throw(ArgumentError("insufficient height for upper NLTE extension"))
    cts = work(zcts)
    ctsfine = work(grid(zcts[1],dz*0.25,4*(nc-1)+1);fine=true)
    cts_escape = only(nlte_working_optics(tables,1,1,cts,ctsfine,Float64[],dz))
    initial_vib = repeat(nlte_at_heights(core.z,corefine.z,corefine.t),1,4)
    curtis, surface = nlte_working_optics(tables,2,1,core,corefine,view(initial_vib,:,1),dz)
    minors = nlte_minor_isotopes(core.p,tables.log_pressure,tables.minor)
    escape, ground = minors[:,1:3], hcat(surface,minors[:,4:6])
    _, vib = nlte_isotope_pass(core,curtis,escape,ground,initial_vib)
    hot_escape, hot_ground = zeros(nl), zeros(nl)
    nu = NLTE_WAVENUMBERS[end]
    weights = (nu/(1285.4087-667.3801),1.0,nu/(1388.1847-667.3801))
    for band in 2:4
        component, _ = nlte_working_optics(tables,3,band,core,corefine,view(vib,:,1),dz)
        transmission = only(nlte_working_optics(tables,4,band,core,corefine,view(vib,:,1),dz))
        hot_escape .+= component .* weights[band-1]
        hot_ground .+= transmission .* weights[band-1]
    end
    hot_escape[end] = hot_escape[end-1]
    peak = maximum(hot_escape)
    hot_escape[findlast(==(peak),hot_escape):end] .= peak
    hot_escape ./= peak
    bands, _ = nlte_isotope_pass(core,curtis,hcat(escape,hot_escape),hcat(ground,hot_ground),vib)
    upper = co2_626_cooling_to_space(cts.t,cts.co2,cts.n2,cts.co,cts.o,cts_escape,cts.conv,cts.nt)
    log_grid = -nlte_pressure_log.([core.p;cts.p[3:end]])
    ratio, last_pressure = cts.p[end]/cts.p[end-1], cts.p[end]
    for _ in nc+1:ncmax
        last_pressure *= ratio
        push!(log_grid,-log(last_pressure))
    end
    top_cts = something(findnext(<=(cts.p[end]),p,top),n)
    return co2_column_cooling(-nlte_pressure_log.(p),log_grid,bands,upper,lower,top_cts)
end
