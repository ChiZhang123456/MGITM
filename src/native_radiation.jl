const MARS_RADIATION_DATA = normpath(joinpath(@__DIR__, "..", "data", "physical_inputs"))

function _radiation_literals(filename)
    Dict(first(v) => parse.(Float64, v[2:end]) for v in split.(readlines(filename)))
end

"""Construct SI absorption, photoionization and photodissociation cross sections from raw cm² tables."""
function _native_euv_tables(raw)
    sig(name) = raw[name] ./ 1e4
    absorption = hcat((sig("PhotoAbs_"*s) for s in ("CO2","CO","O","N2","O2"))...,zeros(59,3))
    ion = hcat(sig("PhotoIon_CO2") .* raw["BranchingRatio_CO2_to_CO2Plus"] .* 1.50,
               sig("PhotoIon_CO2_COP_O"),sig("PhotoIon_CO2_COP_OP"),sig("PhotoIon_CO2_CP_O2"),
               sig("PhotoIon_CO2_CP_OP_O"),sig("PhotoIon_CO2") .* raw["BranchingRatio_CO2_to_OPlus"] .* 1.50,
               sig("PhotoIon_CO_C_OP"),sig("PhotoIon_O2"),sig("PhotoIon_OPlus4S") .* 1.60,
               sig("PhotoIon_N2") .* raw["BranchingRatio_N2_to_N2Plus"] .* 1.40)
    co2_ions = zeros(59)
    for p in 1:6
        co2_ions .+= view(ion,:,p)
    end
    diss = hcat(absorption[:,1] .- co2_ions,sig("PhotoDis_CO2_O2_C"),sig("PhotoDis_CO2_2O_C"),
                sig("PhotoDis_CO_C_O"),absorption[:,4] .- ion[:,10],absorption[:,5] .- ion[:,8])
    wavelength = (raw["WAVEL"] .+ raw["WAVES"]) ./ 2
    energy = @. 6.626e-34*2.998e8/(wavelength*1e-10)
    return (; wavelength,energy,absorption,ion,diss=max.(diss,0.))
end

# Source gas knots are exact powers of ten. Interpolate the logarithm of the
# tabulated coefficient with the same four consecutive pressure nodes as laginterp.
function _native_opacity(filename,nband,pgrid)
    raw = parse.(Float64,strip.(readlines(filename)))
    n = 7*11*nband*17
    length(raw)==n+nband || error("Unexpected coefficient-table size in $filename")
    coarse = reshape(raw[1:n],17,nband,11,7)
    logs = log10.(max.(coarse,1e-200))
    table = zeros(7,51,nband,17)
    for g in 1:17, b in 1:nband, t in 1:7, k in 1:50
        start = clamp(div(k-1,5),1,8)
        x = pgrid[k]
        a = start-7
        x1,x2,x3,x4 = x-a,x-(a+1),x-(a+2),x-(a+3)
        y = (x2*x3*x4*logs[g,b,start,t])/(-6) +
            (x1*x3*x4*logs[g,b,start+1,t])/2 +
            (x1*x2*x4*logs[g,b,start+2,t])/(-2) +
            (x1*x2*x3*logs[g,b,start+3,t])/6
        table[t,k,b,g] = 10.0^y
    end
    for t in 1:7,b in 1:nband,g in 1:17
        table[t,51,b,g] = 10.0^logs[g,b,11,t]
    end
    return table,raw[n+1:end]
end

function _native_planck(x,w,edges)
    planck = zeros(length(edges)-1,8501)
    for b in axes(planck,1)
        a,c = 1e-2/edges[b+1],1e-2/edges[b]
        bpa,bma = (c+a)/2,(c-a)/2
        for i in axes(planck,2)
            temperature = (i+499)/10.0
            integral = 0.
            for j in eachindex(x)
                y = bma*x[j]+bpa
                integral += w[j]*3.741832e-16/(y^5*(exp(1.438786e-2/(y*temperature))-1))
            end
            planck[b,i] = integral*bma/(pi*(edges[b+1]-edges[b]))
        end
    end
    return planck
end

"""Build time-independent spectral tables and read the daily solar input once per experiment."""
function load_native_radiation(dir=MARS_RADIATION_DATA)
    euv = _native_euv_tables(_radiation_literals(joinpath(dir,"ModEUV_literals.txt")))
    lte = _radiation_literals(joinpath(dir,"ModMars_literals.txt"))
    pref = lte["pin"]
    vtable,vzero = _native_opacity(joinpath(dir,"CO2H2O_V_12_95_ASCII_H2O1"),7,pref)
    itable,izero = _native_opacity(joinpath(dir,"CO2H2O_IR_12_95_ASCII_H2O1"),5,pref)
    ray = [begin
        wl = 1e4/(0.5*(lte["BWNV"][i]+lte["BWNV"][i+1]))
        (8.7/3.72)*(1.527*(1+0.013/wl^2)/wl^4)*100/9.423e6
    end for i in 1:7]
    ir_edges = [10.,166.667,416.667,833.333,1250.,2500.]
    factor = lte["qev1"][6]/(2.75*lte["qei1"][4])
    vis = (extinction=lte["qev1"],scattering=lte["qsv1"],asymmetry=lte["gv1"],rayleigh=ray,
           zero_weight=vzero,solar=lte["SOLAR"],table=vtable)
    ir = (extinction=lte["qei1"] .* factor,scattering=lte["qsi1"] .* factor,asymmetry=lte["gi1"],
          rayleigh=zeros(5),zero_weight=izero,bandwidth=diff(ir_edges),
          planck=_native_planck(lte["x"],lte["w"],ir_edges),table=itable)
    lower = (; vis,ir,pref,tref=collect(50.:50.:350.),xlte_p=lte["XLTEPRESSURE"],
             xlte_factor=lte["XLTEFACTOR"],gauss=lte["GWEIGHT"])
    return (; euv,lower,fism=read_daily_irradiance(joinpath(dir,"fismdaily.dat")))
end

"""Recompute photon rates and EUV heating at the current physical altitude centers."""
function native_euv(tables,utc,distance_au,sza,z,radius,dz,tn,gravity,mass,nmajor,rho,cp,temp_unit;
                    flux_at_planet=true,solar_heating=true,use_w=false,w_value=28.0)
    spectral=tables.euv
    flux=daily_photon_flux(tables.fism,utc,spectral.wavelength,distance_au,flux_at_planet)
    c=chapman_column(radius,dz,tn,gravity,nmajor,mass,sza,1.3807e-23)
    e=euv_column(c.slant,nmajor,(z,rho,cp,temp_unit,fill(0.2,length(z)),zeros(length(z))),
                 (flux,spectral.energy,spectral.absorption,spectral.ion,spectral.diss,w_value);
                 use_w,solar_heating)
    return merge(c,e)
end

"""Run the uniform-dust LTE radiation step using physical states and site-specific ground properties."""
function native_lower_radiation(tables,distance_au,mean_cos_sza,z,tn,pressure_pa,gravity,ghost_pressure_pa,surface;
                                dust_depth=0.5,conrath=0.003)
    p = pressure_pa .* 0.01
    layers = findlast(>(1e-6),p)
    !isnothing(layers) && 2<=layers<=length(z)-2 ||
        throw(ArgumentError("the grid must resolve the lower-radiation upper pressure boundary"))
    step = [dust_depth,conrath,6.1,0.,0.,ghost_pressure_pa,surface.surface_temperature_K,
            surface.subsurface_temperature_K,175.,mean_cos_sza,surface.albedo,surface.thermal_inertia,
            5.927e7,88775.,5.67e-8,735.94,0.4,3.51e22,0.5,0.5,35.]
    base=tables.lower
    vis=merge(base.vis,(;solar=base.vis.solar ./ distance_au^2))
    return lower_radiation((;layers,p,t=tn,z,gravity,s=step),merge(base,(;vis)))
end

"""True when the active step crosses an M-GITM radiation update boundary."""
radiation_due(elapsed,dt,interval;first=false) = first || floor((elapsed-dt)/interval) != floor(elapsed/interval)

"""Update the physical cells in place and return the model-internal chemical heat increment.

Cell rates use the incoming electron, ion and neutral state. Ion densities are
advanced with M-GITM's regularized loss coefficient and the new electron
density is the sum of the updated ion densities. The source's active Mars
chemistry produces zero chemical heat at all heights in this version.
"""
function native_chemistry!(s,euv,dt;ion_chemistry=true,neutral_chemistry=true,no_emission_rate=nothing)
    heat=zeros(length(s.physical))
    if !isnothing(no_emission_rate)
        length(no_emission_rate)==length(heat) || throw(DimensionMismatch("NO emission altitude grid"))
        fill!(no_emission_rate,0.)
    end
    ion_chemistry && dt>0 || return heat
    for (j,k) in enumerate(s.physical)
        rates=chemistry_step!(view(s.neutral,k,:),view(s.ions,k,:),s.thermal[k]*s.unit[k],
                              s.ti[k],s.te[k],view(euv.diss,j,:),view(euv.ion,j,:),dt;
                              neutral_chemistry)
        if !isnothing(no_emission_rate)
            no_emission_rate[j]=rates.no_uv_cm3_s
        end
        # Both calc_chemistry and its caller apply this conversion in the pinned
        # Mars code. Preserve that ordering for the diagnostics of this version.
        h=rates.chemical_heating_ev_m3_s*dt
        for _ in 1:2
            h=h*1.6022e-19/s.unit[k]/s.cp[k]/s.rho[k]
        end
        heat[j]=h
    end
    return heat
end

"""Build the photon and neutral-heating source arrays from the current native dynamical state."""
function native_euv(tables,utc,distance_au,sza,s;kwargs...)
    k=s.physical
    @views return native_euv(tables,utc,distance_au,sza,s.z[k],s.radius[k],s.dz,
        s.thermal[k].*s.unit[k],s.gravity[k],s.mass[1:8],s.neutral[k,1:8],s.rho[k],s.cp[k],s.unit[k];kwargs...)
end

"""Evaluate LTE heating with the pressure retained at the start of the split step."""
function native_lower_radiation(tables,distance_au,mean_cos_sza,s,surface;kwargs...)
    k=s.physical
    @views return native_lower_radiation(tables,distance_au,mean_cos_sza,s.z[k],s.thermal[k].*s.unit[k],
                                         s.pressure[k],s.gravity[k],s.pressure[first(k)-1],surface;kwargs...)
end
