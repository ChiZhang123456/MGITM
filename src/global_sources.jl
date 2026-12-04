"""Allocate the source and surface history for a native longitude × latitude grid.

Photoionization and photodissociation have shape (altitude, channel, longitude,
latitude) and units s⁻¹. Each site's ground and cached sources evolve separately.
`no_emission_rate` is the instantaneous NO UV rate in photons cm⁻³ s⁻¹.
`no_emission` is its time integral in photons cm⁻³, the field written to 3DALL.
"""
function global_sources_context(columns)
    nx,ny=size(columns)
    nz=length(first(columns).physical)
    (; ion=zeros(nz,10,nx,ny),diss=zeros(nz,6,nx,ny),euv_heat=zeros(nz,nx,ny),
       lower=zeros(nz,nx,ny),surface=map(s->s.surface,columns),
       surface_dt=zeros(nx,ny),subsurface_dt=zeros(nx,ny),
       no_emission=zeros(nz,nx,ny),no_emission_rate=zeros(nz,nx,ny),
       euv_initialized=Ref(false))
end

# Rates and eddy diffusion have already been refreshed by the transport/source driver.
function site_sources!(s,context,site,tables,cfg,stamp,t,dt,season)
    i,j=Tuple(site)
    utc=utc_parts(stamp)
    refresh_euv=!context.euv_initialized[] || crosses_interval(t,dt,cfg.euv_interval)
    refresh_lte=crosses_interval(t,dt,900.)
    terms=native_transport_sources(s,dt)
    lon=s.longitude_deg*(pi/180)
    lat=s.latitude_deg*(pi/180)
    sun=column_sun(utc,season,lon,lat)
    ion=view(context.ion,:,:,i,j)
    diss=view(context.diss,:,:,i,j)
    heat=view(context.euv_heat,:,i,j)
    if refresh_euv
        euv=native_euv(tables.radiation,stamp,sun.distance,sun.sza,s)
        copyto!(ion,euv.ion)
        copyto!(diss,euv.diss)
        copyto!(heat,euv.neutral_heat)
    end
    k=s.physical
    @views cooling=native_nlte_cooling(tables.nlte,s.z[k],s.pressure[k],s.tn[k],
        s.neutral[k,:],s.rho[k],s.cp[k];total_density_m3=s.ntotal[k])
    lower=view(context.lower,:,i,j)
    if refresh_lte
        ground=context.surface[i,j]
        ground=merge(ground,(;surface_temperature_K=ground.surface_temperature_K+900context.surface_dt[i,j],
                             subsurface_temperature_K=ground.subsurface_temperature_K+900context.subsurface_dt[i,j]))
        context.surface[i,j]=ground
        if s.z[2]<0
            s.tn[1:2].=ground.surface_temperature_K
            s.thermal[1:2].=ground.surface_temperature_K ./ s.unit[1:2]
        end
        cosine=mean_daylight(sun,lon,lat,t,dt)
        lte=native_lower_radiation(tables.radiation,sun.distance,cosine,s,ground;
            dust_depth=cfg.dust[1],conrath=cfg.dust[2])
        fill!(lower,0.)
        lower[axes(lte.rate,1)].=view(lte.rate,:,1)
        s.pressure[2],context.surface_dt[i,j],context.subsurface_dt[i,j]=lte.surface[1:3]
    end
    emission=view(context.no_emission_rate,:,i,j)
    chemical=native_chemistry!(s,(;diss,ion),dt;no_emission_rate=emission)
    @views context.no_emission[:,i,j] .+= emission .* dt
    fill!(s.ion_velocity,0.)
    native_finish_sources!(s,dt,terms;lower_K_s=lower,nlte_cooling_K_s=cooling,
        euv_internal_s=heat,chemical_internal_increment=chemical)
    return nothing
end

"""Advance all active thermospheric and ionospheric sources between transport sweeps.

The four-rank reference assigns one block per rank. The EUV channel histories
are block-local arrays and the radiative/chemistry calculations at a fixed UTC
use only the site's own vertical profile. The geometric state supplied here is
the season from the previous call to calc_planet_sources. Horizontal viscosity
in this reference is vertical diffusion of the east and north winds. All four
ion momentum forces are disabled and the magnetic components are zero.
"""
function global_sources!(columns,context,tables,cfg,stamp,t,dt,season)
    sites=CartesianIndices(columns)
    Threads.@threads :dynamic for idx in eachindex(columns)
        s=columns[idx]
        _native_eddy!(s)
        native_output_rates!(s)
        site_sources!(s,context,sites[idx],tables,cfg,stamp,t,dt,season)
    end
    context.euv_initialized[]=true
    return nothing
end
