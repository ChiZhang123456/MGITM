const MARS_GLOBAL_UAM = normpath(joinpath(@__DIR__, "..", "data", "cases", "global.in"))
const GLOBAL_FIELDS = (COLUMN_FIELDS[1:41]..., "sza_deg", "local_time_h", "NO_emission")
const GLOBAL_UNITS = ("rad", "rad", "m", "kg/m^3", ntuple(_->"m^-3",12)..., "K",
    ntuple(_->"m/s",11)..., ntuple(_->"m^-3",8)..., "K", "K", ntuple(_->"m/s",3)...,
    "deg", "h", "photons/cm^3")

"""Collect the 44 defined 3DALL fields in longitude × latitude × altitude × field order."""
function global_frame(columns, sources, stamp, season)
    nx,ny=size(columns)
    nz=length(columns[1].physical)
    state=Array{Float64}(undef,nx,ny,nz,length(GLOBAL_FIELDS))
    for j in 1:ny, i in 1:nx
        s=columns[i,j]
        k=s.physical
        lon=s.longitude_deg*(pi/180)
        lat=s.latitude_deg*(pi/180)
        sun=column_sun(utc_parts(stamp),season,lon,lat)
        @views begin
            state[i,j,:,1].=lon
            state[i,j,:,2].=lat
            state[i,j,:,3].=s.z[k]
            state[i,j,:,4].=s.rho[k]
            state[i,j,:,5:16].=s.neutral[k,:]
            state[i,j,:,17].=s.tn[k]
            state[i,j,:,18:20].=s.velocity[k,:]
            state[i,j,:,21:28].=s.species_w[k,:]
            state[i,j,:,29:36].=s.ions[k,:]
            state[i,j,:,37].=s.te[k]
            state[i,j,:,38].=s.ti[k]
            state[i,j,:,39:41].=s.ion_velocity[k,:]
            state[i,j,:,42].=sun.sza*180/pi
            state[i,j,:,43].=sun.localtime
            state[i,j,:,44].=sources.no_emission[:,i,j]
        end
    end
    state
end

"""Run the coupled M-GITM Mars sphere using native Julia physics and a common global CFL step.

The reference UAM case uses 2 × 2 logical blocks, each with 8 × 4 horizontal cells,
and 120 uniform altitude levels. State snapshots have axes longitude, latitude,
altitude, field. Coordinates, field IDs, units and UTC times are included in the result.
"""
function run_global(uam=MARS_GLOBAL_UAM; tables=nothing)
    cfg=column_settings(uam)
    sections=uam_sections(uam)
    sections["#SAVEPLOTS"][3]=="3DALL" || throw(ArgumentError("expected 3DALL output"))
    grid=parse.(Float64,sections["#GRID"])
    grid==[2,2,-90,90,0,360] || throw(ArgumentError("expected the 2×2-block full Mars sphere"))
    isnothing(tables) && (tables=native_tables())
    columns=global_columns(uam)
    sources=global_sources_context(columns)
    t=0.
    stamp=cfg.start
    epoch=DateTime(1965)
    start=Dates.value(cfg.start-epoch)/1000
    stop=Dates.value(cfg.stop-epoch)/1000
    current=start
    season=column_season(utc_parts(stamp))
    frames=[global_frame(columns,sources,stamp,season)]
    times=[stamp]
    steps=Float64[]
    speeds=nothing
    while current < stop
        prepared=global_vertical_prepare!(columns,stop-current;cfl=cfg.cfl)
        speeds=global_horizontal_speeds(columns;cfl=cfg.cfl,previous=speeds)
        dt=min(prepared.dt,speeds.dt)
        isfinite(dt) && dt>0 || error("invalid global timestep at $stamp")
        global_vertical_advance!(columns,dt,prepared)
        global_sources!(columns,sources,tables,cfg,stamp,t,dt,season)
        season=column_season(utc_parts(stamp))
        # advance_horizontal_all calls calc_rates again after exchanging halo values.
        foreach(native_output_rates!,columns)
        global_horizontal!(columns,dt,speeds)
        t+=dt
        current=start+t
        stamp=cfg.start+Millisecond(floor(Int,(current-start)*1000))
        push!(steps,dt)
        if current>=stop || crosses_interval(t,dt,cfg.output_interval)
            foreach(native_output_rates!,columns)
            push!(frames,global_frame(columns,sources,stamp,season))
            push!(times,stamp)
        end
    end
    (;frames,times,steps,fields=GLOBAL_FIELDS,units=GLOBAL_UNITS,
      uam_sha256=bytes2hex(open(sha256,uam)))
end

"""Write an ASCII metadata header followed by little-endian Float64 Julia arrays, one per UTC."""
function write_global(path,solution)
    mkpath(dirname(abspath(path)))
    open(path,"w") do io
        println(io,"MarsGITM global 1")
        println(io,join((size(first(solution.frames))...,length(solution.frames)),'\t'))
        println(io,solution.uam_sha256)
        println(io,join(solution.fields,'\t'))
        println(io,join(solution.units,'\t'))
        println(io,join((string(t)*"Z" for t in solution.times),'\t'))
        println(io,join(solution.steps,'\t'))
        for frame in solution.frames
            write(io,htol.(reinterpret(UInt64,frame)))
        end
    end
    path
end
