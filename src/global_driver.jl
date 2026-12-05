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

The UAM supplies the number of logical blocks. Set `block_cells=(nlon,nlat)` and
`nalt` to match the original Fortran build's block dimensions. The defaults
are (8,4) and 120. A .cfg file specifies its own grid spacing.
State snapshots have axes longitude, latitude, altitude, field. A supplied callback
`on_step(step,elapsed_s,utc,dt,frame)` also receives step zero. The frame is
`nothing` between scheduled outputs and must be treated as read-only.
"""
function run_global(uam::AbstractString=MARS_GLOBAL_UAM; tables=nothing,block_cells=(8,4),
                    nalt=120,on_step=nothing)
    if lowercase(splitext(uam)[2])==".cfg"
        block_cells==(8,4) && nalt==120 ||
            throw(ArgumentError("set the grid spacing in the .cfg file when running from a configuration"))
        return run_global(read_global_config(uam);tables,on_step)
    end
    cfg=column_settings(uam)
    sections=uam_sections(uam)
    sections["#SAVEPLOTS"][3]=="3DALL" || throw(ArgumentError("expected 3DALL output"))
    grid=sections["#GRID"]
    bx,by=parse.(Int,grid[1:2])
    parse.(Float64,grid[3:6])==[-90,90,0,360] || throw(ArgumentError("expected a full Mars sphere"))
    return _run_global(uam,cfg,(bx,by),block_cells;nalt,tables,on_step)
end

function _run_global(uam,cfg,block_counts,block_cells; nalt=120,tables=nothing,on_step=nothing,
                     input_sha256=bytes2hex(open(sha256,uam)))
    nlon,nlat=validate_global_grid(block_counts,block_cells,nalt)
    isnothing(tables) && (tables=native_tables())
    columns=global_columns(uam;nlon,nlat,nalt,block_counts)
    sources=global_sources_context(columns)
    vertical_work=[native_vertical_workspace(first(columns)) for _ in 1:min(Threads.nthreads(),length(columns))]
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
    isnothing(on_step) || on_step(0,t,stamp,0.,first(frames))
    speeds=nothing
    while current < stop
        prepared=global_vertical_prepare!(columns,stop-current;cfl=cfg.cfl)
        speeds=global_horizontal_speeds(columns;cfl=cfg.cfl,previous=speeds,block_counts)
        dt=min(prepared.dt,speeds.dt)
        isfinite(dt) && dt>0 || error("invalid global timestep at $stamp")
        global_vertical_advance!(columns,dt,prepared,vertical_work)
        global_sources!(columns,sources,tables,cfg,stamp,t,dt,season)
        season=column_season(utc_parts(stamp))
        # advance_horizontal_all calls calc_rates again after exchanging halo values.
        foreach(native_output_rates!,columns)
        global_horizontal!(columns,dt,speeds)
        t+=dt
        current=start+t
        stamp=current>=stop ? cfg.stop : cfg.start+Millisecond(floor(Int,(current-start)*1000))
        push!(steps,dt)
        frame=nothing
        if current>=stop || crosses_interval(t,dt,cfg.output_interval)
            foreach(native_output_rates!,columns)
            frame=global_frame(columns,sources,stamp,season)
            push!(frames,frame)
            push!(times,stamp)
        end
        isnothing(on_step) || on_step(length(steps),t,stamp,dt,frame)
    end
    (;frames,times,steps,fields=GLOBAL_FIELDS,units=GLOBAL_UNITS,
      uam_sha256=input_sha256)
end

"""Write an ASCII metadata header followed by little-endian Float64 Julia arrays, one per UTC."""
function write_global(path,solution)
    mkpath(dirname(abspath(path)))
    open(path,"w") do io
        println(io,"MarsGITM global 1")
        println(io,join((size(first(solution.frames))...,length(solution.frames)),'\t'))
        # The third header line identifies the exact file that supplied the run parameters.
        println(io,hasproperty(solution,:config_sha256) ? solution.config_sha256 : solution.uam_sha256)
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
