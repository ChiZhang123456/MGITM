const COLUMN_FIELDS = ("lon", "lat", "alt", "rho", "CO2", "CO", "O", "N2", "O2", "Ar", "He",
    "N(4S)", "H", "N(2D)", "NO", "C", "Tn", "u_east", "u_north", "u_up", "w_CO2", "w_CO",
    "w_O", "w_N2", "w_O2", "w_Ar", "w_He", "w_N(4S)", "O+", "O2+", "CO2+", "N2+", "NO+",
    "CO+", "C+", "e-", "Te", "Ti", "vi_east", "vi_north", "vi_up", "CO2_to_CO2+", "CO2_to_CO+_O",
    "CO2_to_CO+_O+", "CO2_to_C+_O2", "CO2_to_C+_O+_O", "CO2_to_O+_CO", "CO_to_C_O+",
    "O2_to_O2+", "O_to_O+", "N2_to_N2+", "sza")

# The orbit and seven planetary perturbations are the constants in ModMars and ModInputs.
const MARS_ORBIT = (1.52369,0.093379,335.538,355.45332,68905103.78)
function column_season(utc)
    seasonal_coordinates(utc, (0.007,0.006,0.004,0.004,0.002,0.002,0.002),
        (2.2353,2.7543,1.1177,15.7866,2.1354,2.4694,32.8493), (49.409,168.173,191.837,21.736,15.704,95.528,49.095))
end
utc_parts(t) = (year(t),month(t),day(t),hour(t),minute(t),second(t))
function column_sun(utc, season, lon, lat)
    g=solar_geometry(utc,season.ls,season.jd,season.eot,25.19,MARS_ORBIT,lon)
    cosine=sin(g.declination)*sin(lat)+cos(g.declination)*cos(lat)*cos(lon-g.sublon)
    merge(g,(;sza=acos(clamp(cosine,-1,1))))
end

# calc_avesza integrates the daylight part of the next 900 s radiation interval.
function mean_daylight(g,lon,lat,elapsed,dt)
    elapsed == 0 && return max(0.,cos(g.sza))
    period=88775.
    omega=2pi/period
    offset=lon<=pi ? lon+pi : lon-pi
    tofd=mod(g.localtime-lon/(2pi)*(period/3600),period/3600)
    t1=tofd*3600-0.5dt
    t2=t1+900
    x3=sin(g.declination)*sin(lat)
    x4=cos(g.declination)*cos(lat)
    light(t)=x3+x4*cos(omega*t+offset)
    integral(a,b)=(x3*(b-a)+x4*(sin(omega*b+offset)-sin(omega*a+offset))/omega)/900
    left,right=light(t1),light(t2)
    left>=0 && right>=0 && return integral(t1,t2)
    left<=0 && right<=0 && return 0.
    angle=acos(clamp(-x3/x4,-1,1))
    crossing=(left>0 ? angle : 2pi-angle)-offset
    tc=t1+mod(crossing/omega-t1,period)
    left>0 ? integral(t1,min(tc,t2)) : integral(min(tc,t2),t2)
end

# Parse records, discarding explanatory text to the right of the first token.
function uam_sections(path)
    sections=Dict{String,Vector{String}}()
    section=""
    for line in eachline(path)
        line=strip(line)
        if startswith(line,"#")
            section=first(split(line))
            haskey(sections,section) && throw(ArgumentError("duplicate UAM record $section"))
            sections[section]=String[]
        elseif !isempty(line) && !isempty(section) && !all(==('-'),line) && !startswith(line,"!")
            push!(sections[section],first(split(line)))
        end
    end
    sections
end

function column_settings(uam)
    cfg=uam_sections(uam)
    # Model switches outside the ported one-column configuration must not be silently ignored.
    # Independent of the editable default input deck. Numbers may use equivalent notation.
    fixed=Dict("#ALTITUDE"=>"0 300 F", "#RESTART"=>"F", "#INITIAL"=>
        "T F 100 250 140 20 1.17e18 4.03e15 2.31e15 3.26e16 2.00e20 2.40e21 3.20e17",
        "#EDDYDIFFUSION"=>"minmax 1500 500","#THERMALDIFFUSION"=>"2.22e-4",
        "#LIMITER"=>"mc 2","#STATISTICALMODELSONLY"=>"F 1800","#KP"=>"1",
        "#CRUSTAL"=>"F","#USELILLIS"=>"F filename 0.42 8","#MHDFIELD"=>"F","#APEX"=>"F",
        "#AMIEFILES"=>"none none","#DAMPING"=>"T","#GRAVITYWAVE"=>"T","#F107"=>"125 125",
        "#EUV_DATA"=>"T T UA/DataIn/fismdaily.dat","#THERMO"=>"T F F F T T F F 1",
        "#WAVEDRAG"=>"F","#VERTICALSOURCES"=>"T T 25","#EDDYVELOCITY"=>"F F",
        "#TIDES"=>"F F F F","#GSWMCOMP"=>"F F F F","#FORCING"=>"T F T T T T",
        "#IONFORCING"=>"F F F F F","#CHEMISTRY"=>"T F T","#STRETCH"=>"65 0 1")
    variable=("#GRID","#TIMESTART","#TIMEEND","#SAVEPLOTS","#CFL","#DEBUG","#CPUTIMEMAX",
              "#LOGFILE","#END","#DUST","#ELECTRODYNAMICS")
    comparable(x)=something(tryparse(Float64,x),x)
    for (key,value) in fixed
        haskey(cfg,key) && comparable.(cfg[key])==comparable.(split(value)) ||
            throw(ArgumentError("unsupported physics configuration in $key"))
    end
    for key in keys(cfg)
        haskey(fixed,key) || key in variable || throw(ArgumentError("unsupported UAM section $key"))
    end
    plots=cfg["#SAVEPLOTS"]
    plots[2]=="1" && plots[3] in ("1DALL","3DALL") || error("expected one ALL output")
    start=DateTime(parse.(Int,cfg["#TIMESTART"])...)
    stop=DateTime(parse.(Int,cfg["#TIMEEND"])...)
    cfl=parse(Float64,only(cfg["#CFL"]))
    output_interval=parse(Float64,plots[4])
    euv_interval=parse(Float64,cfg["#ELECTRODYNAMICS"][2])
    stop>start && all(x->isfinite(x) && x>0,(cfl,output_interval,euv_interval)) || error("invalid UAM time controls")
    dust=parse.(Float64,cfg["#DUST"])
    length(dust)==2 && all(x->isfinite(x) && x>=0,dust) || error("invalid UAM dust controls")
    (;start,stop,cfl,output_interval,euv_interval,dust)
end

function column_frame(s,ion,sza,lon,lat)
    k=s.physical
    n=length(k)
    @views hcat(fill(lon,n),fill(lat,n),s.z[k],s.rho[k],s.neutral[k,:],s.tn[k],
        s.velocity[k,:],s.species_w[k,:],s.ions[k,:],s.te[k],s.ti[k],s.ion_velocity[k,:],ion,fill(sza,n))
end

"""Read immutable radiation inputs once. Independent columns can share these tables."""
native_tables() = (; radiation=load_native_radiation(), nlte=native_nlte_tables())

crosses_interval(t,dt,interval) = floor((t-dt)/interval) != floor(t/interval)

"""Integrate a cold-start Mars column with native Julia kernels. Frames are altitude × field.
Longitude and latitude overrides (degrees east and north) select independent sites with the
same UAM forcing. All model times in the return value are UTC.
"""
function run_native_column(uam=MARS_REFERENCE_UAM; tables=nothing, longitude_deg=nothing,
                           latitude_deg=nothing)
    cfg=column_settings(uam)
    isnothing(tables) && (tables=native_tables())
    cold=cold_start_column(MARS_INITIAL_DATA,uam;longitude_deg,latitude_deg)
    s=native_dynamics(cold)
    k=s.physical
    n=length(k)
    lon=s.longitude_deg*(pi/180)
    lat=s.latitude_deg*(pi/180)
    utc=utc_parts(cfg.start)
    season=column_season(utc)
    sun=column_sun(utc,season,lon,lat)
    frames=[column_frame(s,zeros(n,10),sun.sza,lon,lat)]
    times=[cfg.start]
    elapsed_seconds=[0.]
    steps=Float64[]
    # GITM stores absolute time in double seconds since 1965, and truncates output to ms.
    epoch=DateTime(1965)
    start=Dates.value(cfg.start-epoch)/1000
    stop=Dates.value(cfg.stop-epoch)/1000
    current=start
    t=0.
    stamp=cfg.start
    site=CartesianIndex(1,1)
    sources=global_sources_context(reshape([s],1,1))
    work=native_vertical_workspace(s)
    while current<stop
        dt=native_vertical!(s,stop-current;cfl=cfg.cfl,work)
        # native_vertical! already refreshed this site's eddy and rate coefficients.
        site_sources!(s,sources,site,tables,cfg,stamp,t,dt,season)
        sources.euv_initialized[]=true
        season=column_season(utc_parts(stamp))
        t+=dt
        current=start+t
        stamp=cfg.start+Millisecond(floor(Int,(current-start)*1000))
        push!(steps,dt)
        if current>=stop || crosses_interval(t,dt,cfg.output_interval)
            sun=column_sun(utc_parts(stamp),season,lon,lat)
            native_output_rates!(s)
            push!(frames,column_frame(s,view(sources.ion,:,:,1,1),sun.sza,lon,lat))
            push!(times,stamp)
            push!(elapsed_seconds,t)
        end
    end
    (;frames,times,elapsed_seconds,steps,fields=COLUMN_FIELDS,uam_sha256=bytes2hex(open(sha256,uam)),
      longitude_deg=s.longitude_deg,
      latitude_deg=s.latitude_deg,subsolar_lon_deg=rad2deg(sun.sublon),subsolar_lat_deg=rad2deg(sun.declination))
end

# The two-positional-argument method still exposes the historical coupled validation path.
run_column(uam::AbstractString=MARS_REFERENCE_UAM;kwargs...) = run_native_column(uam;kwargs...)

"""Save portable, self-describing tab-separated columns. Julia's Float64 text round trips exactly."""
function write_native_column(path,result)
    mkpath(dirname(abspath(path)))
    open(path,"w") do io
        println(io,"# uam_sha256 ",result.uam_sha256)
        println(io,"# steps ",length(result.steps))
        println(io,join(("utc","elapsed_s",result.fields...),'\t'))
        for (frame,utc,t) in zip(result.frames,result.times,result.elapsed_seconds)
            for row in eachrow(frame)
                println(io,join((string(utc)*"Z",t,row...),'\t'))
            end
        end
    end
    path
end
