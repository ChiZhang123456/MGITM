# Direct reader and cold start for the Mars MSIS branch of the pinned model.
# Altitude is in m in the public API. The two supplied profiles tabulate km.
const MARS_INITIAL_DATA = normpath(joinpath(@__DIR__,"..","data","initialization"))
const MARS_REFERENCE_UAM = normpath(joinpath(@__DIR__,"..","data","cases","column.in"))

function _initial_table(path, nrows, ncols; marker=nothing)
    lines = readlines(path)
    if !isnothing(marker)
        idx = findfirst(line -> strip(line)==marker, lines)
        isnothing(idx) && error("Missing $marker in $path")
        lines = lines[idx+1:end]
    end
    rows = [parse.(Float64,split(line)) for line in lines if !isempty(strip(line))]
    length(rows)==nrows && all(row->length(row)==ncols,rows) || error("Invalid table shape in $path")
    reduce(vcat,transpose.(rows))
end

function read_initial_atmosphere(dir=MARS_INITIAL_DATA)
    neutral = _initial_table(joinpath(dir,"NewMarsAtm_2p5km.txt"),124,11)
    ion = _initial_table(joinpath(dir,"MarsInitialIonosphere.txt"),25,9;marker="#START")
    all(>(0),diff(neutral[:,1])) && all(>(0),diff(ion[:,1])) || error("Invalid input altitudes")
    neutral_logs = fill(log(1e3),size(neutral,1),12)
    # File order is CO2, O2, CO, N2, O, Ar. Other input species start at 10^3 m^-3.
    for (col,sp) in enumerate((1,5,2,4,3,6))
        neutral_logs[:,sp] .= log.(neutral[:,col+4])
    end
    (; z_neutral=neutral[:,1], tn=neutral[:,2], neutral_logs,
       z_ion=ion[:,1], log10_ne=log10.(ion[:,9].*1e6))
end

function _initial_mars_mass()
    amu=1.6726e-27
    c,o,n=12.011*amu,15.9994*amu,14.00674*amu
    co=c+o
    mass=[co+o,co,o,2n,2o,39.948amu,4.0026amu,n,1.0079amu,n,n+o,c]
    ionmass=[o,2o,co+o,2n,o+n,co,c]
    mass,ionmass
end

function _initial_electrons(z, tab)
    grid,logs=tab.z_ion,tab.log10_ne
    i=clamp(searchsortedlast(grid,z),1,length(grid)-1)
    invh=inv(grid[i+1]-grid[i])
    if z < grid[1]
        gap=grid[1]-z
        slope=(logs[2]-logs[1])/(grid[2]-grid[1])
        logne=logs[1]-slope*gap*5000.0*(exp(gap/5000.0)-1)
    elseif z > grid[end]
        logne=logs[i+1]+(z-grid[i+1])*(logs[i+1]-logs[i])*invh
    else
        logne=logs[i+1]-(grid[i+1]-z)*(logs[i+1]-logs[i])*invh
    end
    max(1.0,10.0^logne)
end

"""Original `init_msis` thermodynamic and composition arrays, including two ghost levels."""
function initial_mars_column(tab, altitude_m, no_plus=ones(length(altitude_m)))
    h=length(altitude_m)
    h>=6 && all(>(0),diff(altitude_m)) || throw(ArgumentError("invalid altitude column"))
    m,mi=_initial_mars_mass()
    neutral=zeros(h,12)
    ions=ones(h,8)
    ions[:,5]=no_plus  # init_msis leaves the allocator's NO+ values in place.
    tn=zeros(h)
    for k in 1:h
        z=altitude_m[k]/1000
        grid=tab.z_neutral
        i=clamp(searchsortedlast(grid,z),1,length(grid)-1)
        invh=inv(grid[i+1]-grid[i])
        if z < grid[1]
            gap=grid[i]-z
            sign,anchor=-1.0,i
        elseif z > grid[end]
            gap=z-grid[i+1]
            sign,anchor=1.0,i+1
        else
            gap=grid[i+1]-z
            sign,anchor=-1.0,i+1
        end
        # Upstream uses the LOWER temperature anchor for all three branches,
        # but the UPPER density anchor for the in-range and upper cases.
        tn[k]=tab.tn[i]+sign*gap*(tab.tn[i+1]-tab.tn[i])*invh
        for sp in 1:12
            logs=tab.neutral_logs
            neutral[k,sp]=exp(logs[anchor,sp]+sign*gap*(logs[i+1,sp]-logs[i,sp])*invh)
        end
        ions[k,8]=_initial_electrons(z,tab)
        ions[k,2]=0.9*ions[k,8]
        ions[k,3]=0.1*ions[k,8]
    end
    tn[1:2].=tn[3]
    tn[end-1:end].=tn[end-2]
    ntotal=zeros(h)
    meanmass=zeros(h)
    meanion=zeros(h)
    for sp in axes(neutral,2)
        @views ntotal .+= neutral[:,sp]
    end
    for sp in axes(neutral,2)
        @views @. meanmass += m[sp]*neutral[:,sp]/ntotal
    end
    for sp in eachindex(mi)
        @views @. meanion += mi[sp]*ions[:,sp]/ions[:,8]
    end
    unit=meanmass./1.3807e-23
    neutral[:,7] .= 2e-6 .* ntotal
    rho=meanmass.*ntotal
    thermal=tn./unit
    physical=3:h-2
    te_ti=plasma_temperatures(altitude_m[physical],thermal[physical].*unit[physical])
    (; neutral, ions, ntotal, meanmass, meanion, unit, rho, thermal, te=te_ti.te, ti=te_ti.ti)
end

function _cold_start_section(lines,label,n)
    i=findfirst(s->strip(s)==label,lines)
    isnothing(i) && error("Missing $label")
    [first(split(lines[i+j])) for j in 1:n]
end

"""Initialize the reference one-dimensional column directly from MGITM physical inputs.

The returned `initial` state contains both altitude ghost layers. `profile`
contains physical-cell values as displayed in the first 1DALL output after
calc_pressure and calc_rates. `surface` holds the selected albedo, thermal
inertia and initial ground temperatures. Supports the uniform-grid Mars
MSIS cold-start configuration of the reference case.
"""
function cold_start_column(data_dir=MARS_INITIAL_DATA, uam_path=MARS_REFERENCE_UAM; nalt=120,
                           longitude_deg=nothing, latitude_deg=nothing)
    lines=readlines(uam_path)
    alt=_cold_start_section(lines,"#ALTITUDE",3)
    grid=_cold_start_section(lines,"#GRID",6)
    last(alt)=="F" || throw(ArgumentError("cold_start_column requires the uniform altitude grid"))
    _cold_start_section(lines,"#RESTART",1)==["F"] &&
        _cold_start_section(lines,"#INITIAL",1)==["T"] || throw(ArgumentError("expected a Mars MSIS cold start"))
    lon0,lon1=parse.(Float64,grid[5:6])
    lat0,lat1=parse.(Float64,grid[3:4])
    single=grid[1:2]==["1","1"] && lon0==lon1 && lat0==lat1
    full_sphere=(lon0,lon1,lat0,lat1)==(0,360,-90,90)
    single || (full_sphere && !isnothing(longitude_deg) && !isnothing(latitude_deg)) ||
        throw(ArgumentError("select explicit coordinates for a full-sphere cold start"))
    lon0 = mod(isnothing(longitude_deg) ? lon0 : longitude_deg,360)
    lat0 = isnothing(latitude_deg) ? lat0 : latitude_deg
    -90 <= lat0 <= 90 || throw(ArgumentError("latitude outside ±90 degrees"))
    zlo,zhi=1000 .* parse.(Float64,alt[1:2])
    altitude=[zlo+(k-0.5)*(zhi-zlo)/nalt for k in -1:nalt+2]
    initial=initial_mars_column(read_initial_atmosphere(data_dir),altitude)
    # calc_pressure uses the eight major neutrals BEFORE the calc_rates floor.
    ntotal=zeros(length(altitude))
    for sp in 1:8
        @views ntotal .+= initial.neutral[:,sp]
    end
    neutral=max.(initial.neutral,1e3)
    mass,_=_initial_mars_mass()
    mass_sum=zeros(length(altitude))
    for sp in 1:8
        @views @. mass_sum += mass[sp]*neutral[:,sp]
    end
    unit=(mass_sum.*(1 ./ (ntotal .+ 1))) ./ 1.3807e-23
    k=3:nalt+2
    profile=(; altitude_m=altitude[k], neutral_m3=neutral[k,:], ions_m3=initial.ions[k,:],
             rho_kg_m3=initial.rho[k], tn_K=(initial.thermal.*unit)[k],
             te_K=initial.te, ti_K=initial.ti, neutral_velocity_m_s=zeros(nalt,3),
             species_w_m_s=zeros(nalt,8), ion_velocity_m_s=zeros(nalt,3))
    surface=mars_surface_at(mars_surface_maps(data_dir),lon0,lat0)
    (; altitude_m=altitude,longitude_deg=lon0,latitude_deg=lat0,initial,profile,surface)
end

function mars_surface_maps(data_dir)
    read_map(name)=reshape(parse.(Float32,split(read(joinpath(data_dir,name),String))),24,36)
    (; albedo=read_map("ALBEDO_ASCII"),inertia=read_map("THERMAL_ASCII"))
end

function mars_surface_at(maps,lon0,lat0)
    # Fortran reads the surface maps as REAL*4 and indexes lat first.
    # Reproduce its radian-to-degree arithmetic at half-tile ties. At the
    # north pole use the last physical latitude tile; longitude is periodic.
    map_lat=(lat0*(Float64(pi)/180))*180/Float64(pi)
    map_lon=(lon0*(Float64(pi)/180))*180/Float64(pi)
    ilat=clamp(round(Int,(map_lat+93.75)/7.5,RoundNearestTiesAway),1,24)
    ilon=mod1(round(Int,(map_lon+5)/10,RoundNearestTiesAway),36)
    return (; albedo=Float64(maps.albedo[ilat,ilon]),thermal_inertia=Float64(maps.inertia[ilat,ilon]),
             surface_temperature_K=170.0,subsurface_temperature_K=180.0)
end

function handle_initialization!(input::IO, run_directory::AbstractString; output::IO=input)
    n,bits=read!(input,Vector{Int32}(undef,2))
    n>=2 && bits==64 || error("Expected double-precision cold-start request")
    h=n+4
    z=read!(input,Vector{Float64}(undef,h))
    no_plus=read!(input,Vector{Float64}(undef,h))
    tab=read_initial_atmosphere(joinpath(run_directory,"UA","DataIn"))
    r=initial_mars_column(tab,z,no_plus)
    reply=vcat(vec(r.neutral),vec(r.ions),r.ntotal,r.meanmass,r.meanion,r.unit,r.thermal,r.rho,r.te,r.ti)
    write(output,reply)
    flush(output)
end
