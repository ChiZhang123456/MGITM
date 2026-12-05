"""Map spherical stencil indices to a physical column and its horizontal neutral-wind sign.

Longitude is periodic. Across either pole the reflected latitude lies half a
turn away in longitude, and both horizontal basis vectors reverse. The radial
velocity, species vertical velocities and scalar fields retain their signs.
"""
@inline function global_halo_index(i,j,nlon,nlat)
    band=fld(j-1,nlat)
    if isodd(band)
        return (mod1(i+nlon÷2,nlon), nlat+1-mod1(j,nlat), -1)
    end
    return (mod1(i,nlon),mod1(j,nlat),1)
end

# SphereAB builds each block from its first ghost center by repeated addition.
# Keeping that arithmetic matters when a physical center lies on a surface map edge.
function global_block_axis(block, count, width)
    spacing=width/count
    position=block*width+0.5*spacing-2spacing
    centers=Vector{Float64}(undef,count+4)
    for i in eachindex(centers)
        centers[i]=position
        position+=spacing
    end
    centers
end

"""Check the physical grid and block constraints shared by UAM and configuration-file runs."""
function validate_global_grid(block_counts,block_cells,nalt)
    block_counts isa Tuple{Integer,Integer} && all(>(0),block_counts) ||
        throw(ArgumentError("expected positive longitude and latitude block counts"))
    bx,by=block_counts
    (bx==1 || iseven(bx)) ||
        throw(ArgumentError("SphereAB requires one or an even number of longitude blocks"))
    block_cells isa Tuple{Integer,Integer} && all(>=(2),block_cells) ||
        throw(ArgumentError("expected (longitude,latitude) cell counts of at least two per block"))
    nlon=Base.checked_mul(bx,block_cells[1])
    nlat=Base.checked_mul(by,block_cells[2])
    nlon>=4 && iseven(nlon) ||
        throw(ArgumentError("polar exchange requires an even global longitude count of at least four"))
    # The upstream Mars radiation routine evaluates P125 = P(50).
    nalt isa Integer && nalt>=50 ||
        throw(ArgumentError("Mars lower-atmosphere radiation requires at least 50 physical altitude cells"))
    return (nlon,nlat)
end

"""Initialize independent cell-centered atmospheric states on the full Mars sphere."""
function global_columns(uam; nlon=nothing,nlat=nothing,nalt=120,block_counts=nothing)
    grid=_cold_start_section(readlines(uam),"#GRID",6)
    bx,by=isnothing(block_counts) ? parse.(Int,grid[1:2]) : block_counts
    parse.(Float64,grid[3:6])==[-90,90,0,360] || error("expected a full M-GITM sphere")
    nx=isnothing(nlon) ? 8bx : nlon
    ny=isnothing(nlat) ? 4by : nlat
    nx>=4 && iseven(nx) && ny>=2 || throw(ArgumentError("the spherical grid requires an even longitude count and at least two latitudes"))
    nx%bx==0 && ny%by==0 || throw(ArgumentError("grid dimensions must be divisible by their block counts"))
    lon=[x*180/π for b in 0:bx-1 for x in global_block_axis(b,nx÷bx,2π/bx)[3:end-2]]
    lat=[(y*π-π/2)*180/π for b in 0:by-1 for y in global_block_axis(b,ny÷by,1.0/by)[3:end-2]]
    base=cold_start_column(MARS_INITIAL_DATA,uam;nalt,longitude_deg=lon[1],latitude_deg=lat[1])
    maps=mars_surface_maps(MARS_INITIAL_DATA)
    return [native_dynamics(merge(base,(; longitude_deg=x,latitude_deg=y,surface=mars_surface_at(maps,x,y))))
            for x in lon,y in lat]
end

"""Refresh pressure and determine the global vertical CFL bound before the horizontal CFL check."""
function global_vertical_prepare!(columns,remaining_seconds; cfl=0.7)
    local_cfl=map(s->_native_vertical_prepare!(s,remaining_seconds,cfl),columns)
    return (; signal=map(x->x.signal,local_cfl),dt=minimum(x->x.dt,local_cfl))
end

"""Advance each altitude column for the common vertical/horizontal CFL timestep."""
function global_vertical_advance!(columns,dt,prepared,workspaces)
    0<dt<=prepared.dt || throw(ArgumentError("global step exceeds the vertical CFL limit"))
    # A chunk owns its scratch for the whole loop, even if the task migrates.
    Threads.@threads for slot in eachindex(workspaces)
        work = workspaces[slot]
        for k in slot:length(workspaces):length(columns)
            _native_vertical_advance!(columns[k],dt,prepared.signal[k],work)
        end
    end
    return columns
end
