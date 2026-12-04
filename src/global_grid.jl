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

"""Initialize independent cell-centered atmospheric states on the full Mars sphere."""
function global_columns(uam; nlon=nothing,nlat=nothing,nalt=120)
    grid=_cold_start_section(readlines(uam),"#GRID",6)
    bx,by=parse.(Int,grid[1:2])
    parse.(Float64,grid[3:6])==[-90,90,0,360] || error("expected a full M-GITM sphere")
    nx=isnothing(nlon) ? 8bx : nlon
    ny=isnothing(nlat) ? 4by : nlat
    nx>=4 && iseven(nx) && ny>=2 || throw(ArgumentError("the spherical grid requires an even longitude count and at least two latitudes"))
    nx%bx==0 && ny%by==0 || throw(ArgumentError("grid dimensions must be divisible by their block counts"))
    # SphereAB offsets two ghost cells then accumulates its coordinate on each
    # longitude block. This preserves the reference rounding at block seams.
    block_width=2π/bx
    cells_per_block=nx÷bx
    spacing=block_width/cells_per_block
    lon=zeros(nx)
    for block in 0:bx-1
        angle=block*block_width+0.5*spacing-2spacing
        for cell in -1:cells_per_block
            cell>=1 && (lon[block*cells_per_block+cell]=angle*180/π)
            angle+=spacing
        end
    end
    lat=[((j-0.5)/ny*π-π/2)*180/π for j in 1:ny]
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
function global_vertical_advance!(columns,dt,prepared)
    0<dt<=prepared.dt || throw(ArgumentError("global step exceeds the vertical CFL limit"))
    Threads.@threads for k in eachindex(columns)
        _native_vertical_advance!(columns[k],dt,prepared.signal[k])
    end
    return columns
end
