# Spherical horizontal transport from the pinned M-GITM advance_horizontal.f90.
# Horizontal field order: rho, normalized T, u/v/w, eight major neutral number
# densities, eight corresponding vertical species velocities. Altitudes decouple.

function _horizontal_geometry(lon,lat,radius)
    nx,ny=length(lon)-4,length(lat)-4
    dxf=zeros(nx+3,ny)
    dyf=zeros(ny+3)
    dxc=zeros(nx,ny)
    dyc=zeros(ny)
    slat,clat=sin.(lat[3:end-2]),cos.(lat[3:end-2])
    tlat=clamp.(tan.(lat[3:end-2]),-100.,100.)
    for j in 1:ny
        cosine=max(abs(clat[j]),0.01)
        for i in 1:nx+2
            dxf[i,j]=(lon[i+1]-lon[i])*radius*cosine
        end
        # The outermost upper face uses the preceding face distance.
        dxf[nx+3,j]=dxf[nx+2,j]
        for i in 1:nx
            dxc[i,j]=0.5*(lon[i+3]-lon[i+1])*radius*cosine
        end
        dyc[j]=0.5*(lat[j+3]-lat[j+1])*radius
    end
    for j in 1:ny+2
        dyf[j]=(lat[j+1]-lat[j])*radius
    end
    dyf[ny+3]=dyf[ny+2]
    (;radius,slat,clat,tlat,dxf,dyf,dxc,dyc)
end

function _horizontal_blocks(columns)
    nlon,nlat=size(columns)
    iseven(nlon) && iseven(nlat) || error("The four-block global grid requires even dimensions")
    nx,ny=nlon÷2,nlat÷2
    nx>=2 && ny>=2 || error("Each logical block must contain at least two cells per direction")
    levels=first(columns).physical
    [begin
        # AB_SPH_get_xyztp builds these coordinates by repeated addition from
        # the first ghost center in each rank, including beyond the poles and seam.
        dlon=Float64(π)/nx
        dlat=0.5/ny
        x=(xoff÷nx)*π+0.5*dlon-2*dlon
        y=(yoff÷ny)*0.5+0.5*dlat-2*dlat
        lon=Vector{Float64}(undef,nx+4)
        lat=Vector{Float64}(undef,ny+4)
        for i in eachindex(lon)
            lon[i]=x
            x+=dlon
        end
        for j in eachindex(lat)
            lat[j]=y*π-π/2
            y+=dlat
        end
        mapping=[global_halo_index(xoff+i,yoff+j,nlon,nlat) for i in -1:nx+2, j in -1:ny+2]
        metric=[_horizontal_geometry(lon,lat,first(columns).radius[k]) for k in levels]
        (;xoff,yoff,mapping,metric,nx,ny)
    end for xoff in (0,nx), yoff in (0,ny)]
end

"""Compute beginning-of-step horizontal characteristic speeds and the global acoustic CFL bound.

Pass the preceding step's cache in `previous` to retain pre-exchange halo winds.
The four logical blocks use separate limiters at their boundaries as in the MPI model.
"""
function global_horizontal_speeds(columns; cfl=0.7,previous=nothing)
    levels=first(columns).physical
    dims=(size(columns)...,length(levels))
    east,north=zeros(dims),zeros(dims)
    blocks=isnothing(previous) ? _horizontal_blocks(columns) : previous.blocks
    exchanged_east=isnothing(previous) ? zeros(dims) : previous.exchanged_east
    exchanged_north=isnothing(previous) ? zeros(dims) : previous.exchanged_north
    dt=Inf
    for b in blocks, (a,k) in enumerate(levels), j in 1:b.ny, i in 1:b.nx
        x,y=b.xoff+i,b.yoff+j
        s=columns[x,y]
        acoustic=sqrt(s.gamma[k]*s.thermal[k])
        e=abs(s.velocity[k,1])
        n=abs(s.velocity[k,2])
        east[x,y,a],north[x,y,a]=e+acoustic,n+acoustic
        if isnothing(previous)
            exchanged_east[x,y,a],exchanged_north[x,y,a]=e,n
        end
        m=b.metric[a]
        dt=min(dt,cfl/(east[x,y,a]/m.dxc[i,j]+north[x,y,a]/m.dyc[j]))
    end
    (;east,north,exchanged_east,exchanged_north,blocks,dt)
end

# dface[1] is Fortran's face 0; the first physical face is dface[2].
function _horizontal_line!(grad,diff,values,speed,dface,dcell,slopes,left,right,flux)
    n=length(speed)-2
    @inbounds for q in axes(values,2)
        for j in 0:n+1
            t=j+2
            up = j==n+1 ? (values[t+1,q]-values[t,q])*(1/dface[j+2]) :
                ((1/dface[j+2])*2)*(0.625*(values[t+1,q]-values[t,q])-
                                     0.0416667*(values[t+2,q]-values[t-1,q]))
            down = j==0 ? (values[t,q]-values[t-1,q])*(1/dface[j+1]) :
                ((1/dface[j+1])*2)*(0.625*(values[t,q]-values[t-1,q])-
                                     0.0416667*(values[t+1,q]-values[t-2,q]))
            slopes[j+1]=_mc_limiter(up,down,2.)
        end
        for j in 1:n+1
            left[j]=values[j+1,q]+0.5*slopes[j]*dface[j+1]
            right[j]=values[j+2,q]-0.5*slopes[j+1]*dface[j+1]
            flux[j]=0.5*max(speed[j],speed[j+1])*(right[j]-left[j])
        end
        for j in 1:n
            grad[j,q]=0.5*(left[j+1]+right[j+1]-left[j]-right[j])*(1/dcell[j])
            diff[j,q]=(flux[j+1]-flux[j])*(1/dcell[j])
        end
    end
end

function _horizontal_block!(out,q,gamma,east,north,m,dt)
    nx,ny,nv=size(out)
    gx,gy,dx,dy=ntuple(_->similar(out),4)
    nmax=max(nx,ny)
    sl,l,r,f=ntuple(_->zeros(nmax+2),4)
    @views for j in 1:ny
        _horizontal_line!(gx[:,j,:],dx[:,j,:],q[:,j+2,:],east[:,j+1],
                          m.dxf[:,j],m.dxc[:,j],sl,l,r,f)
    end
    @views for i in 1:nx
        _horizontal_line!(gy[i,:,:],dy[i,:,:],q[i+2,:,:],north[i+1,:],
                          m.dyf,m.dyc,sl,l,r,f)
    end
    omega=2π/88775.0
    ir=1/m.radius
    @inbounds for j in 1:ny, i in 1:nx
        x,y=i+2,j+2
        rho,tmp,u,v,w=q[x,y,1],q[x,y,2],q[x,y,3],q[x,y,4],q[x,y,5]
        div=gy[i,j,4]+gx[i,j,3]-m.tlat[j]*v*ir
        tsin,tcos=m.slat[j]*2*omega,m.clat[j]*2*omega
        centrifugal=omega^2*m.clat[j]*m.slat[j]
        # Compressible mass/number advection of the eight major species.
        for t in (1,6,7,8,9,10,11,12,13)
            val=q[x,y,t]
            out[i,j,t]=val-dt*(val*div+gy[i,j,t]*v+gx[i,j,t]*u)+dt*(dx[i,j,t]+dy[i,j,t])
        end
        out[i,j,2]=tmp-dt*((gamma[i,j]-1)*tmp*div+gy[i,j,2]*v+gx[i,j,2]*u)+dt*(dx[i,j,2]+dy[i,j,2])
        out[i,j,3]=u-dt*(v*gy[i,j,3]+u*gx[i,j,3]+u*(w-m.tlat[j]*v)*ir+
                         gx[i,j,2]+gx[i,j,1]*tmp/rho)+dt*(dx[i,j,3]+dy[i,j,3])
        out[i,j,4]=v-dt*(v*gy[i,j,4]+u*gx[i,j,4]+(v*w+m.tlat[j]*u^2)*ir+
                         gy[i,j,2]+gy[i,j,1]*tmp/rho)+dt*(dx[i,j,4]+dy[i,j,4])
        out[i,j,3]+=dt*(tsin*v-tcos*w)
        out[i,j,4]-=dt*(centrifugal*m.radius+tsin*u)
        for t in (5,14,15,16,17,18,19,20,21)
            out[i,j,t]=q[x,y,t]-dt*(v*gy[i,j,t]+u*gx[i,j,t])+dt*(dx[i,j,t]+dy[i,j,t])
        end
    end
    out
end

function _horizontal_pack(columns,b,k,a,speeds)
    q=Array{Float64}(undef,b.nx+4,b.ny+4,21)
    gam=zeros(b.nx,b.ny)
    east=zeros(b.nx+2,b.ny+2)
    north=similar(east)
    @inbounds for j in axes(q,2), i in axes(q,1)
        x,y,sign=b.mapping[i,j]
        s=columns[x,y]
        q[i,j,1],q[i,j,2]=s.rho[k],s.thermal[k]
        q[i,j,3],q[i,j,4],q[i,j,5]=sign*s.velocity[k,1],sign*s.velocity[k,2],s.velocity[k,3]
        for sp in 1:8
            q[i,j,sp+5],q[i,j,sp+13]=s.neutral[k,sp],s.species_w[k,sp]
        end
        if 2<=i<=b.nx+3 && 2<=j<=b.ny+3
            if 3<=i<=b.nx+2 && 3<=j<=b.ny+2
                gam[i-2,j-2]=s.gamma[k]
                east[i-1,j-1],north[i-1,j-1]=speeds.east[x,y,a],speeds.north[x,y,a]
            else
                # calc_pressure zeros every gamma halo; the wind is from the
                # preceding exchange, since CFL precedes the current exchange.
                east[i-1,j-1],north[i-1,j-1]=speeds.exchanged_east[x,y,a],speeds.exchanged_north[x,y,a]
            end
        end
    end
    q,gam,east,north
end

"""Advance neutral mass, species, momentum, and internal temperature horizontally on the sphere."""
function global_horizontal!(columns,dt,speeds)
    levels=first(columns).physical
    Threads.@threads for a in eachindex(levels)
        k=levels[a]
        # All four rectangles must read the same start-of-substep physical state and halos.
        packed=map(b->_horizontal_pack(columns,b,k,a,speeds),speeds.blocks)
        for (b,(q,gamma,east,north)) in zip(speeds.blocks,packed)
            result=Array{Float64}(undef,b.nx,b.ny,21)
            _horizontal_block!(result,q,gamma,east,north,b.metric[a],dt)
            @inbounds for j in 1:b.ny, i in 1:b.nx
                x,y=b.xoff+i,b.yoff+j
                s=columns[x,y]
                speeds.exchanged_east[x,y,a]=abs(s.velocity[k,1])
                speeds.exchanged_north[x,y,a]=abs(s.velocity[k,2])
                s.rho[k],s.thermal[k]=result[i,j,1],result[i,j,2]
                s.tn[k]=s.thermal[k]*s.unit[k]
                for d in 1:3
                    s.velocity[k,d]=result[i,j,2+d]
                end
                for sp in 1:8
                    den=result[i,j,5+sp]
                    den>=0 || throw(DomainError(den,"Negative neutral density after horizontal advection"))
                    s.neutral[k,sp],s.species_w[k,sp]=den,result[i,j,13+sp]
                end
            end
        end
    end
    columns
end
