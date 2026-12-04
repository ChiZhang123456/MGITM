using MGITM, Printf
const M=MGITM

"""Replay the original first and final horizontal substeps over all four MPI blocks."""
function replay(dir)
    nx,ny,nz=8,4,120
    groups=(rho=1:1,normalized_temperature=2:2,velocity=3:5,neutral_density=6:13,species_w=14:21)
    println("step\tfield\tmax_abs\tmax_relative_nonzero\tmax_scaled\thalo_max_scaled")
    for step in (1,28)
        io=[open(joinpath(dir,@sprintf("horizontal_%02d_%d.bin",step,r))) for r in 0:3]
        try
            val(s,dims...)=read!(s,Array{Float64}(undef,dims...))
            dt=read.(io,Float64)
            lon=[val(s,nx+4) for s in io]
            lat=[val(s,ny+4) for s in io]
            diff,rel,scaled,halo=ntuple(_->zeros(21),4)
            columns=[(;physical=1:nz,latitude_deg=-90+(j-.5)*180/(2ny),longitude_deg=(i-.5)*360/(2nx),
                      radius=3388250. .+ (0.5:1:nz).*2500.,
                      velocity=zeros(nz,3),species_w=zeros(nz,8),neutral=zeros(nz,8),rho=ones(nz),
                      thermal=ones(nz),gamma=ones(nz),unit=ones(nz),tn=zeros(nz)) for i in 1:2nx,j in 1:2ny]
            speeds=M.global_horizontal_speeds(columns)
            want=zeros(2nx,2ny,nz,21)
            for k in 1:nz
                blocks=map(enumerate(io)) do (r,s)
                    q=val(s,nx+4,ny+4,21)
                    gamma=val(s,nx+4,ny+4)[3:end-2,3:end-2]
                    east,north=val(s,nx+2,ny+2),val(s,nx+2,ny+2)
                    radius=read(s,Float64)
                    dxf,dyf,dxc,dyc=ntuple(_->val(s,nx+4,ny+4),4)
                    m=M._horizontal_geometry(lon[r],lat[r],radius)
                    @assert m.dxf≈dxf[2:end,3:end-2]
                    @assert m.dyf≈dyf[3,2:end]
                    @assert m.dxc≈dxc[3:end-2,3:end-2]
                    @assert m.dyc≈dyc[3,3:end-2]
                    target=val(s,nx,ny,21)
                    xoff,yoff=(r-1)%2*nx,(r-1)÷2*ny
                    for j in 0:ny+1, i in 0:nx+1
                        x,y,sign=M.global_halo_index(xoff+i,yoff+j,2nx,2ny)
                        if 1<=i<=nx && 1<=j<=ny
                            st=columns[x,y]
                            st.rho[k],st.thermal[k],st.gamma[k]=q[i+2,j+2,1],q[i+2,j+2,2],gamma[i,j]
                            st.velocity[k,:]=q[i+2,j+2,3:5]
                            st.neutral[k,:]=q[i+2,j+2,6:13]
                            st.species_w[k,:]=q[i+2,j+2,14:21]
                            speeds.east[x,y,k],speeds.north[x,y,k]=east[i+1,j+1],north[i+1,j+1]
                            want[x,y,k,:]=target[i,j,:]
                        elseif 1<=i<=nx || 1<=j<=ny
                            speeds.exchanged_east[x,y,k],speeds.exchanged_north[x,y,k]=east[i+1,j+1],north[i+1,j+1]
                        end
                    end
                    result=M._horizontal_block!(similar(target),q,gamma,east,north,m,dt[r])
                    for f in axes(result,3)
                        a,b=view(target,:,:,f),view(result,:,:,f)
                        d=abs.(b.-a)
                        diff[f]=max(diff[f],maximum(d))
                        scaled[f]=max(scaled[f],maximum(d./max.(1.,abs.(a))))
                        ok=a.!=0
                        any(ok) && (rel[f]=max(rel[f],maximum(d[ok]./abs.(a[ok]))))
                    end
                    q
                end
                for (r,q) in enumerate(blocks), j in -1:ny+2, i in -1:nx+2
                    if !(1<=i<=nx || 1<=j<=ny)
                        continue # The directional stencil never reads corner halos.
                    end
                    x,y,sign=M.global_halo_index((r-1)%2*nx+i,(r-1)÷2*ny+j,2nx,2ny)
                    source=blocks[(x-1)÷nx+2*((y-1)÷ny)+1]
                    for f in 1:21
                        a=q[i+2,j+2,f]
                        b=source[mod1(x,nx)+2,mod1(y,ny)+2,f]*(f in (3,4) ? sign : 1)
                        halo[f]=max(halo[f],abs(a-b)/max(1.,abs(a)))
                    end
                end
            end
            all(eof,io) || error("Unexpected extra trace data")
            for (name,fs) in pairs(groups)
                @printf("%d\t%s\t%.12g\t%.12g\t%.12g\t%.12g\n",step,name,maximum(diff[fs]),
                        maximum(rel[fs]),maximum(scaled[fs]),maximum(halo[fs]))
            end
            maximum(scaled)<1e-10 || error("Horizontal substep differs from reference")
            maximum(halo)<1e-12 || error("Mapped horizontal halo differs from rank exchange")
            M.global_horizontal!(columns,only(unique(dt)),speeds)
            total=zeros(21)
            for j in axes(columns,2), i in axes(columns,1)
                s=columns[i,j]
                col=hcat(s.rho,s.thermal,s.velocity,s.neutral,s.species_w)
                for f in 1:21
                    a=view(want,i,j,:,f)
                    total[f]=max(total[f],maximum(abs.(a.-col[:,f])./max.(1.,abs.(a))))
                end
            end
            @assert maximum(total)<1e-10
            @info "assembled columns horizontal update" step max_scaled=maximum(total)
        finally
            foreach(close,io)
        end
    end
end
replay(only(ARGS))
