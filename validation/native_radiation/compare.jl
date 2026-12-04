using Dates, MGITM
const M = MGITM
const STAMP = DateTime(2017,11,21)
const TABLES = M.load_native_radiation()
const DISTANCE = M.column_sun(M.utc_parts(STAMP),M.column_season(M.utc_parts(STAMP)),0.,0.).distance

function check(label,got,ref; rtol=3e-12,atol=0.)
    size(got)==size(ref) || error("shape mismatch for $label")
    delta=abs.(got.-ref)
    rel=maximum(delta./max.(abs.(ref),floatmin(Float64)))
    println(label," max abs ",maximum(delta)," max rel ",rel)
    all(delta .<= atol .+ rtol.*abs.(ref)) || error("mismatch in $label")
end

function euv(io)
    nz,ns,nw,ni,nd,wflag,sflag=read!(io,zeros(Int32,7))
    arr(dims...)=read!(io,zeros(Float64,dims...))
    sza,kb,wvalue=arr(3)
    radius,dz,tn,gravity=ntuple(_->arr(nz),4)
    mass,density=arr(ns),arr(nz,ns)
    z,rho,cp,unit,eff,el_eff=ntuple(_->arr(nz),6)
    flux,energy,absorption,ion,diss=arr(nw),arr(nw),arr(nw,ns),arr(nw,ni),arr(nw,nd)
    sp=TABLES.euv
    ph=M.daily_photon_flux(TABLES.fism,STAMP,sp.wavelength,DISTANCE,true)
    for (label,ours,theirs) in (("FISM photons",ph,flux),("photon joules",sp.energy,energy),
            ("absorption m²",sp.absorption,absorption),("ionization m²",sp.ion,ion),
            ("dissociation m²",sp.diss,diss),("neutral heating efficiency",fill(0.2,nz),eff),
            ("electron heating efficiency",zeros(nz),el_eff))
        check(label,ours,theirs)
    end
    r=M.native_euv(TABLES,STAMP,DISTANCE,sza,z,radius,dz,tn,gravity,mass,density,rho,cp,unit;
        use_w=wflag!=0,solar_heating=sflag!=0,w_value=wvalue)
    fields=size(r.slant,2)+1+ni+nd+nw+3
    got=hcat((M.euv_reply_row(r,r,k) for k in axes(r.slant,1))...)
    check("all Chapman, EUV and heating outputs",got,arr(fields,nz))
    eof(io) || error("unconsumed EUV trace")
end

function lower(io)
    nz,layers=read!(io,zeros(Int32,2))
    arr(dims...)=read!(io,zeros(Float64,dims...))
    s=arr(21)
    t,p,z,gravity=ntuple(_->arr(nz),4)
    base=TABLES.lower
    v,i=base.vis,base.ir
    for (name,array) in ((:xlte_p,base.xlte_p),(:xlte_factor,base.xlte_factor),(:tref,base.tref),
            (:pref,base.pref),(:visible_extinction,v.extinction),(:visible_scattering,v.scattering),
            (:visible_asymmetry,v.asymmetry),(:visible_rayleigh,v.rayleigh),(:solar_W_m2,v.solar./DISTANCE^2),
            (:visible_zero_weight,v.zero_weight),(:ir_extinction,i.extinction),(:ir_scattering,i.scattering),
            (:ir_asymmetry,i.asymmetry),(:ir_bandwidth,i.bandwidth),(:ir_zero_weight,i.zero_weight),
            (:gauss,base.gauss),(:planck,i.planck),(:visible_opacity,v.table),(:ir_opacity,i.table))
        check(name,array,arr(size(array)...))
    end
    surface=(;surface_temperature_K=s[7],subsurface_temperature_K=s[8],albedo=s[11],thermal_inertia=s[12])
    r=M.native_lower_radiation(TABLES,DISTANCE,s[10],z,t,p.*100.,gravity,s[6],surface;dust_depth=s[1],conrath=s[2])
    size(r.rate,1)==layers || error("wrong number of radiating layers")
    # Bounds cover the independent -O0/-O3 reference code optimization difference.
    surface_reference=arr(9)
    for (j,tol) in enumerate((1e-14,2e-11,1e-14,2e-7,1e-8,1e-12,0.,1e-14,1e-14))
        check("surface diagnostic $j",[r.surface[j]],[surface_reference[j]];atol=tol)
    end
    rate_reference=arr(layers,4)
    for (j,tol) in enumerate((2e-11,4e-10,1e-11,2e-11))
        check("layer rate $j K/s",r.rate[:,j],rate_reference[:,j];atol=tol)
    end
    for (name,array,tol) in ((:pressure,r.pl,1e-14),(:temperature,r.tl,1e-12),(:dust,r.dust[1:end-1],1e-14),
            (:visible_net,r.fvn,1e-8),(:IR_net,r.fin,2e-7),(:visible_up,r.fvu,1e-8),(:visible_down,r.fvd,1e-8),
            (:IR_up,r.fiu,2e-7),(:IR_down,r.fid,2e-7))
        check(name,array,arr(length(array));atol=tol)
    end
    eof(io) || error("unconsumed lower radiation trace")
end

for file in ("euv_trace.tar.gz","euv_twilight_trace.tar.gz"), member in ("euv-001.bin","euv-002.bin")
    archive=joinpath(@__DIR__,"..","euv",file)
    open(euv,`tar -xOzf $archive $member`)
end
archive=joinpath(@__DIR__,"..","lower_radiation","reference.tar.gz")
open(lower,`tar -xOzf $archive lower-001.bin`)

function check_chemistry_column(io)
    rows=permutedims(hcat((parse.(Float64,split(line)) for line in eachline(io))...))
    for call in 1:3
        a=rows[rows[:,1].==call,:]
        n=size(a,1)
        n==120 && a[:,3]==1:n && all(iszero,a[:,9]) || error("unexpected chemistry trace")
        # Exercise the adapter's offset from physical cells to two ghost cells.
        halo(x)=vcat(fill(NaN,2,size(x,2)),x,fill(NaN,2,size(x,2)))
        v(x)=vcat(NaN,NaN,x,NaN,NaN)
        state=(;physical=3:n+2,neutral=halo(a[:,10:21]),ions=halo(a[:,22:29]),
            thermal=v(a[:,6]),unit=ones(n+4),ti=v(a[:,7]),te=v(a[:,8]),cp=ones(n+4),rho=ones(n+4))
        h=M.native_chemistry!(state,(diss=a[:,30:35],ion=a[:,36:45]),only(unique(a[:,5])))
        check("chemistry $call neutral density m⁻³",state.neutral[state.physical,:],a[:,143:154])
        check("chemistry $call charged density m⁻³",state.ions[state.physical,:],a[:,155:162])
        check("chemistry $call internal heat increment",h,a[:,163])
        for field in (state.neutral,state.ions)
            all(isnan,field[[1,2,n+3,n+4],:]) || error("chemistry changed a ghost cell")
        end
    end
end
archive=joinpath(@__DIR__,"..","chemistry","chemistry_trace.tar.gz")
open(check_chemistry_column,`tar -xOzf $archive chemistry_trace.tsv`)
