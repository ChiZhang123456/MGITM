using MGITM, Printf
const M=MGITM

function compare_step(path)
    s=M.native_dynamics()
    n=length(s.physical)
    h=n+4
    open(path) do io
        arr(dims...)=read!(io,Array{Float64}(undef,dims...))
        dt=M.native_vertical!(s,120.0)
        @assert dt≈read(io,Float64)
        rates=M.native_transport_sources(s,dt)
        lower,nlte,euv,chemical=ntuple(_->arr(n),4)
        ns,ions=arr(n,12),arr(n,8)
        conduction,viscosity,oxygen,gwdrag,gwheat=arr(n),arr(n,3),arr(n),arr(n,2),arr(n)
        lower_ghost=arr(2)
        s.neutral[s.physical,:]=ns
        s.ions[s.physical,:]=ions
        # Radiation sets the lower two ghost temperatures when its clock fires.
        s.thermal[1:2]=lower_ghost
        M.native_finish_sources!(s,dt,rates;lower_K_s=lower,nlte_cooling_K_s=nlte,
            euv_internal_s=euv,chemical_internal_increment=chemical)
        temp,unit,rho,total=ntuple(_->arr(h),4)
        ws,vel,ti,te=arr(h,8),arr(h,3),arr(h),arr(h)
        eof(io) || error("unexpected data after source step")
        println("field\tmax_abs\tmax_scaled")
        for (name,a,b) in (("conduction",rates.conduction,conduction),("viscosity",rates.viscosity,viscosity),
                ("oxygen_cooling",rates.oxygen_cooling,oxygen),("GW_drag",rates.gravity_wave[:,1:2],gwdrag),
                ("GW_heating",rates.gravity_wave[:,5],gwheat),("Tn_K",s.tn,temp.*unit),
                ("rho",s.rho,rho),("total_density",s.ntotal,total),("species_w_m_s",s.species_w,ws),
                ("velocity_m_s",s.velocity,vel),("Ti_K",s.ti,ti),("Te_K",s.te,te))
            d=abs.(a-b)
            scaled=maximum(d./max.(1.0,abs.(b)))
            @printf("%s\t%.9g\t%.9g\n",name,maximum(d),scaled)
            scaled<=1e-8 || error("First source step mismatch: $name")
        end
    end
end
compare_step(only(ARGS))
