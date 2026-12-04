using Dates, MGITM

const M=MGITM

function check_source(io,tables)
    n=120
    readarr(dims...)=read!(io,zeros(Float64,dims...))
    dt,t,lon,lat=readarr(4)
    columns=reshape([M.native_dynamics(M.cold_start_column(;longitude_deg=rad2deg(lon),latitude_deg=rad2deg(lat)))],1,1)
    s=only(columns)
    for a in (s.thermal,s.rho,s.ntotal,s.pressure,s.gamma,view(s.cp,2:n+3),
              s.neutral,s.ions,s.te,s.ti,s.velocity,s.species_w)
        copyto!(a,readarr(size(a)...))
    end
    stamp=DateTime(2017,11,21)
    ctx=M.global_sources_context(columns)
    cfg=(;euv_interval=60.,dust=(0.5,0.003))
    diagnostic_state=deepcopy(s)
    M._native_eddy!(diagnostic_state)
    M.native_output_rates!(diagnostic_state)
    terms=M.native_transport_sources(diagnostic_state,dt)
    M.global_sources!(columns,ctx,tables,cfg,stamp,t,dt,M.column_season(M.utc_parts(stamp)))
    k=s.physical
    rows=(("ion s^-1",ctx.ion[:,:,1,1],1e-18,2e-12),("diss s^-1",ctx.diss[:,:,1,1],1e-18,2e-12),
          ("EUV heat",vec(ctx.euv_heat),1e-16,2e-12),("LTE K/s",vec(ctx.lower),2e-9,2e-9),
          ("NO integral ph/cm^3",vec(ctx.no_emission),1e-15,2e-12),("conduction increment",terms.conduction,1e-9,2e-10),
          ("viscous velocity increment m/s",terms.viscosity,1e-11,2e-10),("thermal m^2/s^2",s.thermal[k],3e-3,1e-7),
          ("neutrals m^-3",s.neutral[k,:],0.,3e-12),("ions m^-3",s.ions[k,:],0.,3e-12),
          ("neutral velocity m/s",s.velocity[k,:],1e-6,1e-7),("species w m/s",s.species_w[k,:],1e-6,1e-7),
          ("Te K",s.te[k],1e-5,1e-8),("Ti K",s.ti[k],1e-5,1e-8))
    println("longitude ",rad2deg(lon)," latitude ",rad2deg(lat)," dt ",dt)
    ok=true
    for (name,val,atol,rtol) in rows
        orig=readarr(size(val)...)
        d=abs.(val.-orig)
        denom=max.(abs.(orig),floatmin(Float64))
        pass=all(d .<= atol .+ rtol.*abs.(orig))
        println(name," pass=",pass," maximum abs=",maximum(d)," maximum rel=",maximum(d./denom))
        ok &= pass
    end
    eof(io) && ok || error("3D source trace mismatch")
end

tables=M.native_tables()
archive=joinpath(@__DIR__,"first_source.tar.gz")
for rank in 0:3
    member="source_$rank.bin"
    open(io->check_source(io,tables),`tar -xOzf $archive $member`)
end
