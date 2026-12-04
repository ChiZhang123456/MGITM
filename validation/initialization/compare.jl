include(joinpath(@__DIR__,"..","..","src","thermal.jl"))
include(joinpath(@__DIR__,"..","..","src","initialization.jl"))
using Printf

function check_initial(path)
    c = cold_start_column()
    h = length(c.altitude_m)
    ref = Matrix{Float64}(undef,h,60)
    open(path) do io
        for j in 1:h
            read(io,Int32)==480 || error("Unexpected 1DALL record size")
            ref[j,:]=read!(io,zeros(60))
            read(io,Int32)==480 || error("Broken Fortran record")
        end
        eof(io) || error("Unexpected altitude count")
    end
    r=ref[3:end-2,:]; p=c.profile
    println("field\tmax_abs\tmax_relative")
    for (name,actual,expected) in (
        ("altitude_m",p.altitude_m,r[:,3]),("rho_kg_m3",p.rho_kg_m3,r[:,4]),
        ("neutral_m3",p.neutral_m3,r[:,5:16]),("Tn_K",p.tn_K,r[:,17]),
        ("velocity_m_s",p.neutral_velocity_m_s,r[:,18:20]),("species_w_m_s",p.species_w_m_s,r[:,21:28]),
        ("ions_m3",p.ions_m3,r[:,29:36]),("Te_K",p.te_K,r[:,37]),("Ti_K",p.ti_K,r[:,38]),
        ("ion_velocity_m_s",p.ion_velocity_m_s,r[:,39:41]))
        delta=abs.(actual-expected)
        rel=maximum(delta ./ max.(floatmin(Float64),abs.(expected)))
        @printf("%s\t%.9g\t%.9g\n",name,maximum(delta),rel)
        rel <= 1e-12 || error("Initial mismatch in $name")
    end
end
check_initial(only(ARGS))
