using Printf
include(joinpath(@__DIR__, "..", "..", "src", "nlte.jl"))
include(joinpath(@__DIR__, "..", "..", "src", "nlte_populations.jl"))
include(joinpath(@__DIR__, "..", "..", "src", "nlte_rates.jl"))
include(joinpath(@__DIR__, "..", "..", "src", "nlte_optics.jl"))
include(joinpath(@__DIR__, "..", "..", "src", "native_nlte.jl"))

function compare_native_nlte(io)
    tables = native_nlte_tables()
    call = 0
    println("call\tlevels\tpeak_reference_K_s\tmax_abs_error_K_s\trms_error_K_s\taltitude_at_max_error_km")
    while !eof(io)
        call += 1
        n, ns = Int(read(io,Int32)), Int(read(io,Int32))
        (n,ns)==(120,12) || error("unexpected reference dimensions")
        profile(d...) = read!(io,Array{Float64}(undef,d...))
        z, p, t = (profile(n) for _ in 1:3)
        neutral = profile(n,ns)
        rho, cp, total, target = (profile(n) for _ in 1:4)
        cooling = native_nlte_cooling(tables,z,p,t,neutral,rho,cp;total_density_m3=total)
        d = abs.(cooling-target)
        peak, j = findmax(d)
        @printf("%d\t%d\t%.10e\t%.10e\t%.10e\t%.2f\n",
                call,n,maximum(abs,target),peak,sqrt(sum(abs2,d)/n),z[j]/1000)
        peak < 3e-13 || error("complete non-LTE closure disagrees in call $call")
    end
    call==28 || error("expected 28 complete original Fortran calls, got $call")
end

if isempty(ARGS)
    archive = joinpath(@__DIR__,"fortran_column_inputs.tar.gz")
    open(`tar -xOf $archive nlte_column.bin`,"r") do io
        compare_native_nlte(IOBuffer(read(io)))
    end
else
    open(compare_native_nlte,only(ARGS))
end
