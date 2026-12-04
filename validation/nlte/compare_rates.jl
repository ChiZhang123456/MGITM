include(joinpath(@__DIR__, "..", "..", "src", "nlte_rates.jl"))

function compare_rates(io)
    counts = Dict(20 => 0, 21 => 0)
    metrics = Dict{String,Vector{Float64}}()
    function check(name, actual)
        expected = read!(io,similar(actual))
        all(isfinite,expected) && all(isfinite,actual) || error("nonfinite $name")
        m = get!(metrics,name,zeros(2))
        m[1] = max(m[1],maximum(abs,actual-expected))
        m[2] = max(m[2],maximum(abs,expected))
    end
    while !eof(io)
        op = Int(read(io,Int32))
        counts[op] += 1
        if op == 20
            source, emission, boundary, einstein, coupling = read_nlte_coefficients(io)
            for (name,x) in zip(("band_source","emission","ground_radiation","einstein"),
                                (source,emission,boundary,einstein))
                for i in axes(x,2)
                    check("$(name)_$(i)", x[:,i])
                end
            end
            for b in axes(coupling,2), c in axes(coupling,3)
                b != c && check("coupling_$(b)_$(c)",coupling[:,b,c])
            end
        elseif op == 21
            heat, vibrational = read_nlte_heating(io)
            for (name, x) in (("heating",heat),("vibrational_T",vibrational)), b in axes(x,2)
                check("$(name)_$(b)",x[:,b])
            end
        else
            error("invalid isotope rate record $op")
        end
    end
    @assert counts[20] == counts[21] > 0
    println("field\tpeak_abs_fortran\tmax_abs_error\terror_over_peak")
    for (name,(error_abs,scale)) in sort(collect(metrics);by=first)
        ratio = scale > 0 ? error_abs/scale : error_abs
        println(join((name,scale,error_abs,ratio),'\t'))
        ratio < 1e-10 || error("isotope rate mismatch $name")
    end
    println(stderr,counts)
end

if isempty(ARGS)
    archive = joinpath(@__DIR__, "rate_reference.tar.gz")
    open(compare_rates, `tar -xOf $archive nlte_rates.bin`, "r")
else
    open(compare_rates, ARGS[1])
end
