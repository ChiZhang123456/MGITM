include(joinpath(@__DIR__, "..", "..", "src", "nlte_optics.jl"))

function compare_optics(io)
    counts = zeros(Int,5)
    metrics = Dict{Tuple{Int,Int},Vector{Float64}}()
    while !eof(io)
        read(io,Int32)==22 || error("invalid optics record")
        # First mode word is also part of the transport request.
        mark(io)
        mode = Int(read(io,Int32))
        reset(io)
        outputs = read_nlte_optics(io)
        counts[mode] += 1
        for (i,result) in enumerate(outputs)
            target = read!(io,similar(result))
            all(isfinite,result) && all(isfinite,target) || error("nonfinite optical response")
            m = get!(metrics,(mode,i),zeros(2))
            m[1] = max(m[1],maximum(abs,result-target))
            m[2] = max(m[2],maximum(abs,target))
        end
    end
    all(>(0),counts) || error("missing band calculation")
    labels = (("cts_escape",),("curtis_matrix","fundamental_ground"),("hot_escape","hot_space_transmission"),
              ("hot_ground",),("minor_isotope_optical_tables",))
    println("field\tcolumn_calls\tpeak_abs_fortran\tmax_abs_error\terror_over_peak")
    for ((mode,i),(abserr,peak)) in sort(collect(metrics);by=first)
        ratio = abserr/peak
        println(join((labels[mode][i],counts[mode],peak,abserr,ratio),'\t'))
        ratio < 5e-8 || error("optical transfer mismatch for mode $mode result $i")
    end
end

if isempty(ARGS)
    archive=joinpath(@__DIR__,"optics_reference.tar.gz")
    open(`tar -xOf $archive nlte_optics.bin`,"r") do f
        compare_optics(IOBuffer(read(f)))
    end
else
    open(compare_optics,ARGS[1])
end
