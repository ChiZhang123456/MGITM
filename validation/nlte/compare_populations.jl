include(joinpath(@__DIR__, "..", "..", "src", "nlte_populations.jl"))

function compare_populations(io)
    counts = zeros(Int, 5)
    worst, peaks = zeros(7), zeros(7)
    while !eof(io)
        read(io, Int32) == 16 || error("invalid isotope population fixture")
        computed = read_nlte_populations(io)
        for (which, result) in enumerate(computed)
            expected = read!(io, similar(result))
            all(isfinite, result) && all(isfinite, expected) || error("nonfinite population")
            if which == 1
                nb = size(result,2)
                counts[nb] += 1
                for b in 1:nb
                    worst[b] = max(worst[b], maximum(abs, expected[:,b]-result[:,b]))
                    peaks[b] = max(peaks[b], maximum(abs, expected[:,b]))
                end
            else
                k = which+4
                worst[k] = max(worst[k], maximum(abs, expected-result))
                peaks[k] = max(peaks[k], maximum(abs, expected))
            end
        end
    end
    counts[4] > 0 && counts[5] > 0 || error("missing first or second population solve")
    println("field\tpeak_abs_fortran\tmax_abs_error\terror_over_peak")
    for (i,name) in enumerate(("626_F", "628_F", "636_F", "627_F", "626_hot", "hr110", "hr121_pre_Einstein"))
        ratio = iszero(peaks[i]) ? worst[i] : worst[i]/peaks[i]
        println(join((name, peaks[i], worst[i], ratio),'\t'))
        ratio < 1e-10 || error("population mismatch for $name")
    end
    println(stderr,"4-band calls ",counts[4],", 5-band calls ",counts[5])
end

if isempty(ARGS)
    archive = joinpath(@__DIR__, "populations_reference.tar.gz")
    open(compare_populations, `tar -xOf $archive nlte_populations.bin`, "r")
else
    open(compare_populations, ARGS[1])
end
