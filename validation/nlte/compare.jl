include(joinpath(@__DIR__, "..", "..", "src", "nlte.jl"))

function compare(io)
    calls = 0
    differences, scale = zeros(2), zeros(2)
    active = Int[]
    while !eof(io)
        read(io, Int32) == 13 || error("unexpected NLTE record")
        actual = read_nlte(io)
        for (i, profile) in enumerate(actual)
            oracle = read!(io, similar(profile))
            all(isfinite, profile) && all(isfinite, oracle) || Base.error("nonfinite NLTE profile")
            differences[i] = max(differences[i], maximum(abs, profile-oracle))
            scale[i] = max(scale[i], maximum(abs, oracle))
            i == 2 && append!(active, findall(!iszero, oracle))
        end
        calls += 1
    end
    calls > 0 || Base.error("no NLTE calculations in fixture")
    println("field\tcolumn_calls\tpeak_abs_fortran\tmax_abs_error\terror_over_peak")
    for (i, name) in enumerate(("626_upper_K_day", "CO2_cooling_K_s"))
        ratio = differences[i]/scale[i]
        println(join((name, calls, scale[i], differences[i], ratio), '\t'))
        ratio < 1e-10 || Base.error("NLTE mismatch for $name")
    end
    println(stderr, "Nonzero CO2 cooling is present from physical altitude indices ", extrema(active))
end

if isempty(ARGS)
    archive = joinpath(@__DIR__, "nlte_reference.tar.gz")
    open(compare, `tar -xOf $archive nlte.bin`, "r")
else
    open(compare, ARGS[1])
end
