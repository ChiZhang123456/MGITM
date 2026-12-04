# Replay complete source-term inputs and compare every returned field against Fortran.
include(joinpath(@__DIR__, "..", "..", "src", "mars_forcing.jl"))

function compare(io)
    labels = Dict(7 => ["eddy_diffusivity"], 8 => ["east_drag", "north_drag", "irreversible_heating",
                  "differential_heating", "net_heating", "beta_total", "beta_nonlinear", "beta_external"],
                  9 => ["oxygen_cooling"])
    counts = Dict(i => 0 for i in keys(labels))
    metrics = Dict(s => zeros(2) for names in values(labels) for s in names)
    while !eof(io)
        op = Int(read(io, Int32))
        actual = read_mars_forcing(io, op)
        expected = read!(io, similar(actual))
        counts[op] += 1
        for (i, label) in enumerate(labels[op])
            reference, result = expected[:,i], actual[:,i]
            all(isfinite, reference) && all(isfinite, result) || error("nonfinite $label")
            peak = maximum(abs, reference)
            difference = maximum(abs, result - reference)
            m = metrics[label]
            m[1], m[2] = max(m[1], difference), max(m[2], peak)
        end
    end
    println("field\tcolumn_calls\tpeak_abs_fortran\tmax_abs_error\terror_over_peak")
    for op in 7:9, label in labels[op]
        difference, peak = metrics[label]
        counts[op] > 0 && peak > 0 || error("empty validation for $label")
        println(join((label, counts[op], peak, difference, difference/peak), '\t'))
        difference <= 1.e-8 * peak || error("reference mismatch for $label")
    end
end

if isempty(ARGS)
    archive = joinpath(@__DIR__, "forcing_reference.tar.gz")
    open(compare, `tar -xOf $archive mars_forcing.bin`, "r")
else
    open(compare, ARGS[1])
end
