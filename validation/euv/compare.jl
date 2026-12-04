include(joinpath(@__DIR__, "..", "..", "src", "euv.jl"))

"""Compare each wavelength, pathway and altitude with the independent Fortran trace."""
function compare_euv(io)
    c, e = read_euv_column(io)
    labels = vcat(["Chapman species $i" for i in 1:8], "column mass", ["ionization $i" for i in 1:10],
                  ["dissociation $i" for i in 1:6], ["secondary $i" for i in 1:59],
                  ["neutral heating", "electron heating", "total heating"])
    relative = zeros(length(labels))
    absolute = zeros(length(labels))
    nonzero = zeros(Int, length(labels))
    for k in axes(c.slant,1)
        julia = euv_reply_row(c, e, k)
        ref = read!(io, Vector{Float64}(undef,length(labels)))
        for j in eachindex(ref)
            all(isfinite, (julia[j],ref[j])) || error("nonfinite $(labels[j]) at level $k")
            diff = abs(ref[j] - julia[j])
            nonzero[j] += !iszero(ref[j])
            err = ref[j] == 0 ? (diff == 0 ? 0.0 : Inf) : diff / abs(ref[j])
            relative[j] = max(relative[j], err)
            absolute[j] = max(absolute[j], diff)
        end
    end
    eof(io) || error("unconsumed trace bytes")
    return (; labels, relative, absolute, nonzero, levels=size(c.slant,1))
end

if abspath(PROGRAM_FILE) == @__FILE__
    archives = joinpath.(@__DIR__, ("euv_trace.tar.gz", "euv_twilight_trace.tar.gz"))
    files = isempty(ARGS) ? [`tar -xOzf $archive $name` for archive in archives for name in ("euv-001.bin","euv-002.bin")] : ARGS
    for (i, file) in enumerate(files)
        r = open(compare_euv, file)
        i_max = argmax(r.relative)
        printed = "$(r.levels) levels, $(length(r.labels)) fields per level, maximum relative error $(r.relative[i_max]) ($(r.labels[i_max]))"
        println("EUV update $i: $printed")
        maximum(r.relative) < 2e-12 || error("EUV comparison failed")
    end
end
