include(joinpath(@__DIR__,"..","..","src","lower_radiation.jl"))

function compare_lower(io, control=nothing)
    r = read_lower_radiation(io)
    labels = ("ghost pressure mbar", "surface K/s", "subsurface K/s", "surface IR W/m²", "surface visible W/m²",
              "bottom K", "radiation layers", "surface mbar", "125 km mbar",
              "total K/s", "near-IR LTE K/s", "near-IR corrected K/s", "far-IR K/s",
              "pressure mbar", "temperature K", "dust optical depth",
              "net visible", "net IR", "upward visible", "downward visible", "upward IR", "downward IR")
    results = (([v] for v in r.surface)...,eachcol(r.rate)...,r.pl,r.tl,r.dust[1:end-1],r.fvn,r.fin,r.fvu,r.fvd,r.fiu,r.fid)
    passing = true
    for (label,julia) in zip(labels,results)
        ref = read!(io,zeros(length(julia)))
        δ = abs.(ref .- julia)
        scale = maximum(abs,ref)
        if !isnothing(control)
            # Pointwise residuals can shift between neighbors when net fluxes are
            # differenced. Compare the maximum error for each field with the same
            # field's measured Fortran optimizer spread, plus a relative noise floor.
            original_o0 = read!(control,zeros(length(julia)))
            spread = maximum(abs.(original_o0-ref))
            budget = 2*spread + 5e-10*scale
            println("$label: max |Julia - O3| $(maximum(δ)), max |O0 - O3| $spread")
        else
            budget = 3e-8*scale
            println("$label: maximum absolute error $(maximum(δ))")
        end
        passing &= all(isfinite,julia) && maximum(δ) <= budget
    end
    eof(io) && (isnothing(control) || eof(control)) && passing || error("lower radiation reference check failed")
end

if abspath(PROGRAM_FILE) == @__FILE__
    if isempty(ARGS)
        archive = joinpath(@__DIR__,"reference.tar.gz")
        open(`tar -xOzf $archive lower-001.bin`) do io
            open(ctrl -> compare_lower(io,ctrl), `tar -xOzf $archive original-O0-outputs.bin`)
        end
    else
        open(compare_lower,ARGS[1])
    end
end
