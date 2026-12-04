# julia --startup-file=no compare.jl [chemistry_trace.tsv|chemistry_trace.tar.gz] [metrics.tsv]
include(joinpath(@__DIR__, "..", "..", "src", "chemistry.jl"))

function compare_chemistry_trace(path; rtol=2e-12)
    labels = vcat(["neutral_source_" * string(k) for k in CHEM_NEUTRALS],
                  ["neutral_loss_" * string(k) for k in CHEM_NEUTRALS],
                  ["ion_source_" * string(k) for k in CHEM_IONS],
                  ["ion_loss_" * string(k) for k in CHEM_IONS],
                  ["reaction_diag_" * string(k) for k in 1:56],
                  ["no_uv_cm3_s"], ["final_" * string(k) for k in CHEM_NEUTRALS],
                  ["final_" * string(k) for k in CHEM_IONS], ["chemical_heating_ev_m3_s"])
    max_relative = zeros(length(labels))
    max_absolute = zeros(length(labels))
    max_at_altitude = zeros(length(labels))
    max_at_call = zeros(Int, length(labels))
    nonzero = zeros(Int, length(labels))
    heights_by_call = Dict{Int,Set{Int}}()
    rows = 0
    input = endswith(path, ".tar.gz") ? `tar -xOzf $path chemistry_trace.tsv` : path
    open(input) do stream
        for line in eachline(stream)
            values = parse.(Float64, split(line))
            length(values) == 163 || error("Unexpected chemistry trace width in row $(rows+1)")
            all(isfinite, values) || error("Nonfinite reference in row $(rows+1)")
            stage, level = Int(values[1]), Int(values[3])
            levels = get!(Set{Int}, heights_by_call, stage)
            level in levels && error("Duplicate height level $level in call $stage")
            push!(levels, level)
            dt, tn, ti, te, impact = values[5:9]
            neutrals, ions = values[10:21], values[22:29]
            s = chemistry_step!(neutrals, ions, tn, ti, te, values[30:35], values[36:45], dt;
                                impact_co2_frequency=impact)
            rates = copy(s.rates)
            rates[7] = rates[14] # Upstream diagnostic, independent of the density update.
            got = vcat(s.neutral_source, s.neutral_loss, s.ion_source, s.ion_loss,
                       rates, s.no_uv_cm3_s, neutrals, ions, s.chemical_heating_ev_m3_s)
            truth = @view values[46:end]
            for k in eachindex(got)
                isfinite(got[k]) || error("Nonfinite Julia output $(labels[k])")
                δ = abs(got[k] - truth[k])
                nonzero[k] += !iszero(truth[k])
                relative = iszero(truth[k]) ? (iszero(δ) ? 0.0 : Inf) : δ / abs(truth[k])
                if relative > max_relative[k]
                    max_relative[k] = relative
                    max_at_altitude[k] = values[4]
                    max_at_call[k] = stage
                end
                max_absolute[k] = max(max_absolute[k], δ)
            end
            rows += 1
        end
    end
    for (_, levels) in heights_by_call
        levels == Set(1:120) || error("Expected all 120 levels")
    end
    keys(heights_by_call) == Set(1:3) || error("Expected three Fortran steps")
    failures = findall(>(rtol), max_relative)
    isempty(failures) || error("Mismatch: " * join(["$(labels[k])=$(max_relative[k])" for k in failures], ", "))
    return (; labels, max_relative, max_absolute, max_at_altitude, max_at_call, nonzero, rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    path = isempty(ARGS) ? joinpath(@__DIR__, "chemistry_trace.tar.gz") : ARGS[1]
    result = compare_chemistry_trace(path)
    println("$(result.rows) cells, $(length(result.labels)) diagnostics per cell, worst relative error ", maximum(result.max_relative))
    if length(ARGS) >= 2
        open(ARGS[2], "w") do stream
            println(stream, "diagnostic\trows\tnonzero_reference\tmax_abs_error\tmax_rel_error\tcall_at_max_rel\taltitude_m_at_max_rel")
            for k in eachindex(result.labels)
                println(stream, join((result.labels[k], result.rows, result.nonzero[k], result.max_absolute[k],
                                      result.max_relative[k], result.max_at_call[k], result.max_at_altitude[k]), '\t'))
            end
        end
    end
end
