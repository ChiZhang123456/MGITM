include(joinpath(@__DIR__, "..", "..", "src", "vertical.jl"))
using Printf

"""Replay each native RK4 step from its own Fortran input and emit errors by field."""
function compare_steps(dir)
    files = sort(filter(f -> occursin(r"^before_\d{6}\.bin$",f), readdir(dir)))
    isempty(files) && error("No every-step snapshots found in $dir")
    fields = fieldnames(VerticalState)
    println(join(["step"; "dt_s"; string.(collect(fields)); "max_reference_abs_species_w_m_s"], '\t'))
    for (i, file) in enumerate(files)
        step = parse(Int, file[8:13])
        step == i || error("Missing snapshot for step $i")
        (; state, metrics, dt) = read_vertical_snapshot(joinpath(dir,file))
        after = read_vertical_snapshot(joinpath(dir,replace(file, "before_" => "after_"))).state
        vertical_step!(state, metrics, dt)
        maxima = Float64[]
        for field in fields
            actual, reference = getfield(state,field), getfield(after,field)
            differences = abs.(actual-reference)
            maximum(differences ./ max.(1, abs.(reference))) <= 1e-8 ||
                error("Mismatch at step $step in $field")
            push!(maxima,maximum(differences))
        end
        @printf("%d\t%.12g", step, dt)
        for value in (maxima..., maximum(abs, after.species_w))
            @printf("\t%.8g", value)
        end
        println()
    end
end

compare_steps(only(ARGS))
