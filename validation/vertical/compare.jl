include(joinpath(@__DIR__, "..", "..", "src", "vertical.jl"))
using Printf

function compare_vertical(before_path, after_path)
    (; state, metrics, dt) = read_vertical_snapshot(before_path)
    target = read_vertical_snapshot(after_path).state
    before = deepcopy(state)
    vertical_step!(state, metrics, dt)
    tolerance = eltype(state.logrho) == Float64 ? 1e-8 : 5e-5
    # Report physical-cell errors separately for each species/component, with mixed tolerances
    # so nearly motionless levels cannot turn roundoff into a spurious large relative error.
    @printf("dt=%.10g s, %d physical levels, %s\n", dt, length(metrics.width), eltype(state.logrho))
    println("field\tcomponent\tmax_abs\tmax_scaled\tmax_abs_reference_change")
    passed = true
    for name in fieldnames(typeof(state))
        prediction = getfield(state, name)
        expected = getfield(target, name)
        prior = getfield(before, name)
        for j in 1:size(expected,2)
            physical = 3:size(expected,1)-2
            x, y = prediction[physical,j], expected[physical,j]
            delta = abs.(x .- y)
            relative = maximum(delta ./ max.(1,abs.(y)))
            change = maximum(abs.(y .- prior[physical,j]))
            passed &= all(isfinite, delta) && relative <= tolerance
            @printf("%s\t%d\t%.8g\t%.8g\t%.8g\n", name, j, maximum(delta), relative, change)
        end
        # RK4 also populates both ghost layers, validated at the same tolerance.
        passed &= all(abs.(prediction .- expected) .<= tolerance .* max.(1,abs.(expected)))
    end
    passed || error("Vertical step differs from reference")
end

paths = isempty(ARGS) ? joinpath.(@__DIR__, ("vertical_before.bin","vertical_after.bin")) : ARGS
length(paths) == 2 || error("Expected before and after snapshot paths")
compare_vertical(paths...)
