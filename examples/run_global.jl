using MGITM

root = dirname(@__DIR__)
if !isempty(ARGS) && first(ARGS) == "--check"
    length(ARGS) <= 2 || error("Usage: run_global.jl --check [MGITM.cfg]")
    plan = read_global_config(get(ARGS, 2, joinpath(root, "MGITM.cfg")))
    show(stdout, MIME"text/plain"(), plan)
    println()
    exit()
end

length(ARGS) <= 2 || error("Usage: run_global.jl [MGITM.cfg or UAM.in] [output.bin]")
input = get(ARGS, 1, MGITM.MARS_GLOBAL_UAM)
if lowercase(splitext(input)[2]) == ".cfg"
    plan = read_global_config(input)
    show(stdout, MIME"text/plain"(), plan)
    println()
    path = get(ARGS, 2, joinpath(root, "runs", splitext(basename(input))[1], "global.bin"))
    solution = run_global(plan)
else
    path = get(ARGS, 2, joinpath(root, "runs", "global", "julia.bin"))
    solution = run_global(input)
end
write_global(path,solution)
println(length(solution.steps)," shared timesteps; UTC ",join(solution.times,", "))
println(size(first(solution.frames))," (lon, lat, altitude, field) written to ",path)
