using MGITM

uam=get(ARGS,1,MGITM.MARS_GLOBAL_UAM)
path=get(ARGS,2,joinpath(dirname(@__DIR__),"runs","global","julia.bin"))
solution=run_global(uam)
write_global(path,solution)
println(length(solution.steps)," shared timesteps; UTC ",join(solution.times,", "))
println(size(first(solution.frames))," (lon, lat, altitude, field) written to ",path)
