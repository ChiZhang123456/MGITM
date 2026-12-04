using MGITM
const root=dirname(@__DIR__)
uam=get(ARGS,1,joinpath(root,"data","cases","column.in"))
out=get(ARGS,2,joinpath(root,"runs","windows","column.tsv"))
result=run_native_column(uam)
write_native_column(out,result)
println("Wrote ",length(result.frames)," frames from ",length(result.steps)," time steps to ",out)
println("UTC: ",join(result.times,", "))
