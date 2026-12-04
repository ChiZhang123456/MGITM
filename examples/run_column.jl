using MGITM

if length(ARGS) <= 1
    include("run_native_column.jl")
elseif length(ARGS) == 2
    # Retain the two-argument interface used by the coupled reference builder.
    println(run_column(ARGS[1], ARGS[2]))
else
    error("usage: examples/run_column.jl [UAM_INPUT] or BACKEND_EXE FRESH_RUN_DIRECTORY")
end
