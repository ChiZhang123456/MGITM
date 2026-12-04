include(joinpath(@__DIR__,"..","..","src","conduction.jl"))
open(only(ARGS)) do io
    output = IOBuffer()
    handle_conduction!(io, output)
    seekstart(output)
    n = bytesavailable(output) ÷ 8
    prediction = read!(output, Vector{Float64}(undef,n))
    reference = read!(io, similar(prediction))
    eof(io) || error("Trailing fixture data")
    @assert maximum(abs,reference) > 0.1
    println("levels=", n, ", max_abs_increment=", maximum(abs,reference),
            ", max_abs_error=", maximum(abs,prediction-reference))
    @assert isapprox(prediction, reference, atol=1e-12, rtol=1e-12)
end
