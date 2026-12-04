include(joinpath(@__DIR__,"..","..","src","rates.jl"))
exe, dest = ARGS
redirect = raw"""exec "$1" 3<&0 4>&1 > stdout.log 2>&1"""
command = Cmd(`bash -c $redirect bash $exe`;dir=dest)
io = open(command,"r+")
try
    while !eof(io)
        read(io,Int32)==14 || error("Unexpected rate audit opcode")
        handle_rates!(io)
    end
finally
    close(io)
end
success(io) || error("Rate audit backend failed; see $(joinpath(dest,"stdout.log"))")
