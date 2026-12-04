include(joinpath(@__DIR__,"..","..","src","thermal.jl"))
include(joinpath(@__DIR__,"..","..","src","initialization.jl"))
exe, dest=ARGS
redirect=raw"""exec "$1" 3<&0 4>&1 > stdout.log 2>&1"""
cmd=Cmd(`bash -c $redirect bash $exe`;dir=dest)
let io=open(cmd,"r+"), count=0
    try
        while !eof(io)
            read(io,Int32)==17 || error("Unexpected cold-start check opcode")
            handle_initialization!(io,dest)
            count+=1
        end
    finally
        close(io)
    end
    success(io) && count==25 || error("Cold-start backend failed; see $dest/stdout.log")
end
