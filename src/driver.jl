function handle_sources!(io)
    nz, ns, width = (Int(read(io, Int32)) for _ in 1:3)
    0 < nz <= 10000 && ns == 8 || error("invalid Mars column dimensions")
    T = width == 8 ? Float64 : width == 4 ? Float32 : error("unsupported Fortran real size")
    scalar() = T(read(io, Float64))
    array(dims...) = T.(read!(io, Array{Float64}(undef, dims...)))
    dt, bottom_ghost = scalar(), scalar()
    altitude, temp, scale, mass = array(nz), array(nz), array(nz), array(ns)
    vel, w, nmajor = array(nz, 3), array(nz, ns), array(nz, ns)
    thermal = array(nz, 8)
    ion_drag, gw_drag, viscosity = array(nz,3), array(nz,3), array(nz,3)
    vi_drag, friction = array(nz,ns), array(nz,ns)
    rho, density = apply_column_sources!(temp, vel, w, nmajor, mass, scale, dt,
                                         thermal, ion_drag, gw_drag, viscosity,
                                         vi_drag, friction, bottom_ghost)
    te, ti = plasma_temperatures(altitude, temp .* scale)
    for values in (temp, vel, w, rho, density, te, ti)
        write(io, values)
    end
    flush(io)
end

"""
    run_column(executable, run_directory)

Run one coupled 1-D trajectory on Linux, using the UAM.in and DataIn in the
prepared run directory. Julia updates the prognostic variables passed by
the live backend. Returns the number of calls to each Julia operator.
"""
function run_column(executable, run_directory)
    Sys.islinux() || throw(ArgumentError("run the coupled executable in Linux or WSL2"))
    logname = joinpath(abspath(run_directory), "model.stdout")
    isfile(logname) && throw(ArgumentError("run directory already contains model.stdout"))
    exe = abspath(executable)
    # Keep Fortran stdout in the log and reserve two pipe descriptors for physics.
    redirect = raw"""exec "$1" 3<&0 4>&1 > "$2" 2>&1"""
    cmd = Cmd(`bash -c $redirect bash $exe $logname`; dir=abspath(run_directory))
    counts = zeros(Int,22)
    fism_cache = Dict{String,DailyIrradiance}()
    phase = 0
    finished = false
    io = open(cmd, "r+")
    try
        while !eof(io)
            op = Int(read(io, Int32))
            if op == 1
                handle_sources!(io)
            elseif op == 2
                handle_vertical!(io)
            elseif op == 3
                handle_chemistry!(io)
            elseif op == 4
                handle_conduction!(io)
            elseif op == 5
                handle_euv!(io)
            elseif op == 6
                handle_irradiance!(io, fism_cache, run_directory)
            elseif op in 7:9
                handle_mars_forcing!(io,op)
            elseif op == 10
                times = read!(io, zeros(5))
                action, elapsed, current = next_column_action(phase, times...)
                write(io, Float64[action, elapsed, current])
                flush(io)
                phase = action == 3 ? 0 : action
                finished = action == 0
            elseif op == 11
                handle_timestep!(io)
            elseif op == 12
                handle_lower_radiation!(io)
            elseif op == 13
                handle_nlte!(io)
            elseif op == 14
                handle_rates!(io)
            elseif op == 15
                handle_mixture!(io)
            elseif op == 16
                handle_nlte_populations!(io)
            elseif op == 17
                handle_initialization!(io, run_directory)
            elseif op == 18 || op == 19
                handle_geometry!(io,op)
            elseif op == 20 || op == 21
                handle_nlte_rates!(io,op)
            elseif op == 22
                handle_nlte_optics!(io)
            else
                error("unknown backend opcode $op, see $logname")
            end
            counts[op] += 1
        end
    finally
        close(io)
    end
    success(io) || error("backend exited with status $(io.exitcode), see $logname")
    finished || error("backend stopped before the integrator reached its end time, see $logname")
    counts[1] > 0 || error("no source steps completed, see $logname")
    return (; sources=counts[1], vertical=counts[2], chemistry=counts[3],
            conduction=counts[4], euv=counts[5], eddy=counts[7], gravity_wave=counts[8],
            oxygen_cooling=counts[9], timesteps=counts[11], fism=counts[6],
            rates=counts[14], mixture=counts[15], lower_radiation=counts[12], nlte=counts[13],
            nlte_populations=counts[16], cold_start=counts[17], season=counts[18], solar_geometry=counts[19],
            nlte_coefficients=counts[20], nlte_band_heating=counts[21], nlte_optics=counts[22])
end
