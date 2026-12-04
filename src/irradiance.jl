"""Daily FISM irradiances from the unmodified MGITM #START table (W m^-2 per bin)."""
struct DailyIrradiance
    times::Vector{DateTime}
    watts_m2::Vector{Vector{Float64}}
end

function read_daily_irradiance(path)
    times = DateTime[]
    rows = Vector{Float64}[]
    open(path) do io
        found = false
        for line in eachline(io)
            if !found
                found = strip(line) == "#START"
                continue
            end
            isempty(strip(line)) && continue
            cols = split(line)
            length(cols) == 65 || error("Expected six time fields and 59 irradiances in $path")
            stamp = DateTime(parse.(Int, cols[1:6])...)
            isempty(times) || stamp > last(times) || error("FISM timestamps out of order")
            row = parse.(Float64, cols[7:end])
            all(isfinite, row) || error("Nonfinite FISM input at $stamp")
            push!(times, stamp)
            push!(rows, row)
        end
    end
    isempty(rows) && error("No FISM records in $path")
    DailyIrradiance(times, rows)
end

"""Select the latest daily measurement at or before UTC and convert to photons m^-2 s^-1."""
function daily_photon_flux(table, utc, wavelength_angstrom, distance_au, flux_at_planet)
    index = searchsortedlast(table.times, utc)
    index > 0 || throw(DomainError(utc, "requested time precedes the FISM file"))
    flux = @. table.watts_m2[index] * wavelength_angstrom * 1e-10 / (6.626e-34 * 2.998e8)
    if !flux_at_planet
        flux ./= distance_au^2
    end
    return flux
end

function handle_irradiance!(io, cache, rundir)
    n, at_planet = read!(io, zeros(Int32,2))
    0 < n <= 4096 || error("invalid FISM path length")
    utc = DateTime(Int.(read!(io, zeros(Int32,7)))...)
    distance = read(io, Float64)
    path = joinpath(rundir, String(read(io,n)))
    wavelengths = read!(io, zeros(59))
    table = get!(cache, path) do
        read_daily_irradiance(path)
    end
    write(io, daily_photon_flux(table, utc, wavelengths, distance, at_planet != 0))
    flush(io)
end
