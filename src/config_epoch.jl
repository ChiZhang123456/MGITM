"""Read a UTC epoch for the model's integer-second clock."""
function cfg_datetime(value, key)
    if value isa DateTime || value isa Date
        t = DateTime(value)
    elseif value isa AbstractString
        # ISO local date-times in the config are UTC. A trailing Z is explicit UTC.
        raw = replace(chopsuffix(strip(value), "Z"), ' ' => 'T')
        t = tryparse(DateTime, raw)
        isnothing(t) && throw(ArgumentError("$key must be an ISO UTC date or date-time, e.g. 2017-11-21T00:00:00Z"))
    else
        throw(ArgumentError("$key must be a UTC date or date-time"))
    end
    iszero(millisecond(t)) || throw(ArgumentError("$key must have whole-second precision"))
    return t
end

# Find the next negative-to-nonnegative crossing. The signed Ls offset also
# jumps downward at the opposite season. The upward-direction test skips it.
function _next_orbit_crossing(value, start::DateTime)
    if value(start - Second(1)) < 0 <= value(start)
        return start
    end
    lo = start
    flo = value(lo)
    # A Mars year lasts about 687 Earth days. Each 10-day interval is much
    # shorter than the separation of the ascending and descending crossings.
    for _ in 1:71
        hi = lo + Day(10)
        fhi = value(hi)
        if flo < 0 <= fhi
            while hi - lo > Second(1)
                half_seconds = Dates.value(hi - lo) ÷ 2000
                mid = lo + Second(half_seconds)
                if value(mid) >= 0
                    hi = mid
                else
                    lo = mid
                end
            end
            return hi
        end
        lo, flo = hi, fhi
    end
    throw(ArgumentError("could not locate the requested orbital event within 710 Earth days after $start"))
end

function _config_orbit_distance(t)
    utc = utc_parts(t)
    return column_sun(utc, column_season(utc), 0.0, 0.0).distance
end

"""Resolve exactly one start UTC, Ls, or orbital apsis in a configuration time table.

A seasonal selector uses the first matching whole-second epoch on or after
`search_from_utc`. Apsis selection uses the distance in the model's Kepler orbit.
"""
function config_epoch(settings)
    selectors = ("start_utc", "ls_deg", "apsis")
    count(k -> haskey(settings, k), selectors) == 1 ||
        throw(ArgumentError("select exactly one of start_utc, ls_deg, or apsis"))
    if haskey(settings, "start_utc")
        haskey(settings, "search_from_utc") &&
            throw(ArgumentError("search_from_utc applies only to ls_deg or apsis"))
        return cfg_datetime(settings["start_utc"], "start_utc")
    end
    haskey(settings, "search_from_utc") ||
        throw(ArgumentError("ls_deg and apsis require search_from_utc to select the Mars orbit"))
    start = cfg_datetime(settings["search_from_utc"], "search_from_utc")
    if haskey(settings, "ls_deg")
        target = settings["ls_deg"]
        target isa Real && !(target isa Bool) && 0 <= target <= 360 ||
            throw(ArgumentError("ls_deg must be a number from 0 to 360 degrees"))
        return _next_orbit_crossing(start) do t
            mod(column_season(utc_parts(t)).ls - target + 180, 360) - 180
        end
    end
    apsis = settings["apsis"]
    apsis in ("perihelion", "aphelion") ||
        throw(ArgumentError("apsis must be perihelion or aphelion"))
    # Radius is symmetric about each apsis in the model's Kepler orbit. Its
    # centered difference changes sign there. A one-hour baseline resolves
    # the sign at one-second precision despite rounding of the distance in AU.
    return _next_orbit_crossing(start) do t
        delta = _config_orbit_distance(t + Hour(1)) - _config_orbit_distance(t - Hour(1))
        apsis == "perihelion" ? delta : -delta
    end
end
