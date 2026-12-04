"""A resolved global run, including the grid, UTC interval and chosen solar spectrum."""
struct GlobalRunConfig{Settings,Solar}
    grid::NTuple{3,Int}
    block_counts::NTuple{2,Int}
    block_cells::NTuple{2,Int}
    settings::Settings
    solar::Solar
    input_sha256::String
end

function _cfg_keys(table, section, allowed)
    table isa AbstractDict || throw(ArgumentError("$section must be a TOML table"))
    for key in keys(table)
        key in allowed || throw(ArgumentError("unknown key '$key' in $section"))
    end
end

function _cfg_positive(table, key)
    value = get(table, key, nothing)
    value isa Real && !(value isa Bool) && isfinite(value) && value > 0 ||
        throw(ArgumentError("$key must be a positive finite number"))
    return Float64(value)
end

function _cfg_axis(grid, key, extent)
    spacing = _cfg_positive(grid, key)
    count = extent / spacing
    1 <= count < typemax(Int) || throw(ArgumentError("invalid grid spacing for $key"))
    n = round(Int, count)
    isapprox(n * spacing, extent; atol=32eps(Float64)*extent, rtol=0) ||
        throw(ArgumentError("$key must divide $extent into a whole number of cells"))
    return n
end

function _cfg_blocks(grid, key, total, fallback)
    n = get(grid, key, fallback)
    n isa Integer && !(n isa Bool) && 1 <= n <= total && total % n == 0 ||
        throw(ArgumentError("$key must be a positive integer divisor of $total"))
    return Int(n)
end

"""Read an MGITM.cfg TOML file and resolve its inputs without allocating the model grid."""
function read_global_config(path::AbstractString)
    return open(read_global_config, path)
end

function read_global_config(io::IO)
    bytes = read(io)
    digest = bytes2hex(sha256(bytes))
    data = TOML.parse(String(bytes))
    _cfg_keys(data, "configuration", ("grid","time","solar"))
    grid = get(data, "grid", nothing)
    clock = get(data, "time", nothing)
    solar = get(data, "solar", Dict())
    _cfg_keys(grid, "grid", ("delta_lon","delta_lat","dalt","blocks_lon","blocks_lat"))
    _cfg_keys(clock, "time", ("start_utc","ls_deg","apsis","search_from_utc","duration_s",
                              "duration_sols","output_interval_s"))
    _cfg_keys(solar, "solar", ("activity",))

    nlon = _cfg_axis(grid, "delta_lon", 360)
    nlat = _cfg_axis(grid, "delta_lat", 180)
    nalt = _cfg_axis(grid, "dalt", 300)
    # Match the reference 2×2 and 2×3 decompositions, including odd latitude grids.
    by_default = if iseven(nlat) && nlat >= 4
        2
    elseif nlat % 3 == 0 && nlat >= 6
        3
    else
        1
    end
    bx = _cfg_blocks(grid, "blocks_lon", nlon, 2)
    by = _cfg_blocks(grid, "blocks_lat", nlat, by_default)
    cells = (nlon ÷ bx, nlat ÷ by)
    validate_global_grid((bx,by), cells, nalt)

    start = config_epoch(clock)
    haskey(clock,"duration_s") != haskey(clock,"duration_sols") ||
        throw(ArgumentError("set exactly one of duration_s and duration_sols"))
    seconds = haskey(clock,"duration_s") ? _cfg_positive(clock,"duration_s") :
              88775 * _cfg_positive(clock,"duration_sols")
    millis = seconds * 1000
    0.5 <= millis < typemax(Int64) || throw(ArgumentError("duration exceeds model clock precision or range"))
    stop = start + Millisecond(round(Int, millis, RoundNearestTiesUp))
    stop > start || throw(ArgumentError("stop time must be after start time"))
    baseline = column_settings(MARS_GLOBAL_UAM)
    output_interval = haskey(clock,"output_interval_s") ? _cfg_positive(clock,"output_interval_s") :
                      baseline.output_interval
    settings = merge(baseline, (;start, stop, output_interval))
    source = config_solar(get(solar,"activity","historical"), start)
    return GlobalRunConfig((nlon,nlat,nalt), (bx,by), cells, settings, source, digest)
end

function Base.show(io::IO, ::MIME"text/plain", plan::GlobalRunConfig)
    cfg, sun = plan.settings, plan.solar
    utc = utc_parts(cfg.start)
    season = column_season(utc)
    geo = column_sun(utc, season, 0., 0.)
    frame_gib = Float64(prod(big.(plan.grid)) * length(GLOBAL_FIELDS) * sizeof(Float64)) / 2.0^30
    println(io, "Grid (lon × lat × altitude): ", join(plan.grid, " × "),
            "    Blocks: ", join(plan.block_counts, " × "), "    Cells/block (lon × lat): ", join(plan.block_cells, " × "))
    println(io, "UTC: ", cfg.start, "Z to ", cfg.stop, "Z    Duration: ", Dates.value(cfg.stop-cfg.start)/1000, " s")
    println(io, "Start Ls: ", round(season.ls; digits=5), "°    Sun–Mars distance: ", round(geo.distance; digits=6), " AU")
    println(io, "Output interval: ", cfg.output_interval, " s    One 44-field snapshot: ", round(frame_gib; sigdigits=4), " GiB")
    println(io, "Solar forcing: ", sun.activity, "    ", isnothing(sun.percentile) ? "Initial" : "Fixed",
            " FISM record: ", sun.reference_utc, "Z")
    if !isnothing(sun.percentile)
        println(io, "Archive percentile: ", sun.percentile, "%    Sum of 59 channels at 1 AU: ",
                round(sun.band_sum_1au_w_m2; sigdigits=6), " W/m²")
    elseif cfg.stop > sun.archive_end
        println(io, "Daily FISM coverage ends at ", sun.archive_end, "Z. Later updates use the last spectrum.")
    end
    print(io, "Config SHA-256: ", plan.input_sha256)
end

"""Integrate a resolved .cfg run. The configuration supplies the solar forcing and grid."""
function run_global(plan::GlobalRunConfig; tables=nothing, on_step=nothing)
    base = isnothing(tables) ? native_tables() : tables
    radiation = merge(base.radiation, (;fism=plan.solar.forcing))
    result = _run_global(MARS_GLOBAL_UAM, plan.settings, plan.block_counts, plan.block_cells;
                         tables=merge(base, (;radiation)), on_step, nalt=plan.grid[3],
                         input_sha256=plan.input_sha256)
    return (;result.frames, result.times, result.steps, result.fields, result.units,
             config_sha256=plan.input_sha256, config=plan)
end
