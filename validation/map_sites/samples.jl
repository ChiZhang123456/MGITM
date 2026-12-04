using MGITM

"""Write all 52 independent native fields at all five frames at six selected sites."""
function main()
    root = dirname(dirname(@__DIR__))
    output = get(ARGS, 1, joinpath(root,"runs","map_original"))
    mkpath(output)
    # Keep index order and zero-based indices consistent with original.py.
    sample = [(4,2), (4,10), (7,2), (0,10), (3,6), (1,14)]
    tables = native_tables()
    Threads.@threads :dynamic for (j,i) in sample
        lat,lon = -78.75 + j*22.5, 11.25 + i*22.5
        col = run_native_column(;tables,longitude_deg=lon,latitude_deg=lat)
        write_native_column(joinpath(output,"sample_$(j)_$(i).tsv"),col)
    end
end
main()
