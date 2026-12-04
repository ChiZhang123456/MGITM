using MGITM

"""Column-integrated O₂⁺ dissociative-recombination production in O atoms m⁻² s⁻¹."""
function hot_o_column(frame)
    z=frame[:,3]
    edges=vcat(1.5z[1]-0.5z[2],(z[2:end].+z[1:end-1])./2,1.5z[end]-0.5z[end-1])
    width=max.(0.,min.(edges[2:end],250000.).-max.(edges[1:end-1],100000.))
    sum(width)≈150000 || error("column does not cover 100–250 km")
    q=hot_oxygen_production.(frame[:,36],frame[:,30],frame[:,37])
    sum(width.*q)
end

function main()
    root=dirname(@__DIR__)
    uam=get(ARGS,1,joinpath(root,"data","cases","column.in"))
    out=get(ARGS,2,joinpath(root,"validation","native_results","map.tsv"))
    lons=11.25:22.5:348.75
    lats=-78.75:22.5:78.75
    sites=vec(collect(Iterators.product(lons,lats)))
    tables=native_tables()
    values=Vector{String}(undef,length(sites))
    final_fields=length(ARGS)>=3 ? Array{Float64}(undef,120,52,length(sites)) : nothing
    Threads.@threads :dynamic for i in eachindex(sites)
        lon,lat=sites[i]
        c=run_native_column(uam;tables,longitude_deg=lon,latitude_deg=lat)
        f=last(c.frames)
        if !isnothing(final_fields)
            final_fields[:,:,i]=f
        end
        values[i]=join((string(last(c.times))*"Z",lon,lat,rad2deg(f[1,end]),hot_o_column(f),
                        length(c.steps)),'\t')
    end
    mkpath(dirname(abspath(out)))
    open(out,"w") do io
        println(io,"utc\tlon_deg_e\tlat_deg_n\tsza_deg\thot_o_100_250_m2_s\tsteps")
        foreach(row->println(io,row),values)
    end
    println(length(sites)," independent columns written to ",out)
    if !isnothing(final_fields)
        mkpath(dirname(abspath(ARGS[3])))
        open(ARGS[3],"w") do io
            write(io,htol.(reinterpret(UInt64,final_fields)))
        end
    end
end

main()
