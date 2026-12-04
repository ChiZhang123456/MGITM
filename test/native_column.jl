@testset "surface map half-cell ties, north pole and longitude seam" begin
    data = MGITM.MARS_INITIAL_DATA
    albedo, inertia = (reshape(parse.(Float32,split(read(joinpath(data,name),String))),24,36)
                       for name in ("ALBEDO_ASCII","THERMAL_ASCII"))
    # Fortran rounds the 120°E, 75°S site to (2,12) after converting back from radians.
    # The native polar convention chooses the last valid latitude row.
    for (lat,lon,j,i) in ((-75.0,120.0,2,12),(90.0,65.0,24,7),
                           (0.0,360.0,13,1),(0.0,-0.001,13,36))
        surface = cold_start_column(;latitude_deg=lat,longitude_deg=lon).surface
        @test surface.albedo == Float64(albedo[j,i])
        @test surface.thermal_inertia == Float64(inertia[j,i])
    end
end

@testset "native 120-second Mars dayside column" begin
    tables = native_tables()
    column = run_native_column(;tables)
    repeat_column = run_native_column(;tables)
    @test column.frames == repeat_column.frames
    @test column.steps == repeat_column.steps
    @test column.times == repeat_column.times

    @test length(column.steps) == 28
    @test all(>(0),column.steps)
    @test sum(column.steps) ≈ 120.0 atol=1e-6
    @test column.times == DateTime(2017,11,21) .+ Millisecond.([0,30549,60625,90677,120000])
    @test all(frame -> size(frame)==(120,52) && all(isfinite,frame),column.frames)
    @test column.uam_sha256 == "7986fa433fc553f29ffc8702d374085c8945760be7ef1322e38a5c9728c2735e"

    final = last(column.frames)
    field(name) = view(final,:,only(findall(==(name),column.fields)))
    @test field("alt") == 1250.0:2500.0:298750.0
    # Archived original Fortran values at 151.25 km and 120 s, in output SI units.
    j = only(findall(==(151250.0),field("alt")))
    @test field("rho")[j] ≈ 9.30297121045e-10 rtol=1e-5     # kg m⁻³
    @test field("Tn")[j] ≈ 169.274474626 atol=0.01            # K
    @test field("u_up")[j] ≈ 9.232461084 atol=1e-3           # m s⁻¹
    @test field("O2+")[j] ≈ 1.18396973368e11 rtol=1e-5       # m⁻³
    @test field("CO2_to_CO2+")[j] ≈ 2.28321471979e-7 rtol=1e-6 # s⁻¹
    @test field("sza")[j] ≈ 0.44009255047 atol=1e-9          # rad

    q = hot_oxygen_production.(field("e-"),field("O2+"),field("Te"))
    @test field("alt")[argmax(q)] == 138750.0
    @test maximum(q) ≈ 6.50763065175e9 rtol=1e-5            # m⁻³ s⁻¹
end
