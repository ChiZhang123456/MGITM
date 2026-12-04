@testset "season and apsis configuration epochs" begin
    resolve(; kwargs...) = MGITM.config_epoch(Dict(string(k) => v for (k,v) in kwargs))
    angle(t) = MGITM.column_season(MGITM.utc_parts(t)).ls
    offset(t, target) = mod(angle(t) - target + 180, 360) - 180
    start = DateTime(2017,11,21)

    @test resolve(start_utc="2017-11-21T00:00:00Z") == start
    @test resolve(start_utc="2017-11-21 00:00:00") == start
    @test resolve(start_utc=Date(2020,2,29)) == DateTime(2020,2,29)
    @test resolve(ls_deg=angle(start), search_from_utc=start) == start
    for target in (0.0, 90.0, 180.0, 251.0, 359.9, 360.0)
        epoch = resolve(ls_deg=target, search_from_utc=start)
        @test start <= epoch < start + Day(690)
        @test offset(epoch - Second(1),target) < 0 <= offset(epoch,target)
        @test offset(epoch,target) < 1e-5
        @test resolve(ls_deg=target, search_from_utc=epoch) == epoch
    end
    @test resolve(ls_deg=360, search_from_utc=start) == resolve(ls_deg=0, search_from_utc=start)
    @test resolve(ls_deg=0, search_from_utc=DateTime(2019,12,31)) > DateTime(2020,2,29)

    for apsis in ("perihelion", "aphelion")
        epoch = resolve(; apsis, search_from_utc=start)
        radius(t) = MGITM._config_orbit_distance(t)
        a, e = MGITM.MARS_ORBIT[1:2]
        sign = apsis == "perihelion" ? 1 : -1
        @test radius(epoch) ≈ a*(1 - sign*e) atol=5e-14
        @test sign*radius(epoch) < min(sign*radius(epoch-Day(1)),sign*radius(epoch+Day(1)))
        @test resolve(; apsis, search_from_utc=epoch) == epoch
        next = resolve(; apsis, search_from_utc=epoch + Second(1))
        @test Day(685) < next - epoch < Day(689)
    end

    @test_throws ArgumentError resolve(ls_deg=90)
    @test_throws ArgumentError resolve(apsis="winter", search_from_utc=start)
    @test_throws ArgumentError resolve(ls_deg=NaN, search_from_utc=start)
    @test_throws ArgumentError resolve(ls_deg=true, search_from_utc=start)
    @test_throws ArgumentError resolve(start_utc=start, ls_deg=0)
    @test_throws ArgumentError resolve(start_utc=start, search_from_utc=start)
    @test_throws ArgumentError resolve(start_utc="2017-11-21T12:00:00.001Z")
    @test_throws ArgumentError resolve(start_utc="2017-11-21T12:00:00-05:00")
end
