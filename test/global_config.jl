@testset "global configuration and solver dispatch" begin
    sample = joinpath(pkgdir(MGITM), "MGITM.cfg")
    raw = read(sample, String)
    cfg = read_global_config(sample)
    @test cfg.grid == (30,15,120)
    @test cfg.block_counts == (2,3) && cfg.block_cells == (15,5)
    @test cfg.settings.stop == DateTime(2017,11,22,0,39,35)
    @test cfg.solar.reference_utc == DateTime(2017,11,20,19)
    @test cfg.input_sha256 == bytes2hex(open(MGITM.sha256, sample))
    change(pairs...) = read_global_config(IOBuffer(replace(raw, pairs...)))
    @test change("delta_lon = 12.0"=>"delta_lon = 1", "delta_lat = 12.0"=>"delta_lat = 1").grid == (360,180,120)
    @test_throws ArgumentError change("delta_lon = 12.0"=>"delta_lon = 7")
    @test_throws ArgumentError change("dalt = 2.5"=>"dalt = 10")
    @test_throws ArgumentError change("delta_lat = 12.0"=>"delta_lat = 12\nblocks_lat = 4")
    @test_throws ArgumentError change("duration_sols = 1.0"=>"duration_sols = 1\nduration_s = 24")
    @test_throws ArgumentError change("duration_sols = 1.0"=>"duration_days = 1")
    @test_throws ArgumentError run_global(sample; nalt=100)
    # Small seasonal experiment on 100 altitude cells exercises the full global entry point.
    changes = ("delta_lon = 12.0"=>"delta_lon = 90", "delta_lat = 12.0"=>"delta_lat = 90",
               "dalt = 2.5"=>"dalt = 3.0", "duration_sols = 1.0"=>"duration_s = 1.25",
               "start_utc = \"2017-11-21T00:00:00Z\""=>"ls_deg = 90\nsearch_from_utc = \"2017-01-01\"")
    low = change(changes..., "activity = \"historical\""=>"activity = \"min\"")
    high = change(changes..., "activity = \"historical\""=>"activity = \"max\"")
    @test occursin("Fixed FISM record", sprint(show, MIME"text/plain"(), high))
    tables = native_tables()
    a, b = run_global(low; tables), run_global(high; tables)
    @test a.times == b.times == [low.settings.start,low.settings.start+Millisecond(1250)]
    @test size(last(a.frames)) == (4,2,100,44)
    @test a.config_sha256 != b.config_sha256
    @test first(a.frames) == first(b.frames)
    i = findfirst(==("O2+"), a.fields)
    @test all(isfinite, last(a.frames)) && all(isfinite, last(b.frames))
    @test last(a.frames)[:,:,:,i] != last(b.frames)[:,:,:,i]
end
