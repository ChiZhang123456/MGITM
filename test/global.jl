@testset "global Mars benchmark" begin
    # Polar continuation crosses the opposite meridian and reverses tangent winds.
    @test MGITM.global_halo_index(1,0,16,8)==(9,1,-1)
    @test MGITM.global_halo_index(1,10,16,8)==(9,7,-1)
    @test MGITM.global_halo_index(0,4,16,8)==(16,4,1)
    solution=run_global()
    @test solution.times == [DateTime(2017,11,21),DateTime(2017,11,21,0,2)]
    @test solution.uam_sha256=="6f29c65e25cbc3f0e8b26ae8e9d85253c1217f7d180250d6c553ac5ba2be9a41"
    @test length(solution.steps)==28
    @test sum(solution.steps)≈120 atol=1e-6
    @test all(f->size(f)==(16,8,120,44) && all(isfinite,f),solution.frames)
    final=last(solution.frames)
    # Physical cell at 33.75°E, 11.25°S, 148.75 km in the original four-rank output.
    value(name)=final[2,4,60,only(findall(==(name),solution.fields))]
    @test value("u_east")≈-0.120562902476 atol=1e-5
    @test value("u_north")≈0.471750341026 atol=1e-5
    @test value("O2+")≈1.11668775020e11 rtol=1e-5
    @test value("CO2")≈6.13163371285e15 rtol=1e-5
    @test value("O")≈1.45505617266e16 rtol=1e-5
    @test value("sza_deg")≈46.7587635724 atol=1e-8
    @test value("NO_emission")≈2.00475272833 rtol=1e-5
end

@testset "six-block spherical grid" begin
    @test MGITM.global_halo_index(30,0,30,15)==(15,1,-1)
    @test MGITM.global_halo_index(1,17,30,15)==(16,14,-1)
    @test MGITM.global_halo_index(31,8,30,15)==(1,8,1)
    lat=[(y*180)-90 for b in 0:2 for y in MGITM.global_block_axis(b,5,1/3)[3:end-2]]
    @test maximum(abs,lat .- (-84.:12.:84.)) <= 5e-14
    lon=[rad2deg(x) for b in 0:1 for x in MGITM.global_block_axis(b,15,Float64(π))[3:end-2]]
    @test maximum(abs,lon .- (6.:12.:354.)) <= 2e-13
    @test_throws ArgumentError run_global(; block_cells=(8,1))
end
