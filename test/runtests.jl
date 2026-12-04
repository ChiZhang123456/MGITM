using MGITM
using Test
using Dates

@testset "standalone Mars cold start" begin
    c = cold_start_column()
    p = c.profile
    @test p.altitude_m == 1250.0:2500.0:298750.0
    @test size(p.neutral_m3) == (120,12)
    @test size(p.ions_m3) == (120,8)
    @test all(isfinite, p.tn_K) && all(>(0), p.rho_kg_m3)
    @test p.ions_m3[:,2] ≈ 0.9 * p.ions_m3[:,8]
    @test all(iszero, p.species_w_m_s)
end

@testset "daily irradiance selection" begin
    t = DateTime(2017,11,20,19)
    table = MGITM.DailyIrradiance([t,t+Day(1)], [fill(1.0,59),fill(2.0,59)])
    wavelengths = fill(100.0,59)
    x = MGITM.daily_photon_flux(table,t+Hour(5),wavelengths,1.5,true)
    @test all(x .≈ (1e-8/(6.626e-34*2.998e8)))
    @test MGITM.daily_photon_flux(table,t+Day(1),wavelengths,1.5,true) == 2*x
    @test MGITM.daily_photon_flux(table,t,wavelengths,2.,false) == x/4
    @test_throws DomainError MGITM.daily_photon_flux(table,t-Second(1),wavelengths,2.,false)
end

@testset "column CFL and physical step sequence" begin
    temp, gamma, winds = ones(5), ones(5), zeros(5,8)
    dz = [5.,10.,10.]
    speed, dt = MGITM.column_timestep(temp,gamma,winds,fill(15.,3),dz,0.7,10.,false)
    @test speed == ones(5)
    @test dt ≈ 3.5
    @test MGITM.column_timestep(temp,gamma,winds,fill(15.,3),dz,0.7,10.,true).dt ≈ 0.7*5/16
    @test MGITM.column_timestep(temp,gamma,winds,zeros(3),dz,0.7,0.01,false).dt == 0.01
    @test MGITM.next_column_action(0,9.,10.,19.,20.,0.5)[1] == 1
    @test MGITM.next_column_action(1,9.,10.,19.,20.,0.5)[1] == 2
    @test MGITM.next_column_action(2,9.,10.,19.,20.,0.5) == (3,9.5,19.5)
    @test MGITM.next_column_action(0,10.,10.,20.,20.,0.5)[1] == 0
end

@testset "frozen 120-level Fortran vertical step" begin
    folder = joinpath(@__DIR__, "..", "validation", "vertical")
    initial = MGITM.read_vertical_snapshot(joinpath(folder,"vertical_before.bin"))
    reference = MGITM.read_vertical_snapshot(joinpath(folder,"vertical_after.bin"))
    result = vertical_step!(initial.state, initial.metrics, initial.dt)
    for field in fieldnames(typeof(result))
        x, y = getfield(result,field), getfield(reference.state,field)
        @test all(abs.(x-y) .<= 1e-8 .* max.(1,abs.(y)))
    end
end

@testset "empirical plasma temperatures" begin
    z = 1000 .* [125., 130., 155., 180., 241., 300., 301.]
    tn = [200., 210., 220., 225., 230., 235., 240.]
    te, ti = plasma_temperatures(z, tn)
    @test te[1:4] == [200., 200., 505., 810.]
    @test te[5] == 1825.
    @test ti[1:3] == tn[1:3]
    @test ti[4] ≈ 10^2.243
    @test ti[6] ≈ 10^(2.243 + 120/95)
    @test ti[7] == te[7]
    @test_throws ArgumentError plasma_temperatures([140000.], [200.])
    @test_throws ArgumentError plasma_temperatures([0., 0.], [200., 200.])
end

@testset "hot oxygen production in SI" begin
    @test hot_oxygen_production(1e10, 5e9, 300.) ≈ 1.95e7
    @test hot_oxygen_production(1., 1., 1200.) == 2 * 1.95e-13 * 0.25^0.70
    @test hot_oxygen_production(1., 1., 2400.) == 2 * 7.39e-14 * 0.5^0.56
    @test_throws DomainError hot_oxygen_production(1., 1., 0.)
end

include("native_column.jl")
include("global.jl")
include("config_epoch.jl")
include("config_solar.jl")
include("global_config.jl")
