using Test
include(joinpath(@__DIR__, "..", "..", "src", "chemistry.jl"))

@testset "Mars chemistry switches and rate indices" begin
    n = fill(1.0e13, 12)
    p = fill(1.0e9, 8)
    p[end] = 7e9
    dissociation, ionization = zeros(6), zeros(10)
    ionization[4], ionization[8] = 2e-6, 3e-5
    a = chemistry_sources(n, p, 270., 1200., 2500., dissociation, ionization)
    @test a.rates[7] == 2e-6 * n[1] && a.rates[14] == 3e-5 * n[5]
    @test a.rates[19] ≈ 1.95e-13 * (2500 / 300)^(-0.7) * p[2] * p[8]
    b = chemistry_sources(n, p, 270., nextfloat(1200.), 2500., dissociation, ionization)
    @test b.rates[19] ≈ 7.39e-14 * (2500 / 1200)^(-0.56) * p[2] * p[8]
    impact = chemistry_sources(n, p, 270., 1200., 2500., dissociation, ionization;
                               impact_co2_frequency=2e-5)
    @test impact.ion_source[3] - a.ion_source[3] ≈ 2e-5 * n[1]
    @test impact.neutral_loss[1] - a.neutral_loss[1] ≈ 2e-5 * n[1]
    initial_n, initial_p = copy(n), copy(p)
    @test chemistry_step!(n, p, 270., 1200., 2500., dissociation, ionization, 1.; ion_chemistry=false) === nothing
    @test n == initial_n && p == initial_p
    chemistry_step!(n, p, 270., 1200., 2500., dissociation, ionization, 1.; neutral_chemistry=false)
    @test n == initial_n && p != initial_p
    @test p[end] ≈ sum(p[1:7])
end
