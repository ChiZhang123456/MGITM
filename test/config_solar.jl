@testset "configured historical and fixed solar spectra" begin
    daily = MGITM.read_daily_irradiance(joinpath(MGITM.MARS_RADIATION_DATA, "fismdaily.dat"))
    start = DateTime(2017,11,21)
    wavelengths = MGITM._native_euv_tables(MGITM._radiation_literals(
        joinpath(MGITM.MARS_RADIATION_DATA, "ModEUV_literals.txt"))).wavelength
    historic = MGITM.config_solar("historical", start; daily)
    @test historic.reference_utc == DateTime(2017,11,20,19)
    @test isnothing(historic.percentile)
    @test historic.forcing === daily
    at_start = MGITM.daily_photon_flux(historic.forcing, start, wavelengths, 1.5, true)
    at_next = MGITM.daily_photon_flux(historic.forcing, DateTime(2017,11,21,19), wavelengths, 1.5, true)
    @test at_start != at_next
    @test MGITM.config_solar("historical", last(daily.times) + Day(1); daily).reference_utc == last(daily.times)
    @test_throws DomainError MGITM.config_solar("historical", first(daily.times) - Second(1); daily)
    @test_throws ArgumentError MGITM.config_solar("typo", start; daily)
    for (level, quantile, reference_utc) in
        (("min", 10, DateTime(2019,11,16,19)), ("intermediate", 50, DateTime(2020,9,30,20)),
         ("max", 90, DateTime(2015,2,2,19)))
        # Any orbit/time can be used with the same selected spectrum.
        selection = MGITM.config_solar(level, DateTime(2000); daily)
        @test selection.reference_utc == reference_utc
        @test selection.percentile == quantile
        distance = selection.reference_distance_au
        flux_at_reference = MGITM.daily_photon_flux(daily, reference_utc, wavelengths, distance, true)
        selected_flux(t,d) = MGITM.daily_photon_flux(selection.forcing, t, wavelengths, d, true)
        @test selected_flux(start, distance) ≈ flux_at_reference rtol=1e-14
        @test selected_flux(start, 1.0) ≈ flux_at_reference * distance^2 rtol=1e-14
        @test selected_flux(start, 2.0) == selected_flux(start + Day(200), 1.0) / 4
        row = searchsortedfirst(daily.times, reference_utc)
        @test selection.band_sum_1au_w_m2 ≈ sum(daily.watts_m2[row]) * distance^2
    end
    invalid = MGITM.DailyIrradiance([start], [zeros(59)])
    @test_throws ArgumentError MGITM.config_solar("min", start; daily=invalid)
end
