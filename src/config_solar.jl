# Select the solar irradiance independently of the model's season when a
# controlled activity experiment is requested. All tabulated inputs are at Mars.
struct FixedSolarSpectrum
    spectrum_at_1au::DailyIrradiance
end

function daily_photon_flux(fixed::FixedSolarSpectrum, utc, wavelengths, distance_au, flux_at_planet)
    # The one-record table already has a known reference distance of 1 AU.
    # Reuse the normal W/m² → photon conversion and the model's inverse-square dilution.
    table = fixed.spectrum_at_1au
    return daily_photon_flux(table, only(table.times), wavelengths, distance_au, false)
end

"""Resolve the EUV input for a historical or min/intermediate/max global experiment.

For historical runs, the reference information describes the record at startup.
The solver continues to select daily records at each radiation update. The other
modes use the nearest-rank 10th/50th/90th percentile of the sum of the 59 model
channels at 1 AU, in the bundled archive. Each uses all channels from one day.
Returned irradiances are in W/m². The channel sum is an activity proxy.
"""
function config_solar(activity, start_utc::DateTime;
                      daily=read_daily_irradiance(joinpath(MARS_RADIATION_DATA, "fismdaily.dat")))
    activity in ("historical", "min", "intermediate", "max") ||
        throw(ArgumentError("solar.activity must be historical, min, intermediate, or max"))
    if activity == "historical"
        i = searchsortedlast(daily.times, start_utc)
        i > 0 || throw(DomainError(start_utc, "requested UTC precedes the first FISM record $(first(daily.times))"))
        percentile = nothing
        forcing = daily
    else
        percentile = activity == "min" ? 10 : activity == "intermediate" ? 50 : 90
        strengths = map(daily.times, daily.watts_m2) do stamp, spectrum
            length(spectrum) == 59 && all(x -> isfinite(x) && x >= 0, spectrum) && sum(spectrum) > 0 ||
                throw(ArgumentError("invalid 59-channel solar spectrum for activity ranking at $stamp"))
            sum(spectrum) * _config_orbit_distance(stamp)^2
        end
        rank = cld(length(strengths) * percentile, 100)
        i = sortperm(strengths)[rank]
        spectrum_1au = daily.watts_m2[i] .* _config_orbit_distance(daily.times[i])^2
        forcing = FixedSolarSpectrum(DailyIrradiance([daily.times[i]], [spectrum_1au]))
    end
    reference_utc = daily.times[i]
    reference_distance_au = _config_orbit_distance(reference_utc)
    band_sum_1au_w_m2 = sum(daily.watts_m2[i]) * reference_distance_au^2
    return (; activity, reference_utc, reference_distance_au, band_sum_1au_w_m2, percentile,
              archive_start=first(daily.times), archive_end=last(daily.times), forcing)
end
