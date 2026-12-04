"""
    plasma_temperatures(altitude_m, neutral_temperature_K)

Empirical dayside Mars electron and ion temperatures (K) from the pinned
MGITM calc_electron_temperature.Mars.f90. Input is the ordered physical
column, excluding ghost cells. The 130 km anchor uses the highest grid
cell strictly below 130 km. The fit is applied at all latitudes by upstream.
"""
function plasma_temperatures(altitude_m::AbstractVector, neutral_temperature_K::AbstractVector)
    axes(altitude_m) == axes(neutral_temperature_K) || throw(DimensionMismatch("column lengths differ"))
    isempty(altitude_m) && throw(ArgumentError("empty altitude grid"))
    all(isfinite, altitude_m) && all(>(0), diff(altitude_m)) || throw(ArgumentError("invalid altitude grid"))
    all(t -> isfinite(t) && t > 0, neutral_temperature_K) || throw(ArgumentError("invalid neutral temperature"))
    T = float(promote_type(eltype(altitude_m), eltype(neutral_temperature_K)))
    te = similar(neutral_temperature_K, T)
    ti = similar(te)
    anchor = findlast(<(130_000), altitude_m)
    for k in eachindex(te)
        z = T(altitude_m[k]) / T(1000)
        tn = T(neutral_temperature_K[k])
        if z < 130
            te[k] = tn
        elseif z <= 180
            isnothing(anchor) && throw(ArgumentError("130–180 km fit requires a grid level below 130 km"))
            t0 = T(neutral_temperature_K[anchor])
            te[k] = t0 + (T(810) - t0) * (z - T(130)) / T(50)
        else
            te[k] = T(1825) + T(1315) * tanh((z - T(241)) / T(60))
        end
        ti[k] = z < 180 ? tn : z <= 300 ? T(10)^(T(2.243) + (z - T(180)) / T(95)) : te[k]
    end
    return (; te, ti)
end

"""
    hot_oxygen_production(ne_m3, o2plus_m3, te_K)

Two O atoms per dissociative recombination, using the MarsHotO
electron-temperature convention. Returns O atoms m^-3 s^-1.
"""
function hot_oxygen_production(ne_m3::Real, o2plus_m3::Real, te_K::Real)
    all(isfinite, (ne_m3, o2plus_m3, te_K)) && min(ne_m3, o2plus_m3) >= 0 && te_K > 0 ||
        throw(DomainError((ne_m3, o2plus_m3, te_K), "invalid plasma state"))
    k_m3_s = te_K <= 1200 ? 1.95e-13 * (300 / te_K)^0.70 : 7.39e-14 * (1200 / te_K)^0.56
    return 2 * ne_m3 * o2plus_m3 * k_m3_s
end
