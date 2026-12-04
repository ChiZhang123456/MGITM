# Mars chemistry from dpawlows/MGITM, commit 278544ca, src/calc_chemistry.Mars.f90.
# Species and reaction numbers are those of the active Fortran density solver.
const CHEM_NEUTRALS = (:CO2, :CO, :O, :N2, :O2, :Ar, :He, :N4S, :H, :N2D, :NO, :C)
const CHEM_IONS = (:Op, :O2p, :CO2p, :N2p, :NOp, :COp, :Cp, :electron)
const DISSOCIATION_PATHS = (:CO2_CO_O, :CO2_O2_C, :CO2_2O_C, :CO_C_O, :N2_N4S_N2D, :O2_O_O)
const IONIZATION_PATHS = (:CO2_CO2p, :CO2_COp_O, :CO2_COp_Op, :CO2_Cp_O2, :CO2_Cp_Op_O,
                          :CO2_Op_CO, :CO_C_Op, :O2_O2p, :O_Op, :N2_N2p)

"""
    chemistry_sources(neutrals, ions, tn, ti, te, dissociation, ionization; ...)

Return the 56 reaction rates and production/loss of each species in m⁻³ s⁻¹.
The inputs use m⁻³, kelvin and s⁻¹, in the order given by `CHEM_NEUTRALS`,
`CHEM_IONS`, `DISSOCIATION_PATHS` and `IONIZATION_PATHS`. The last ion entry
is the electron density before the step. Optional `impact_co2_frequency` is the
summed frequency of the three empirical CO₂ impact channels, in s⁻¹.
The returned rates use physical reaction IDs, including reaction 7. Upstream's
diagnostic vector overwrites slot 7 with reaction 14 after applying reaction 7.
"""
function chemistry_sources(neutrals, ions, tn, ti, te, dissociation, ionization;
                           neutral_chemistry=true, impact_co2_frequency=0.0)
    length(neutrals) == 12 && length(ions) == 8 || throw(DimensionMismatch("12 neutrals and 8 charge species required"))
    length(dissociation) == 6 && length(ionization) == 10 || throw(DimensionMismatch("6 dissociation and 10 ionization pathways required"))
    all(x -> isfinite(x) && x > 0, (tn, ti, te)) || throw(DomainError((tn, ti, te), "temperatures must be finite and positive"))
    co2, co, o, n2, o2, _, _, n4s, _, n2d, no, c = neutrals
    op, o2p, co2p, n2p, nop, cop, cp, e = ions
    tn300, ti300, te300 = tn / 300, ti / 300, te / 300
    # Upstream selects this branch using Ti, then evaluates the coefficient using Te.
    k19 = ti <= 1200 ? 1.95e-13 * te300^(-0.7) : 7.39e-14 * (te / 1200)^(-0.56)
    k25 = ti <= 800 ? 1.1e-15 : 1.1e-15 * (ti / 800)^(-0.39)
    k27 = ti <= 1500 ? 1.33e-16 * ti300^(-0.44) : 6.55e-17 * (ti / 1500)^0.2
    k28 = ti <= 1000 ? 1.20e-18 * ti300^(-0.45) : 7.00e-19 * (ti / 1000)^2.12
    k30 = ti <= 1500 ? 5.50e-17 * ti300^(-0.82) : 1.50e-17 * (ti / 1500)^0.75
    k34 = ti <= 1000 ? 5.10e-17 * ti300^(-1.16) : 1.26e-17 * (ti / 1000)^0.67
    k35 = ti <= 1500 ? 7.00e-18 * ti300^(-0.23) : 4.83e-18 * (ti / 1500)^0.41
    k37 = ti <= 900 ? 1.6e-17 * ti300^(-0.52) : 9.00e-18 * (ti / 900)^0.92

    # Keep the published-source order and the separate N₂⁺ recombination branches.
    r = [
        3 * dissociation[5] * n2, ionization[10] * n2, ionization[1] * co2,   # 1:3
        ionization[6] * co2, ionization[2] * co2, ionization[3] * co2,
        ionization[4] * co2, ionization[5] * co2, dissociation[1] * co2,
        dissociation[2] * co2, dissociation[3] * co2, dissociation[4] * co,
        ionization[7] * co, ionization[8] * o2, dissociation[6] * o2, ionization[9] * o,
        1.01e-13 * te300^(-0.39) * e * n2p, 1.01e-13 * te300^(-0.39) * e * n2p, # 17:18
        k19 * e * o2p, 3.5e-13 * te300^(-0.5) * e * co2p,
        3.4e-13 * te300^(-0.5) * e * nop, 0.6e-13 * te300^(-0.5) * e * nop,
        1.64e-16 * o * co2p, 9.60e-17 * o * co2p, k25 * co2 * op,
        9.00e-16 * ti300^(-0.23) * co2 * n2p, k27 * o * n2p, k28 * n2 * op,
        1.00e-16 * n4s * o2p, k30 * o2 * co2p, 1.23e-16 * no * co2p,
        1.8e-16 * n2d * o2p, 1.00e-21 * n2 * o2p, k34 * o2 * n2p,
        k35 * o * n2p, 3.60e-16 * no * n2p, k37 * o2 * op,
        4.90e-17 * (tn / 298)^(-0.32) * o2 * c, 1.80e-13 * te300^(-0.55) * cop * e,
        1.10e-15 * cop * co2, 1.10e-15 * cp * co2, 1.10e-16 * cp * co2,  # 40:42
        3.22e-40 * tn^(-2) * o * o * co2, 1.40e-45 * tn300^(-2.5) * o * o2 * co2,
        1.6e-44 * exp(-2184 / tn) * o * co * co2, 1.83e-44 * tn300^(-0.5) * o * n4s * co2,
        2.8e-19 * n2d * co2, 1.9e-18 * n2d * co, 2.0e-18 * n2d * o,
        9.7e-18 * exp(-185 / tn) * n2d * o2, 1.7e-20 * n2d * n2,
        2.5e-16 * sqrt(tn300) * exp(-600 / tn) * n4s * no,
        1.9e-23 * (tn300 * (1 - 0.57 / sqrt(tn))) * n4s * o,
        1.7e-25 * n4s * co2, 6.7e-17 * n2d * no, 5.5e-16 * sqrt(te300) * n2d * e,
    ]
    impact = impact_co2_frequency * co2
    z = zero(eltype(r))
    neutral_source = [
        r[24] + r[30] + r[31] + r[45],                                    # CO₂
        r[4] + r[9] + r[20] + r[23] + r[25] + r[38] + r[40] + r[41] + r[47] + r[54],
        r[5] + r[8] + r[9] + 2*r[11] + r[12] + 2*r[15] + 2*r[19] + r[20] +
            r[21] + r[22] + r[29] + r[32] + r[37] + r[38] + r[39] + r[52] + r[55],
        r[26] + r[34] + r[35] + r[36] + r[52] + r[55],                    # N₂
        r[7] + r[10] + r[43], z, z,                                       # O₂, Ar, He
        r[1] + r[17] + r[22] + r[28] + r[48] + r[49] + r[50] + r[51] + r[56],
        z, r[1] + r[17] + 2*r[18] + r[21] + r[27],                        # H, N(²D)
        r[33] + r[46] + r[47] + r[53] + r[54], r[10] + r[11] + r[12] + r[13] + r[39] + r[42],
    ]
    neutral_loss = [
        r[3] + r[4] + r[5] + r[6] + r[7] + r[8] + r[9] + r[10] + r[11] + impact +
            r[25] + r[26] + r[40] + r[41] + r[42] + r[47] + r[54],
        r[12] + r[13] + r[45],
        r[16] + r[23] + r[24] + r[27] + r[35] + 2*r[43] + r[44] + r[45] + r[46] + r[53],
        r[1] + r[2] + r[28] + r[33], r[14] + r[15] + r[30] + r[34] + r[37] + r[38] + r[44],
        z, z, r[29] + r[46] + r[52] + r[53] + r[54], z,
        r[32] + r[47] + r[48] + r[49] + r[50] + r[51] + r[55] + r[56], r[31] + r[36] + r[52] + r[55], r[38],
    ]
    ion_source = [
        r[4] + r[6] + r[8] + r[13] + r[16] + r[24] + r[35],
        r[14] + r[23] + r[25] + r[30] + r[34] + r[37],
        r[3] + impact + r[26] + r[40] + r[42], r[2],
        r[27] + r[28] + r[29] + r[31] + r[32] + r[33] + r[36],
        r[5] + r[6] + r[41], r[7] + r[8], z,
    ]
    ion_loss = [
        r[25] + r[28] + r[37], r[19] + r[29] + r[32] + r[33],
        r[20] + r[23] + r[24] + r[30] + r[31], r[17] + r[18] + r[26] + r[27] + r[34] + r[35] + r[36],
        r[21] + r[22], r[39] + r[40], r[41] + r[42], z,
    ]
    if !neutral_chemistry
        fill!(neutral_source, z)
        fill!(neutral_loss, z)
    end
    return (; rates=r, neutral_source, neutral_loss, ion_source, ion_loss,
            no_uv_cm3_s=1.0e-6 * r[53], chemical_heating_ev_m3_s=z)
end

"""
    chemistry_step!(neutrals, ions, tn, ti, te, dissociation, ionization, dt; kwargs...)

Advance one cell by `dt` seconds with M-GITM's production and semiimplicit loss
update. Recalculate electrons from all seven updated positive ion densities.
Return the pre-update rates and diagnostics. When the upstream ion chemistry
switch is disabled the entire chemistry step is skipped and returns `nothing`.
"""
function chemistry_step!(neutrals, ions, tn, ti, te, dissociation, ionization, dt;
                         ion_chemistry=true, kwargs...)
    isfinite(dt) && dt >= 0 || throw(DomainError(dt, "time step must be nonnegative and finite"))
    ion_chemistry && dt > 0 || return nothing
    s = chemistry_sources(neutrals, ions, tn, ti, te, dissociation, ionization; kwargs...)
    ions[end] = 0
    for j in 1:7
        loss_frequency = s.ion_loss[j] / (ions[j] + 1.0e-6)
        ions[j] = (ions[j] + s.ion_source[j] * dt) / (1 + dt * loss_frequency)
        ions[end] += ions[j]
    end
    for j in eachindex(neutrals)
        loss_frequency = s.neutral_loss[j] / (neutrals[j] + 0.1)
        neutrals[j] = (neutrals[j] + s.neutral_source[j] * dt) / (1 + dt * loss_frequency)
    end
    return s
end
