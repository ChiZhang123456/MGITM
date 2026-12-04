"""Handle one cell from the live Fortran driver, returning chemistry in Float64 SI."""
function handle_chemistry!(io)
    neutral_chemistry = read(io, Int32) != 0
    dt, tn, ti, te, impact = read!(io, Vector{Float64}(undef, 5))
    readvector(n) = read!(io, Vector{Float64}(undef, n))
    neutrals, ions = readvector(12), readvector(8)
    dissociation, ionization = readvector(6), readvector(10)
    s = chemistry_step!(neutrals, ions, tn, ti, te, dissociation, ionization, dt;
                        neutral_chemistry, impact_co2_frequency=impact)
    # Preserve M-GITM output numbering after the physical tendencies are evaluated.
    rates = copy(s.rates)
    rates[7] = rates[14]
    reply = vcat(neutrals, ions, s.neutral_source, s.neutral_loss, s.ion_source, s.ion_loss,
                 rates, s.no_uv_cm3_s, s.chemical_heating_ev_m3_s)
    write(io, reply)
    flush(io)
end
