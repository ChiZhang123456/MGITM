# dpawlows/MGITM src/calc_rates.Mars.f90 at 278544ca392c.
const _MARS_CMRF = (135.8,185.7,230.4,271.0,308.3,343.3,373.7,406.1)
const _MARS_COM = (0.3966,0.7692,1.0776,1.340,1.574,1.787,1.986,2.172)

"""Mars composition, mixture conductivity and viscosity on one ghost-padded column.

`neutral` and `ions` include the 12 neutrals and 8 ion/electron slots.
The upstream mixing-law coefficients `crn` and `prco` are carried between
columns in the original loop order. Transport coefficients are published for
physical horizontal columns, including one altitude ghost at each end.
"""
function mars_transport_rates(temperature, ntotal, neutral, ions, mass, ionmass,
                              amu, rgas, kb, crn, prco, turbulent)
    h = length(temperature)
    T = eltype(temperature)
    ns = ifelse.(neutral .< T(1e3), T(1e3), neutral)
    invtotal = 1 ./ (ntotal .+ one(T))
    meanmass = zeros(T,h)
    ionmean = zeros(T,h)
    for sp in eachindex(mass)
        @views @. meanmass += mass[sp]*ns[:,sp]
    end
    @. meanmass *= invtotal
    @. meanmass = ifelse(meanmass == 0, mass[1], meanmass)
    for sp in eachindex(ionmass)
        @views @. ionmean += ionmass[sp]*ions[:,sp]/ions[:,8]
    end
    unit = meanmass ./ kb
    ninner = h-2
    molecular = zeros(T,ninner)
    visc = similar(molecular)
    conductivity = similar(molecular)
    rrco2 = rgas*amu/mass[1]
    cpco2 = T(3.5)*rgas*amu/mass[1]
    for k in 1:ninner
        z = k+1
        t = temperature[z]*unit[z]
        if t < 500
            crn = T(1.64) - (t-500)*T(2.5e-4)
        end
        if t > 400
            prco = T(0.72)
        elseif 300 < t < 400
            prco = T(0.73) - (t-350)*T(1.5e-4)
        elseif t < 300
            prco = T(0.75) - (t-250)*T(2.6e-4)
        end
        # Coefficients from horizontal ghost columns can enter later cells
        # through crn/prco. No km/kt from these columns is written by MGITM.
        isnothing(turbulent) && continue
        isfinite(crn) && isfinite(prco) ||
            error("Upstream CO2/CO coefficient has no defined prior value at T=$t")
        i = trunc(Int,clamp((t-T(173.3))/100,one(T),T(7)))
        cj, ck = T(_MARS_CMRF[i]), T(_MARS_CMRF[i+1])
        co2km = (cj + (ck-cj)*(t-(i*100+T(73.3)))*T(0.01))*T(1e-6)
        co2kt = (cpco2-rrco2)*co2km*crn
        j = trunc(Int,clamp(t/100,one(T),T(7)))
        cj, ck = T(_MARS_COM[j]), T(_MARS_COM[j+1])
        cokm = (cj+(ck-cj)*(t-100*j)*T(0.01))*T(1.65e-4)
        cokt = (T(3.5)*rgas*cokm)/(28*prco)
        co2, co, o, n2 = (ns[z,sp]*invtotal[z] for sp in 1:4)
        t69 = t^T(0.69)
        molecular[k] = ((n2*T(3.42)+o*T(3.9))*T(1e-6)*t69 +
                        co2*co2km + co*cokm)*T(0.10)
        kt = ((o*T(75.9)+n2*T(56))*t69 + co*cokt + co2*co2kt)*T(1e-5)
        eddy, cp, rho = turbulent
        conductivity[k] = kt + eddy[k]*cp[k]*rho[k]/10
        visc[k] = molecular[k] + 150*rho[k]*eddy[k]
    end
    (; ns, meanmass, ionmean, unit, molecular, visc, conductivity, crn, prco)
end

"""Active Mars ion/electron collision frequencies and gyrofrequencies."""
function mars_collision_rates(ntotal, meanmass, ionmean, te, ne, bmag, ns, charge, me, amu)
    T = eltype(te)
    mnd = ntotal .+ one(T)
    ieee_sqrt(x) = x < 0 ? T(NaN) : sqrt(x)
    vin = T(2.6e-15) .* (mnd .+ ne) ./ ieee_sqrt.(meanmass ./ amu)
    ven = T(5.4e-16) .* mnd .* ieee_sqrt.(ifelse.(te .== 0, T(1000), te))
    coeff = T[2e-14,1.8e-14,6.4e-15,1.8e-14,1.8e-14,1.2e-14,6.4e-15,9e-15]
    (; vin, ven, egyro=charge.*bmag./me, igyro=charge.*bmag./ionmean,
       oxygen_ion=ns .* transpose(coeff))
end

function handle_rates!(input::IO, output::IO=input)
    mode, nz, bits, physical = read!(input, Vector{Int32}(undef,4))
    nz>=2 && bits in (32,64) || error("Invalid Mars rate request")
    T = bits == 32 ? Float32 : Float64
    values(dims...) = T.(read!(input,Array{Float64}(undef,dims...)))
    h = nz+4
    if mode == 1
        amu,rgas,kb,crn,prco = values(5)
        mass,ionmass = values(8),values(7)
        temperature,ntotal,neutral,ions = values(h),values(h),values(h,12),values(h,8)
        mixing = physical == 1 ? (values(h-2),values(h-2),values(h-2)) : nothing
        r = mars_transport_rates(temperature,ntotal,neutral,ions,mass,ionmass,amu,rgas,kb,crn,prco,mixing)
        reply = vcat(r.crn,r.prco,vec(r.ns),r.meanmass,r.ionmean,r.unit)
        !isnothing(mixing) && append!(reply,vcat(r.molecular,r.visc,r.conductivity))
    elseif mode == 2
        charge, me, amu = values(3)
        r = mars_collision_rates(values(h),values(h),values(h),values(h),values(h),values(h),
                                 values(h,8),charge,me,amu)
        reply = vcat(r.vin,r.ven,r.egyro,r.igyro,vec(r.oxygen_ion))
    else
        error("Invalid rate opcode subtype $mode")
    end
    write(output,Float64.(reply))
    flush(output)
end
