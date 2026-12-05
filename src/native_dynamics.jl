"""Native Mars dynamical state for the reference uniform-altitude column.

All cell-centered fields include two altitude halos on either end; `physical`
is the range of physical cells. `thermal` is the model's internal temperature
in m²/s² and `tn` is its current temperature in kelvin. The pressure and the
mixture heat capacity retain the values from the last pressure update, as in
the split Fortran solver.
"""
function native_dynamics(cold=cold_start_column())
    initial=cold.initial
    z=copy(cold.altitude_m)
    h=length(z)
    physical=3:h-2
    n=length(physical)
    radius=3388250.0 .+ z
    inv_radius=1 ./ radius
    gravity=@. -3.73*(3388250.0*inv_radius)^2
    dz=0.5 .* (z[4:end-1].-z[2:end-3])
    neutral=copy(initial.neutral)
    ions=copy(initial.ions)
    te,ti=ones(h),ones(h)
    te[physical],ti[physical]=initial.te,initial.ti
    mass,ionmass=_initial_mars_mass()
    # ModMars only initializes vibration for six species. O2 and Ar retain
    # the upstream value of zero in the active mixture calculation.
    vibration=[8.66667,7.0,5.0,7.0,0.0,0.0,5.0,5.0]
    state=(; z,physical,radius,inv_radius,dz,gravity,mass,ionmass,vibration,
        latitude_deg=cold.latitude_deg,longitude_deg=cold.longitude_deg,surface=cold.surface,
        neutral,ions,te,ti,rho=copy(initial.rho),ntotal=copy(initial.ntotal),
        unit=copy(initial.unit),thermal=copy(initial.thermal),tn=initial.unit.*initial.thermal,
        pressure=zeros(h),cp=zeros(h),gamma=zeros(h),eddy=zeros(h),
        meanmass=copy(initial.meanmass),meanion=copy(initial.meanion),
        molecular_viscosity=zeros(h),viscosity=zeros(h),conductivity=zeros(h),
        velocity=zeros(h,3),ion_velocity=zeros(h,3),species_w=zeros(h,8))
    _native_pressure!(state)
    _native_eddy!(state)
    native_output_rates!(state)
    # Output at t=0 invokes calc_rates again, after the first density floor.
    native_output_rates!(state)
    state
end

function _native_pressure!(s)
    fill!(s.ntotal,0)
    for sp in 1:8
        @views s.ntotal .+= s.neutral[:,sp]
    end
    @. s.pressure=s.thermal*s.rho
    shell=2:length(s.z)-1
    mix=mixture_thermodynamics(s.neutral[shell,1:8],s.vibration,s.mass[1:8],1.3807e-23)
    s.cp[shell]=mix.heat_capacity
    s.gamma[shell]=mix.gamma
    # Only the inner altitude halos are read by the Mars time-step operators.
    for arr in (s.cp,s.gamma)
        arr[1],arr[end]=arr[2],arr[end-1]
    end
    s
end

function _native_eddy!(s)
    s.eddy .= mars_eddy_diffusivity(s.pressure,s.ntotal,500.0,1500.0,:minmax)
end

"""Refresh the fields modified by the reference output routine's calc_rates call."""
function native_output_rates!(s)
    shell=2:length(s.z)-1
    turbulence=(view(s.eddy,shell),view(s.cp,shell),view(s.rho,shell))
    kb=1.3807e-23
    r=mars_transport_rates(s.thermal,s.ntotal,s.neutral,s.ions,s.mass[1:8],s.ionmass,
                           1.6726e-27,(6.02e23*kb)*1e7,kb,NaN,NaN,turbulence)
    s.neutral.=r.ns
    s.unit.=r.unit
    s.meanmass.=r.meanmass
    s.meanion.=r.ionmean
    s.tn.=s.thermal.*s.unit
    s.conductivity[shell]=r.conductivity
    s.viscosity[shell]=r.visc
    s.molecular_viscosity[shell]=r.molecular
    s
end

"""Compute CFL dt, advance the vertical RK4 dynamics, then refresh the source coefficients.

Pressure and specific heats use the beginning-of-step state. The unit
conversion and transport coefficients are evaluated both before and after
vertical transport. The reference column disables ion advection.
"""
function native_vertical!(s,remaining_seconds; cfl=0.7, work=native_vertical_workspace(s))
    signal,dt=_native_vertical_prepare!(s,remaining_seconds,cfl)
    _native_vertical_advance!(s,dt,signal,work)
    _native_eddy!(s)
    native_output_rates!(s)
    dt
end

function _native_vertical_prepare!(s,remaining_seconds,cfl)
    _native_pressure!(s)
    k=s.physical
    shell=2:length(s.z)-1
    column_timestep(s.thermal[shell],s.gamma[shell],s.species_w[shell,:],
                    s.ion_velocity[k,3],s.dz,cfl,remaining_seconds,false)
end

function native_vertical_workspace(s)
    h = length(s.z)
    T = eltype(s.z)
    return (; state=VerticalState(T,h,4), solver=VerticalWorkspace(T,h,4), tau=fill(T(1e9),h-4))
end

function _native_vertical_advance!(s,dt,signal,work)
    k=s.physical
    native_output_rates!(s)
    omega_cos=cosd(s.latitude_deg)*(2*Float64(π)/88775.0)
    m=VerticalMetrics(s.mass[1:8],s.z,s.gravity,s.dz,s.inv_radius[k],signal,
        s.eddy[k],s.viscosity[k],s.meanmass[k],s.gamma[k],work.tau,
        2.0,25.0,omega_cos^2,2*omega_cos,true,true,true,false,false)
    next = work.state
    next.logrho .= log.(s.rho)
    @views next.logns .= log.(s.neutral[:,1:8])
    @views next.logions .= log.(s.ions[:,1:4])
    copyto!(next.velocity,s.velocity)
    copyto!(next.temperature,s.tn)
    copyto!(next.ion_velocity,s.ion_velocity)
    copyto!(next.species_w,s.species_w)
    vertical_step!(next,m,dt,work.solver)
    s.rho.=exp.(next.logrho)
    s.velocity.=next.velocity
    s.thermal.=next.temperature./s.unit
    s.species_w.=next.species_w
    s.neutral[:,1:8].=exp.(next.logns)
    fill!(s.ntotal,0)
    for sp in 1:8
        @views s.ntotal .+= s.neutral[:,sp]
    end
    dt
end

"""Compute post-transport, pre-chemistry increments for the reference column."""
function native_transport_sources(s,dt)
    k=s.physical
    shell=2:length(s.z)-1
    capacity=s.rho[shell].*s.cp[shell]
    conduction=radial_conduction(s.z,s.radius[shell],s.tn[shell],
        s.conductivity[shell],capacity,dt)./s.unit[k]
    visc=zeros(length(k),3)
    for direction in 1:2
        visc[:,direction]=radial_conduction(s.z,s.radius[shell],s.velocity[shell,direction],
            s.viscosity[shell],s.rho[shell],dt)
    end
    gw=mars_gravity_waves(s.tn[k],s.velocity[k,1],s.velocity[k,2],s.pressure[k],s.z[k],
        s.cp[k],s.gravity[k],s.ntotal[k],s.neutral[k,3],s.neutral[k,2],
        s.neutral[k,4],s.neutral[k,1],s.molecular_viscosity[k])
    oxygen=mars_oxygen_cooling(s.tn[k],s.unit[k],s.neutral[k,3],s.rho[k],s.cp[k])
    (; conduction,viscosity=visc,gravity_wave=gw,oxygen_cooling=oxygen)
end

"""Finish a native source step after chemistry has replaced the physical densities.

Lower-atmosphere and positive NLTE cooling rates are in K/s. EUV is in
upstream internal temperature units per second. The chemical increment
is already duration-integrated, in the same internal temperature unit.
"""
function native_finish_sources!(s,dt,terms; lower_K_s,nlte_cooling_K_s,euv_internal_s,
                                chemical_internal_increment)
    k=s.physical
    n=length(k)
    fields=hcat(lower_K_s,nlte_cooling_K_s./s.unit[k].+terms.oxygen_cooling,
        euv_internal_s,zeros(n),zeros(n),terms.gravity_wave[:,5],terms.conduction,
        chemical_internal_increment)
    gwdrag=hcat(terms.gravity_wave[:,1:2],zeros(n))
    # B components, ambipolar forcing, ion gravity, neutral drag on ions,
    # ion drag on neutrals, and Joule/auroral heating are off in this case.
    # Neutral-neutral friction was already applied in each RK4 stage.
    zero_drag=zeros(n,8)
    rho,density=apply_column_sources!(view(s.thermal,k),view(s.velocity,k,:),view(s.species_w,k,:),
        view(s.neutral,k,1:8),s.mass[1:8],view(s.unit,k),dt,fields,
        zeros(n,3),gwdrag,terms.viscosity,zero_drag,zero_drag,s.thermal[2])
    s.rho[k]=rho
    s.ntotal[k]=density
    s.tn.=s.thermal.*s.unit
    plasma=plasma_temperatures(s.z[k],s.tn[k])
    s.te[k],s.ti[k]=plasma.te,plasma.ti
    s
end
