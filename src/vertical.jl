# Mars vertical transport, translated from dpawlows/MGITM at 278544ca392c.
# Upstream source copyright 2002 Regents of the University of Michigan, Apache-2.0.
# Arrays include two ghost cells on both sides (Julia row 3 is Fortran level 1).

struct VerticalState{T<:AbstractFloat}
    logrho::Vector{T}
    logns::Matrix{T}
    velocity::Matrix{T}
    temperature::Vector{T}
    logions::Matrix{T}
    ion_velocity::Matrix{T}
    species_w::Matrix{T}
end

# Work buffers are owned by one column solver at a time.
struct VerticalWorkspace{T<:AbstractFloat}
    original::VerticalState{T}
    weighted::VerticalState{T}
    next::VerticalState{T}
    ns::Matrix{T}
    rho::Vector{T}
    dz::Vector{T}
    slope::Vector{T}
    left::Vector{T}
    right::Vector{T}
    flux::Vector{T}
    gradient::Matrix{T}
    diffusion::Matrix{T}
    mass_gradient::Matrix{T}
    logfraction::Matrix{T}
    total_density::Matrix{T}
    friction_matrix::Matrix{T}
    friction_scale::Vector{T}
    friction_pivots::Vector{Int}
end

function VerticalState(::Type{T}, h, nion) where T<:AbstractFloat
    return VerticalState(Vector{T}(undef,h), Matrix{T}(undef,h,8),
        Matrix{T}(undef,h,3), Vector{T}(undef,h), Matrix{T}(undef,h,nion),
        Matrix{T}(undef,h,3), Matrix{T}(undef,h,8))
end

function VerticalWorkspace(::Type{T}, h, nion) where T<:AbstractFloat
    n = h - 4
    # Derivative slots hold temperature, three wind components, and two
    # reusable columns for whichever neutral or ion is being advanced.
    return VerticalWorkspace(VerticalState(T,h,nion), VerticalState(T,h,nion),
        VerticalState(T,h,nion), Matrix{T}(undef,h,8), Vector{T}(undef,h),
        Vector{T}(undef,h-1), Vector{T}(undef,n+2), Vector{T}(undef,n+1),
        Vector{T}(undef,n+1), Vector{T}(undef,n+1), Matrix{T}(undef,n,6),
        Matrix{T}(undef,n,6), Matrix{T}(undef,n,8), Matrix{T}(undef,h,8),
        Matrix{T}(undef,h,1), Matrix{T}(undef,8,8), Vector{T}(undef,8), Vector{Int}(undef,8))
end

struct VerticalMetrics{T<:AbstractFloat}
    mass::Vector{T}
    altitude::Vector{T}
    gravity::Vector{T}
    width::Vector{T}              # interior cell widths
    inv_radius::Vector{T}         # interior cells
    cmax::Vector{T}               # first lower ghost through first upper ghost
    eddy::Vector{T}
    viscosity::Vector{T}
    mean_mass::Vector{T}
    gamma::Vector{T}
    tau::Vector{T}
    beta::T
    max_w::T
    centrifugal::T
    coriolis::T
    use_damping::Bool
    use_coriolis::Bool
    use_friction::Bool
    use_stress_heat::Bool
    use_boqueho::Bool
end

"""Read the little-endian, version-1 single-column diagnostic produced by write_snapshot.f90."""
function read_vertical_snapshot(io::IO)
    version, n, ns, ni, bits = read!(io, Vector{Int32}(undef, 5))
    version == 1 && n >= 2 && ns == 8 && ni == 4 && bits in (32, 64) ||
        error("Unrecognized vertical snapshot header")
    flags = Bool.(read!(io, Vector{Int32}(undef, 5)))
    T = bits == 32 ? Float32 : Float64
    values(dims...) = T.(read!(io, Array{Float64}(undef, dims...)))
    dt, beta, max_w, centrifugal, coriolis = values(5)
    h = n + 4
    metrics = VerticalMetrics(values(ns), values(h), values(h), values(n), values(n),
        values(n+2), values(n), values(n), values(n), values(n), values(n),
        beta, max_w, centrifugal, coriolis, flags...)
    state = VerticalState(values(h), values(h,ns), values(h,3), values(h),
        values(h,ni), values(h,3), values(h,ns))
    (; state, metrics, dt)
end

function read_vertical_snapshot(path::AbstractString)
    open(path, "r") do io
        result = read_vertical_snapshot(io)
        eof(io) || error("Trailing data in vertical snapshot")
        result
    end
end

function handle_vertical!(input::IO, output::IO=input)
    (; state, metrics, dt) = read_vertical_snapshot(input)
    vertical_step!(state, metrics, dt)
    write_vertical_state(output, state)
    flush(output)
end

"""Write the seven updated fields, in Fortran array order, as little-endian binary64."""
function write_vertical_state(io, state::VerticalState)
    for field in fieldnames(typeof(state))
        write(io, htol.(reinterpret(UInt64, vec(Float64.(getfield(state,field))))))
    end
end

function vertical_boundaries!(s::VerticalState{T}, m::VerticalMetrics{T}) where T
    top = length(s.temperature) - 2
    w = s.species_w
    s.velocity[1:2, :] .= 0
    w[1:2, :] .= 0
    s.ion_velocity[1:2, 3] .= 0
    for sp in (3, 8) # O, N(4S)
        slope = abs(s.logns[4,sp] - s.logns[3,sp])
        s.logns[2,sp] = s.logns[3,sp] - slope
        s.logns[1,sp] = s.logns[2,sp] - slope
        if w[3,sp] > 0
            w[2,sp], w[1,sp] = -w[3,sp], -w[4,sp]
        else
            w[2,sp] = w[1,sp] = w[3,sp]
        end
    end
    for sp in axes(s.logions,2)
        slope = s.logions[4,sp] - s.logions[3,sp]
        s.logions[2,sp] = s.logions[3,sp] - slope
        s.logions[1,sp] = s.logions[2,sp] - slope
        slope = s.logions[top,sp] - s.logions[top-1,sp]
        slope > 0 && (slope = -T(0.1)*s.logions[top,sp])
        s.logions[top+1,sp] = s.logions[top,sp] + slope
        s.logions[top+2,sp] = s.logions[top+1,sp] + slope
    end
    outflow = s.velocity[top,3] > 0
    slope = s.logrho[top] - s.logrho[top-1]
    for j in top+1:top+2
        mirror = 2top + 1 - j
        for direction in 1:2
            s.velocity[j,direction] = s.velocity[top,direction]
            s.ion_velocity[j,direction] = s.ion_velocity[top,direction]
        end
        s.ion_velocity[j,3] = s.ion_velocity[mirror,3]
        s.velocity[j,3] = outflow ? s.velocity[top,3] : -s.velocity[mirror,3]
        s.temperature[j] = s.temperature[top]
        s.logrho[j] = s.logrho[j-1] + slope
        for sp in axes(w,2)
            w[j,sp] = outflow ? w[top,sp] : -w[mirror,sp]
            inv_scale = -m.gravity[j]*m.mass[sp]/(s.temperature[j]*T(1.3807e-23))
            s.logns[j,sp] = s.logns[j-1,sp] - (m.altitude[j]-m.altitude[j-1])*inv_scale
        end
    end
    return s
end

function _mc_limiter(up, down, beta)
    if up > 0 && down > 0
        min(beta*up, beta*down, (up+down)/2)
    elseif up < 0 && down < 0
        max(beta*up, beta*down, (up+down)/2)
    else
        zero(up)
    end
end

"""Limited Rusanov gradient and diffusive divergence on the physical cells."""
function vertical_rusanov!(grad, diffusive, v, m::VerticalMetrics{T}, work) where T
    n = length(m.width)
    (; slope,dz,left,right,flux) = work
    for j in 2:n+3
        if j == 2 || j == n+3
            up = (v[j+1]-v[j]) / dz[j]
            down = (v[j]-v[j-1]) / dz[j-1]
        else
            # Keep the literal upstream coefficient rather than replacing it by 1/24.
            a, b = T(0.625), T(0.0416667)
            up = (2/dz[j])*(a*(v[j+1]-v[j]) - b*(v[j+2]-v[j-1]))
            down = (2/dz[j-1])*(a*(v[j]-v[j-1]) - b*(v[j+1]-v[j-2]))
        end
        slope[j-1] = _mc_limiter(up, down, m.beta)
    end
    for k in 1:n+1
        j = k+1
        left[k] = v[j] + T(0.5)*slope[k]*dz[j]
        right[k] = v[j+1] - T(0.5)*slope[k+1]*dz[j]
        flux[k] = T(0.5)*max(m.cmax[k],m.cmax[k+1])*(right[k]-left[k])
    end
    for k in 1:n
        grad[k] = T(0.5)*(left[k+1]+right[k+1]-left[k]-right[k])/m.width[k]
        diffusive[k] = (flux[k+1]-flux[k])/m.width[k]
    end
    return grad, diffusive
end

function _vertical_mass_fraction_gradient!(m, work)
    n = length(m.width)
    (; ns,rho,dz,logfraction,mass_gradient) = work
    grad = mass_gradient
    if m.use_boqueho
        for sp in 1:8, k in 1:n
            grad[k,sp] = -m.gravity[k+2]*(1 - m.mean_mass[k]/m.mass[sp])
        end
        return grad
    end
    logfraction .= log.(ns .* transpose(m.mass) ./ rho)
    for k in 1:n
        h1,h2,h3,h4 = dz[k],dz[k+1],dz[k+2],dz[k+3]
        b,c,d = h2+h1, h3+h2+h1, h4+h3+h2+h1
        c0 = h2*h3*(h3+h4)/(h1*b*c*d)
        c1 = -b*h3*(h3+h4)/(h1*h2*(h2+h3)*(h2+h3+h4))
        c2 = (h2*h3*(h3+h4) + b*h3*(h3+h4) - b*h2*(h3+h4) - b*h2*h3) /
             (b*h2*h3*(h3+h4))
        c3 = b*h2*(h4+h3)/(c*(h2+h3)*h3*h4)
        c4 = -b*h2*h3/(d*(h2+h3+h4)*(h3+h4)*h4)
        for sp in 1:8
            grad[k,sp] = c0*logfraction[k,sp] + c1*logfraction[k+1,sp] +
                c2*logfraction[k+2,sp] + c3*logfraction[k+3,sp] + c4*logfraction[k+4,sp]
        end
    end
    grad
end

# ModMars declares the table by columns in Fortran (the He/N pair is asymmetric).
const _DIFF0_MARS_COLS = [
    0      .7762 .2219 .6580 .5770 1.192 2.4292 .2219
    .7762  0     .9466 .9280 .8300 .6625 1159.55 .9466
    .2219  .9466 0     .9690 .9690 .5510 3.4346 .9690
    .6580  .9280 .9690 0     .7150 .6640 1159.55 .9690
    .5770  .8300 .9690 .7150 0     .7170 3.2070 .9690
    1.192  .6625 .5510 .6640 .7170 0     1000.0 .5510
    2.4292 1159.55 3.4346 1159.55 3.2070 1000.0 0 3.34346
    .2219  .9466 .9690 .9690 .9690 .5510 3.4346 0]
const _DIFFEXP_MARS_COLS = [
    0    .750 .750 .752 .749 .750 .720 .750
    .750 0    .750 .710 .724 .750 .524 .750
    .750 .750 0    .774 .774 .841 .749 .750
    .752 .710 .774 0    .750 .752 .524 .774
    .749 .724 .774 .750 0    .736 .710 .774
    .750 .750 .841 .752 .736 0    .524 .841
    .720 .524 .749 .524 .710 .524 0    .749
    .750 .750 .750 .774 .774 .841 .749 0]

# Scaled-pivot elimination reproduces the ordering of the upstream friction solve.
# The near-surface collision matrix is strongly conditioned by differences in density.
function _friction_solve!(a::Matrix{T}, b::AbstractVector{T}, scale, pivots) where T
    n = length(b)
    for i in 1:n
        scale[i] = inv(maximum(abs, view(a,i,:)))
    end
    for j in 1:n
        pivot = j
        largest = zero(T)
        for i in 1:n
            val = a[i,j]
            for k in 1:min(i-1,j-1)
                val -= a[i,k]*a[k,j]
            end
            a[i,j] = val
            if i >= j
                candidate = scale[i]*abs(val)
                if candidate >= largest
                    largest, pivot = candidate, i
                end
            end
        end
        pivots[j] = pivot
        if pivot != j
            for k in 1:n
                a[pivot,k], a[j,k] = a[j,k], a[pivot,k]
            end
            scale[pivot] = scale[j]
        end
        iszero(a[j,j]) && (a[j,j]=T(1e-20))
        invpivot = inv(a[j,j])
        for i in j+1:n
            a[i,j] *= invpivot
        end
    end
    for i in 1:n
        p = pivots[i]
        val = b[p]
        b[p] = b[i]
        for j in 1:i-1
            val -= a[i,j]*b[j]
        end
        b[i] = val
    end
    for i in n:-1:1
        val = b[i]
        for j in i+1:n
            val -= a[i,j]*b[j]
        end
        b[i] = val/a[i,i]
    end
    b
end

function _neutral_friction!(w, s::VerticalState{T}, m, dt, work) where T
    grad = _vertical_mass_fraction_gradient!(m, work)
    (; ns,friction_matrix,total_density,friction_scale,friction_pivots) = work
    matrix = friction_matrix
    sum!(total_density, ns)
    nt = total_density
    @. nt = exp(log(nt))
    for (k,z) in enumerate(3:size(w,1)-2)
        denscale = inv(nt[z])
        for i in 1:8
            kt_over_mass = T(1.3807e-23)*s.temperature[z]/m.mass[i]
            rowsum = zero(T)
            for j in 1:8
                i == j && continue
                diffusion0 = T(1e17)*T(_DIFF0_MARS_COLS[j,i])
                exponent = T(_DIFFEXP_MARS_COLS[j,i])
                diffusion = T(1e-4)*(diffusion0*s.temperature[z]^exponent)/(nt[z]*T(1e-6))
                rate = kt_over_mass*denscale*ns[z,j]/diffusion
                matrix[i,j] = -dt*rate
                rowsum += rate
            end
            matrix[i,i] = 1 + dt*rowsum
        end
        _friction_solve!(matrix, view(w,z,:), friction_scale, friction_pivots)
        for i in 1:8
            w[z,i] -= m.eddy[k]*grad[k,i]
        end
    end
end

function _vertical_stage!(s::VerticalState{T}, m, dt, work) where T
    (; next,ns,rho,gradient,diffusion) = work
    for field in _VERTICAL_EVOLVED
        copyto!(getfield(next,field),getfield(s,field))
    end
    ns .= exp.(s.logns)
    rho .= exp.(s.logrho)
    temp_grad, temp_diff = @views vertical_rusanov!(gradient[:,1], diffusion[:,1], s.temperature, m, work)
    @views for i in 1:3
        vertical_rusanov!(gradient[:,i+1], diffusion[:,i+1], s.velocity[:,i], m, work)
    end
    kb = T(1.3807e-23)
    for sp in axes(ns,2)
        ngrad, ndiff = @views vertical_rusanov!(gradient[:,5], diffusion[:,5], s.logns[:,sp], m, work)
        wgrad, wdiff = @views vertical_rusanov!(gradient[:,6], diffusion[:,6], s.species_w[:,sp], m, work)
        for (k,z) in enumerate(3:length(rho)-2)
            w, temp = s.species_w[z,sp], s.temperature[z]
            invr = m.inv_radius[k]
            div_w = wgrad[k] + 2*w*invr
            next.logns[z,sp] = s.logns[z,sp] - dt*(div_w + w*ngrad[k]) + dt*ndiff[k]
            tau = m.use_damping ? 15 - (1-exp(-m.altitude[z]/1000/40))*5 : m.tau[k]
            next.species_w[z,sp] = w - dt*(w*wgrad[k] -
                (s.velocity[z,2]^2+s.velocity[z,1]^2)*invr +
                temp*ngrad[k]*kb/m.mass[sp] + temp_grad[k]*kb/m.mass[sp] - m.gravity[z]) +
                dt*wdiff[k] - w/tau
            if m.use_coriolis
                next.species_w[z,sp] += dt*(m.centrifugal/invr + m.coriolis*s.velocity[z,1])
            end
            if sp == 7
                next.species_w[z,sp] -= dt*(-T(0.25)*kb*temp_grad[k])/m.mass[sp]
            end
        end
    end
    if m.use_friction
        _neutral_friction!(next.species_w, s, m, dt, work)
    end
    for sp in axes(s.logions,2)
        grad, diffusive = @views vertical_rusanov!(gradient[:,5], diffusion[:,5], s.logions[:,sp], m, work)
        for (k,z) in enumerate(3:length(rho)-2)
            next.logions[z,sp] = s.logions[z,sp] - dt*(s.ion_velocity[z,3]*grad[k]) + dt*diffusive[k]
        end
    end
    next.velocity[:,3] .= 0
    for (k,z) in enumerate(3:length(rho)-2)
        w = s.velocity[z,3]
        div_w = gradient[k,4] + 2*w*m.inv_radius[k]
        newmass = zero(T)
        for sp in axes(ns,2)
            next.species_w[z,sp] = clamp(next.species_w[z,sp], -m.max_w, m.max_w)
            next.velocity[z,3] += next.species_w[z,sp]*(m.mass[sp]*ns[z,sp]/rho[z])
            newmass += m.mass[sp]*exp(next.logns[z,sp])
        end
        next.logrho[z] = log(newmass)
        for i in 1:2
            next.velocity[z,i] = s.velocity[z,i] - dt*w*gradient[k,i+1] + dt*diffusion[k,i+1]
        end
        heat = zero(T)
        if m.use_stress_heat
            nt = exp(log(sum(view(ns,z,:))))
            east, north, up = gradient[k,2], gradient[k,3], gradient[k,4]
            heat = m.viscosity[k]*((m.gamma[k]-1)/(nt*kb) * (T(4)/3*up^2 + north^2 + east^2))
        end
        next.temperature[z] = s.temperature[z] - dt*(w*temp_grad[k] +
            (m.gamma[k]-1)*(s.temperature[z]*div_w)) + dt*temp_diff[k] + dt*heat
    end
    next
end

const _VERTICAL_EVOLVED = (:logrho, :logns, :velocity, :temperature, :logions, :species_w)

"""Advance the native Mars vertical RK4 split operator over one Fortran CFL time step.

`state` holds the eight major neutral species (CO₂, CO, O, N₂, O₂, Ar, He, N)
and four advected ion slots. The external full model only copies ion slots back
when ion advection is enabled. Rates and grid metrics are fixed during the step.
"""
function vertical_step!(state::VerticalState{T}, metrics::VerticalMetrics{T}, dt::T) where T
    work = VerticalWorkspace(T, length(state.temperature), size(state.logions,2))
    return vertical_step!(state, metrics, dt, work)
end

function vertical_step!(state::VerticalState{T}, metrics::VerticalMetrics{T}, dt::T,
                        work::VerticalWorkspace{T}) where T
    vertical_boundaries!(state,metrics)
    (; original,weighted,dz) = work
    for j in eachindex(dz)
        dz[j] = metrics.altitude[j+1] - metrics.altitude[j]
    end
    for field in _VERTICAL_EVOLVED
        copyto!(getfield(original,field),getfield(state,field))
        fill!(getfield(weighted,field),zero(T))
    end
    for stage in 1:4
        next = _vertical_stage!(state,metrics,dt,work)
        weight = stage in (2,3) ? T(2) : one(T)
        for field in _VERTICAL_EVOLVED
            data = getfield(state,field)
            accum = getfield(weighted,field)
            anchor = getfield(original,field)
            advanced = getfield(next,field)
            fraction = stage == 3 ? one(T) : T(0.5)
            for i in eachindex(data)
                delta = advanced[i] - data[i]
                accum[i] += weight*delta
                data[i] = stage == 4 ? anchor[i] + (one(T)/6)*accum[i] : anchor[i] + fraction*delta
            end
        end
        vertical_boundaries!(state,metrics)
    end
    state
end
