# Delta-Eddington visible and hemispheric infrared two-stream solvers.
# Equations and layer numbering follow GFLUXV, GFLUXI, DSOLVER and DTRIDGL in Mars.f90.
function two_stream_amplitudes(γ, exponent, cp, cm, cp_top, cm_top, top, bottom, albedo)
    n = length(γ)
    ep = exp.(exponent)
    em = 1 ./ ep
    e1, e2 = ep .+ γ .* em, ep .- γ .* em
    e3, e4 = γ .* ep .+ em, γ .* ep .- em
    a, b, c, d = ntuple(_ -> zeros(2n), 4)
    b[1], c[1], d[1] = γ[1]+1, γ[1]-1, top-cm_top[1]
    for j in 1:n-1
        i = 2j
        a[i] = (e1[j]+e3[j])*(γ[j+1]-1)
        b[i] = (e2[j]+e4[j])*(γ[j+1]-1)
        c[i] = 2*(1-γ[j+1]^2)
        d[i] = (γ[j+1]-1)*(cp_top[j+1]-cp[j]) + (1-γ[j+1])*(cm[j]-cm_top[j+1])
        a[i+1] = 2*(1-γ[j]^2)
        b[i+1] = (e1[j]-e3[j])*(1+γ[j+1])
        c[i+1] = (e1[j]+e3[j])*(γ[j+1]-1)
        d[i+1] = e3[j]*(cp_top[j+1]-cp[j]) + e1[j]*(cm[j]-cm_top[j+1])
    end
    a[end], b[end] = e1[end]-albedo*e3[end], e2[end]-albedo*e4[end]
    d[end] = bottom-cp[end]+albedo*cm[end]
    a[end] /= b[end]
    d[end] /= b[end]
    for j in 2n-1:-1:1
        x = 1/(b[j]-c[j]*a[j+1])
        a[j] *= x
        d[j] = (d[j]-c[j]*d[j+1])*x
    end
    for j in 2:2n
        d[j] -= a[j]*d[j-1]
    end
    return (d[1:2:end] .+ d[2:2:end], d[1:2:end] .- d[2:2:end])
end

function visible_two_stream(depth, layer_tau, tau_half, scatter, asymmetry, μ, solar, albedo, max_tau)
    n = length(depth)
    scale = 1 .- scatter .* asymmetry.^2
    ω, g, Δτ = scatter .* (1 .- asymmetry.^2) ./ scale, asymmetry ./ (1 .+ asymmetry), depth .* scale
    τ = zeros(n+1)
    τ[1] = layer_tau[1]*scale[1]
    half = zeros(2n+2)
    half[2] = tau_half[2]*scale[1]
    half[3] = tau_half[2]+(tau_half[3]-tau_half[2])*scale[1]
    for j in 1:n
        τ[j+1] = τ[j]+Δτ[j]
        k = 2(j+1)
        half[k] = τ[j+1]
        if j < n
            half[k+1] = half[k]+(tau_half[k+1]-tau_half[k])*scale[j]
        end
    end
    g1 = (sqrt(3.0)*0.5) .* (2 .- ω .* (1 .+ g))
    g2 = (sqrt(3.0) .* ω .* 0.5) .* (1 .- g)
    g3 = 0.5 .* (1 .- sqrt(3.0) .* g .* μ)
    λ = sqrt.(g1.^2 .- g2.^2)
    γ = (g1 .- λ) ./ g2
    denom = λ.^2 .- 1/μ^2
    replace!(denom, 0.0 => 1e-10)
    am = solar .* ω .* ((1 .- g3) .* (g1 .+ 1/μ) .+ g2 .* g3) ./ denom
    ap = solar .* ω .* (g3 .* (g1 .- 1/μ) .+ g2 .* (1 .- g3)) ./ denom
    trans = exp.(-τ ./ μ)
    bottom = albedo*μ*solar*exp(-min(layer_tau[end],max_tau)/μ)
    x1, x2 = two_stream_amplitudes(γ, min.(max_tau,λ .* Δτ),
        ap .* trans[2:end], am .* trans[2:end], ap .* trans[1:end-1], am .* trans[1:end-1], 0., bottom, albedo)
    up, down = zeros(n), zeros(n)
    for j in 1:n
        optical_mid = half[2j+1]
        ep = exp(min(max_tau, λ[j]*(optical_mid-half[2j])))
        em = 1/ep
        mid = j == n ? min(optical_mid,max_tau) : optical_mid
        up[j] = x1[j]*ep+γ[j]*x2[j]*em+ap[j]*exp(-mid/μ)
        down[j] = x1[j]*ep*γ[j]+x2[j]*em+am[j]*exp(-mid/μ)
        down[j] += μ*solar*exp(-min(mid,max_tau)/μ)
    end
    return up, down
end

function infrared_two_stream(depth, τ, ω, g, level_B, μ, albedo, btop, bsurf, max_tau)
    n = length(depth)
    α = sqrt.((1 .- ω) ./ (1 .- ω .* g))
    λ = α .* (1 .- ω .* g) ./ μ
    γ = (1 .- α) ./ (1 .+ α)
    term = μ ./ (1 .- ω .* g)
    b0 = level_B[2:2:2n]
    b1 = [(level_B[min(2j+2,2n+1)]-b0[j])/depth[j] for j in 1:n]
    cp = b0 .+ b1 .* depth .+ b1 .* term
    cm = b0 .+ b1 .* depth .- b1 .* term
    x1, x2 = two_stream_amplitudes(γ,min.(max_tau,λ .* depth),cp,cm,b0 .+ b1 .* term,
                                   b0 .- b1 .* term,btop,bsurf,albedo)
    up, down = zeros(n), zeros(n)
    for j in 1:n
        Δτ = j == n ? depth[j] : τ[2j+1]-τ[2j]
        ep = exp(min(λ[j]*Δτ,max_tau))
        em = 1/ep
        cp_mid, cm_mid = b0[j]+b1[j]*Δτ+b1[j]*term[j], b0[j]+b1[j]*Δτ-b1[j]*term[j]
        up[j] = (x1[j]*ep+γ[j]*x2[j]*em+cp_mid)*pi
        down[j] = (x1[j]*ep*γ[j]+x2[j]*em+cm_mid)*pi
    end
    return up, down
end
