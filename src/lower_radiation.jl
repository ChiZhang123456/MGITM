include("lower_two_stream.jl")

"""Interleave model centers and interfaces on the descending radiation grid (mbar, K, m)."""
function radiation_levels(p, t, z, ps, ts, layers)
    m = 2layers + 3
    pl, tl, zl = zeros(m), zeros(m), zeros(m)
    pl[2], tl[2], zl[2] = p[layers+1],t[layers+1],z[layers+1]
    zl[1] = (z[layers+1]+z[layers+2])/2
    zl[3] = (z[layers]+z[layers+1])/2
    pl[1] = exp(log(pl[2]) + (log(p[layers+2])-log(pl[2]))*(zl[1]-zl[2])/(z[layers+2]-zl[2]))
    tl[1] = tl[2]+(t[layers+2]-tl[2])*log(pl[1]/pl[2])/log(p[layers+2]/pl[2])
    for k in 4:2:m-1
        j = layers-div(k,2)+2
        pl[k], tl[k], zl[k] = p[j],t[j],z[j]
        if j > 1
            zl[k+1] = (z[j-1]+z[j])/2
        end
    end
    for k in 3:2:m-2
        pl[k] = exp(log(pl[k+1])+(log(pl[k-1])-log(pl[k+1]))*(zl[k]-zl[k+1])/(zl[k-1]-zl[k+1]))
        tl[k] = tl[k+1]+(tl[k-1]-tl[k+1])*log(pl[k]/pl[k+1])/log(pl[k-1]/pl[k+1])
    end
    pl[end], tl[end] = ps, ts
    pm, tm = copy(pl),copy(tl)
    pm[1],tm[1] = pl[1],tl[2]
    for k in 3:2:m-2
        pm[k+1],tm[k+1] = pl[k],tl[k]
    end
    return pl,tl,pm,tm
end

"""Conrath uniform-dust reference optical depths at the half-layer boundaries."""
function conrath_optical_depth(p, τ, ν, reference_p)
    pr = zeros(100)
    pr[1] = p[3]
    ratio = (5p[end]/pr[1])^(1/99)
    for i in 2:100
        pr[i] = ratio*pr[i-1]
    end
    norm = 0.
    k = 2
    while k <= 100 && pr[k] < reference_p
        norm += exp(ν*(1-reference_p/(0.5*(pr[k]+pr[k-1]))))*(pr[k]-pr[k-1])
        k += 1
    end
    norm += exp(ν*(1-reference_p/(0.5*(reference_p+pr[k-1]))))*(reference_p-pr[k-1])
    base = τ/norm
    τgrid = zeros(100)
    for i in 1:99
        lo, hi = pr[i],pr[i+1]
        q = if reference_p > hi
            base*exp(ν*(1-reference_p/(0.5*(hi+lo))))
        elseif reference_p >= lo
            base*(exp(ν*(1-reference_p/(0.5*(lo+reference_p))))*(reference_p-lo)+hi-reference_p)/(hi-lo)
        else
            base
        end
        τgrid[i+1] = τgrid[i]+q*(hi-lo)
    end
    result = zeros(length(p)+1)
    previous = 0.
    for k in 4:length(p)
        pk = max(p[k],pr[1])
        i = clamp(searchsortedlast(pr,pk),1,99)
        cumulative = τgrid[i]+(pk-pr[i])*(τgrid[i+1]-τgrid[i])/(pr[i+1]-pr[i])
        result[k] = cumulative-previous
        previous = cumulative
    end
    return result
end

# Upstream uses the last entry of the pressure table for the entire uppermost
# pressure interval. Keep its pressure search distinct from its temperature search.
function opacity_weights(p, t, pref, tref)
    it = clamp(searchsortedfirst(tref,t)-1,1,length(tref)-1)
    u = clamp((t-tref[it])/(tref[it+1]-tref[it]),0.,1.)
    lp = log10(p)
    ip = clamp(searchsortedfirst(pref,lp)-1,1,length(pref)-1)
    if lp > pref[end-1]
        ip, w = length(pref)-1, 1.
    else
        w = clamp((lp-pref[ip])/(pref[ip+1]-pref[ip]),0.,1.)
    end
    return it,ip,((1-w)*(1-u), w*(1-u), w*u, (1-w)*u)
end

"""Correlated-k optical depths, aerosol scattering and asymmetry for one spectral band."""
function band_optics(pl, dust, weights, table, qext, qscat, asymmetry, rayleigh,
                     reference_q, cmk, cutoff, visible)
    m, ng = length(pl),size(table,3)
    n = div(m-1,2)
    half_depth = zeros(m+1,ng)
    ray = zeros(m+1)
    aerosol = zeros(m+1)
    depth, scattering, asym = zeros(n,ng),zeros(n,ng),zeros(n,ng)
    layers, cumulative = zeros(n+1,ng),zeros(m,ng)
    first_gauss = ng
    for k in 2:m
        ray[k] = rayleigh*(pl[k]-pl[k-1])
        aerosol[k] = dust[k]*qext/reference_q
        half_depth[k,ng] = aerosol[k]+ray[k]
    end
    for g in ng-1:-1:1
        total_gas = 0.
        for k in 2:m
            it,ip,w = weights[k]
            absorption = w[1]*table[it,ip,g]+w[2]*table[it,ip+1,g]+
                         w[3]*table[it+1,ip+1,g]+w[4]*table[it+1,ip,g]
            τgas = cmk*(pl[k]-pl[k-1])*absorption
            total_gas += τgas
            half_depth[k,g] = τgas+ray[k]+aerosol[k]
        end
        total_gas < cutoff && break
        first_gauss = g
    end
    for g in first_gauss:ng
        for j in 1:n
            k = 2j+1
            dt = half_depth[k,g]+half_depth[k+1,g]
            τref = (dust[k]+dust[k+1])/reference_q
            τray = ray[k]+ray[k+1]
            if visible
                scattering[j,g] = (qscat*τref+τray*0.9999)/dt
                asym[j,g] = (asymmetry*qscat*τref)/(τray+qscat*τref)
            else
                scattering[j,g] = dt > 1e-9 ? qscat*τref/dt : 0.
                dt = max(dt,1e-9)
                asym[j,g] = aerosol[k] > 0 ? asymmetry : 0.
            end
            depth[j,g] = dt
            layers[j+1,g] = layers[j,g]+dt
        end
        for k in 2:m
            cumulative[k,g] = cumulative[k-1,g]+half_depth[k,g]
        end
    end
    return (; first_gauss,depth,scattering,asym,layers,cumulative)
end

function lower_band_fluxes(pl,tl,dust,weights,visible,data,constants)
    n = div(length(pl)-1,2)
    net,up_sum,down_sum = zeros(n),zeros(n),zeros(n)
    μ, albedo, μir, max_tau, cmk, cutoff, reference_q, gauss = constants
    if visible && μ < 1e-5
        return net,up_sum,down_sum
    end
    for band in eachindex(data.extinction)
        o = band_optics(pl,dust,weights,view(data.table,:,:,band,:),data.extinction[band],data.scattering[band],
                        data.asymmetry[band],data.rayleigh[band],reference_q,cmk,cutoff,visible)
        ng = length(gauss)
        f0 = data.zero_weight[band]
        zeroweight = f0
        if f0 < 0.99
            for g in 1:o.first_gauss-1
                zeroweight += (1-f0)*gauss[g]
            end
        end
        first_bin = f0 < 0.99 ? o.first_gauss : ng
        level_B = visible ? Float64[] : [data.planck[band,trunc(Int,t*10-499)] for t in tl]
        for g in first_bin:ng
            depth, τ, ω, asym = view(o.depth,:,g),view(o.cumulative,:,g),view(o.scattering,:,g),view(o.asym,:,g)
            if visible
                up,down = visible_two_stream(depth,view(o.layers,:,g),τ,ω,asym,μ,data.solar[band],albedo,max_tau)
                spacing = 1.
            else
                τtop = depth[1]*pl[2]/(pl[4]-pl[2])
                up,down = infrared_two_stream(depth,τ,ω,asym,level_B,μir,.04,
                    (1-exp(-τtop/μir))*level_B[2],(1-.04)*level_B[end],max_tau)
                spacing = data.bandwidth[band]
            end
            gw = g == ng ? zeroweight : gauss[g]
            remaining = g == ng ? 1. : 1-f0
            for j in 1:n
                net[j] += (up[j]-down[j])*spacing*gw*remaining
                up_sum[j] += up[j]*spacing*gw*remaining
                down_sum[j] += down[j]*spacing*gw*remaining
            end
        end
    end
    return net,up_sum,down_sum
end

"""Compute the uniform-dust lower-atmosphere correlated-k heating and surface exchange."""
function lower_radiation(state, tables)
    (; layers,p,t,z,gravity,s)=state
    τdust, ν, reference_p, _, _, pghost_pa, ts, tsub, core, μ, albedo,
        inertia, year_s, day_s, stefan, cpco2, p_long, cmk, cutoff, μir, max_tau = s
    ps = pghost_pa*0.01
    pl,tl,pm,tm = radiation_levels(p,t,z,ps,ts,layers)
    dust = conrath_optical_depth(pl,τdust,ν,reference_p)
    weights = [opacity_weights(pm[k],tm[k],tables.pref,tables.tref) for k in eachindex(pl)]
    constants = (μ,albedo,μir,max_tau,cmk,cutoff,tables.vis.extinction[6],tables.gauss)
    fvn, fvu, fvd = lower_band_fluxes(pl,tl,dust,weights,true,tables.vis,constants)
    fin, fiu, fid = lower_band_fluxes(pl,tl,dust,weights,false,tables.ir,constants)
    rate = zeros(layers,4)
    for j in 3:layers
        k = layers+1-j
        if p[k] > tables.xlte_p[1]
            correction = 1.
        else
            i = clamp(something(findlast(x -> p[k] <= x,tables.xlte_p),1),1,length(tables.xlte_p)-1)
            correction = tables.xlte_factor[i]+(tables.xlte_factor[i+1]-tables.xlte_factor[i])*
                log(p[k]/tables.xlte_p[i])/log(tables.xlte_p[i+1]/tables.xlte_p[i])
        end
        l = j+1
        denominator = cpco2*100*(pl[2l+1]-pl[2l-1])
        vis = (fvn[l]-fvn[l-1])*(-gravity[k])/denominator
        ir = (fin[l]-fin[l-1])*(-gravity[k])/denominator
        ir = p[k] > p_long*0.01 ? ir : 0.
        rate[k,:] .= (vis/correction+ir,vis,vis/correction,ir)
    end
    dsub = -2*pi/sqrt(year_s*day_s)*(tsub-ts)+2*pi/year_s*(core-tsub)
    dsurface = 1/(0.5*inertia*sqrt(day_s/pi))*(fvd[end]*(1-albedo)+fid[end]-stefan*ts^4)+
               2*pi/day_s*(tsub-ts)
    surface = [ps,dsurface,dsub,fid[end],fvd[end],t[1],layers+1,pl[end],p[50]]
    return (; surface,rate,pl,tl,dust, fvn,fin,fvu,fvd,fiu,fid)
end

function read_lower_radiation(io)
    nz,layers = Int.(read!(io,zeros(Int32,2)))
    1 < layers && layers+2 <= nz && nz >= 50 || error("invalid lower-atmosphere grid")
    arr(dims...) = read!(io,Array{Float64}(undef,dims...))
    s = arr(21)
    t,p,z,gravity = ntuple(_ -> arr(nz),4)
    xlte_p,xlte_factor,tref,pref = arr(37),arr(37),arr(7),arr(51)
    exv,scv,gv,rv,sol,fv = ntuple(_ -> arr(7),6)
    exi,sci,gi,dw,fi = ntuple(_ -> arr(5),5)
    gauss, planck = arr(17),arr(5,8501)
    vis = (extinction=exv,scattering=scv,asymmetry=gv,rayleigh=rv,solar=sol,zero_weight=fv,table=arr(7,51,7,17))
    ir = (extinction=exi,scattering=sci,asymmetry=gi,rayleigh=zeros(5),bandwidth=dw,zero_weight=fi,
          planck,table=arr(7,51,5,17))
    return lower_radiation((;layers,p,t,z,gravity,s),(;xlte_p,xlte_factor,tref,pref,gauss,vis,ir))
end

function handle_lower_radiation!(io)
    r = read_lower_radiation(io)
    write(io,r.surface)
    for j in axes(r.rate,1)
        write(io,r.rate[j,:])
    end
    flush(io)
end
