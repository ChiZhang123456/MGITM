"""Scaled-pivot LU in the operation order of M-GITM's small NLTE band solve."""
function nlte_scaled_solve(coefficients, forcing)
    a, rhs = copy(coefficients), copy(forcing)
    n = length(rhs)
    inverse_scale = vec(1.0 ./ maximum(abs, a; dims=2))
    all(isfinite, inverse_scale) || error("singular NLTE isotope matrix")
    pivots = zeros(Int, n)
    for j in 1:n
        for i in 1:j-1
            for k in 1:i-1
                a[i,j] -= a[i,k] * a[k,j]
            end
        end
        pivot, largest = j, 0.0
        for i in j:n
            for k in 1:j-1
                a[i,j] -= a[i,k] * a[k,j]
            end
            magnitude = inverse_scale[i] * abs(a[i,j])
            if magnitude >= largest
                pivot, largest = i, magnitude
            end
        end
        if j != pivot
            a[j,:], a[pivot,:] = a[pivot,:], a[j,:]
            inverse_scale[pivot] = inverse_scale[j]
        end
        pivots[j] = pivot
        a[j,j] == 0.0 && (a[j,j] = 1e-20)
        if j < n
            a[j+1:end, j] .*= 1.0/a[j,j]
        end
    end
    for i in 1:n
        k = pivots[i]
        v, rhs[k] = rhs[k], rhs[i]
        for j in 1:i-1
            v -= a[i,j] * rhs[j]
        end
        rhs[i] = v
    end
    for i in n:-1:1
        v = rhs[i]
        for j in i+1:n
            v -= a[i,j] * rhs[j]
        end
        rhs[i] = v / a[i,i]
    end
    return rhs
end

function nlte_row_ratios(a, x, diagonal)
    n = length(x)
    result = zeros(n)
    for i in 1:n, j in 1:n
        result[i] += a[i,j]*x[j]/diagonal[j]
    end
    result
end

"""
    nlte_band_radiances(wavenumbers, surface_temperature, source, emission,
                       boundary_radiation, transfer, coupling)

Eliminate the four fundamental isotope bands and optional 626 hot band in the
order used by the upstream CZALU solver. The two altitude endpoints use the
upstream lower Planck radiance and upper extrapolation boundary conditions.
"""
function nlte_band_radiances(wavenumbers, surface_temperature, source, emission,
                             boundary_radiation, transfer, coupling)
    nz, nb = size(source)
    nb in (4,5) || throw(ArgumentError("expected four or five NLTE bands"))
    interior = 2:nz-1
    matrices = [(-emission[interior,b] .* transfer[interior,interior,b]) for b in 1:nb]
    for matrix in matrices, i in axes(matrix,1)
        matrix[i,i] += 1.0
    end
    vectors = [source[interior,b] .+ emission[interior,b].*boundary_radiation[interior,b] for b in 1:nb]
    d = copy(coupling[interior,:,:])
    order = nb == 5 ? [5,2,3,4] : [2,3,4]
    present = trues(nb)
    for q in order
        present[q] = false
        for b in findall(present)
            diagonal = d[:,b,q]
            vectors[b] = nlte_row_ratios(matrices[q], vectors[b], diagonal) .+ vectors[q]
            block = (matrices[q] .* permutedims(1.0 ./ diagonal)) * matrices[b]
            for i in axes(block,1)
                block[i,i] -= d[i,q,b]
            end
            matrices[b] = block
            for c in findall(present)
                b == c && continue
                d[:,b,c] = nlte_row_ratios(matrices[q], d[:,b,c], diagonal) .+ d[:,q,c]
            end
        end
    end
    solved = falses(nb)
    radiance = zeros(nz, nb)
    for b in [1; reverse(order)]
        rhs = copy(b == 5 ? source[interior,5] : vectors[b])
        for c in findall(solved)
            rhs .+= d[:,b,c] .* radiance[interior,c]
        end
        radiance[interior,b] = nlte_scaled_solve(matrices[b], rhs)
        nu = wavenumbers[b]
        radiance[1,b] = 1.191043934e-5 * nu^3 / exp(1.43876866 * nu / surface_temperature)
        radiance[nz,b] = 2.0*radiance[nz-1,b] - radiance[nz-2,b]
        solved[b] = true
    end
    fundamental = zeros(nz)
    hotband = zeros(nz)
    for i in interior
        for j in interior
            fundamental[i] += transfer[i,j,1] * radiance[j,1]
            if nb == 5
                hotband[i] += transfer[i,j,5] * radiance[j,5]
            end
        end
        fundamental[i] += boundary_radiation[i,1]
        if nb == 5
            hotband[i] += boundary_radiation[i,5]
        end
    end
    return radiance, fundamental, hotband
end

function read_nlte_populations(io)
    nz, nb, scheme = (Int(read(io, Int32)) for _ in 1:3)
    3 <= nz <= 1000 && nb in (4,5) && scheme in (13,15) || error("invalid population dimensions")
    lower_temperature = read(io, Float64)
    array(dims...) = read!(io, Array{Float64}(undef, dims...))
    nu = array(nb)
    source, emission, boundary = (array(nz,nb) for _ in 1:3)
    transfer = array(nz,nz,nb)
    coupling = zeros(nz,nb,nb)
    for b in 1:nb, c in 1:nb
        if b != c
            coupling[:,b,c] = array(nz)
        end
    end
    radiance, fundamental, hot = nlte_band_radiances(nu, lower_temperature, source, emission, boundary, transfer, coupling)
    # Scheme 13 computes hot-band heating in the subsequent Einstein-rate closure.
    scheme == 13 && fill!(hot, 0.0)
    return radiance, fundamental, hot
end

function handle_nlte_populations!(io)
    radiance, fundamental, hot = read_nlte_populations(io)
    write(io, radiance, fundamental, hot)
    flush(io)
end
