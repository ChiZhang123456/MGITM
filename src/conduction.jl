# dpawlows/MGITM src/calc_conduction.f90 at 278544ca392c, transformed to SI
# array arguments for a single radial column. Inputs and output retain the
# quantity units of the caller (temperature or a wind component).

"""Implicit spherical diffusion increment, with fixed lower value and zero upper gradient.

`quantity`, `radius`, diffusivity `diffusion`, and the factor `capacity` include
one ghost cell on each side; `altitude` includes two. The result spans physical
cells and already includes the duration `dt`.
"""
function radial_conduction(altitude, radius, quantity, diffusion, capacity, dt::T) where T<:AbstractFloat
    h = length(quantity)
    length(altitude) == h+2 && length(radius) == length(diffusion) == length(capacity) == h ||
        throw(DimensionMismatch("Conduction column arrays disagree"))
    h >= 4 || throw(ArgumentError("At least two physical cells required"))
    # Upstream zeroes the gradient-of-diffusivity contribution (dl) before
    # assembling the linear system, including for variable diffusivity.
    cp, dp = zeros(T,h), zeros(T,h)
    dp[1] = quantity[1]
    for j in 2:h-1
        up = altitude[j+2]-altitude[j+1]
        down = altitude[j+1]-altitude[j]
        r = up/down
        r2 = radius[j]^2
        m = dt/(capacity[j]*r2)
        c = (diffusion[j]*r2)/(T(0.5)*(down*up+up*up))
        a = c*r
        b = -1/m - c*(1+r)
        denominator = b-cp[j-1]*a
        cp[j] = c/denominator
        dp[j] = (-quantity[j]/m-dp[j-1]*a)/denominator
    end
    # The last row enforces new[h-1] - new[h] = 0.
    top = -dp[h-1]/(-1-cp[h-1])
    delta = similar(quantity,h-2)
    for j in h-1:-1:2
        top = dp[j] - cp[j]*top
        delta[j-1] = top-quantity[j]
    end
    delta
end

function handle_conduction!(input::IO, output::IO=input)
    n, bits = read!(input, Vector{Int32}(undef,2))
    n >= 2 && bits in (32,64) || error("Invalid conduction request")
    T = bits == 32 ? Float32 : Float64
    values(count) = T.(read!(input, Vector{Float64}(undef,count)))
    dt = T(read(input, Float64))
    delta = radial_conduction(values(n+4),values(n+2),values(n+2),values(n+2),values(n+2),dt)
    write(output, Float64.(delta))
    flush(output)
end
