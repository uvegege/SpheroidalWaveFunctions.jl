# Second-kind radial functions. σ = 1 for prolate, -1 for oblate.
# Use the Neumann expansion outside ξ = 2 and continue the solution
# inwards (Kirby, Comput. Phys. Commun., 2010). The same equation applies
# to both geometries.

# Ratios of successive terms of Fmn, without forming large factorials.
# Use the forward fraction up to the modal degree, then the minimal tail.
function neumann_weights(m, n, c, σ, λ)
    v = isodd(n - m) ? 1 : 0
    p = div(n - m, 2)
    N = p + 64 + ceil(Int, c)
    γ² = σ * c^2
    ratios = zeros(N)
    ratio = 0.0
    for i in 1:p
        r = 2i - 2 + v
        ratio = αᵣ(m, r, γ²) / (λ - βᵣ(m, r, γ²) - γᵣ(m, r, γ²)*ratio)
        ratios[i] = inv(ratio)
    end
    ratio = 0.0
    for i in N:-1:p+1
        r = 2i + v
        ratio = -γᵣ(m, r, γ²) / (βᵣ(m, r, γ²) - λ + αᵣ(m, r, γ²)*ratio)
        ratios[i] = ratio
    end
    for i in eachindex(ratios)
        r = 2i + v
        ratios[i] *= (2m+r) * (2m+r-1) / (r*(r-1))
    end

    term = F = magnitude = 1.0
    for ratio in ratios
        term *= ratio
        F += term
        magnitude += abs(term)
    end
    return ratios, (-1)^p / F, magnitude / abs(F)
end

# Propagate weighted yₗ and yₗ₋₁ together. Test both the derivative and
# the value, including cancellation in the normalization.
function radial2_neumann(m, n, c, σ, ξ, weights)
    ratios, scale, condition = weights
    condition <= 64 || return nothing
    z = c * ξ
    isfinite(z) || throw(OverflowError("cξ exceeds Float64 range"))
    l = m + mod(n-m, 2)
    y = sphericalbessely(l, z)
    prev = l == 0 ? sin(z)/z : sphericalbessely(l-1, z)
    S = dS = magnitude = tail = 0.0
    for i in eachindex(ratios)
        dy = prev - (l+1)/z*y
        S += y
        dS += dy
        magnitude += abs(y) + abs(dy)
        if i > length(ratios)-8
            tail += abs(y) + abs(dy)
        end
        ratio = -ratios[i]
        prev = ratio * ((2l+1)/z*y - prev)
        y = (2l+3)/z*prev - ratio*y
        l += 2
    end
    norm = abs(S) + abs(dS)
    if !(0 < norm < Inf && tail <= eps(Float64)*norm && magnitude <= 64*norm)
        return nothing
    end
    factor = scale * (1 - σ/ξ^2)^(m/2)
    R = factor * S
    dR = factor * (c*dS + m*σ*S/(ξ*(ξ^2-σ)))
    return isfinite(R) && isfinite(dR) ? (R, dR) : nothing
end

# Independent outer data when the weighted sum is ill-conditioned.
# sqrt(z²-σc²) (R₁+iR₂) = (-i)^(n+1) exp(iz) Σ aⱼ/zʲ, z = cξ.
function radial2_far(m, n, c, σ, λ, ξ)
    q = σ*c^2
    z = max(c*ξ, 64.0, 5c, abs(q-λ)/2, cbrt(2c^2*m^2))
    terms = zeros(ComplexF64, 33)
    terms[1] = 1
    for _ in 1:6
        F = 1.0 + 0.0im
        dF = 0.0 + 0.0im
        for j in 0:31
            s = j*(j+1)*terms[j+1]
            power = 1.0
            for k in 0:div(j, 2)
                s += (q-λ + k*(1-m^2))*power*terms[j-2k+1]
                power *= q/z^2
            end
            term = s / (2im*(j+1)*z)
            terms[j+2] = term
            F += term
            dF -= (j+1)*term/z
        end
        if maximum(abs, @view terms[end-3:end]) < eps(Float64)*abs(F)
            P = z^2 - q
            phase = (-im)^(n+1) * cis(z) / sqrt(P)
            return z/c, imag(phase*F), c*imag(phase*(dF + (im-z/P)*F))
        end
        z *= 2
    end
    error("Could not resolve the exterior radial expansion")
end

# Taylor coefficients at x from P²R″ + 2xP R′ + ((c²x²-λ)P-σm²)R = 0.
function radial2_series!(a, m, c, σ, λ, x, P, R, dR, h)
    A = (P*P, 4x*P, 4x*x+2P, 4x, 1.0)
    B = (2x*P, 4x*x+2P, 6x, 2.0)
    q = c*c
    b = σ*q-λ
    C = (q*A[1]+b*P, q*A[2]+2b*x, q*A[3]+b, q*A[4], q)
    A = (A[1], h*A[2], h^2*A[3], h^3*A[4], h^4)
    B = (h*B[1], h^2*B[2], h^3*B[3], h^4*B[4])
    C = (h^2*C[1], h^3*C[2], h^4*C[3], h^5*C[4], h^6*C[5])
    a[1], a[2] = R, h*dR
    @inbounds for i in 0:length(a)-3
        s = -σ*m*m*h^2*a[i+1]
        for j in 0:min(i, 4)
            k = i-j
            s += C[j+1]*a[k+1]
            j < 4 && (s += B[j+1]*(k+1)*a[k+2])
            j > 0 && (s += A[j+1]*(k+2)*(k+1)*a[k+3])
        end
        a[i+3] = -s/(A[1]*(i+2)*(i+1))
    end
end

function radial2_pair(a, h, step)
    R, dR = a[end], 0.0
    for j in length(a)-1:-1:1
        dR = h*dR + R
        R = h*R + a[j]
    end
    return R, dR/step
end

# Process points in descending order. Use distance from the singularity
# as independent variable in the prolate case.
function radial2_values!(values, m, n, c, σ, λ, ξs, order)
    isempty(order) && return values
    isfinite(c) && c > 0 || throw(DomainError(c, "R₂ requires c > 0"))
    ξmin, ξmax = Float64(ξs[last(order)]), Float64(ξs[first(order)])
    isfinite(ξmax) || throw(DomainError(ξmax, "Require a finite radial coordinate"))
    if !(σ == 1 ? ξmin > 1 : ξmin >= 0)
        throw(DomainError(ξmin, "Require finite ξ > 1 (prolate) or ξ ≥ 0 (oblate)"))
    end
    weights = neumann_weights(m, n, c, σ, λ)
    i = 1
    while i <= length(order) && ξs[order[i]] >= 2
        j = order[i]
        if i > 1 && ξs[j] == ξs[order[i-1]]
            values[j] = values[order[i-1]]
            i += 1
            continue
        end
        pair = radial2_neumann(m, n, c, σ, Float64(ξs[j]), weights)
        isnothing(pair) && break
        values[j] = pair
        i += 1
    end
    i > length(order) && return values

    pair = ξs[order[i]] >= 2 ? nothing : radial2_neumann(m, n, c, σ, 2.0, weights)
    if isnothing(pair)
        # Far points can be evaluated directly at their own argument.
        # Avoid marching across a large empty gap in a sparse array.
        while true
            ξ = Float64(ξs[order[i]])
            x, R, dR = radial2_far(m, n, c, σ, λ, ξ)
            x > nextfloat(ξ) && break
            values[order[i]] = (R, dR)
            i += 1
            i > length(order) && return values
        end
    else
        x, (R, dR) = 2.0, pair
    end
    isfinite(x) || throw(OverflowError("Exterior radius exceeds Float64 range"))
    offset = σ == 1 ? 1.0 : 0.0
    t = x - offset
    a = zeros(33)
    while i <= length(order)
        x = t + offset
        P = σ == 1 ? t*(t+2) : 1+t*t
        step = min((σ == 1 ? t : sqrt(P))/5, 1/c)
        radial2_series!(a, m, c, σ, λ, x, P, R, dR, step)
        # Last four terms estimate local truncation for R and step*R′.
        magnitude = abs(R) + step*abs(dR)
        h = min(step, t-(ξmin-offset))
        while true
            ratio = h/step
            tail = 0.0
            for j in length(a):-1:length(a)-3
                tail = ratio*tail + j*abs(a[j])
            end
            tail *= ratio^(length(a)-5)
            isfinite(tail) || error("Radial Taylor coefficients outside Float64 range")
            tail <= 8eps(Float64)*magnitude && break
            h /= 2
        end
        next = t-h
        while i <= length(order) && Float64(ξs[order[i]])-offset >= next
            j = order[i]
            pair = radial2_pair(a, ((Float64(ξs[j])-offset)-t)/step, step)
            all(isfinite, pair) || throw(OverflowError("R₂ or its derivative exceeds Float64 range"))
            values[j] = pair
            i += 1
        end
        i > length(order) && break
        next < t || error("Radial Taylor step below Float64 resolution")
        R, dR = radial2_pair(a, (next-t)/step, step)
        t = next
    end
    return values
end

function radial2_selected(m, n, c, σ, λ, ξs::AbstractArray)
    xs = vec(ξs)
    values = Vector{Tuple{Float64, Float64}}(undef, length(xs))
    radial2_values!(values, m, n, Float64(c), σ, λ, xs, sortperm(xs; rev=true))
    return reshape(values, size(ξs))
end

function radial2_selected(m, n, c, σ, λ, ξ)
    values = Vector{Tuple{Float64, Float64}}(undef, 1)
    radial2_values!(values, m, n, Float64(c), σ, λ, (ξ,), 1:1)
    return values[1]
end