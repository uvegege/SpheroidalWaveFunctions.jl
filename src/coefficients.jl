"""
    compute_dr2_mix(m, n, c, λ, max_terms=60 + div(n - m, 2) + round(Int, abs(c)))

Compute the expansion coefficients dᵣ for the spheroidal wave function using a mixed method.

Combines backward and forward recursion to compute the expansion coefficients in the
Legendre function expansion. The coefficients satisfy a three-term recurrence relation.

# Arguments
- `m::Integer`: azimuthal order
- `n::Integer`: mode number
- `c::Number`: spheroidal parameter
- `λ::Number`: characteristic value
- `max_terms::Int`: maximum number of expansion terms before tail trimming

# Returns
- Vector of normalized expansion coefficients dᵣ

# Method
Uses backward recursion from the tail and forward recursion from the start, joining
at an optimal point to maintain numerical stability, then trims negligible tail terms.
"""
function compute_dr2_mix(m, n, c, λ, max_terms = 60 + div(n - m, 2) + round(Int, abs(c)))

    γ² = real(first(promote(c, 0.0))^2)
    is_even = iseven(n - m)
    dr = zeros(max_terms)
    r_values = is_even ? (0:2:2*(max_terms-1)) : (1:2:2*max_terms-1)

    if iszero(γ²)
        dr[div(n - m, 2) + 1] = 1.0
        x = compute_normalization_sum(dr, r_values, m, is_even)
        s = compute_normalization_constant(m, n, is_even) / x
        dr .*= s
        return dr[1:div(n - m, 2) + 1]
    end

    # March from the recessive tail to the first local maximum in the
    # orthonormal Legendre basis. The squared norm ratio is αᵣ₋₂ / γᵣ.
    point = 1
    dr[end] = 1.0
    α = 0.0
    for i in max_terms:-1:2
        r = r_values[i]
        γ = γᵣ(m, r, γ²)
        next = i == max_terms ? 0.0 : dr[i+1]
        previous = -((βᵣ(m, r, γ²) - λ)*dr[i] + α*next)/γ
        α = αᵣ(m, r-2, γ²)
        if abs(γ)*previous^2 <= abs(α)*dr[i]^2
            point = i
            break
        end
        dr[i-1] = previous
        if abs(previous) > 1e100
            for k in i-1:max_terms
                dr[k] *= 1e-100
            end
        end
    end

    # Match the forward solution to the stored tail without dividing
    # by any intermediate coefficient (it may be close to zero).
    if point > 1
        tail = dr[point]
        dr[1] = 1.0
        for i in 1:point-1
            r = r_values[i]
            previous = i == 1 ? 0.0 : dr[i-1]
            dr[i+1] = -((βᵣ(m, r, γ²) - λ)*dr[i] + γᵣ(m, r, γ²)*previous)/αᵣ(m, r, γ²)
            if abs(dr[i+1]) > 1e100
                for k in 1:i+1
                    dr[k] *= 1e-100
                end
            end
        end
        scale = tail / dr[point]
        for i in 1:point-1
            dr[i] *= scale
        end
        dr[point] = tail
    end

    # In the oblate equatorial barrier the Legendre sum at zero can
    # lose all significant digits. Match before the first oscillation.
    η = γ² < 0 ? equatorial_limit(m, abs(c), λ) : 0.0
    if η > 0
        target = first(maclaurin_pair(m, n, γ², λ, η))
        value = legendre_value(m, n, dr, η)
        dr .*= target/value
    else
        x = compute_normalization_sum(dr, r_values, m, is_even)
        dr .*= compute_normalization_constant(m, n, is_even)/x
    end
    return trim_dr_tail(dr, m, n)
end

function trim_dr_tail(dr, m, n; guard_terms=3)
    minimum_terms = div(n - m, 2) + 1
    length(dr) <= minimum_terms + guard_terms && return dr
    return dr[1:end-guard_terms]
end

"""
    compute_normalization_sum(dr, r_values, m, is_even)

Compute the normalization sum for the expansion coefficients.

# Arguments
- `dr::Vector`: expansion coefficients
- `r_values::Range`: range of r indices
- `m::Integer`: azimuthal order
- `is_even::Bool`: true if (n-m) is even

# Returns
- Normalization sum value
"""
function compute_normalization_sum(dr, r_values, m, is_even)
    x = 0.0
    a = 1.0
    for (i, r) in enumerate(r_values)
        if is_even
            if r > 0
                a *= (-(2*m + r - 1) * (2*m + r)) / (4 * (m + r/2) * (r/2))
            else
                a = expr_1(m) # factorial(2m) / factorial(m)
            end
        else
            if r > 1
                a *= (-(2*m + r) * (2*m + r + 1)) / (4 * (m + (r+1)/2) * ((r-1)/2))
            else
                a = expr_2(m) # factorial(2m + 2) / (2 * factorial(m + 1))
            end
        end
        x += dr[i] * a
    end
    return x
end

"""
    compute_normalization_constant(m, n, is_even)

Compute the normalization constant based on the parity of (n-m).

# Arguments
- `m::Integer`: azimuthal order
- `n::Integer`: mode number
- `is_even::Bool`: true if (n-m) is even

# Returns
- Normalization constant
"""
function compute_normalization_constant(m, n, is_even)
    if is_even
        return (-1)^((n-m) ÷ 2) * expr_3(m, n)
    else
        return (-1)^((n-m-1) ÷ 2) * expr_4(m, n)
    end
end

"""
    compute_c2k(m, n, dr)

Expand each Legendre polynomial in powers of 1-x². Accumulate the
normalized terms directly, without forming separate Pochhammer products.
"""
function compute_c2k(m, n, dr)
    parity = mod(n-m,2)
    c2k = zeros(length(dr))
    weight = 1.0
    for i in 1:m
        weight *= 2*i-1
    end
    parity == 1 && (weight *= 2*m+1)
    for j in 0:length(dr)-1
        r = 2*j+parity
        term = dr[j+1]*weight
        c2k[1] += term
        for k in 1:j
            term *= (k-1-j)*(m+j+parity+k-0.5)/(k*(m+k))
            c2k[k+1] += term
        end
        weight *= (2*m+r+1)*(2*m+r+2)/((r+1)*(r+2))
    end
    return c2k
end

# Expand S = t^(m/2) x^v Σ c₂ₖ t^k about the pole, t = 1 - x².
# The angular equation determines all coefficients up to a common scale.
function compute_c2k(m, n, c, λ, dr)
    q = real(first(promote(c, 0.0))^2)
    v = mod(n - m, 2)
    c2k = similar(dr)
    c2k[1] = 1.0
    prev = 0.0
    for i in 1:length(dr)-1
        l = m + v + 2*(i - 1)
        c2k[i+1] = ((l*(l+1) + q - λ)*c2k[i] - q*prev) / (4*i*(m+i))
        prev = c2k[i]
    end

    # In the prolate polar barrier the endpoint sum can lose all digits.
    # Match the regular solution at the turning point (λ - q + qt)t = m².
    b = λ - q
    if q > 0 && (m > 0 || b < 0)
        h = hypot(b, 2*m*abs(c))
        t = b < 0 ? (h - b)/(2*q) : 2*m^2/(b + h)
        x = sqrt(1 - t)
        scale = legendre_value(m, n, dr, x) / first(spheroidal_ang_2(m, n, c2k, x))
    else
        scale = Fmn(m, n, dr)
        for k in 1:m
            scale /= 2*k
        end
    end
    return c2k .*= scale
end