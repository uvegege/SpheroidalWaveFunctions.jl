# First turning point of (λ + c²η²)(1-η²) = m².
function equatorial_limit(m, c, λ)
    q = c*c
    d = m*m-λ
    d > 0 && q > λ || return 0.0
    D = (q-λ)^2-4*q*d
    D > 0 || return 0.0
    return sqrt(2*d /(q - λ + sqrt(D)))
end

function legendre_value(m, n, dr, x)
    v = mod(n-m, 2)
    a = b = 0.0
    for r in 2*(length(dr)-1)+v:-1:0
        l = m+r
        d = iseven(r-v) ? dr[div(r-v,2)+1] : 0.
        a, b = d + (2*l + 1)*x*a/(r + 1) - (2*m + r + 1)*b/(r + 2), a
    end
    for i in 1:m
        a *= 2*i-1
    end
    return (1-x*x)^(m/2)*a
end

# Expand S/(1-η²)^(m/2) 
function maclaurin_pair(m, n, γ², λ, η, terms=nothing)
    abs(η) < 1 || throw(DomainError(η, "The central series requires |η| < 1"))
    even = iseven(n - m)
    scale = ldexp(compute_normalization_constant(m, n, even),-m)
    η = Float64(η)
    t = η^2
    prev, a = 0.0, scale
    v, d = a, 0.0
    isnothing(terms) || push!(empty!(terms),a)
    # γ² = c² for prolate and -c² for oblate. Each term includes η^(2i).
    for i in 1:max(512,ceil(Int,4sqrt(abs(γ²))))
        k = 2*(i-1) + !even
        b = (((k + m) * (k + m + 1) - λ) * a + γ² * t * prev)*t/((k+1)*(k+2))
        isnothing(terms) || push!(terms,b)
        v += b
        d += 2*i*b
        if 2*i*(abs(b)+abs(a)) <= eps(Float64)*max(abs(v),abs(d))
            return angular_pair(v,d,m,even,η)
        end
        prev,a = a,b
    end
    error("Equatorial angular series did not converge")
end

function angular_pair(v, d, m, even, η)
    η = Float64(η)
    t = η^2
    f = (1-t)^(m/2)
    d -= m*t*v/(1-t)
    return even ? (f*v, iszero(η) ? 0.0 : f*d/η) : (η*f*v, f*(d+v))
end

"""
    spheroidal_ang_1(m, n, dr, x)

Compute the angular spheroidal wave function using Legendre function expansion (method 1).

Evaluates the spheroidal function as:
- Sₘₙ(x, γ²) = ∑ₖ d₂ₖ(c) Pₘ₊₂ₖᵐ(x)  for even (n-m)
- Sₘₙ(x, γ²) = ∑ₖ d₂ₖ₊₁(c) Pₘ₊₂ₖ₊₁ᵐ(x)  for odd (n-m)

where Pₙᵐ are associated Legendre functions.

# Arguments
- `m::Integer`: azimuthal order
- `n::Integer`: mode number
- `dr::Vector`: expansion coefficients dᵣ
- `x::Number`: argument in [-1, 1]

# Returns
- `S`: value of the angular function Sₘₙ(x)
- `dS`: derivative dSₘₙ/dx
"""
function spheroidal_ang_1(m, n, dr, x)
    v = iseven(n-m) ? 0 : 1
    P, dP = assoc_legendre_Pm(m, m + 2*(length(dr)-1) + v, x)
    return spheroidal_ang_1(m, n, dr, x, P, dP)
end

function spheroidal_ang_1(m, n, dr, x, P, dP)
    v = iseven(n-m) ? 0 : 1
    S = 0.0
    dS = 0.0
    if m == 1 && abs(x) == 1
        return 0.0, -x^(v + 1) * copysign(Inf, Fmn(m, n, dr))
    end

    for k in eachindex(dr)
        coef = dr[k]
        Plm  = P[2*k-1+v]
        dPlm = dP[2*k-1+v]
        S += coef * Plm
        dS += coef * dPlm
    end
    s = iseven(m) ? 1 : -1
    return s*S, s*dS
end


"""
    spheroidal_ang_2(m, n, c2k, x)

Compute the angular spheroidal wave function using power series expansion (method 2).

Evaluates the spheroidal function as:
- Sₘₙ(x, γ²) = (-1)ᵐ (1 - x²)^(m/2) ∑ₖ c₂ₖ (1 - x²)ᵏ  for even (n-m)
- Sₘₙ(x, γ²) = (-1)ᵐ x(1 - x²)^(m/2) ∑ₖ c₂ₖ (1 - x²)ᵏ  for odd (n-m)

# Arguments
- `m::Integer`: azimuthal order
- `n::Integer`: mode number
- `c2k::Vector`: power series coefficients c₂ₖ
- `x::Number`: argument in [-1, 1]

# Returns
- `S`: value of the angular function Sₘₙ(x)
- `dS`: derivative dSₘₙ/dx
"""
function spheroidal_ang_2(m, n, c2k, x)
    # Horner evaluation of the polynomial and its derivative in t.
    x = Float64(x)
    t = (1 - x) * (1 + x)
    S, dS = c2k[end], 0.0
    for i in length(c2k)-1:-1:1
        dS = muladd(t, dS, S)
        S = muladd(t, S, c2k[i])
    end
    dS *= -2*x
    if isodd(n - m)
        S, dS = x*S, S + x*dS
    end
    m == 0 && return S, dS
    factor = t^(m/2)
    return factor*S, factor*dS - m*x*t^(m/2 - 1)*S
end