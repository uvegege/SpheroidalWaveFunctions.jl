function odd_double_factorial(n)
    value = 1.0
    for k in 1:2:n
        value *= k
    end
    return value
end

function oblate_radial1_origin_data(m, n, c, dr)
    init = iseven(n - m) ? 0 : 1
    fact = 1.0
    for i in init+1:2*m+init
        fact *= i
    end
    sign = (-1)^div(init - (n - m), 2)
    leading = sign * dr[1] * fact * c^(m + init) / (Fmn(m, n, dr) * odd_double_factorial(2m + 2init + 1))

    return init == 0 ? (leading, 0.0) : (0.0, leading)
end

"""
    Fmn(m, n, dr)

Compute the normalization factor Fₘₙ for radial spheroidal wave functions.

# Arguments
- `m::Integer`: azimuthal order
- `n::Integer`: mode number
- `dr::Vector`: expansion coefficients

# Returns
- Normalization factor Fₘₙ
"""
function Fmn(m, n, dr)
    init = iseven(n-m) ? 0 : 1
    nmax = length(dr)
    sum = 0.0
    fac = 1.0
    for i in init+1:2*m + init
        fac *= i
    end
    sum = dr[1] * fac
    r = init
    for i in 2:nmax
        r += 2
        fac *= (2*m+r) * (2*m + r - 1)/(r*(r-1))
        sum += dr[i] * fac
    end
    return sum
end

# For small positive z, propagate z^l/(2l+1)!! separately from
# the power series. Differentiate term by term
function regular_pair(l, z, leading)
    if z > 0.5
        return sphericalbesselj(l,z), sphericalbesselj_derivative(l,z)
    end
    term = one(z)
    value = term
    derivative = l*term
    for j in 1:32
        term *= -z*z/(2j*(2l+2j+1))
        value += term
        derivative += (l+2j)*term
        abs(term) <= eps(one(z))*abs(value) && abs((l+2j)*term) <= eps(one(z))*abs(derivative) && break
    end
    return leading*value, (leading/z)*derivative
end

"""
    spheroidal_rad_1(m, n, c, dr, ξ)

Compute the radial spheroidal wave function of the first kind using spherical Bessel functions.

The first kind radial function is regular at ξ = 1 and is expressed as a series
of spherical Bessel functions jₙ.

# Arguments
- `m::Integer`: azimuthal order
- `n::Integer`: mode number
- `c::Number`: spheroidal parameter
- `dr::Vector`: expansion coefficients
- `ξ::Number`: radial argument (ξ ≥ 1)

# Returns
- `R`: value of the radial function Rₘₙ⁽¹⁾(c, ξ)
- `dR`: derivative dRₘₙ⁽¹⁾/dξ
"""
function spheroidal_rad_1(m, n, c, dr, ξ)
    c, ξ, _ = promote(c, ξ, 0.0)
    if !isreal(c) && iszero(ξ)
        return oblate_radial1_origin_data(m, n, abs(c), dr)
    end
    #λ =  find_eigenvalue(m, n, c)
    #dr = compute_dr2_mix(m, n, c, λ)
    Fmn_val = Fmn(m, n, dr)
    factor = 1/Fmn_val * (1 - 1/real(ξ^2))^(m/2)
    dfactor = iszero(m) ? 0.0 : m * sign(real(ξ^2)) * (1 - 1/real(ξ^2)) ^((m-2)/2) * abs(ξ)^(-3)  / Fmn_val
    init = iseven(n-m) ? 0 : 1
    nmax = length(dr)

    fact = 1.0
    for i in init+1:2*m + init
        fact *= i
    end
    r = init
    v = (-1)^((r - (n-m))/2) * dr[1] * fact 
    z = float(abs(c)*abs(ξ))
    leading = one(z)
    if z <= 0.5
        for l in 1:m+r
            leading *= z/(2*l+1)
        end
    end
    j, dj = regular_pair(m+r,z,leading)
    S = v*j
    dS = v*dj*abs(c)
    for i in 2:nmax
        r += 2
        fact *= (2*m+r) * (2*m + r - 1)/(r*(r-1))
        v = (-1)^((r - (n-m))/2) * dr[i] * fact
        if z <= 0.5
            l = m+r
            leading *= z*z/((2*l-1)*(2*l+1))
        end
        j, dj = regular_pair(m+r, z, leading)
        S += v*j
        dS += v*dj*abs(c)
    end

    dS = factor * dS + dfactor * S
    S = S * factor
    return S, dS
end