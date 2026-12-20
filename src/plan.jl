"""
    prolate_plan(m, n, c; power_series=false)
    oblate_plan(m, n, c; power_series=false)

Prepare the characteristic values and expansion coefficients for degrees
m through n at fixed m and c. Set power_series=true to store c₂ₖ as well.
Treat the stored arrays as read-only. The entry for degree l is l-m+1.

# Examples
```julia
plan = prolate_plan(1, 8, 2.0)
S, dS = angular_leg(plan, 4, 0.3)
R, dR = radial1(plan, 4, 1.5)
```
"""
struct SpheroidalPlan{T}
    m::Int
    c::T
    oblate::Bool
    λ::Vector{Float64}
    dr::Vector{Vector{Float64}}
    c2k::Union{Nothing, Vector{Vector{Float64}}}
end

function prepare_plan(m, n, c, oblate, power_series)
    0 <= m <= n || throw(ArgumentError("Require 0 ≤ m ≤ n"))
    c = Float64(c)
    γ = oblate ? im*c : c
    λ = find_eigenvalue_seq(m, n, γ)
    dr = [compute_dr2_mix(m, l, γ, λ[l-m+1]) for l in m:n]
    c2k = power_series ? [compute_c2k(m, l, γ, λ[l-m+1], dr[l-m+1]) for l in m:n] : nothing
    return SpheroidalPlan(Int(m), c, oblate, λ, dr, c2k)
end

"""Prepare a prolate plan. See [`SpheroidalPlan`](@ref)."""
prolate_plan(m::Integer, n::Integer, c::Real; power_series=false) = prepare_plan(m, n, c, false, power_series)

"""Prepare an oblate plan. See [`SpheroidalPlan`](@ref)."""
oblate_plan(m::Integer, n::Integer, c::Real; power_series=false) = prepare_plan(m, n, c, true, power_series)

"""Evaluate the angular function and its derivative by Legendre expansion."""
function angular_leg(plan::SpheroidalPlan, n, x)
    return spheroidal_ang_1(plan.m, n, plan.dr[n-plan.m+1], x)
end

"""Evaluate the angular power series. Compute c₂ₖ on demand if not stored."""
function angular_ps(plan::SpheroidalPlan, n, x)
    i = n - plan.m + 1
    c2k = isnothing(plan.c2k) ? compute_c2k(plan.m, n, plan.oblate ? im*plan.c : plan.c, plan.λ[i], plan.dr[i]) : plan.c2k[i]
    return spheroidal_ang_2(plan.m, n, c2k, x)
end

"""Evaluate the angular function and derivative about η = 0 using only λ."""
function angular_ps_center(plan::SpheroidalPlan, n, η)
    γ² = plan.oblate ? -plan.c^2 : plan.c^2
    return maclaurin_pair(plan.m,n,γ²,plan.λ[n-plan.m+1],η)
end

# The angular equation changes sign at the boundary of the attenuated region.
function use_angular_series(m, c, oblate, λ, x)
    c, x = Float64(c), Float64(x)
    if oblate
        return abs(x) < equatorial_limit(m, c, λ)
    end
    return (λ - (c*x)^2)*(1 - x)*(1 + x) <= m^2
end

"""
    angular(plan, n, x)

Evaluate the angular function and its derivative. Use Legendre in the
oscillatory region, the polar series in the prolate polar region and the
central series in the oblate equatorial region. This is a numerical
heuristic, not an error bound. Use power_series=true for repeated prolate
evaluations near the poles.
"""
function angular(plan::SpheroidalPlan, n, x)
    λ = plan.λ[n-plan.m+1]
    if use_angular_series(plan.m, plan.c, plan.oblate, λ, x)
        return plan.oblate ? angular_ps_center(plan,n,x) : angular_ps(plan,n,x)
    end
    return angular_leg(plan,n,x)
end

"""Evaluate a prolate angular function and derivative with automatic selection."""
function prolate_angular(m, n, c, x)
    λ = prolate_cv(m,n,c)
    f = use_angular_series(m,c,false,λ,x) ? prolate_angular_ps : prolate_angular_leg
    return f(m,n,c,λ,x)
end

"""Evaluate an oblate angular function and derivative with automatic selection."""
function oblate_angular(m, n, c, x)
    λ = oblate_cv(m,n,c)
    f = use_angular_series(m,c,true,λ,x) ? oblate_angular_ps_center : oblate_angular_leg
    return f(m,n,c,λ,x)
end

"""Evaluate the regular radial function and its derivative."""
function radial1(plan::SpheroidalPlan, n, ξ)
    i = n - plan.m + 1
    f = plan.oblate ? oblate_radial1 : prolate_radial1
    return f(plan.m, n, plan.c, plan.λ[i], plan.dr[i], ξ)
end

"""Evaluate the second radial function at one point or an array of points."""
function radial2(plan::SpheroidalPlan, n, ξ)
    i = n - plan.m + 1
    σ = plan.oblate ? -1 : 1
    return radial2_selected(plan.m, n, plan.c, σ, plan.λ[i], ξ)
end

# Terms already include the powers of the expansion radius.
function central_horner(terms, radius, m, even, x)
    x = Float64(x)
    t = (x/radius)^2
    v, d = terms[end], 0.0
    for k in length(terms)-1:-1:1
        d = muladd(t, d, v)
        v = muladd(t, v, terms[k])
    end
    return angular_pair(v, 2*t*d,m,even,x)
end

"""
    evaluate!(values, derivatives, f, plan, xs)

Evaluate angular, angular_leg, angular_ps, angular_ps_center, radial1 or radial2 at a vector of points.
Rows correspond to points, columns to increasing degree. The two output
matrices must be distinct and must not overlap xs.
"""
function evaluate!(values, derivatives, f, plan::SpheroidalPlan, xs::AbstractVector)
    Base.require_one_based_indexing(values, derivatives, xs)
    dims = (length(xs), length(plan.λ))
    size(values) == size(derivatives) == dims || throw(DimensionMismatch("Expected $dims"))
    if Base.mightalias(values, derivatives) || Base.mightalias(values, xs) || Base.mightalias(derivatives, xs)
        throw(ArgumentError("Output matrices and points must not overlap"))
    end
    if f === angular_ps_center
        isempty(xs) && return values, derivatives
        # Expand once at the largest radius and reuse terms by Horner's rule.
        radius = Float64(maximum(abs,xs))
        γ² = plan.oblate ? -plan.c^2 : plan.c^2
        terms = Float64[]
        for j in eachindex(plan.λ)
            pair = maclaurin_pair(plan.m,plan.m+j-1,γ²,plan.λ[j],radius,terms)
            for i in eachindex(xs)
                if iszero(radius)
                    values[i,j], derivatives[i,j] = pair
                    continue
                end
                values[i,j], derivatives[i,j] = central_horner(terms,radius,plan.m,isodd(j),xs[i])
            end
        end
        return values, derivatives
    end

    if f === angular_leg || f === angular
        isempty(xs) && return values, derivatives
        # Both parities share the same P and dP. Build them only when needed.
        m, c = plan.m, plan.c
        N = maximum(m + 2*(length(dr)-1) + iseven(j) for (j, dr) in enumerate(plan.dr))
        limits = f === angular && plan.oblate ? equatorial_limit.(m,c,plan.λ) : nothing
        # Temporary coefficients belong to this call, never to a shared plan.
        series = f === angular && (plan.oblate || isnothing(plan.c2k)) ?
                similar(plan.dr) : plan.c2k
        for i in eachindex(xs)
            x = Float64(xs[i])
            table = nothing
            for j in eachindex(plan.λ)
                n = m + j - 1
                if f === angular && plan.oblate && abs(x) < limits[j]
                    if !isassigned(series,j)
                        series[j] = Float64[]
                        maclaurin_pair(m,n,-c^2,plan.λ[j],limits[j],series[j])
                    end
                    pair = central_horner(series[j],limits[j],m,isodd(j),x)
                elseif f === angular && !plan.oblate && use_angular_series(m,c,false,plan.λ[j],x)
                    if !isassigned(series,j)
                        series[j] = compute_c2k(m,n,c,plan.λ[j],plan.dr[j])
                    end
                    pair = spheroidal_ang_2(m,n,series[j],x)
                else
                    isnothing(table) && (table = assoc_legendre_Pm(m,N,x))
                    pair = spheroidal_ang_1(m,n,plan.dr[j],x,table...)
                end
                values[i,j], derivatives[i,j] = pair
            end
        end
        return values, derivatives
    end

    if f === radial2
        order = sortperm(xs; rev=true)
        pairs = Vector{Tuple{Float64, Float64}}(undef, length(xs))
        σ = plan.oblate ? -1 : 1
        for j in eachindex(plan.λ)
            radial2_values!(pairs, plan.m, plan.m+j-1, Float64(plan.c), σ, plan.λ[j], xs, order)
            for i in eachindex(xs)
                values[i,j], derivatives[i,j] = pairs[i]
            end
        end
        return values, derivatives
    end

    for j in eachindex(plan.λ)
        n = plan.m + j - 1
        if f === angular_ps && isnothing(plan.c2k)
            c2k = compute_c2k(plan.m, n, plan.oblate ? im*plan.c : plan.c, plan.λ[j], plan.dr[j])
            for i in eachindex(xs)
                values[i,j], derivatives[i,j] = spheroidal_ang_2(plan.m, n, c2k, xs[i])
            end
        else
            for i in eachindex(xs)
                values[i,j], derivatives[i,j] = f(plan, n, xs[i])
            end
        end
    end
    return values, derivatives
end

"""
    legendre_coefficients!(B, plan, first)

Fill columns of B with unit-norm angular functions in the orthonormal
associated Legendre basis. Both axes start at first (m or m+1) and advance
by two. Truncating the rows preserves the full-series normalization.
"""
function legendre_coefficients!(B::AbstractMatrix{Float64}, plan::SpheroidalPlan, first::Int)
    Base.require_one_based_indexing(B)
    m = plan.m
    first in (m,m+1) || throw(ArgumentError("Expected first=m or m+1"))
    first + 2*(size(B,2)-1) < m + length(plan.λ) || throw(DimensionMismatch("Requested degree exceeds plan"))
    isempty(B) && return B
    q = plan.oblate ? -plan.c^2 : plan.c^2
    if iszero(q)
        fill!(B,0.0)
        for j in 1:min(size(B)...)
            B[j,j] = 1.0
        end
        return B
    end
    for j in axes(B,2)
        k = first-m+2j-1
        d = plan.dr[k]
        weight, total = 1.0, 0.0
        # The common norm of the first polynomial cancels.
        for i in eachindex(d)
            l = first + 2(i-1)
            a = d[i]*weight
            total = hypot(total,a)
            i <= size(B,1) && (B[i,j] = a)
            weight *= sqrt((2l+1)/(2l+5)*(l+1+m)/(l+1-m)*(l+2+m)/(l+2-m))
        end
        isfinite(total) && total > 0 || error("Unrepresentable Legendre norm")
        last = min(size(B,1), length(d))
        while last > j && abs(d[last]) < floatmin(Float64)
            last -= 1
        end
        for i in 1:last
            B[i,j] /= total
        end
        if last < size(B,1)
            # Backward ratios in the orthonormal basis. Store ratios in
            # the output column so extending a plan needs no scratch array.
            ratio = right = 0.0
            for i in size(B,1)+16:-1:last+1
                r = first-m + 2(i-1)
                left = copysign(sqrt(βᵐ(m,r,q)),q)
                ratio = left / (plan.λ[k] - βᵣ(m,r,q) - right*ratio)
                right = left
                i <= size(B,1) && (B[i,j] = ratio)
            end
            for i in last+1:size(B,1)
                B[i,j] *= B[i-1,j]
            end
        end
    end
    return B
end
