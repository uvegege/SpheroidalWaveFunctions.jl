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
    γ = oblate ? im*c : c
    λ = find_eigenvalue_seq(m, n, γ)
    dr = [compute_dr2_mix(m, l, γ, λ[l-m+1]) for l in m:n]
    c2k = power_series ? [compute_c2k(m, l, dr[l-m+1]) for l in m:n] : nothing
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
    c2k = isnothing(plan.c2k) ? compute_c2k(plan.m, n, plan.dr[i]) : plan.c2k[i]
    return spheroidal_ang_2(plan.m, n, c2k, x)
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

"""
    evaluate!(values, derivatives, f, plan, xs)

Evaluate angular_leg, angular_ps, radial1 or radial2 at a vector of points.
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
    if f === angular_leg
        # Both parities use the same P and dP at each point.
        m = plan.m
        N = maximum(m + 2*(length(dr)-1) + iseven(j) for (j, dr) in enumerate(plan.dr))
        for i in eachindex(xs)
            P, dP = assoc_legendre_Pm(m, N, xs[i])
            for j in eachindex(plan.λ)
                values[i,j], derivatives[i,j] = spheroidal_ang_1(m, m+j-1, plan.dr[j], xs[i], P, dP)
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
            c2k = compute_c2k(plan.m, n, plan.dr[j])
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
