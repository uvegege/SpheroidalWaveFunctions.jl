@testset "Radial2 automatic selection regressions" begin
    for (m, n, c, xi, rtol) in ((3, 12, 20.0, 1.001, 1e-7),
                                 (3, 12, 20.0, 1.01, 1e-4))
        W = scaled_prolate_radial_wronskian(m, n, c, xi)
        @test isapprox(W, inv(c); rtol=rtol, atol=1e-11)
    end
end

@testset "Oblate radial2 odd parity regressions" begin
    for (m, n, c) in ((1, 2, 1.1), (2, 5, 4.0), (3, 6, 4.0))
        @test isodd(n - m)
        λ = oblate_cv(m, n, c)
        dr = SWF.compute_dr2_mix(m, n, im * c, λ)

        for ξ in (0.001, 0.05, 0.2)
            R1, dR1 = oblate_radial1(m, n, c, λ, dr, ξ)
            R2, dR2 = oblate_radial2(m, n, c, λ, ξ)
            W = (1 + ξ^2) * (R1 * dR2 - dR1 * R2)

            @test all(isfinite, (R2, dR2))
            @test isapprox(W, inv(c); rtol=1e-10, atol=1e-12)
            @test tuple_isapprox(oblate_radial2(m, n, c, ξ),
                                 oblate_radial2(m, n, c, λ, ξ);
                                 rtol=1e-12, atol=1e-12)
        end

        for ξ in (0.05, 0.2)
            residual, d2_error = oblate_radial_ode_relative_residual(x -> oblate_radial2(m, n, c, λ, x), m, λ, c, ξ)
            @test d2_error < 1e-6
            @test residual < 2e-7
        end
    end
end

@testset "Second kind across switching points" begin
    # BigFloat angular spectrum and exterior data at cξ = 256.
    for (f,m,n,c,x,ref) in (
            (oblate_radial2,0,0,1.,.25,(-.966237049824209,1.1469623042045907)),
            (oblate_radial2,0,0,1.,.250001,(-.9662359028619878,1.1469621383129758)),
            (oblate_radial2,0,0,1.,.5,(-.6890905745631529,1.055706292380339)),
            (oblate_radial2,1,25,1.,1.1,(-6.884614472105287e28,1.1961483884591918e30)),
            (prolate_radial2,0,0,24.,1.001,(.03242013721635211,99.19654534380933)),
            (prolate_radial2,1,25,1.,2.,(-5.692677477958287e24,8.548801108351317e25)),
            (oblate_radial2,2,4,1.,2.,(-3.3002360695239426,6.071101890202606)))
        @test tuple_isapprox(f(m,n,c,x), ref; rtol=1e-12)
        xs = [x 3.; prevfloat(x) x; nextfloat(x) 3.]
        pairs = f(m,n,c,xs)
        @test size(pairs) == size(xs)
        @test pairs[1,1] == pairs[2,2]
        @test pairs[1,2] == pairs[3,2]
        for i in eachindex(xs)
            @test tuple_isapprox(pairs[i], f(m,n,c,xs[i]); rtol=1e-12)
        end
    end
    @test_throws DomainError prolate_radial2(0,0,1.,1.)
    @test_throws DomainError oblate_radial2(0,0,1.,[.5,-.1])
    @test_throws DomainError oblate_radial2(0,0,1.,[.1,NaN])
    @test isempty(prolate_radial2(1,2,1.,Float64[]))
end
