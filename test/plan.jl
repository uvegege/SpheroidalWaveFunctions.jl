@testset "Characteristic values at large c and at a single degree" begin
    # BigFloat Sturm counts, 180 rows per parity.
    for (cv, seq, expected) in ((prolate_cv, prolate_cv_seq, 9501.369313247136),
                                (oblate_cv, oblate_cv_seq, 282.60335842948535))
        @test cv(0, 64, 96.0) ≈ expected rtol=2e-13
        @test last(seq(0, 64, 96.0)) ≈ expected rtol=2e-13
        @test seq(8, 8, 3.0) ≈ [cv(8, 8, 3.0)]
    end
end

@testset "Radial limits and interior values" begin
    # Integrate the radial equation from z=96 with a separate angular eigenvalue.
    @test tuple_isapprox(prolate_radial2(2, 4, 3., 1.1),
                         (-4.2036720940078, 55.37818131622361); rtol=1e-12)
    @test tuple_isapprox(prolate_radial2(0, 3, 1., 1.1),
                         (-54.27953685602336,527.3620186541463); rtol=1e-11)
    for (m,n,ref) in ((0,0,(-1.2523360744654648,1.1165113233201838)),
                      (1,2,(-15.621719431163175,34.9206438441095)))
        a,b = oblate_radial1(m,n,1.,0.)
        u,v = oblate_radial2(m,n,1.,0.)
        @test tuple_isapprox((u,v),ref)
        @test first(oblate_radial2(m,n,1.,[0.,.1])) == (u,v)
        @test a*v-b*u ≈ 1.
    end
    for (ξ, R, dR) in ((1.001, 1.8192030242223743e-22, 1.8243513267143366e-19),
                        (1.1, 2.3714285708389198e-20, 2.97324262939448e-19),
                        (2.1, 1.5397838219840013e-18, 3.4120634832249393e-18))
        a, b = prolate_radial1(2, 4, 1e-4, ξ)
        @test a ≈ R rtol=1e-11
        @test b ≈ dR rtol=1e-11
    end
end

@testset "Angular endpoint limits" begin
    for x in (-1.,1.)
        @test SWF.assoc_legendre_Pm(0,2,x)[2] == [0.,1.,3x]
        @test SWF.assoc_legendre_Pm(2,2,x) == ([0.],[-6x])
        for method in (prolate_angular_leg,prolate_angular_ps)
            @test method(1,1,1.,x) == (0.,-x*Inf)
            @test tuple_isapprox(method(0,2,0.,x),(1.,3x))
            @test tuple_isapprox(method(2,2,0.,x),(0.,-6x))
        end
    end
end

@testset "Reusing a fixed m across points and degrees" begin
    for (prepare, functions) in ((prolate_plan,(prolate_angular_leg,prolate_angular_ps,prolate_radial1,prolate_radial2)),
                                 (oblate_plan,(oblate_angular_leg,oblate_angular_ps,oblate_radial1,oblate_radial2)))
        for cache in (false,true)
            plan = prepare(1,6,1.; power_series=cache)
            V = zeros(3,6)
            D = similar(V)
            for (f,scalar) in zip((angular_leg,angular_ps,radial1,radial2),functions)
                xs = f in (angular_leg,angular_ps) ? [.2,-.4,.2] : [2.4,2.,2.4]
                evaluate!(V,D,f,plan,xs)
                for n in 1:6, i in eachindex(xs)
                    pair = scalar(1,n,1.,xs[i])
                    @test tuple_isapprox((V[i,n],D[i,n]),pair)
                    @test tuple_isapprox(f(plan,n,xs[i]),pair)
                end
            end
        end
    end
end

@testset "Angular normalization by Gauss-Legendre quadrature" begin
    k = 1:63
    x, V = eigen(SymTridiagonal(zeros(64), k ./ sqrt.(4 .* k.^2 .- 1)))
    w = 2 .* V[1,:].^2
    for prepare in (prolate_plan, oblate_plan), m in (0, 3)
        plan = prepare(m, 9, 4.0)
        for n in m:9
            integral = sum(w[i] * first(angular_leg(plan, n, x[i]))^2 for i in eachindex(x))
            @test SWF.Nmn(m, n, plan.dr[n-m+1]) ≈ integral rtol=2e-12
        end
    end
end
