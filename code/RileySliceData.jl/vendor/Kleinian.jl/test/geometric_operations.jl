@testset "Geometric constructions and intersections" begin
    e0,e1,e2,e3 = (basisvector(i,big(1)//1) for i in 0:3)
    o = HyperbolicPoint(e0)
    x = HyperbolicPoint(2,1,0,0)
    y = HyperbolicPoint(2,0,1,0)
    p = HyperbolicPoint(5,1,2,3)
    zaxis = Geodesic(e0∧e3)
    him = IdealPoint(e0+e3)
    h0 = IdealPoint(e0-e3)
    H = Horosphere(e0+e3)

    @testset "Scale, orientation and constructors" begin
        a = unoriented(zaxis)
        @test a == unoriented(reverse(zaxis))
        @test sameaxis(a,zaxis)
        @test o in a && him in a
        @test representative(a) == representative(zaxis)
        @test a != unoriented(Geodesic(e0∧e1))
        @test isequal(a,a)
        @test hash(a) == hash(unoriented(reverse(zaxis)))
        @test join(o,him) == zaxis
        plane = join(o,x,y)
        @test plane == HyperbolicPlane(-e3)
        @test o in plane && x in plane && y in plane
        @test kind(join(o,o,o)) == :degenerate
        @test kind(join(o,zaxis)) == :contained
        plane2 = join(x,zaxis)
        @test x in plane2 && o in plane2 && him in plane2
        @test horospherethrough(him,o) == H
        @test perpendicular(o,HyperbolicPlane(e3)) == zaxis
        @test perpendicularplane(o,zaxis) == HyperbolicPlane(e3)
        @test foot(x,HyperbolicPlane(e1)) == o
        @test foot(p,zaxis) ≈ HyperbolicPoint(5,0,0,3)
        @test_throws ArgumentError perpendicularplane(p,zaxis)
        T = Translation(zaxis;multiplier=2//1)
        @test T(H) == Horosphere(2*(e0+e3))
        @test T(o) in T(H)
    end

    @testset "Plane meets" begin
        P,Q = HyperbolicPlane(e1),HyperbolicPlane(e2)
        r = meet(P,Q)
        @test kind(r) == :geodesic
        @test resultvalue(r) == reverse(zaxis)
        @test invariant(r) == -1
        @test o in resultvalue(r)
        @test kind(meet(P,HyperbolicPlane(2*e1))) == :coincident
        A = HyperbolicPlane(e1)
        B = HyperbolicPlane(e0+e1+e2)
        r = meet(A,B)
        @test kind(r) == :asymptotic
        @test resultvalue(r) == IdealPoint(e0+e2)
        c,s = big(5)//4,big(3)//4
        B = HyperbolicPlane(s*e0+c*e1)
        r = meet(A,B)
        @test kind(r) == :ultraparallel
        v = resultvalue(r)
        @test v.leftfoot == o
        @test v.rightfoot == HyperbolicPoint(15,9,0,0)
        @test v.leftfoot in A && v.leftfoot in v.axis
        @test v.rightfoot in B && v.rightfoot in v.axis
        @test v.separation ≈ acosh(1.25)
        @test distance(v.leftfoot,v.rightfoot) ≈ v.separation
        @test sameaxis(Geodesic(v.leftfoot,v.rightfoot),v.axis)
    end

    @testset "Line--plane and three-plane meets" begin
        P1 = HyperbolicPlane(e1)
        @test kind(meet(zaxis,P1)) == :contained
        r = meet(zaxis,HyperbolicPlane(e3))
        @test kind(r) == :finite && resultvalue(r) == o
        n = e0-e3+2*e1
        r = meet(zaxis,HyperbolicPlane(n))
        @test kind(r) == :asymptotic
        @test resultvalue(r) == h0
        hypernormal = 5*e0+5*e1+3*e3
        r = meet(zaxis,HyperbolicPlane(hypernormal))
        @test kind(r) == :hyperideal
        @test resultvalue(r).pole == HyperidealPole(3*e0+5*e3)
        @test resultvalue(r).plane == polarplane(resultvalue(r).pole)
        P2,P3 = HyperbolicPlane(e2),HyperbolicPlane(e3)
        r = meet(P1,P2,P3)
        @test kind(r) == :finite && resultvalue(r) == o
        r = meet(P1,P2,HyperbolicPlane(e0+e1+e3))
        @test kind(r) == :ideal && resultvalue(r) == him
        r = meet(P1,P2,HyperbolicPlane(hypernormal))
        @test kind(r) == :hyperideal
        @test resultvalue(r).pole.vector^2 == scalar(16)
        @test kind(meet(P1,P2,HyperbolicPlane(e1+e2))) == :degenerate
    end

    @testset "Two geodesics use an independent kernel" begin
        L,M = Geodesic(e0∧e1),Geodesic(e0∧e2)
        @test kind(meet(L,Geodesic(2*representative(L)))) == :coincident
        r = meet(L,M)
        @test kind(r) == :finite && resultvalue(r) == o
        M = Geodesic(x,him)
        r = meet(zaxis,M)
        @test kind(r) == :asymptotic && resultvalue(r) == him
        n = 3*e0+5*e1
        M = Geodesic(dual(e3∧n))
        r = meet(Geodesic(dual(e3∧e1)),M)
        @test kind(r) == :hyperideal
        @test resultvalue(r).vector^2 != scalar(0)
        M = Geodesic((5*e0+3*e2)∧(e3+e1))
        @test kind(meet(Geodesic(e0∧e1),M)) == :skew
    end

    @testset "Horosphere intersections" begin
        P = HyperbolicPlane(e3)
        r = intersection(P,H)
        @test kind(r) == :tangent && resultvalue(r) == o
        @test kind(intersection(P,Horosphere(2*(e0+e3)))) == :empty
        @test kind(intersection(P,Horosphere((e0+e3)/2))) == :circle
        @test kind(intersection(HyperbolicPlane(e1),H)) == :horocycle
        L = Geodesic(e0∧e1)
        @test kind(intersection(L,Horosphere((e0+e3)/2))) == :two_points
        @test kind(intersection(L,H)) == :tangent
        @test kind(intersection(L,Horosphere(2*(e0+e3)))) == :empty
        r = intersection(zaxis,H)
        @test kind(r) == :one_point
        @test resultvalue(r).centre == him
        @test kind(intersection(H,H)) == :coincident
        @test kind(intersection(H,Horosphere(2*(e0+e3)))) == :concentric
        @test kind(intersection(H,Horosphere((e0-e3)/2))) == :circle
        @test kind(intersection(H,Horosphere(e0-e3))) == :tangent
        @test kind(intersection(H,Horosphere(2*(e0-e3)))) == :empty
        # The plane tangency constructor respects arbitrary normal scale.
        r = intersection(HyperbolicPlane(3*e3),H)
        @test kind(r) == :tangent
    end

    @testset "Covariance and pole polarity" begin
        g = Translation(zaxis;multiplier=2//1)
        P,Q = HyperbolicPlane(e1),HyperbolicPlane(e3)
        r = meet(zaxis,Q)
        rg = meet(g(zaxis),g(Q))
        @test kind(rg) == kind(r) == :finite
        @test resultvalue(rg) == g(resultvalue(r))
        rh = intersection(P,H)
        rhg = intersection(g(P),g(H))
        @test invariant(rhg) == invariant(rh)
        @test kind(rhg) == kind(rh)
        q = HyperidealPole(e1)
        @test o in polarplane(q)
        @test mapcoefficients(Float64,q) isa HyperidealPole{Float64}
    end
end
