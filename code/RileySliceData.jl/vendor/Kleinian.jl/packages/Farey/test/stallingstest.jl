using Farey.Monoids
using Farey.Stallings

@testset "Stallings graphs" begin
    f, g = FreeGen("f g")

    @testset "folding, membership and bases" begin
        trivial = stallings([])
        @test nvertices(trivial) == 1
        @test rank(trivial) == 0
        @test accepts(trivial, one(f))
        @test !accepts(trivial, f)

        # <f,fg> is the full free group, and folding must recover both loops.
        full = stallings([f, f*g])
        @test nvertices(full) == 1
        @test nedges(full) == 2
        @test rank(full) == 2
        @test accepts(full, g)
        @test accepts(full, inv(f)*g*f*inv(g))
        @test same_subgroup(full, stallings([g, f]))
        @test same_subgroup(full, stallings(basis(full)))

        cyclic = stallings([f^3])
        @test accepts(cyclic, f^6)
        @test accepts(cyclic, f^-3)
        @test !accepts(cyclic, f^2)
        @test !accepts(cyclic, g)
        @test same_subgroup(cyclic, stallings(basis(cyclic)))

        # Folding cancels a reducible generating set before membership tests.
        reducible = stallings([f*inv(f), f*g*inv(f)])
        @test accepts(reducible, f*g*inv(f))
        @test !accepts(reducible, f)
    end

    @testset "product intersections" begin
        even = stallings([f^2])
        multiples_three = stallings([f^3])
        common = intersection(even, multiples_three)
        @test rank(common) == 1
        @test nvertices(common) == 6
        @test accepts(common, f^6)
        @test !accepts(common, f^2)
        @test same_subgroup(common, stallings([f^6]))
        @test same_subgroup(common, intersection(multiples_three, even))

        left = stallings([f^2, f*g])
        right = stallings([f^2, g])
        common = intersection(left, right)
        @test rank(common) >= 1
        for word in basis(common)
            @test accepts(left, word)
            @test accepts(right, word)
        end
        @test same_subgroup(common, stallings(basis(common)))
        @test same_subgroup(common, intersection(right, left))

        trivial = intersection(stallings([f]), stallings([g]))
        @test nvertices(trivial) == 1
        @test rank(trivial) == 0
        @test isempty(basis(trivial))
        @test accepts(trivial, one(f))
        @test !accepts(trivial, f)
        @test same_subgroup(trivial, stallings([]))
        @test is_conjugate(trivial, stallings([]))
    end

    @testset "rooted equality and conjugacy" begin
        square = stallings([f^2])
        conjugated_square = stallings([g*f^2*inv(g)])
        @test is_conjugate(square, conjugated_square)
        @test !same_subgroup(square, conjugated_square)
        @test nvertices(core(conjugated_square)) == 2
        @test isomorphic(core(square), core(conjugated_square))
        @test !is_conjugate(stallings([f]), stallings([g]))
        @test !is_conjugate(stallings([f]), stallings([f^2]))
        @test is_conjugate(stallings([f*g]), stallings([g*f]))
        @test is_conjugate(stallings([f*g*inv(f)]), stallings([g]))
    end

    @testset "slope-2/5 canonical peripheral pair" begin
        W = f*g*f*(-g)*(-f)*g*f*g*(-f)*(-g)
        theta = g*f*(-g)*(-f)
        psi = reverse(theta)
        v = f*g
        D = theta*g*inv(theta)
        B = inv(psi)*g*psi
        A = v*f*inv(v)
        C = v*B*inv(v)
        @assert A*C == W

        first = stallings([f, D])
        second = stallings([A, C])
        common = intersection(first, second)
        @test accepts(first, W)
        @test accepts(second, W)
        @test !is_conjugate(first, second)
        @test rank(common) == 1
        @test nvertices(common) == 10
        @test nedges(common) == 10
        @test same_subgroup(common, stallings([W]))
        @test same_subgroup(common, stallings(basis(common)))
    end
end
