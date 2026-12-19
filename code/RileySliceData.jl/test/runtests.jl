using RileySliceData
using Nemo
using Test

@testset "RileySliceData" begin
    @testset "loading" begin
        ray = load_ray(3 // 5)
        @test ray.p == 3 && ray.q == 5
        @test slope(ray) == 3 // 5
        @test length(ray.outer_t) == length(ray.outer_rho) == 91
        @test length(ray.eye_theta) == length(ray.eye_rho) == 1206
        @test ray.outer_t[end] == -2.0
        @test ray.eye_trace[1] == -2.0 && ray.eye_trace[end] > 1.9999
        @test length(merged_polyline(ray).rho) == length(ray)
        # a slope without eye data
        outer_only = filter(s -> isempty(load_ray(s).eye_theta), archive_slopes())
        isempty(outer_only) || @test length(load_ray(outer_only[1]).eye_theta) == 0
    end

    @testset "archive" begin
        slopes = archive_slopes()
        @test length(slopes) == 2298
        @test slopes[2] == 1 // 2 && slopes[1] == 1 // 1
        @test all(1 // 2 <= s <= 1 for s in slopes)
        @test length(load_archive(max_q=4)) == 4
    end

    @testset "cusp endpoints" begin
        ray = load_ray(3 // 5)
        stored = cusp_point(ray; polish=false)
        refined = cusp_point(ray)
        @test stored == ray.outer_rho[end]
        @test refined isa ComplexF64
        # A high-precision Newton step need not change the Float64 output.
        P = trace_polynomial(3 // 5)
        @test Float64(abs(Nemo.evaluate(P, Nemo.AcbField(256)(
            real(refined), imag(refined))) + 2)) < 1e-14

        hi = cusp_point(3 // 5; tol=1e-40, bits=384, as_bigfloat=true)
        @test hi isa Complex{BigFloat}

        points = cusp_polyline([1 // 2, 3 // 5])
        @test points == [cusp_point(1 // 2), refined]
        @test abs(points[1] - 2im) < 1e-14
        @test collect(zip(points[1:end-1], points[2:end])) ==
            [(points[1], points[2])]
    end

    @testset "cusp interpolation" begin
        @test farey_interval(1 // 2) == (1 // 2, 1 // 2)
        @test farey_interval(3 // 5) == (3 // 5, 3 // 5)
        @test farey_interval(0) == (0 // 1, 0 // 1)
        @test farey_interval(1) == (1 // 1, 1 // 1)
        @test farey_interval(2 // 5) == (2 // 5, 2 // 5)
        @test farey_interval(0.51; max_den=10) == (1 // 2, 5 // 9)
        @test farey_interval(0.49; max_den=10) == (4 // 9, 1 // 2)
        @test_throws ArgumentError farey_interval(1.1)
        @test_throws ArgumentError farey_interval(Inf)
        @test_throws ArgumentError farey_interval(0.6; max_den=2)

        exact = cusp_interpolate(3 // 5; polish=false)
        @test exact.rho == cusp_point(3 // 5; polish=false)
        @test exact.lower == exact.upper == 3 // 5
        @test exact.lambda == 0

        approx = cusp_interpolate(0.51; max_den=10, polish=false)
        expected = (1 - 0.18) * cusp_point(1 // 2; polish=false) +
            0.18 * cusp_point(5 // 9; polish=false)
        @test approx.rho ≈ expected
        @test approx.lambda ≈ 0.18
        @test 1 // 2 < 0.51 < 5 // 9

        low = cusp_point(2 // 5; polish=false)
        @test low == -conj(cusp_point(3 // 5; polish=false))
        @test cusp_interpolate(2 // 5; polish=false).rho == low
        reflected = cusp_interpolate(0.49; max_den=10, polish=false)
        @test reflected.lower == 4 // 9 && reflected.upper == 1 // 2
        @test reflected.rho ≈ -conj(approx.rho)
    end

    @testset "trace polynomials" begin
        P = trace_polynomial(3 // 5)
        @test degree(P) == 5
        cusp = load_ray(3 // 5).outer_rho[end]
        @test Float64(abs(Nemo.evaluate(P, Nemo.AcbField(128)(
            real(cusp), imag(cusp))) + 2)) < 1e-12
    end

    @testset "polish" begin
        ray = load_ray(3 // 5)
        polished = polish_ray(ray)
        @test isempty(polished.outer.failures) && isempty(polished.eye.failures)
        finite = filter(isfinite, polished.outer.residuals)
        # relative-aware threshold: far-field samples carry huge |t|
        ts = ray.outer_t
        @test maximum(finite[i] / max(1.0, abs(ts[i])) for i in eachindex(finite)) < 1e-12
        # beyond-Float64 refinement
        hi = polish_ray(ray; bits=384, tol=1e-40, rel_tol=0.0, as_bigfloat=true)
        @test eltype(hi.outer.rho) == Complex{BigFloat}
        @test maximum(filter(isfinite, hi.outer.residuals)) < 1e-30
    end

    @testset "computation" begin
        ray = load_ray(3 // 5)
        z = ray.outer_rho[end]
        @test abs(real(word_trace(z, 3 // 5)) + 2) < 1e-12
        @test abs(commutator_trace(z) - (2 + z^2)) < 1e-12
        a, b = riley_generators(z)
        @test a isa Any  # generators exist and do not throw
        W = ray_isometry(ray, z)
        @test W isa Any
    end
end
