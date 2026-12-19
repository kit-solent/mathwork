using Test

@testset "signed-even continued fractions" begin
  cases = (
    (2//5, [2, 2]),
    (2//7, [4, -2]),
    (4//11, [2, 2, -2, 2]),
    (21//50, [2, 2, 2, -2, -2]),
    (10//37, [4, -4, 2, -2]),
    (24//103, [4, 4, -2, 4]),
    (3//8, [2, 2, -2]),
  )
  for (q, coefficients) in cases
    even = even_cf(q)
    @test even.leading == 0
    @test even.L == coefficients
    @test all(iseven, even.L)
    @test Rational(even) == q
    @test make_evens(q) == even_cf(q)
  end

  # The odd/odd adjustment deliberately appends a unit coefficient.
  adjusted = ((3//5, [2, -2, -1]), (7//19, [2, 2, -2, 2, 1]), (1//3, [2, 1]))
  for (q, coefficients) in adjusted
    even = even_cf(q)
    @test even.L == coefficients
    @test Rational(even) == q
  end

  # Preferred-positive normalisation remains available but is now opt-in.
  @test positive_form(even_cf(4//11)) == ContinuedFraction(4//11)
  @test positive_form(even_cf(4//11)).L == [2, 1, 3]
end
