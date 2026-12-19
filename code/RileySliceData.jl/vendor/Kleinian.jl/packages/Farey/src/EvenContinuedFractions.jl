"""
    RawContinuedFraction(leading, coefficients)

A continued-fraction representation whose coefficients are stored verbatim.
Unlike `ContinuedFraction`, constructing this type never canonicalises a
terminal `1`, folds coefficients, or replaces them by the positive normal form.

Use this representation for signed-even and ORS coefficient algorithms, where
the particular expansion is mathematical data rather than just its rational
value. Use `positive_form` explicitly only when ordinary canonical form is
wanted.
"""
struct RawContinuedFraction{T<:Integer}
  leading::T
  L::Vector{T}
end

RawContinuedFraction(leading::S, L::Vector{T}) where {S<:Integer,T<:Integer} =
  RawContinuedFraction{DEFAULT_INT}(DEFAULT_INT(leading), DEFAULT_INT.(L))

Base.keys(c::RawContinuedFraction) = LinearIndices(1:length(c))
Base.length(c::RawContinuedFraction) = length(c.L) + 1
Base.firstindex(c::RawContinuedFraction) = 1
Base.lastindex(c::RawContinuedFraction) = length(c)
Base.getindex(c::RawContinuedFraction, i::Integer) = i == 1 ? c.leading : c.L[i-1]
Base.getindex(c::RawContinuedFraction, I) = [c[i] for i in I]
Base.eltype(::Type{RawContinuedFraction{T}}) where {T<:Integer} = T
Base.collect(c::RawContinuedFraction) = [c.leading; c.L]
Base.iterate(c::RawContinuedFraction) = c.leading, 1
Base.iterate(c::RawContinuedFraction, state::Int) =
  state < length(c) ? (c[state+1], state+1) : nothing
Base.:(==)(a::RawContinuedFraction, b::RawContinuedFraction) =
  a.leading == b.leading && a.L == b.L

function _raw_rational(c::RawContinuedFraction)
  isempty(c.L) && return c.leading // 1
  c.L[1] == 0 && return c.leading // 0
  reduce(collect(c) |> reverse) do q, l
    l + 1 // q
  end
end

Base.Rational(c::RawContinuedFraction) = _raw_rational(c)
Base.convert(::Type{T}, c::RawContinuedFraction) where {T<:Real} = T(_raw_rational(c))

function Base.show(io::IO, c::RawContinuedFraction)
  print(io, "$(Rational(c)): [$(c.leading); $(join(c.L, ", "))]")
end

positive_form(c::RawContinuedFraction) = ContinuedFraction(Rational(c))

"""
    even_cf(q)
    make_evens(q)

Construct a signed-even (or ORS-adjusted) continued-fraction representation of
`q` as a `RawContinuedFraction`, preserving every generated coefficient.

This raw coefficient transformation comes from the Farey experiments. The
returned object deliberately does not use `CF0` or the canonicalising
`ContinuedFraction` constructor. The preferred-positive normalisation introduced
by commits `a1396cb` (2026-02-26) and `c905855` (2026-04-24) otherwise erases
signed-even representations. Use `positive_form` explicitly only when that
ordinary normal form is desired.

The final coefficient may be `±1` for the ORS odd/odd adjustment, so callers
needing an all-even list should also check their slope-normalisation hypothesis.
"""
function even_cf(L::Number)
  perpFlag = false
  q = ContinuedFraction(L)
  if !iseven(denominator(q) * numerator(q))
    q = CF(q.leading, [q.L[1:end-1]..., q.L[end] - 1])
    perpFlag = true
  end
  q = ContinuedFraction(q)
  remains = 0
  s = 1
  Lnew = BigInt[]
  for (_, p) in enumerate(q.L)
    if remains == 1
      p = s * p > 0 ? s + p : s - p
      remains = 0
    end
    if isodd(p) && remains == 0
      s * p > 0 ? push!(Lnew, s + p) : push!(Lnew, s - p)
      remains = -1
      s = -s
    elseif remains == -1
      append!(Lnew, vcat([[2s, -2s] for i in 1:(p÷2+1)]...)[1:p-1]...)
      s = isodd(p) ? s : -s
      remains = 1
    else
      s * p > 0 ? push!(Lnew, p) : push!(Lnew, -p)
    end
  end
  coefficients = perpFlag ? [Lnew..., sign(Lnew[end])] : Lnew
  RawContinuedFraction(0, coefficients)
end

const make_evens = even_cf
