# Geometric joins, meets and horosphere intersections

Implementation: `src/GeometricOperations.jl`. Tests:
`test/geometric_operations.jl` and `test/coefficient_protocol.jl`.
The formulas follow the fixed conventions in [Geometric algebra kernel](geometric-algebra.md)
and [Geometry and isometries](isometries.md).

## Orientation and polar objects

`unoriented(g)` returns a `GeodesicAxis(g)` view. A `GeodesicAxis` identifies
`g` with `reverse(g)`, while `Geodesic` remains oriented for signed translations
and rotations. `GeodesicAxis` supports incidence, `sameaxis`, equality and
isometry action. The name deliberately avoids Makie's exported `Axis` type.
Do not pass a `GeodesicAxis` to constructors whose mathematical parameter depends on
an oriented axis.

`HyperidealPole(q)` stores a spacelike vector up to nonzero projective scale.
It is not a point in hyperbolic space. `polarplane(q)` returns the genuine
hyperbolic plane with normal `q`. Both objects use `representative` to expose
the stored multivector.

`IntersectionResult{K}` is a typed result with four API functions:

- `kind(r)` returns the symbol `K`;
- `resultvalue(r)` returns the geometric object or associated tuple;
- `invariant(r)` returns the scalar used for classification;
- `residual(r)` returns the raw blade, vector or matrix residual where useful.

`nothing` in `resultvalue` means that there is no single geometric object of
the requested kind, not a failed or invalid computation. For example, skew
geodesics and empty horosphere intersections have no finite point value.
Curves are classified but are not yet separate curve types.

## Joins and perpendicular constructors

`join` extends `Base.join` for geometric objects.

```julia
join(p,q)         # oriented Geodesic p -> q
join(p,q,r)       # oriented plane through three noncollinear points
join(p,L)         # plane through geodesic L and an exterior point
```

A dependent three-point input returns `kind == :degenerate`; an incident point
and geodesic return `kind == :contained`. Ordinary valid two-point joins return
a `Geodesic` directly, and valid higher joins return a `HyperbolicPlane`.

The remaining constructors are

```julia
horospherethrough(q,x)  # null ideal q, finite x
perpendicular(x,P)      # Geodesic x∧normal(P)
perpendicularplane(x,L) # plane normal -unit(x)⌟unit(L); requires x in L
foot(x,P)               # perpendicular foot on plane P
foot(x,L)               # perpendicular foot on geodesic L
```

These use unit Lorentz representatives only where required. Exact unit inputs
are preserved without taking a square root; other inputs require an analytic
square root in their coefficient backend.

## Plane, line and point meets

`meet` computes projective/polar intersections and preserves their causal type.

### Two planes

```julia
meet(P,Q)
```

| `kind` | `resultvalue` |
| --- | --- |
| `:coincident` | The first plane |
| `:geodesic` | `Geodesic(dual(m∧n))`, using the stored normals `n,m` |
| `:asymptotic` | Common `IdealPoint` |
| `:ultraparallel` | Named tuple `(axis,leftfoot,rightfoot,separation)` |

With unit normals and $c=n\cdot m$, the separator is
$\ell=\operatorname{arcosh}|c|$. In the ultraparallel case, $n\wedge m$ is the
common perpendicular axis. A zero square $N^2=0$ is handled before any
geodesic normalisation.

### Geodesic and plane

```julia
meet(L,P) == meet(P,L)
```

| `kind` | `resultvalue` |
| --- | --- |
| `:contained` | The geodesic |
| `:finite` | A `HyperbolicPoint` |
| `:asymptotic` | An `IdealPoint` |
| `:hyperideal` | Named tuple `(pole,plane)` |

The raw vector is `normal(P)⌟representative(L)`. Its square determines the
causal classification.

### Three planes

```julia
meet(P,Q,R)
```

The common vector is `dual(nP∧nQ∧nR)`. Results are `:degenerate`, `:finite`,
`:ideal`, or `:hyperideal`; the last includes both the pole and its polar
plane.

### Two geodesics

```julia
meet(L,M)
```

The implementation converts each simple bivector to two spanning vectors and
computes a generic small-matrix kernel independently of the GA inner-product
formulas. Results distinguish `:coincident`, `:finite`, `:asymptotic`,
`:hyperideal`, and `:skew`. A spacelike common vector gives a coplanar
ultraparallel pair, not skew lines. The present result does not automatically
construct every common perpendicular.

`GeodesicAxis` inputs are accepted and forget line orientation in tests/equality.
Return values are chosen by the deterministic construction signs; call
`unoriented` when oriented blades are not wanted.

## Actual horosphere intersections

`intersection` classifies intersections with a `Horosphere`. Unlike projective
point data, the horosphere null vector's scale deliberately affects the result.

### Plane--horosphere

For normal `n` and null `h`, classify
$\nu^2=(n\cdot h)^2/n^2$:

| Condition | `kind` and value |
| --- | --- |
| $\nu^2=0$ | `:horocycle`, with `(plane,horosphere)` |
| $0<\nu^2<1$ | `:circle`, with `(plane,horosphere)` |
| $\nu^2=1$ | `:tangent`, with the finite tangent point |
| $\nu^2>1$ | `:empty` |

At tangency, the returned point is constructed in projective Lorentz coordinates
before conversion to a `HyperbolicPoint`.

### Geodesic--horosphere

For $B=L/\sqrt{L^2}$, the implementation classifies
$\tau=|(h\lrcorner B)^2|$ without taking the square root:

| Condition | `kind` |
| --- | --- |
| $\tau=0$ | `:one_point`; the horosphere centre is an endpoint |
| $0<\tau<1$ | `:two_points` |
| $\tau=1$ | `:tangent` |
| $\tau>1$ | `:empty` |

The absolute value is required: the contraction has opposite causal signs in
common normal forms. Circle/two-point results currently retain the input
objects; they do not yet construct explicit circle equations or point lists.

### Two horospheres

For $c=-h\cdot k$, first distinguish $c=0$ (common ideal centre). Equal scaled
vectors return `:coincident`; unequal concentric horospheres return
`:concentric`. Otherwise $0<c<2$ gives `:circle`, $c=2$ gives `:tangent`, and
$c>2$ gives `:empty`.

## Exact arithmetic, tolerances and analytic operations

The default `atol=0` uses exact residual predicates. Exact rational and the
parent-dependent coefficient protocol are covered by the tests. Any nonzero
`atol` is an **absolute algebraic residual**, not a projectively invariant
metric tolerance: scaling a plane normal, geodesic blade or horosphere changes
the corresponding raw residual. Use an explicit scale convention before
supplying tolerances.

The routines do not currently certify an interval result or automatically
return `:indeterminate` near a classification boundary. If an error estimate
crosses zero, one, or the horosphere threshold two, raise the precision or treat
that classification as uncertain. `BigFloat` increases precision but is not a
proof certificate.

Square roots and `acosh` occur only when explicitly normalising feet, computing
separation, or constructing a horosphere through a non-unit point. Such calls
require the corresponding analytic operations in the coefficient backend.
