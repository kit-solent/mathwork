"""
    Kleinian

Tools for studying Kleinian groups and hyperbolic geometry.

The geometric algebra kernel uses the metric (-,+,+,+). See
`docs/geometric-algebra.md` for storage and operation conventions.
"""
module Kleinian

using StaticArrays: SVector, SMatrix
import LinearAlgebra: dot, ⋅
import Base: join

# All files share the Kleinian namespace. Load foundations before their users.
include("Coefficients.jl")
include("GeometricAlgebra.jl")
include("HyperbolicGeometry.jl")
include("HyperbolicObjects.jl")
include("Isometries.jl")
include("Models.jl")
include("GeometricOperations.jl")
include("Boundary.jl")
# Plotting interfaces live here; Makie methods live in ext/KleinianMakieExt.jl.
include("Visualization.jl")

export AbstractIsometry, GeodesicAxis, basisblade, basisvector, checked_inverse, cliffordconjugate,
       clvector, coefficient, coefficient_complex, coefficient_imaginary_unit, coefficient_isfinite,
       coefficients, complexcoordinate, complexidealpoint, coordinates, crossratio,
       distance, dot, dual, Elliptic, foot, Geodesic,
       geometricproduct, grade, gradeinvolution, HalfTurn, Horosphere, horospherethrough,
       HyperbolicPlane, hyperbolicplot, hyperbolicplot!, HyperbolicPoint, HyperidealPole,
       idealcenter, IdealPoint, intersection, IntersectionResult, invariant, isidentity,
       isincident, IsometryProduct, join, kind, leftcontract,
       mapcoefficients, matrix, meet, MobiusIsometry, modelboundary!, modelcoordinates,
       modelidealpoint, modelpoint, Multivector, Parabolic, perpendicular, perpendicularplane,
       plotgeometry, polarplane, representative, rescale, residual, resultvalue, sameaxis,
       scalar, scalarpart, sl2matrix, Translation, undual, unitvector, unoriented, versor,
       VersorIsometry, wedge, ∧, ⋅

end
