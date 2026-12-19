# Geometric constructions in the fixed Cl(3,1), (-,+,+,+) convention.
# Functions here classify before normalising; hyperideal results are not points
# of hyperbolic space and are never coerced into HyperbolicPoint.

"""An orientation-forgetting view of a GA geodesic."""
struct GeodesicAxis{G<:Geodesic}
    geodesic::G
end
GeodesicAxis(L::Multivector) = GeodesicAxis(Geodesic(L))
unoriented(g::Geodesic) = GeodesicAxis(g)
unoriented(a::GeodesicAxis) = a
representative(a::GeodesicAxis) = representative(a.geodesic)
sameaxis(a::GeodesicAxis,b::GeodesicAxis) = sameaxis(a.geodesic,b.geodesic)
sameaxis(a::GeodesicAxis,b::Geodesic) = sameaxis(a.geodesic,b)
sameaxis(a::Geodesic,b::GeodesicAxis) = sameaxis(a,b.geodesic)
Base.:(==)(a::GeodesicAxis,b::GeodesicAxis) = sameaxis(a,b)
Base.isequal(a::GeodesicAxis,b::GeodesicAxis) = a==b
Base.hash(a::GeodesicAxis,h::UInt) = hash(_blade_key(representative(a)),hash(:GeodesicAxis,h))
mapcoefficients(f,a::GeodesicAxis) = GeodesicAxis(mapcoefficients(f,a.geodesic))
function Base.show(io::IO,a::GeodesicAxis)
    print(io,"GeodesicAxis("); show(io,representative(a)); print(io,")")
end
isincident(p::Union{HyperbolicPoint,IdealPoint},a::GeodesicAxis;atol=0) =
    isincident(p,a.geodesic;atol)
Base.in(p::Union{HyperbolicPoint,IdealPoint},a::GeodesicAxis) = isincident(p,a)
(g::AbstractIsometry)(a::GeodesicAxis) = GeodesicAxis(g(a.geodesic))

"""A projective spacelike pole; its polar is a genuine hyperbolic plane."""
struct HyperidealPole{T}
    vector::Multivector{T}
    function HyperidealPole(q::Multivector{T}) where {T}
        w = _geometric_input(q,1)
        _square_scalar(w) > zero(real(scalarpart(w))) ||
            throw(ArgumentError("hyperideal pole must be spacelike"))
        new{T}(q)
    end
end
HyperidealPole(t,x,y,z) = HyperidealPole(clvector(t,x,y,z))
representative(q::HyperidealPole) = q.vector
polarplane(q::HyperidealPole) = HyperbolicPlane(q.vector)
Base.:(==)(a::HyperidealPole,b::HyperidealPole) = _blade_key(a.vector)==_blade_key(b.vector)
Base.isequal(a::HyperidealPole,b::HyperidealPole) = a==b
Base.hash(a::HyperidealPole,h::UInt) = hash(_blade_key(a.vector),hash(:HyperidealPole,h))
mapcoefficients(f,q::HyperidealPole) = HyperidealPole(mapcoefficients(f,q.vector))
(g::AbstractIsometry)(q::HyperidealPole) = HyperidealPole(_linear_action(g,q.vector))
function Base.show(io::IO,q::HyperidealPole)
    print(io,"HyperidealPole("); show(io,q.vector); print(io,")")
end

"""A typed geometric result with kind `K`, value, invariant and residual."""
struct IntersectionResult{K,V,I,R}
    value::V
    invariant::I
    residual::R
    IntersectionResult{K}(value,invariant,residual) where {K} =
        new{K,typeof(value),typeof(invariant),typeof(residual)}(value,invariant,residual)
end
function IntersectionResult(kind::Symbol,value;invariant=nothing,residual=nothing)
    IntersectionResult{kind}(value,invariant,residual)
end
kind(::IntersectionResult{K}) where {K} = K
resultvalue(r::IntersectionResult) = r.value
invariant(r::IntersectionResult) = r.invariant
residual(r::IntersectionResult) = r.residual
function Base.show(io::IO,r::IntersectionResult{K}) where {K}
    print(io,"IntersectionResult(:",K,", ")
    show(io,r.value)
    print(io,"; invariant="); show(io,r.invariant)
    print(io,", residual="); show(io,r.residual); print(io,")")
end

const _PointLike = Union{HyperbolicPoint,IdealPoint}

# Preserve exact unit representatives (including the common rational fixtures).
# Other inputs use the backend's available analytic square root.
function _lorentz_unit(v::Multivector)
    s = real(scalarpart(v*v))
    abs(s) == one(s) ? v : _divide(v,_sqrt_preserving(abs(s)))
end

# A nonzero timelike/null vector determines a unique future representative
# after multiplication by a sign. Constructors perform the final exact checks.
function _finite_future(q::Multivector)
    coefficient(q,1) > zero(coefficient(q,1)) ? HyperbolicPoint(q) : HyperbolicPoint(-q)
end
function _ideal_future(q::Multivector)
    coefficient(q,1) > zero(coefficient(q,1)) ? IdealPoint(q) : IdealPoint(-q)
end

"""Join two distinct finite/ideal points as an oriented geodesic."""
join(p::_PointLike,q::_PointLike) = Geodesic(p,q)

"""Join three noncollinear finite/ideal points as a cooriented plane."""
function join(x::_PointLike,y::_PointLike,z::_PointLike;atol=0)
    J = representative(x)∧representative(y)∧representative(z)
    if all(c -> _incident_zero(c,atol),coefficients(J))
        return IntersectionResult(:degenerate,nothing;residual=J)
    end
    HyperbolicPlane(dual(J))
end

"""Join an exterior point and a geodesic as a cooriented plane."""
function join(x::_PointLike,L::Geodesic;atol=0)
    J = representative(x)∧representative(L)
    if all(c -> _incident_zero(c,atol),coefficients(J))
        return IntersectionResult(:contained,L;residual=J)
    end
    HyperbolicPlane(dual(J))
end
join(x::_PointLike,a::GeodesicAxis;kwargs...) = join(x,a.geodesic;kwargs...)

"""Construct the unique horosphere centred at q and passing through x."""
function horospherethrough(q::IdealPoint,x::HyperbolicPoint)
    xv = _lorentz_unit(representative(x))
    d = -scalarpart(leftcontract(xv,representative(q)))
    iszero(d) && throw(ArgumentError("point and ideal centre are not a finite/ideal pair"))
    Horosphere(_divide(representative(q),d))
end

"""Geodesic through x perpendicular to plane P."""
perpendicular(x::HyperbolicPoint,P::HyperbolicPlane) =
    Geodesic(representative(x)∧representative(P))

"""Plane through an incident point x perpendicular to geodesic L."""
function perpendicularplane(x::HyperbolicPoint,L::Geodesic)
    isincident(x,L) || throw(ArgumentError("point must lie on the geodesic"))
    B = _lorentz_unit(representative(L))
    HyperbolicPlane(-leftcontract(unitvector(x),B))
end
perpendicularplane(x::HyperbolicPoint,a::GeodesicAxis) = perpendicularplane(x,a.geodesic)

"""Perpendicular foot of a finite point on a hyperbolic plane."""
function foot(x::HyperbolicPoint,P::HyperbolicPlane)
    xv = _lorentz_unit(representative(x))
    nv = _lorentz_unit(representative(P))
    q = xv - scalarpart(leftcontract(xv,nv))*nv
    _finite_future(q)
end

"""Perpendicular foot of a finite point on a geodesic."""
function foot(x::HyperbolicPoint,L::Geodesic)
    xv = _lorentz_unit(representative(x))
    B = _lorentz_unit(representative(L))
    _finite_future(leftcontract(xv,B)*B)
end
foot(x::HyperbolicPoint,a::GeodesicAxis) = foot(x,a.geodesic)

# Meet two plane normals. n∧m = 0 is coincidence; a nonzero null square
# is asymptotic; a positive square is the common perpendicular axis.
function meet(P::HyperbolicPlane,Q::HyperbolicPlane;atol=0)
    n,m = representative(P),representative(Q)
    N = n∧m
    if all(c -> _incident_zero(c,atol),coefficients(N))
        return IntersectionResult(:coincident,P;residual=N)
    end
    s = real(scalarpart(N*N))
    if _incident_zero(s,atol)
        q = leftcontract(n,N) # n^2*m-(n·m)n; null, not zero in this branch.
        return IntersectionResult(:asymptotic,_ideal_future(q);invariant=s,residual=N)
    elseif s < zero(s)
        L = Geodesic(dual(m∧n))
        return IntersectionResult(:geodesic,L;invariant=s,residual=N)
    end
    a,b,c = real(scalarpart(n*n)),real(scalarpart(m*m)),real(scalarpart(leftcontract(n,m)))
    axis = Geodesic(N)
    fn,fm = _finite_future(leftcontract(n,N)),_finite_future(leftcontract(m,N))
    r = abs(c)/sqrt(_analytic_value(a)*_analytic_value(b))
    if r < one(r)
        r isa AbstractFloat && one(r)-r <= 16eps(typeof(r)) ||
            throw(DomainError(r,"separation argument below 1; use higher precision"))
        r = one(r)
    end
    ell = acosh(r)
    value = (axis=axis,leftfoot=fn,rightfoot=fm,separation=ell)
    IntersectionResult(:ultraparallel,value;invariant=c,residual=N)
end

function meet(L::Geodesic,P::HyperbolicPlane;atol=0)
    q = leftcontract(representative(P),representative(L))
    if all(c -> _incident_zero(c,atol),coefficients(q))
        return IntersectionResult(:contained,L;residual=q)
    end
    s = real(scalarpart(q*q))
    if _incident_zero(s,atol)
        return IntersectionResult(:asymptotic,_ideal_future(q);invariant=s,residual=q)
    elseif s < zero(s)
        return IntersectionResult(:finite,_finite_future(q);invariant=s,residual=q)
    end
    pole = HyperidealPole(q)
    IntersectionResult(:hyperideal,(pole=pole,plane=polarplane(pole));invariant=s,residual=q)
end
meet(P::HyperbolicPlane,L::Geodesic;kwargs...) = meet(L,P;kwargs...)
meet(a::GeodesicAxis,P::HyperbolicPlane;kwargs...) = meet(a.geodesic,P;kwargs...)
meet(P::HyperbolicPlane,a::GeodesicAxis;kwargs...) = meet(a.geodesic,P;kwargs...)

function meet(P::HyperbolicPlane,Q::HyperbolicPlane,R::HyperbolicPlane;atol=0)
    J = representative(P)∧representative(Q)∧representative(R)
    q = dual(J)
    if all(c -> _incident_zero(c,atol),coefficients(q))
        return IntersectionResult(:degenerate,nothing;residual=q)
    end
    s = real(scalarpart(q*q))
    if _incident_zero(s,atol)
        return IntersectionResult(:ideal,_ideal_future(q);invariant=s,residual=q)
    elseif s < zero(s)
        return IntersectionResult(:finite,_finite_future(q);invariant=s,residual=q)
    end
    pole = HyperidealPole(q)
    IntersectionResult(:hyperideal,(pole=pole,plane=polarplane(pole));invariant=s,residual=q)
end

# Two independent spanning vectors are contractions at a nonzero coefficient
# e_i∧e_j of a simple bivector.
function _geodesic_factors(L::Geodesic;atol=0)
    B = representative(L)
    u = one(scalarpart(B))
    for i in 0:3, j in i+1:3
        if !_incident_zero(coefficient(B,(1<<i)|(1<<j)),atol)
            return leftcontract(basisvector(i,u),B),leftcontract(basisvector(j,u),B)
        end
    end
    throw(ArgumentError("nonzero geodesic bivector has no coordinate pivot"))
end

# Independent small-matrix reference kernel over the coefficient backend.
# A has four columns; integer division is widened to exact rational arithmetic.
function _kernelbasis(A::Matrix{Any};atol=0)
    sample = A[1,1]
    M = copy(A)
    pivots = Int[]
    row = 1
    for col in 1:4
        p = findfirst(r -> !_incident_zero(M[r,col],atol),row:4)
        p === nothing && continue
        pr = row+p-1
        if pr != row
            M[row,:],M[pr,:] = M[pr,:],M[row,:]
        end
        pivot = M[row,col]
        for j in 1:4
            M[row,j] = _fielddiv(M[row,j],pivot)
        end
        for r in 1:4
            r == row && continue
            factor = M[r,col]
            _incident_zero(factor,atol) && continue
            for j in 1:4
                M[r,j] -= factor*M[row,j]
            end
        end
        push!(pivots,col)
        row += 1
        row > 4 && break
    end
    free = [j for j in 1:4 if !(j in pivots)]
    basis = Vector{Vector{Any}}()
    for f in free
        x = Any[zero(sample) for _ in 1:4]
        x[f] = one(sample)
        for (r,col) in enumerate(pivots)
            x[col] = -M[r,f]
        end
        push!(basis,x)
    end
    basis
end

function _combine_vector(a::Multivector,b::Multivector,x)
    x[1]*a+x[2]*b
end

"""Meet two geodesics, retaining finite, ideal, hyperideal and skew cases."""
function meet(L::Geodesic,M::Geodesic;atol=0)
    sameaxis(L,M) && return IntersectionResult(:coincident,GeodesicAxis(L);residual=zero(representative(L)))
    a,b = _geodesic_factors(L;atol)
    c,d = _geodesic_factors(M;atol)
    sample = coefficient(a,1)
    A = Matrix{Any}(undef,4,4)
    for (j,v) in enumerate((a,b,-c,-d)), i in 1:4
        A[i,j] = coefficient(v,1<<(i-1))
    end
    kernel = _kernelbasis(A;atol)
    if isempty(kernel)
        return IntersectionResult(:skew,nothing;invariant=0,residual=A)
    elseif length(kernel) == 2
        return IntersectionResult(:coincident,GeodesicAxis(L);residual=A)
    end
    x = kernel[1]
    q = _combine_vector(a,b,x)
    s = real(scalarpart(q*q))
    if _incident_zero(s,atol)
        return IntersectionResult(:asymptotic,_ideal_future(q);invariant=s,residual=x)
    elseif s < zero(s)
        return IntersectionResult(:finite,_finite_future(q);invariant=s,residual=x)
    end
    IntersectionResult(:hyperideal,HyperidealPole(q);invariant=s,residual=x)
end
meet(a::GeodesicAxis,b::GeodesicAxis;kwargs...) = meet(a.geodesic,b.geodesic;kwargs...)
meet(a::GeodesicAxis,b::Geodesic;kwargs...) = meet(a.geodesic,b;kwargs...)
meet(a::Geodesic,b::GeodesicAxis;kwargs...) = meet(a,b.geodesic;kwargs...)

"""Classify the actual intersection of two horospheres/horosphere objects."""
function intersection(P::HyperbolicPlane,H::Horosphere;atol=0)
    n,h = representative(P),representative(H)
    nh = real(scalarpart(leftcontract(n,h)))
    nu2 = _fielddiv(nh*nh,real(scalarpart(n*n)))
    if _incident_zero(nh,atol)
        return IntersectionResult(:horocycle,(plane=P,horosphere=H);invariant=nu2,residual=nh)
    end
    if _incident_zero(nu2-one(nu2),atol)
        x = _divide(h,nu2) - _divide(n,nh)
        return IntersectionResult(:tangent,_finite_future(x);invariant=nu2,residual=nh)
    elseif zero(nu2) < nu2 < one(nu2)
        return IntersectionResult(:circle,(plane=P,horosphere=H);invariant=nu2,residual=nh)
    end
    IntersectionResult(:empty,nothing;invariant=nu2,residual=nh)
end
intersection(H::Horosphere,P::HyperbolicPlane;kwargs...) = intersection(P,H;kwargs...)

function intersection(L::Geodesic,H::Horosphere;atol=0)
    h,B = representative(H),representative(L)
    u = leftcontract(h,B)
    u2 = real(scalarpart(u*u))
    b2 = real(scalarpart(B*B))
    tau = abs(_fielddiv(u2,b2))
    if _incident_zero(tau,atol)
        return IntersectionResult(:one_point,(geodesic=L,horosphere=H,centre=idealcenter(H));invariant=tau,residual=u)
    elseif _incident_zero(tau-one(tau),atol)
        return IntersectionResult(:tangent,(geodesic=L,horosphere=H);invariant=tau,residual=u)
    elseif zero(tau) < tau < one(tau)
        return IntersectionResult(:two_points,(geodesic=L,horosphere=H);invariant=tau,residual=u)
    end
    IntersectionResult(:empty,nothing;invariant=tau,residual=u)
end
intersection(H::Horosphere,L::Geodesic;kwargs...) = intersection(L,H;kwargs...)
intersection(a::GeodesicAxis,H::Horosphere;kwargs...) = intersection(a.geodesic,H;kwargs...)
intersection(H::Horosphere,a::GeodesicAxis;kwargs...) = intersection(a.geodesic,H;kwargs...)

function intersection(H::Horosphere,K::Horosphere;atol=0)
    h,k = representative(H),representative(K)
    c = -real(scalarpart(leftcontract(h,k)))
    if _incident_zero(c,atol)
        if h == k
            return IntersectionResult(:coincident,H;invariant=c,residual=c)
        end
        return IntersectionResult(:concentric,(horospheres=(H,K),);invariant=c,residual=c)
    elseif _incident_zero(c-2one(c),atol)
        return IntersectionResult(:tangent,(horospheres=(H,K),);invariant=c,residual=c)
    elseif zero(c) < c < 2one(c)
        return IntersectionResult(:circle,(horospheres=(H,K),);invariant=c,residual=c)
    end
    IntersectionResult(:empty,nothing;invariant=c,residual=c)
end
