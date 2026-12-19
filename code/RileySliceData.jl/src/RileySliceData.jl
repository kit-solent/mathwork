"""
    RileySliceData

Loading, refinement (Newton polish) and computation for a packaged dataset of
candidate pleating rays of the fully parabolic Riley slice, in the parameter
convention `X(z) = z + 1`, `Y(z) = z / (rho*z + 1)`.

Each slope `s = p/q` in `[1/2, 1]` carries two branches:

  * **outer branch** — the stored real-trace branch, trace `t` from far
    negative up to the trace `-2` cusp endpoint on the candidate slice
    boundary;
  * **eye branch** — the inside-eye continuation, parameterised by cone angle
    `theta` in `[0, 2*pi]`, with trace sweeping from `-2` at `theta = 0` up to
    `+2`, present for 1,543 of the 2,298 packaged slopes.

All values are stored `Float64`. The data are numerical candidates; loading,
refinement and small residuals do not establish discreteness, faithfulness,
or that a branch is a geometric pleating ray.

Refinement is opt-in: `polish_ray` runs a backtracking Newton iteration on the
exact Farey trace polynomial `P_s(rho) = trace` in arbitrary-precision Acb
arithmetic.
"""
module RileySliceData

using CodecZlib: GzipDecompressorStream
using JSON
using Nemo
using Printf
import Farey
import Kleinian
import Riley
using Farey.Monoids: eachgen, FreeGen

export PleatingRay, slope, load_ray, load_archive, archive_slopes, merged_polyline,
       cusp_point, cusp_polyline, farey_interval, cusp_interpolate,
       trace_polynomial, newton_polish, polish_ray,
       residual_report, riley_matrices, word_matrix, word_trace, commutator_trace,
       riley_generators, ray_isometry

const PKG_DIR = dirname(@__DIR__)
const DEFAULT_DATA_DIR = joinpath(PKG_DIR, "data")
const Slope = Rational{Int}

data_dir() = get(ENV, "RILEYSLICEDATA_DATA", DEFAULT_DATA_DIR)
rays_dir() = joinpath(data_dir(), "pleating_rays")
ray_path(s::Slope) = joinpath(rays_dir(), "$(numerator(s))_$(denominator(s)).json.gz")

# ---------------------------------------------------------------- data types

"""
    PleatingRay

Both stored branches for one slope, ordered outward-to-inward on the outer
branch and by increasing cone angle on the eye branch. All values are stored
`Float64`; use `polish_ray` for refined values.
"""
struct PleatingRay
    p::Int
    q::Int
    outer_t::Vector{Float64}          # trace, from the outermost sample to -2
    outer_rho::Vector{ComplexF64}
    eye_theta::Vector{Float64}        # cone angle in [0, 2*pi]; empty if absent
    eye_trace::Vector{Float64}        # trace, from -2 at theta = 0 up to +2
    eye_rho::Vector{ComplexF64}
    eye_w::Vector{ComplexF64}
    metadata::Dict{String,Any}        # provenance only; never validated
end

Base.length(ray::PleatingRay) = length(ray.outer_t) + length(ray.eye_theta)
slope(ray::PleatingRay) = Slope(ray.p, ray.q)

function Base.show(io::IO, ray::PleatingRay)
    print(io, "PleatingRay($(ray.p)/$(ray.q), outer=$(length(ray.outer_t)), ",
        "eye=$(length(ray.eye_theta)))")
end

"""
    merged_polyline(ray) -> (rho, trace)

Single combined polyline: the outer branch (as stored) followed by the eye
branch. The trace `-2` junction sample appears once per branch.
"""
function merged_polyline(ray::PleatingRay)
    return (rho = vcat(ray.outer_rho, ray.eye_rho),
            trace = vcat(ray.outer_t, ray.eye_trace))
end

# ------------------------------------------------------------------ loading

function read_gzip_json(path::AbstractString)
    return open(path, "r") do io
        stream = GzipDecompressorStream(io)
        try
            JSON.parse(stream)
        finally
            close(stream)
        end
    end
end

complex_pairs(v) = [complex(Float64(pair[1]), Float64(pair[2])) for pair in v]

"""
    load_ray(s::Rational{Int}) -> PleatingRay

Load both branches for the stored slope `s` in `[1/2, 1]`. The eye branch is
empty when no continuation was computed for this slope.
"""
function load_ray(s::Slope)
    path = ray_path(s)
    isfile(path) || error("No packaged data for slope $s at $path")
    record = read_gzip_json(path)
    outer = record["outer"]
    eye = record["eye"]
    metadata = Dict{String,Any}(
        "note" => get(record, "note", ""),
        "outer_status" => get(outer, "status", "unknown"),
        "outer_source_sha256" => get(outer, "source_sha256", nothing),
    )
    if haskey(eye, "alpha")
        merge!(metadata, Dict{String,Any}(
            "eye_alpha" => eye["alpha"],
            "eye_status" => get(eye, "status", "unknown"),
            "eye_kind" => get(eye, "kind", nothing),
            "eye_precision_bits" => get(eye, "precision_bits", nothing),
            "eye_heckoid_points" => get(eye, "heckoid_points", []),
            "eye_source_run" => get(eye, "source_run", nothing),
        ))
    end
    return PleatingRay(
        Int(record["p"]), Int(record["q"]),
        Float64.(outer["t"]), complex_pairs(outer["rho"]),
        Float64.(eye["theta"]), Float64.(eye["trace"]),
        complex_pairs(eye["rho"]), complex_pairs(eye["w"]),
        metadata,
    )
end

"""
    archive_slopes(; max_q=nothing) -> Vector{Rational{Int}}

All slopes with packaged data, sorted by (q, p).
"""
function archive_slopes(; max_q::Union{Nothing,Int}=nothing)
    slopes = Slope[]
    for name in readdir(rays_dir())
        endswith(name, ".json.gz") || continue
        p, q = parse.(Int, split(splitext(splitext(name)[1])[1], "_"))
        max_q === nothing || q <= max_q || continue
        push!(slopes, Slope(p, q))
    end
    return sort!(slopes; by = x -> (x.den, x.num))
end

"""
    load_archive(; max_q=nothing) -> Vector{PleatingRay}

Load every packaged ray in (q, p) slope order.
"""
function load_archive(; max_q::Union{Nothing,Int}=nothing)
    return PleatingRay[load_ray(s) for s in archive_slopes(max_q=max_q)]
end

# ------------------------------------------------------------- cusp points

"""
    cusp_point(s::Rational{Int}; polish=true, kwargs...)
    cusp_point(ray::PleatingRay; polish=true, kwargs...)

Return the numerical cusp endpoint `rho` of slope `s`. By default, Newton-refine
the last point of the stored outer branch against the exact Farey trace
polynomial `P_s(rho) = -2`; no all-roots solve or geometric certification is
performed. Set `polish = false` to return the unrefined stored endpoint.
For `0 <= s < 1/2`, reflect the stored result for `1-s` with
`rho(s) = -conj(rho(1-s))`.

Keyword arguments `bits`, `tol`, `maxiter` and `as_bigfloat` are passed to
`newton_polish`, with `rel_tol = 0`. Failure to converge raises an error rather
than silently returning the stored seed.

Unpack coordinates with `real(rho)` and `imag(rho)`. The value is numerical
candidate data, not a certificate of discreteness or slice membership.
"""
function cusp_point(s::Slope; kwargs...)
    if s < 1//2
        0 <= s || error("Slope must lie in [0, 1], got $s")
        return -conj(cusp_point(1 - s; kwargs...))
    end
    s <= 1 || error("Slope must lie in [0, 1], got $s")
    return cusp_point(load_ray(s); kwargs...)
end

function cusp_point(ray::PleatingRay; polish::Bool=true, bits::Int=256,
                    tol::Float64=1e-30, maxiter::Int=60,
                    as_bigfloat::Bool=false)
    seed = ray.outer_rho[end]
    polish || return seed
    result = newton_polish(trace_polynomial(slope(ray)), seed, -2.0;
        bits=bits, tol=tol, rel_tol=0.0, maxiter=maxiter,
        as_bigfloat=as_bigfloat)
    result === nothing && error("Cusp Newton refinement failed for slope $(slope(ray))")
    return result.rho
end

"""
    cusp_polyline(slopes; kwargs...) -> Vector

Load one stored cusp point per slope and return the points in exactly the order
of `slopes`. Connect consecutive entries to obtain line segments, for example
with `zip(points[1:end-1], points[2:end])`. Keywords are those of `cusp_point`.

The caller supplies the ordering: this function does not claim that consecutive
slopes are geometrically adjacent on the Riley boundary. In particular,
`archive_slopes` is sorted by `(q, p)`, not by position along the boundary.
"""
function cusp_polyline(slopes; kwargs...)
    return [cusp_point(s; kwargs...) for s in slopes]
end

"""
    farey_interval(x; max_den=161) -> (lower, upper)

Bracket `x` by adjacent packaged slopes in numerical order. Only stored slopes
with denominator strictly less than `max_den` are considered; an exact stored
result has `lower == upper`. Require `0 <= x <= 1` and `max_den >= 3`.
Inputs in `[0, 1/2)` are handled by reflecting the stored bracket for `1-x`,
exchanging its endpoints, and mapping `s` to `1-s`.

The archive has denominator cutoffs but does not contain every reduced
fraction. This routine always returns available data endpoints, rather than
constructing a theoretical Stern--Brocot endpoint that cannot be loaded.
"""
function farey_interval(x::Real; max_den::Int=161)
    max_den >= 3 || throw(ArgumentError("max_den must be at least 3"))
    isfinite(x) || throw(ArgumentError("x must be finite"))
    0 <= x <= 1 || throw(ArgumentError("x must lie in [0, 1]"))
    if x < 1//2
        stored_lower, stored_upper = farey_interval(1 - x; max_den=max_den)
        return 1 - stored_upper, 1 - stored_lower
    end
    slopes = sort!(archive_slopes(max_q=max_den - 1))
    i = searchsortedfirst(slopes, x)
    if i <= length(slopes) && slopes[i] == x
        return slopes[i], slopes[i]
    end
    return slopes[i - 1], slopes[i]
end

"""
    cusp_interpolate(x; max_den=161, kwargs...) -> NamedTuple

Linearly interpolate between the stored numerical cusp points at the Farey
bracket returned by `farey_interval(x; max_den)`. If
`lower = a/b` and `upper = c/d`, the returned point is
`(1-lambda)*rho_lower + lambda*rho_upper`, where
`lambda = (x-a/b)/(c/d-a/b)`. Keywords are those of `cusp_point`.

Returns `(rho, lower, upper, lambda, rho_lower, rho_upper)`. For an exact slope,
`lambda` is zero and the value is that slope's cusp point. This is piecewise
linear numerical interpolation in slope, not an assertion of geometric
adjacency on the Riley boundary.
"""
function cusp_interpolate(x::Real; max_den::Int=161, kwargs...)
    lower, upper = farey_interval(x; max_den=max_den)
    rho_lower = cusp_point(lower; kwargs...)
    lower == upper &&
        return (rho=rho_lower, lower=lower, upper=upper, lambda=0.0,
                rho_lower=rho_lower, rho_upper=rho_lower)
    rho_upper = cusp_point(upper; kwargs...)
    lambda = Float64((x - lower) / (upper - lower))
    return (rho=(1 - lambda) * rho_lower + lambda * rho_upper,
            lower=lower, upper=upper, lambda=lambda,
            rho_lower=rho_lower, rho_upper=rho_upper)
end

# -------------------------------------------------------------- refinement

const _TRACE_POLY_LOCK = ReentrantLock()
const _TRACE_POLY_RECORDS = Ref{Union{Nothing,Vector{Any}}}(nothing)
const _TRACE_POLY_CACHE = Dict{Slope,Any}()

const _TRACE_POLY_FILE = joinpath(data_dir(), "trace_polynomials.json")

function _trace_coefficients()
    lock(_TRACE_POLY_LOCK) do
        if _TRACE_POLY_RECORDS[] === nothing
            _TRACE_POLY_RECORDS[] = JSON.parsefile(_TRACE_POLY_FILE)["polynomials"]
        end
        return _TRACE_POLY_RECORDS[]
    end
end

"""
    trace_polynomial(s::Rational{Int}) -> ZZPolyRingElem

Exact Farey-word trace polynomial `P_s(rho)` for the packaged slope `s`.
Coefficients are in ascending powers of `rho`.
"""
function trace_polynomial(s::Slope)
    lock(_TRACE_POLY_LOCK) do
        get!(_TRACE_POLY_CACHE, s) do
            for entry in _trace_coefficients()
                Int(entry["p"]) == numerator(s) && Int(entry["q"]) == denominator(s) &&
                    return polynomial_ring(ZZ, "rho")[1](
                        parse.(BigInt, entry["trace_coefficients_ascending"]))
            end
            error("No trace polynomial packaged for slope $s")
        end
    end
end

"""
    newton_polish(P, z0, t; bits=256, tol=1e-14, rel_tol=1e-13, maxiter=60,
                  as_bigfloat=false)

Refine a stored Float64 sample `z0` to a root of `P(rho) = t` by Newton
iteration with backtracking line search in `bits`-bit Acb arithmetic. The
convergence tolerance is `max(tol, rel_tol * |t|)` (absolute near the cusp,
relative in the far field). With `as_bigfloat = true` the refined value is
returned as `Complex{BigFloat}` at the full iteration precision; otherwise it
is truncated to `ComplexF64`.

The iteration stops as soon as the residual falls below the tolerance: stored
Float64 seeds already have residuals around `1e-15`, so refining beyond
Float64 requires `tol` (and, near the cusp, `rel_tol = 0`) well below that.

Returns `(rho, residual, iterations)` or `nothing` on failure.
"""
function newton_polish(P, z0::ComplexF64, t::Float64;
                       bits::Int=256, tol::Float64=1e-14, rel_tol::Float64=1e-13,
                       maxiter::Int=60, as_bigfloat::Bool=false)
    C = AcbField(bits)
    ring, _ = polynomial_ring(C, "rho")
    F = ring(P)
    dF = derivative(F)
    target = C(t)
    tol_i = max(tol, rel_tol * abs(t))

    z = C(real(z0), imag(z0))
    f = Nemo.evaluate(F, z) - target
    iterations = 0
    for iter in 1:maxiter
        Float64(abs(f)) < tol_i && break
        df = Nemo.evaluate(dF, z)
        Float64(abs(df)) > 0 || return nothing
        step = f / df
        accepted = false
        for j in 0:30                        # backtracking line search
            candidate = z - C(2.0^(-j)) * step
            # Recenter to stop interval wrapping; not an interval certificate.
            candidate = C(midpoint(real(candidate)), midpoint(imag(candidate)))
            newf = Nemo.evaluate(F, candidate) - target
            if Float64(abs(newf)) < Float64(abs(f))
                z, f = candidate, newf
                accepted = true
                break
            end
        end
        accepted || return nothing
        iterations = iter
        iter == maxiter && Float64(abs(f)) >= tol_i && return nothing
    end
    return (rho = as_bigfloat ?
                complex(BigFloat(midpoint(real(z))), BigFloat(imag(z))) :
                complex(Float64(real(z)), Float64(imag(z))),
            residual = Float64(abs(f)), iterations = iterations)
end

"""
    polish_ray(ray::PleatingRay; bits=256, tol=1e-14, rel_tol=1e-13,
               maxiter=60, as_bigfloat=false)

Newton-refine every sample of both branches against the exact trace
polynomial `P_s`. Returns a named tuple `(slope, outer, eye,
outer_displacement, eye_displacement)` where each branch is
`(rho, residuals, iterations, failures)`; samples that fail to converge are
left unrefined and counted in `failures`. With `as_bigfloat = true` the
polished samples are `Complex{BigFloat}` at the full `bits` precision.
"""
function polish_ray(ray::PleatingRay; bits::Int=256, tol::Float64=1e-14,
                    rel_tol::Float64=1e-13, maxiter::Int=60,
                    as_bigfloat::Bool=false)
    P = trace_polynomial(slope(ray))

    function polish_branch(traces, rhos)
        T = as_bigfloat ? Complex{BigFloat} : ComplexF64
        out = Vector{T}(undef, length(rhos))
        residuals = fill(NaN, length(rhos))
        iterations = zeros(Int, length(rhos))
        failures = Int[]
        for i in eachindex(rhos)
            result = newton_polish(P, rhos[i], traces[i]; bits=bits, tol=tol,
                rel_tol=rel_tol, maxiter=maxiter, as_bigfloat=as_bigfloat)
            if result === nothing
                out[i] = rhos[i]
                push!(failures, i)
            else
                out[i] = result.rho
                residuals[i] = result.residual
                iterations[i] = result.iterations
            end
        end
        return (rho = out, residuals = residuals, iterations = iterations,
            failures = failures)
    end

    outer = polish_branch(ray.outer_t, ray.outer_rho)
    eye = isempty(ray.eye_theta) ? nothing :
        polish_branch(ray.eye_trace, ray.eye_rho)
    displacement(rhos_new, rhos_old) =
        maximum(abs(z - w) for (z, w) in zip(rhos_new, rhos_old); init=0.0)

    return (
        slope = slope(ray),
        outer = outer,
        eye = eye,
        outer_displacement = displacement(outer.rho, ray.outer_rho),
        eye_displacement = eye === nothing ? 0.0 : displacement(eye.rho, ray.eye_rho),
    )
end

"""
    residual_report(polished)

Print residual and convergence statistics from `polish_ray`.
"""
function residual_report(polished)
    println("Newton polish report for slope ", polished.slope)
    for (name, branch) in (("outer", polished.outer), ("eye", polished.eye))
        branch === nothing && (println("  $name: no data"); continue)
        finite = filter(isfinite, branch.residuals)
        println("  $name: ", length(branch.residuals), " samples, ",
            length(branch.failures), " failures")
        isempty(finite) && continue
        @printf("    residual after polish: max %.3e, median %.3e\n",
            maximum(finite), sort(finite)[div(end, 2) + 1])
    end
    @printf("  max |rho_polished - rho_stored|: outer %.3e, eye %.3e\n",
        polished.outer_displacement, polished.eye_displacement)
    return nothing
end

# --------------------------------------------------------------- computation

"""
    riley_matrices(rho) -> (X, Y)

Parabolic generators as raw `ComplexF64` matrices:
`X(z) = z + 1`, `Y(z) = z / (rho*z + 1)`.
"""
function riley_matrices(rho::ComplexF64)
    X = ComplexF64[1 1; 0 1]
    Y = ComplexF64[1 0; rho 1]
    return X, Y
end

"""
    word_matrix(rho, s) -> Matrix{ComplexF64}

Product of the generator matrices along the Farey word `W_s` evaluated at
`rho`, via `Farey.farey_word`.
"""
function word_matrix(rho::ComplexF64, s::Slope)
    f, g = Farey.Monoids.FreeGen("f g")
    X, Y = riley_matrices(rho)
    images = Dict(f => X, inv(f) => inv(X), g => Y, inv(g) => inv(Y))
    return mapreduce(letter -> images[letter], *,
        eachgen(Farey.farey_word(s, f, g)); init = ComplexF64[1 0; 0 1])
end

"""
    word_trace(rho, s) -> ComplexF64

Trace of the Farey word `W_s` in the Riley representation at `rho`, as a raw
matrix product. Independent of the Acb polynomial used for refinement;
`word_trace(rho, s) ≈ P_s(rho)` up to floating-point rounding (with
`O(eps * ||W||)` word-growth error at large |trace|).
"""
function word_trace(rho::ComplexF64, s::Slope)
    W = word_matrix(rho, s)
    return complex(W[1, 1] + W[2, 2])
end

"""
    commutator_trace(rho) -> ComplexF64

Trace of `[X, Y] = X Y X^{-1} Y^{-1}` at `rho`. For these generators the
trace equals `2 + rho^2`; it is `-2` only at `rho = 2i` (the slope-1/2 cusp),
not on the whole slice.
"""
function commutator_trace(rho::ComplexF64)
    X, Y = riley_matrices(rho)
    K = X * Y * inv(X) * inv(Y)
    return complex(K[1, 1] + K[2, 2])
end

"""
    riley_generators(rho) -> (a, b)

Kleinian isometry generators of the Riley representation at `rho`, via the
vendored `Riley` package (`Riley.rileygroup`).
"""
function riley_generators(rho::ComplexF64)
    return Riley.rileygroup(rho)
end

"""
    ray_isometry(ray::PleatingRay, rho) -> Kleinian isometry

The Farey-word isometry `W_s` at parameter `rho`, via the vendored
`Kleinian`/`Riley` packages.
"""
function ray_isometry(ray::PleatingRay, rho::ComplexF64)
    a, b = riley_generators(rho)
    f, g = Farey.Monoids.FreeGen("f g")
    word = Farey.farey_word(slope(ray), f, g)
    return Riley.wordisometry(word, Dict(f => a, g => b); identity = one(a))
end

end # module
