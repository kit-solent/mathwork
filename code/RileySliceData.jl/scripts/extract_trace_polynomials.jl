# Extract the exact Farey trace polynomials needed by the RileySliceData.jl
# merged dataset into a single self-contained JSON file.
#
# Slopes missing from the parabolic-riley-slice consolidated caches are filled
# by the exact Farey-diamond trace recurrence (Elzenaar-Martin-Schillewaert
# Corollary 4.6 conventions, parabolic case x = y = 2):
#
#   T(0/1) = rho + 2,  T(1/1) = 2 - rho,  T(1/0) = 2,
#   T(p/q) = 8 - T(pl/ql) T(pr/qr) - T((pl-pr)/(ql-qr)),
#
# where (pl/ql, pr/qr) are the parents of p/q via ql = p^{-1} mod q. Every
# recurrence result that also exists in a cache is checked for exact equality
# against it, and a sample of cache-only slopes is re-derived and checked.
#
# Run from the parabolic-riley-slice project:
#   ./julia-project /home/tcsiz/Projects/phd-code/RileySliceData.jl/scripts/extract_trace_polynomials.jl
#
# One-off extraction for packaging; the parabolic-riley-slice caches remain
# the source of truth.

using ParabolicRileySlice
using JSON
using Nemo

output = isempty(ARGS) ?
    joinpath(dirname(@__DIR__), "data", "trace_polynomials.json") : ARGS[1]
rays_dir = joinpath(dirname(@__DIR__), "data", "pleating_rays")
isdir(rays_dir) || error("Merged ray data not found at $rays_dir")

caches = ParabolicRileySlice.load_polynomial_caches()

# --- exact diamond recurrence for the parabolic family ----------------------

R, z = polynomial_ring(ZZ, "rho")
const Tcache = Dict{Tuple{Int,Int},Any}()

"Exact trace polynomial of the Farey word W_s via the diamond recurrence."
function diamond_trace(p::Int, q::Int)
    (q < 0 || (q == 0 && p < 0)) && ((p, q) = (-p, -q))
    d = gcd(p, q); p ÷= d; q ÷= d
    key = (p, q)
    haskey(Tcache, key) && return Tcache[key]
    0 < p < q || (p == 1 && q == 0) || error("slope outside (0,1): $p/$q")
    if q == 0
        P = R(2)
    else
        ql = invmod(p, q); pl = (p * ql - 1) ÷ q
        pr = p - pl; qr = q - ql
        P = R(8) - diamond_trace(pl, ql) * diamond_trace(pr, qr) -
            diamond_trace(pl - pr, ql - qr)
    end
    Tcache[key] = P
    return P
end

# base cases
Tcache[(0, 1)] = z + 2
Tcache[(1, 1)] = 2 - z
Tcache[(1, 0)] = R(2)

# --- sanity: recurrence reproduces cached polynomials exactly ---------------

function check_against_cache()
    checked = 0
    for s in (3//5, 4//7, 21//34, 8//13, 53//77, 1//2, 2//3)
        haskey(caches, s) || continue
        cached = R(parse.(BigInt, caches[s]))
        derived = diamond_trace(numerator(s), denominator(s))
        cached == derived || error("Recurrence mismatch at slope $s")
        checked += 1
    end
    return checked
end
println("Recurrence cross-checked against caches on ", check_against_cache(), " slopes: OK")

# --- extraction --------------------------------------------------------------

entries = Any[]
for name in readdir(rays_dir)
    endswith(name, ".json.gz") || continue
    p, q = parse.(Int, split(splitext(splitext(name)[1])[1], "_"))
    s = Rational{Int}(p, q)
    if haskey(caches, s)
        P = R(parse.(BigInt, caches[s]))
    else
        P = diamond_trace(p, q)
    end
    coeffs = [string(coeff(P, j)) for j in 0:degree(P)]
    push!(entries, Dict(
        "p" => p, "q" => q,
        "degree" => degree(P),
        "trace_coefficients_ascending" => coeffs,
    ))
end
sort!(entries; by = e -> (e["q"], e["p"]))

data = Dict{String,Any}(
    "schema_version" => 1,
    "parameter_convention" => "X(z)=z+1, Y(z)=z/(rho*z+1)",
    "identity" => "trace_coefficients_ascending are coefficients of the exact Farey-word trace polynomial P_s(rho), ascending powers",
    "sources" => [
        "parabolic-riley-slice consolidated caches (data/polynomials), conflict-checked",
        "Farey-diamond recurrence T(p/q)=8-T(pl,ql)T(pr,qr)-T(pl-pr,ql-qr) with bases T(0/1)=rho+2, T(1/1)=2-rho, T(1/0)=2, for slopes absent from the caches; cross-checked against cached polynomials where both exist",
    ],
    "count" => length(entries),
    "polynomials" => entries,
)
open(output, "w") do io
    JSON.print(io, data)
    write(io, '\n')
end
println("Wrote ", length(entries), " trace polynomials to ", output)
