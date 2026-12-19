# Quickstart: load, refine and compute with one packaged pleating ray.
#
#   julia --project=. examples/quickstart.jl [p/q ...]      (default 3/5)

using RileySliceData
using Printf

slopes = isempty(ARGS) ? [3 // 5] :
    [Rational{Int}(parse(Rational{Int}, replace(a, "/" => "//"))) for a in ARGS]

for s in slopes
    println("="^70)
    ray = load_ray(s)
    println("Loaded: ", ray, "   (", length(ray), " samples)")
    println("  outer: trace from ", ray.outer_t[1], " to ", ray.outer_t[end])
    isempty(ray.eye_theta) || println("  eye: theta in [0, ", ray.eye_theta[end],
        "], trace from ", ray.eye_trace[1], " to ", ray.eye_trace[end])

    println("\nComputation at the stored cusp endpoint:")
    cusp = ray.outer_rho[end]
    println("  raw matrix word trace: ", word_trace(cusp, s))
    println("  commutator trace:      ", commutator_trace(cusp))

    println("\nOpt-in Newton refinement (Float64 output):")
    polished = polish_ray(ray)
    residual_report(polished)

    println("\nFull-precision refinement (BigFloat output, 512 bits):")
    hi = polish_ray(ray; bits=512, tol=1e-40, rel_tol=0.0, as_bigfloat=true)
    residual_report(hi)
end
