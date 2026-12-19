# Load numerical cusp points and construct line segments between them.
#
#   julia --project=. examples/cusps.jl

using RileySliceData
using Printf

s = 3 // 5
rho = cusp_point(s)                    # one Newton refinement, not all roots
@printf("Cusp for slope %s: rho = %.16f %+.16fim\n", s, real(rho), imag(rho))
@printf("Coordinates for box counting: (x, y) = (%.16f, %.16f)\n",
    real(rho), imag(rho))

# Use polish=false to inspect the unrefined stored endpoint.
stored = cusp_point(s; polish=false)
@printf("Stored seed displacement: %.3e\n", abs(rho - stored))

# The caller chooses the order. This short list is only an API example, not a
# claim that these two cusps are adjacent on the geometric Riley boundary.
points = cusp_polyline([1 // 2, 3 // 5])
segments = collect(zip(points[1:end-1], points[2:end]))
println("One segment, represented by its two endpoints: ", segments[1])

# For deeper numerical experiments, enumerate the available slopes as follows:
#   slopes = filter(!=(1 // 1), archive_slopes(max_q=40))
# This is a (q, p)-sorted data inventory, not a boundary-adjacency ordering.
