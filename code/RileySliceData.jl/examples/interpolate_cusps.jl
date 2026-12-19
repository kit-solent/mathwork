# Farey brackets and linear interpolation between stored cusp points.
#
#   julia --project=. examples/interpolate_cusps.jl [x [max_den]]

using RileySliceData

x = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 0.57735026919
max_den = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 21

lower, upper = farey_interval(x; max_den=max_den)
a = cusp_interpolate(x; max_den=max_den)
println("x = $x, denominator bound < $max_den")
println("Farey interval: $lower < x < $upper" *
    (lower == upper ? " (exact endpoint)" : ""))
println("Interpolation weight lambda = $(a.lambda)")
println("rho_lower = $(a.rho_lower)")
println("rho_upper = $(a.rho_upper)")
println("interpolated rho = $(a.rho)")
