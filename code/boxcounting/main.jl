""" boxcounting/main.jl uses the code in boxcounting/curves/RileySlice.jl
to approximate the boxcounting dimension of the Riley slice.
"""

using Revise # hopefully means I don't have to restart a julia session to re-run code
using LinearAlgebra, StaticArrays, Plots, Nemo

using CurveFit
using CommonSolve: solve

includet("../common/Main.jl")
using .Main

includet("./BoxCounting.jl")
using .BoxCounting

includet("../common/Graphing.jl")
using .Graphing

includet("./curves/RileySlice.jl")
using .RileySlice

using RileySliceData

const DEN_LIM = 60 # the stored data only goes up to this point
const EPSILON = 0.0001
const SPLIT_FACTOR = 2
const riley_box = Box((Vec2([-4.01, -0.01]), 8.02))
const DISREGARD = 4 # remove some of the first points as large box approximations are meaningless

const N = 100 # how fine should the fitted curves be

# shift points away from negatives (which will break log fitting) then back again afterwards
const SAFETY_SHIFT = 100

pts = riley_points_data(DEN_LIM)

data = pt_seg_grids(riley_box, EPSILON, SPLIT_FACTOR, pts; status_updates = true)
pt_time     = data[1]
log_pt_bc   = -log.(data[2])
log_pt_eps  = log.(data[3])
inv_pt_eps  = 1 ./ data[3]
seg_time    = data[4]
log_seg_bc  = -log.(data[5])
log_seg_eps = log.(data[6])
inv_seg_eps = 1 ./ data[6]

log_pt_bc = log_pt_bc[DISREGARD+1:end]
log_pt_eps = log_pt_eps[DISREGARD+1:end]
inv_pt_eps = inv_pt_eps[DISREGARD+1:end]
log_seg_bc = log_seg_bc[DISREGARD+1:end]
log_seg_eps = log_seg_eps[DISREGARD+1:end]
inv_seg_eps = inv_seg_eps[DISREGARD+1:end]

println()
println("-log(pt box count): $log_pt_bc")
println("log(pt epsilon): $log_pt_eps")
println("1/epsilon (pt): $inv_pt_eps")
println("-log(seg box count): $log_seg_bc")
println("log(seg epsilon): $log_seg_eps")
println("1/epsilon (seg): $inv_seg_eps")

#region point based cull logs
pt_plot = plot(
    log_pt_bc, log_pt_eps,
    xlabel = "-log(boxcount)", ylabel = "log(epsilon)",
    title = "Point based cull: -log(boxcount) against log(epsilon)",
    titlefontsize = 13,

    seriestype = :scatter,
    ms = 1, mc = :black,
)

plot!(pt_plot, # add some segments between the points
    log_pt_bc, log_pt_eps,
    label = "",
    linewidth = 0.15,
)

fit = solve(CurveFitProblem(log_pt_bc .+ SAFETY_SHIFT, log_pt_eps .+ SAFETY_SHIFT), LogCurveFitAlgorithm())
unshifted_fit(x) = fit(x+SAFETY_SHIFT)-SAFETY_SHIFT

xs = range(min(log_pt_bc...), -2, length = N)

savefig(plot(xs, unshifted_fit.(xs)), "results/problematic_linear_thing.png") # TODO: The log fit is looking linear

plot!(pt_plot, # add the fitted curve
    xs, unshifted_fit.(xs),
    linecolor = :red,
    label = "fitted log curve extended to -2",
)
#endregion point based cull logs

#region point based cull accuracy
pt_plot2 = plot(
    inv_pt_eps, log_pt_bc ./ log_pt_eps,
    xlabel = "1/epsilon", ylabel = "dimension",
    title = "Point based cull: 1/epsilon against box dimension",
    titlefontsize = 13,
    seriestype = :scatter,
    ms = 1, mc = :black,
)

fit = solve(CurveFitProblem(inv_pt_eps .+ SAFETY_SHIFT, log_pt_bc ./ log_pt_eps .+ SAFETY_SHIFT), LogCurveFitAlgorithm())
unshifted_fit(x) = fit(x+SAFETY_SHIFT)-SAFETY_SHIFT

xs = range(min(inv_pt_eps...), 3*10^4, length = N)
plot!(pt_plot2, # add the fitted curve
    xs, unshifted_fit.(xs),
    linecolor = :red,
    label = "fitted log curve extended to 3*10^4",
)
#endregion point based cull accuracy

#region segment based cull logs
seg_plot = plot(
    log_seg_bc, log_seg_eps,
    xlabel = "-log(boxcount)", ylabel = "log(epsilon)",
    title = "Segment based cull: -log(boxcount) against log(epsilon)",
    titlefontsize = 13,
    fmt = :svg, grid = false,

    seriestype = :scatter,
    ms = 1, mc = :black,
)

plot!(seg_plot, # add some segments between the points
    log_seg_bc, log_seg_eps,
    label = "",
    linewidth = 0.15,
)

fit = solve(CurveFitProblem(log_seg_bc, log_seg_eps), LinearCurveFitAlgorithm())

xs = range(min(log_seg_bc...), -2, length = N)
plot!(seg_plot, # add the fitted curve
    xs, fit.(xs),
    linecolor = :red,
    label = "fitted linear curve extended to -2",
)
#endregion segment based cull logs

#region segment based cull accuracy
seg_plot2 = plot(
    inv_seg_eps, log_seg_bc ./ log_seg_eps,
    xlabel = "1/epsilon", ylabel = "dimension",
    title = "Segment based cull: 1/epsilon against box dimension",
    titlefontsize = 13,
    seriestype = :scatter,
    ms = 1, mc = :black,
)

fit = solve(CurveFitProblem(inv_seg_eps .+ SAFETY_SHIFT, log_seg_bc ./ log_seg_eps .+ SAFETY_SHIFT), LogCurveFitAlgorithm())
unshifted_fit(x) = fit(x+SAFETY_SHIFT)-SAFETY_SHIFT

xs = range(min(inv_seg_eps...), 3*10^4, length = N)
plot!(seg_plot2, # add the fitted curve
    xs, unshifted_fit.(xs),
    linecolor = :red,
    label = "fitted log curve extended to 3*10^4",
)
#endregion segment based cull accuracy

savefig(pt_plot, "results/point_based_cull_logs_graph.svg")
savefig(seg_plot, "results/segment_based_cull_logs_graph.svg")
savefig(pt_plot2, "results/point_based_cull_accuracy_graph.png")
savefig(seg_plot2, "results/segment_based_cull_accuracy_graph.png")

# take the last of each approximation (the most accurate one)
# and compute the dimension.
pt_based_dim = last(log_pt_bc)/last(log_pt_eps)
seg_based_dim = last(log_seg_bc)/last(log_seg_eps)

println()
println("Data points generated: pt based = $(length(log_pt_bc)+DISREGARD), seg based = $(length(log_seg_bc)+DISREGARD)")
println("The first $DISREGARD are disregarded.")
println()
println("The final point based boxcounting dimension approximation is $pt_based_dim")
println("The final segment based boxcounting dimension approximation is $seg_based_dim")
println("Point based culling took $(pt_time)s")
println("Segment based culling took $(seg_time)s")
