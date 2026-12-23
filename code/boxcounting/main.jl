""" boxcounting/main.jl uses the code in boxcounting/curves/RileySlice.jl
to approximate the boxcounting dimension of the Riley slice.
"""

# using Revise # hopefully means I don't have to restart a julia session to re-run code
using LinearAlgebra, StaticArrays, Plots, Nemo

include("../common/Main.jl")
using .Main

include("./BoxCounting.jl")
using .BoxCounting

include("../common/Graphing.jl")
using .Graphing

include("./curves/RileySlice.jl")
using .RileySlice

using RileySliceData

const DEN_LIM = 60 # the stored data only goes up to this point
const EPSILON = 0.01

pts = riley_points_data(DEN_LIM)
xs, ys = first.(pts), last.(pts)
segs = riley_segments_data(DEN_LIM)

riley_box = Box((Vec2([-4.01, -0.01]), 8.02))

full, empty = calculate_grid(riley_box, EPSILON, 2, segs)

plt = plot(
    xs, ys, label = "Riley Slice Segments ($(length(segs)))",
    title = "Upper half Riley Slice Boundary",
    titlefontsize = 13,
    linewidth = 0.015, linecolor = :black,
    fmt = :svg, grid = false, aspect_ratio = :equal,
)

fill_boxes(plt, full, true, true)
fill_boxes(plt, empty, false, true)

savefig(plt, "riley_boundary.svg")

epsilon = length(full) > 0 ? full[1][2] : EPSILON
dim = box_dim(length(full), epsilon)
println("estimated dimension is $dim")