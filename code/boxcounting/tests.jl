using LinearAlgebra, StaticArrays, Plots, Nemo, Revise

includet("../common/Main.jl")
using .Main

includet("./BoxCounting.jl")
using .BoxCounting

includet("../common/Graphing.jl")
using .Graphing


# certain boxes fail to show as full despite having line segment through them
# this test is the top most failing box on the left side of the slice and the
# data is taken from Inkscape inspection.

curve_seg = Segment([
    Vec2([305.675, 284.603]),
    Vec2([305.635, 284.223])
])

box_top = Segment([
    Vec2([305.392, 284.272]),
    Vec2([305.695, 284.272])
])

println(BoxCounting.segs_intersect(curve_seg, box_top)) # true