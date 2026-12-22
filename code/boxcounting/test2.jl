using LinearAlgebra, StaticArrays, Plots, Nemo, Revise

includet("./Main.jl")
using .Main

includet("./BoxCounting.jl")
using .BoxCounting

includet("./Graphing.jl")
using .Graphing

seg_hor = Segment([
    Vec2([-0.92, 1.315]),
    Vec2([-0.89, 1.315])
])

seg_vrt = Segment([
    Vec2([-0.9154, 1.3085]),
    Vec2([-0.9093, 1.3261])
])

println(BoxCounting.segs_intersect(seg_hor, seg_vrt))