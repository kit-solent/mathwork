import Symbolics
import PolynomialRoots

using LinearAlgebra, StaticArrays, Nemo, Plots

include("./Base.jl")
using .Base

include("./RileySlice.jl")
using .RileySlice

points = list_riley_points(30)
println("generated points")

xs, ys = split_points(complex_to_points(ComplexF64.(points)))

plot_thing = plot(xs, ys,
    seriestype = :scatter,
    aspect_ratio = :equal,
    fmt = :svg,
    ms = 0.3,
    mc = :black
)

savefig(plot_thing, "riley_slice_graph2.svg")