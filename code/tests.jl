using LinearAlgebra, StaticArrays, Plots, Nemo, Revise

includet("./Base.jl")
using .Base

includet("./curves/RileySlice.jl")
using .RileySlice

# points = list_riley_points(15)
# println("\rgenerated points         ")

# xs, ys = split_points(complex_to_points(ComplexF64.(points)))

# plot_thing = plot(xs, ys,
#     seriestype = :scatter,
#     aspect_ratio = :equal,
#     fmt = :svg,
#     ms = 0.5,
#     mc = :black
# )

# # now add a pleating ray
# rational = 2//5

# p = RileySlice.polynomial_from_rational(rational)
# println(p)
# p = map_coefficients(RileySlice.CC, p)

# for pt in -10:0.1:10
#     if pt != 2
#         #println(pt)
#         new_roots = roots(p - pt)
#         dotsx, dotsy = complex_to_points((root -> Complex(Float64(real(root)), Float64(imag(root)))).(new_roots))
#         scatter!(plot_thing, dotsx, dotsy, ms=0.7, mc=:red, label= "", markerstrokewidth = 0)
#     end
# end


# savefig(plot_thing, "riley_slice_graph4.svg");


using RileySliceData # currently failing to import the package, Pkg.develop gives an error, waiting on Thomas's help (when its not a sunday)
pts = cusp_point.(farey_sequence(15))
plt = plot(
    real.(pts), imag.(pts),
    seriestype = :scatter,
    aspect_ratio :equal,
    fmt = :svg,
    ms = 0.5,
    mc = :black,
)

savefig(plt, "riley_boundary.svg")