using LinearAlgebra, StaticArrays, Plots, Nemo, Revise

includet("./Main.jl")
using .Main

includet("./BoxCounting.jl")
using .BoxCounting

includet("./Graphing.jl")
using .Graphing

function farey_sequence(den_limit)
    rationals = [0//1]

    for den in 1:den_limit
        for num in 1:den
            if gcd(num, den) == 1
                push!(rationals, num//den)
            end
        end
    end

    return rationals
end

const EPSILON = 0.01


using RileySliceData
seq = sort(farey_sequence(60)) # the stored data only goes up to this point
cusps = cusp_point.(seq) # complex numbers
xs, ys = real.(cusps), imag.(cusps)
pts = [Vec2([x, y]) for (x,y) in zip(xs, ys)] # Vec2 points
num_pts = length(seq)
segs = [Segment([a, b]) for (a, b) in zip(pts[1:end-1], pts[2:end])]

riley_box = Box((Vec2([-4.01, -0.01]), 8.02))
full, empty = calculate_grid(riley_box, EPSILON, 2, segs)

plt = plot(xs, ys, label = "Cusp Points ($num_pts)",
    seriestype = :scatter,
    aspect_ratio = :equal, fmt = :svg,
    ms = 0.005, mc = :transparent,
    grid = false,
    size = (9000, 6000),
    series_annotations = (x -> Plots.text(x, 1)).(string.((x -> round(x; digits=4)).(cusps))),
)

plot!(plt, xs, ys, label = "Segments",
    linewidth = 0.015, linecolor = :black)

plot!(plt; title = "Upper half Riley Slice Boundary",
    titlefondsize = 13)

fill_boxes(plt, full, true, true)
fill_boxes(plt, empty, false, true)

savefig(plt, "riley_boundary.svg")
epsilon = length(full) > 0 ? full[1][2] : EPSILON
dim = box_dim(length(full), epsilon)
println("estimated dimension is $dim")