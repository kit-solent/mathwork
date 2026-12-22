""" Graphing.jl contains graphing tools
"""
module Graphing

export fill_boxes, fill_box

using Plots

include("./Main.jl")
using .Main

""" Adds a little transparent box to the existing graph with plot!(...)
"""
function fill_box(plot, box, red = false, border = false)
    box_polygon = Shape([
        (box[1][1], box[1][2]), # bottom left
        (box[1][1]+box[2], box[1][2]), # bottom right
        (box[1][1]+box[2], box[1][2]+box[2]), # top right
        (box[1][1], box[1][2]+box[2]), # top left
    ])
    
    plot!(
        plot, # add to an existing plot
        box_polygon,
        fillalpha = 0.2,
        fillcolor = (red ? :red : :green),
        linecolor = border ? :black : :transparent, # no border
        linewidth = 0.01,
        label = "" # no legend entry
    )
    nothing
end

""" Calls fill_box on every box in the given vector of boxes
"""
function fill_boxes(plot, boxes, red = false, border = false)
    for box in boxes
        fill_box(plot, box, red, border)
    end

    nothing
end

end