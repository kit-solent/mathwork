""" The Base module contains types and basic functionality used by
all other fractal modules
"""
module Base

export Vec2, Segment, DSegment, Line, Box, rot_vec2, split_points

using StaticArrays

# some new types
Vec2 = SVector{2,Float64} # Cartesian 2-space vector
Segment = SVector{2,Vec2} # A line segment determined by its endpoints
DSegment = Tuple{Segment, Vec2} # a line segment along with a unit normal vector
Line = Vector{Vec2} # A line composed of segments
Box = Tuple{Vec2, Float64} # represents an axis aligned box as a bottom left corner position and a side length.

""" Rotates the given Vec2 by the given amount theta in radians
"""
function rot_vec2(vec2::Vec2, theta::Float64)::Vec2
    return [cos(theta) -sin(theta); sin(theta) cos(theta)] * vec2
end

""" Converts a vector of points into a vector of x values and
a vector of y values
"""
function split_points(points::Line)::NTuple{2, Vector{Float64}}
    xs::Vector{Float64} = []
    ys::Vector{Float64} = []

    for point in points
        push!(xs, point[1])
        push!(ys, point[2])
    end

    return (xs, ys)
end

end