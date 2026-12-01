""" Base.jl contains types and basic functionality used by all other fractal modules
"""
module Base

export Vec2, Segment, DSegment, Line, Box, Entity
export rot_vec2, split_points, complex_to_vectors, complex_to_points

using StaticArrays

# some new types
Vec2 = SVector{2,Float64} # Cartesian 2-space vector
Segment = SVector{2,Vec2} # A line segment determined by its endpoints
DSegment = Tuple{Segment, Vec2} # a line segment along with a unit normal vector
Line = Vector{Vec2} # A line composed of segments
Box = Tuple{Vec2, Float64} # represents an axis aligned box as a bottom left corner position and a side length
Entity = Union{Vec2, Segment} # a fractal can be represented by points or line segments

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

""" Converts a vector of complex numbers into a vector of real
values and a vector of imaginary values like in split_points
"""
function complex_to_vectors(points::Vector{ComplexF64})::NTuple{2, Vector{Float64}}
    return split_points(complex_to_points(points))
end

""" Converts a vector of complex numbers into a vector of Vec2 points
"""
function complex_to_points(nums::Vector{ComplexF64})::Vector{Vec2}
    result::Vector{Vec2} = []

    for num in nums
        push!(result, [real(num), imag(num)])
    end

    return result
end

end