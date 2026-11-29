""" The MandelbrotSet module contains functions to generate the Mandlebrot set.
"""
module MandelbrotSet

# export

include("./Base.jl")
using .Base

include("./JuliaSet.jl")
import .JuliaSet

""" Returns true if the given point c remains bounded in magnitude by
the given bound after n iterations of the Julia set process z^2 + c.
Note that as the whole Mandlebrot set is within |z| <= 2 we can use
this as a sensible bound
"""
function test_point(c::ComplexF64, bound::Float64 = 2.0, n::UInt64)::Bool
    return JuliaSet.test_divergence(0, c, bound, n)
end

""" Returns all numbers in the complex grid with spacing delta and
r_min <= Re(z) <= r_max, i_min <= Im(z) <= i_max that are in the
mandlebrot set for the given bound and n.
"""
function generate_set(
    r_min::Float64,
    r_max::Float64,
    i_min::Float64,
    i_max::Float64,

    delta::Float64,
    n::Uint64,
    bound::Float64 = 2.0)::Vector{ComplexF64}

    result::Vector{ComplexF64} = []
    for r in r_min:delta:r_max
        for i in i_min:delta:i_max
            if test_point(r+i*im, bound, n)
                push!(result, r+i*im)
            end
        end
    end

    return result
end

end