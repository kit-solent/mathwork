""" MandelbrotSet.jl contains functions to generate the Mandelbrot set.
"""
module MandelbrotSet

export test_point, generate_set, test_stuff, generate_boundary_set

include("./Base.jl")
using .Base

include("./JuliaSet.jl")
import .JuliaSet

""" Returns true if the given point c remains bounded in magnitude by
the given bound after n iterations of the Julia set process z^2 + c.
Note that as the whole Mandelbrot set is within |z| <= 2 we can use
this as a sensible bound
"""
function test_point(c::ComplexF64, n::Int64, bound::Float64 = 2.0)::Bool
    return JuliaSet.test_divergence(0.0+0.0im, c, bound, n)
end

""" Returns true if the given point c passes the Mandelbrot set test with
n iterations and the given bound. Additionally four points around c,
computed by going neighborhood length along the 4 cardinal directions, are
tested and c passes only if at least one of those points fails, i.e. is not
a Mandelbrot point.
"""
function test_boundary(c::ComplexF64, n::Int64, neighborhood::Float64, bound::Float64 = 2.0)::Bool
    return test_point(c, n, bound) && !all((
        test_point(c + neighborhood, n, bound),
        test_point(c - neighborhood, n, bound),
        test_point(c + im*neighborhood, n, bound),
        test_point(c - im*neighborhood, n, bound)
    ))
end

""" Returns all numbers in the complex grid with spacing delta and
r_min <= Re(z) <= r_max, i_min <= Im(z) <= i_max that are in the
mandelbrot set for the given bound and n. If boundary is true then
points are culled based on the test_boundary method instead of test_point
"""
function generate_set(
    r_min::Float64,
    r_max::Float64,
    i_min::Float64,
    i_max::Float64,

    delta::Float64,
    n::Int64;
    bound::Float64 = 2.0)::Vector{ComplexF64}

    result::Vector{ComplexF64} = []
    for r in r_min:delta:r_max
        for i in i_min:delta:i_max
            if test_point(r+i*im, n, bound)
                push!(result, r+i*im)
            end
        end
    end

    return result
end

""" like generate_set but only generates boundary points
"""
function generate_boundary_set(
    r_min::Float64,
    r_max::Float64,
    i_min::Float64,
    i_max::Float64,

    delta::Float64,
    n::Int64,
    neighborhood::Float64;
    bound::Float64 = 2.0)::Vector{ComplexF64}

    result::Vector{ComplexF64} = []
    for r in r_min:delta:r_max
        for i in i_min:delta:i_max
            if test_boundary(r+i*im, n, neighborhood, bound)
                push!(result, r+i*im)
            end
        end
    end

    return result
end


end