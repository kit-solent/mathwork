""" JuliaSet.jl contains functions to generate Julia sets.
"""
module JuliaSet

export test_divergence, test_julia_boundary, generate_julia_set, generate_julia_boundary_set

include("./Base.jl")
using .Base

""" Returns true if the given point remains bounded by the given bound after n
iterations of the z_{n+1} = z_n^2 + c Julia set process. This function assumes
that the given z0 is bounded by the given bound
"""
function test_divergence(z0::ComplexF64, c::ComplexF64, bound::Float64, n::Int64)::Bool
    z = z0

    for i in 1:n
        z = z^2 + c

        if abs(z) > bound
            return false
        end
    end

    return true
end

""" Returns true if the given point c passes the Julia set test with
n iterations and the given bound. Additionally four points around c,
computed by going neighborhood length along the 4 cardinal directions, are
tested and c passes only if at least one of those points fails, i.e. is not
a Mandelbrot point.
"""
function test_julia_boundary(z0::ComplexF64, c::ComplexF64, n::Int64, neighborhood::Float64, bound::Float64 = 2.0)::Bool
    return test_divergence(z0, c, bound, n) && !all((
        test_divergence(z0 + neighborhood, c, bound, n),
        test_divergence(z0 - neighborhood, c, bound, n),
        test_divergence(z0 + im*neighborhood, c, bound, n),
        test_divergence(z0 - im*neighborhood, c, bound, n)
    ))
end

""" Returns all numbers in the complex grid with spacing delta and
r_min <= Re(z) <= r_max, i_min <= Im(z) <= i_max that are in the
Julia set for the given bound, c, and n.
"""
function generate_julia_set(
    c::ComplexF64,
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
            if test_divergence(r+i*im, c, bound, n)
                push!(result, r+i*im)
            end
        end
    end

    return result
end

""" like generate_julia_set but only generates boundary points
"""
function generate_julia_boundary_set(
    c::ComplexF64,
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
            if test_julia_boundary(r+i*im, c, n, neighborhood, bound)
                push!(result, r+i*im)
            end
        end
    end

    return result
end

end