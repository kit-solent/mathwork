""" The JuliaSet module contains functions to generate Julia sets.
"""
module JuliaSet

export test_divergence

include("./Base.jl")
using .Base

""" Returns true if the given point remains bounded by the given bound after n
iterations of the z_{n+1} = z_n^2 + c Julia set process. This function assumes
that the given z0 is bounded by the given bound
"""
function test_divergence(z0::ComplexF64, c::ComplexF64, bound::Float64, n::UInt64)::Bool
    z = z0

    for i in 1:n
        z = z^2 + c

        if abs(z) > bound
            return false
        end
    end

    return true
end



end