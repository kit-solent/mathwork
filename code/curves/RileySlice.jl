""" RileySlice.jl contains code to generate Riley Slice points.
"""
module RileySlice

export list_riley_points

using Nemo
using Farey
using Farey.Monoids
using Plots
using StaticArrays

include("../Base.jl")
using .Base

CC = AcbField()

Zz, z = ZZ["z"]

const A = Zz[1 1; 0 1]
const B = Zz[1 0; z 1]
const a = Zz[1 -1; 0 1]
const b = Zz[1 0; -z 1]

I2 = one(b)

f,g = FreeGen("f g")
Fw(Q) = farey_word(Q,f,g)


images = Dict(f => A, g => B,
    inv(f) => a, inv(g) => b)

""" Computes the word into one matrix
"""
function evaluate_letters(word, images; identity)
    mapreduce(letter -> images[letter], *, eachgen(word); init=identity)
end

""" Returns a vector of all unique non-negative rational
numbers with denominator less than or equal to den.
"""
function farey_sequence(den_limit)
    rationals = [(0,1)]

    for den in 1:den_limit
        for num in 1:den
            if gcd(num, den) == 1
                push!(rationals, (num, den))
            end
        end
    end

    return rationals
end

""" Uses the given rational number p/q to generate a Farey
word from the two given 2x2 matrices X and Y and their inverses
x and y. The return value is a trace polynomial.
"""
function polynomial_from_rational(p, q)
    word = Fw(p//q)

    return tr(evaluate_letters(word, images; identity = I2))
end

""" Given a rational number p/q constructs the Farey word
and solves trace = +- 2 to get Riley boundary points
"""
function riley_points_from_rational(p, q)
    poly = polynomial_from_rational(p, q)

    return roots(map_coefficients(CC, poly + 2))
end

function list_riley_points(den_limit)
    points = []

    farey = farey_sequence(den_limit)
    println("generated farey sequence of $(length(farey)) rationals")

    i = 1
    for rational in farey
        print("\rworking on rational $i")
        i += 1
        append!(points, riley_points_from_rational(rational[1], rational[2]))
    end
    println()

    return unique(points)
end

end