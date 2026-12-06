""" RileySlice.jl contains code to generate Riley Slice points.
"""
module RileySlice

# export

import Symbolics
import PolynomialRoots

using LinearAlgebra, StaticArrays, Nemo, Plots

include("./Base.jl")
using .Base

""" A modified ceil function with the convention
that ceil(n)=n+1 for integer n.
"""
function ceil2(x::Number)::Number
    if isinteger(x)
        return x+1
    else
        return ceil(x)
    end
end

@Symbolics.variables z

const X = [1 1; 0 1]
const x = [1 -1; 0 1]
const Y = [1 0; z 1]
const y = [1 0; -z 1]

""" Uses the given rational number p/q to generate a Farey
word from the two given 2x2 matrices X and Y and their inverses
x and y. The return value is another 2x2 matrix.
"""
function farey_word_from_rational(p::Int, q::Int, X::Matrix = X, Y::Matrix = Y, x::Matrix = x, y::Matrix = y)::Matrix
    word::Matrix{Symbolics.Num} = [1 0;0 1] # start with I2

    for k in 1:2*q
        expon = ceil2((p/q)*k)

        # odd k is a Y/y component
        if isodd(k)
            if isodd(expon)
                # odd exponent gives -1, i.e. the inverse
                # don't use *= as this could multiply on the left
                word = word*y
            else
                word = word*Y
            end
        # even k is a X/x component
        else
            if isodd(1+expon)
                word = word*x
            else
                word = word*X
            end
        end
    end

    return map(x -> Symbolics.simplify(x; expand=true), word)
end

""" Extracts the coefficients of a Symbolics polynomial.
Coefficients start from the constant term and go upwards
including the 0 terms.
"""
function extract_coeffs(poly::Symbolics.Num, var::Symbolics.Num)::Vector{Complex}
    poly = Symbolics.simplify(Symbolics.expand(poly))

    degree = Symbolics.degree(poly, var)
    coeffs::Vector{Complex} = [ # start with the constant term
        Complex(Symbolics.value(Symbolics.substitute(poly, var => 0)))
    ]

    for i in 1:degree
        push!(coeffs, Complex(Symbolics.value(Symbolics.coeff(poly, var^i))))
    end

    return coeffs
end

""" Given a rational number p/q constructs the Farey word
and solves trace = +- 2 to get Riley boundary points
"""
function riley_points_from_rational(p::Int, q::Int)::Vector{Complex}
    word::Matrix = farey_word_from_rational(p, q)

    # each trace equation is a polynomial usually of too
    # high a degree for Symbolics to solve

    minus_coeffs = extract_coeffs(tr(word) - 2, z)
    #plus_coeffs = extract_coeffs(tr(word) + 2, z)

    minus_roots = PolynomialRoots.roots(minus_coeffs)
    #plus_roots = PolynomialRoots.roots(plus_coeffs)

    # return Complex.([minus_roots; plus_roots])
    return Complex.(minus_roots)
end

""" Returns a vector of all unique non-negative rational
numbers with denominator less than or equal to den.
"""
function farey_sequence(den_limit::Int)::Vector{NTuple{2,Int}}
    rationals::Vector{NTuple{2,Int}} = [(0,1)]

    for den in 1:den_limit
        for num in 1:den
            if gcd(num, den) == 1
                push!(rationals, (num, den))
            end
        end
    end

    return rationals
end

function list_riley_points(den_limit::Int)::Vector{Complex}
    points::Vector{Complex} = []

    farey = farey_sequence(den_limit)
    println("generated farey sequence of $(length(farey)) rationals")

    i = 1
    for rational in farey
        print("\rworking on rational $i")
        i += 1
        append!(points, riley_points_from_rational(rational[1], rational[2]))
    end
    println()

    return points
end

points = list_riley_points(20)
println("generated points")
# make the type more strict because I was stupid and typed
# everything as strictly as I could when there's no performance benefit

xs, ys = split_points(complex_to_points(ComplexF64.(points)))

plot_thing = plot(xs, ys,
    seriestype = :scatter,
    aspect_ratio = :equal,
    fmt = :svg,
    ms = 0.3,
    mc = :black
)

savefig(plot_thing, "riley_slice_graph2.svg")

end

RileySlice.plot_thing