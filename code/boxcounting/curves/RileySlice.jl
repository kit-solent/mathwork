""" RileySlice.jl contains code to generate Riley Slice points.
"""
module RileySlice

export farey_sequence, riley_points_data, riley_segments_data

using StaticArrays, Nemo

using Farey
using Farey.Monoids
using RileySliceData

include("../../common/Main.jl")
using .Main


""" Returns a vector of all unique (reduced) rational numbers
0 ≤ r ≤ 1 with denominator less than or equal to the given limit.
Rationals are given in ascending order.
"""
function farey_sequence(den_limit)
    rationals = [0//1]

    for den in 1:den_limit
        for num in 1:den
            if gcd(num, den) == 1
                push!(rationals, num//den)
            end
        end
    end

    return sort(rationals)
end

""" Uses RileySliceData.jl to generate cusp points for all
rationals in the Farey sequence up to the given denominator.
Points are returned as a vector of (x,y) pairs.
See also riley_segments_data.
"""
function riley_points_data(den_limit)
    (z -> (real(z), imag(z))).(cusp_point.(farey_sequence(den_limit)))
end

""" Uses RileySliceData.jl to generate cusp points for all
rationals in the Farey sequence up to the given denominator.
Points are returned as a vector of segments where each point
is connected to the next in order. See also riley_points_data.
"""
function riley_segments_data(den_limit)
    data = riley_points_data(den_limit)
    # unpack the zip into a vector and broadcast them into Segments
    Segment.([zip(data[1:end-1], data[2:end])...])
end

# CC = AcbField()

# Zz, z = ZZ["z"]

# const A = Zz[1 1; 0 1]
# const B = Zz[1 0; z 1]
# const a = Zz[1 -1; 0 1]
# const b = Zz[1 0; -z 1]

# I2 = one(b)

# f,g = FreeGen("f g")
# Fw(Q) = farey_word(Q,f,g)


# images = Dict(f => A, g => B,
#     inv(f) => a, inv(g) => b)

# """ Computes the word into one matrix
# """
# function evaluate_letters(word, images; identity)
#     mapreduce(letter -> images[letter], *, eachgen(word); init=identity)
# end

# """ Uses the given rational number r to generate a Farey
# word from the two given 2x2 matrices X and Y and their inverses
# x and y. The return value is a trace polynomial.
# """
# function polynomial_from_rational(r)
#     word = Fw(r)

#     return tr(evaluate_letters(word, images; identity = I2))
# end

# """ Given a rational number p/q constructs the Farey word
# and solves trace = +- 2 to get Riley boundary points
# """
# function riley_points_from_rational(r)
#     poly = polynomial_from_rational(r)

#     return roots(map_coefficients(CC, poly + 2))
# end

# function list_riley_points(den_limit)
#     points = []

#     farey = farey_sequence(den_limit)
#     println("generated farey sequence of $(length(farey)) rationals")

#     i = 1
#     for rational in farey
#         print("\rworking on rational $i")
#         i += 1
#         append!(points, riley_points_from_rational(rational))
#     end

#     return unique(points)
# end

# function gen_pts(den_lim)
#     pts = cusp_point.(farey_sequence(den_lim))
#     return (real.(pts), imag.(pts))
# end


end