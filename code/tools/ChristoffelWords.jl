""" ChristoffelWords.jl contains code to work with Christoffel Words.
"""
module ChristoffelWords

export word_from_rational, is_christoffel_word

using StaticArrays

include("../Base.jl")
using .Base

# our two generators, luckily strings use "multiplication" syntax
# for concatenation so moving to matrices, numbers, etc should be easy
const A = [1 2; 0 1] # 'A'
const B = [1 0; 2 1] # 'B'

function one(char::Char)
    return ""
end

""" Uses the two global constants A and B and the given
rational to generate a (lower) Christoffel word
"""
function word_from_rational(rational)
    word = one(A)
    vrt_dist = 0

    for i in 1:(numerator(rational) + denominator(rational))
        if vrt_dist >= 1
            vrt_dist -= 1
            word *= B
        else
            vrt_dist += rational
            word *= A
        end
    end

    return word
end

""" Converts the word to a rational and back to see if the same
word is obtained. i.e. compares the word to the christoffel word
of the same slope
"""
function is_christoffel_word(word)
    return word_from_rational(rational_from_word(word)) == word
end

""" Returns the rational number associated with the given
Christoffel word. If the word is not a valid Christoffel
word the function just gives the rational slope of the
path given by the word without raising an error
"""
function rational_from_word(word)
    # count the A and B characters
    A_count = 0
    B_count = 0

    for char in word
        if char == A
            A_count += 1
        elseif char == B
            B_count += 1
        end
    end

    return B_count // A_count
end

""" Returns the standard factorization of the given Christoffel word
This is done by looping through the word to find the 1/q point then
splitting the word there
"""
function factorize(word::String)
    rational = rational_from_word(word)

    factors = [one(A), one(A)]
    current_factor = 1

    A_count = 0
    B_count = 0

    for i in eachindex(word)
        char = word[i]
        if char == A
            A_count += 1
        elseif char == B
            B_count += 1
        end

        factors[current_factor] *= char

        if A_count*numerator(rational) - B_count*denominator(rational) == 1
            current_factor = 2
        end
    end

    return (factors[1], factors[2])
end

""" Converts the given rational into a Christoffel word,
factorizes it, and returns the result as new rationals
"""
function factorize(rational::Rational)
    factors = factorize(word_from_rational(rational))
    return (rational_from_word(factors[1]), rational_from_word(factors[2]))
end


end