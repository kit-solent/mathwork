""" ChristoffelWords.jl contains code to work with Christoffel Words.
"""
module ChristoffelWords

export word_from_rational, is_christoffel_word, rational_from_word, factorize, one

using StaticArrays, LinearAlgebra

include("../common/Main.jl")
using .Main

# struct AbstractGenerator
#     name::Char
# end

# Base.@kwdef mutable struct AbstractWord
#     letters::Vector{AbstractWord} = AbstractWord[]
# end

# # define multiplication for words and generators
# # note that Christoffel words don't have to worry about cancellations as they don't have inverses
# Base.:*(x::AbstractWord,      y::AbstractWord)      = AbstractWord(letters = vcat(x.letters, y.letters))
# Base.:*(x::AbstractGenerator, y::AbstractGenerator) = AbstractWord(letters = [x, y])
# Base.:*(x::AbstractGenerator, y::AbstractWord)      = AbstractWord(letters = vcat([x], y.letters))
# Base.:*(x::AbstractWord,      y::AbstractGenerator) = AbstractWord(letters = vcat(x.letters, [y]))

# # define equality for words and generators
# Base.:(==)(x::AbstractWord,      y::AbstractWord)      = (x.letters == y.letters) # will hopefully internally do an item-wise equality check
# Base.:(==)(x::AbstractGenerator, y::AbstractGenerator) = (x.name == y.name)
# Base.:(==)(x::AbstractGenerator, y::AbstractWord)      = (length(y) == 1 && y[1] == x)
# Base.:(==)(x::AbstractWord,      y::AbstractGenerator) = (length(x) == 1 && x[1] == y)

# eachindex(word::AbstractWord) = eachindex(word.letters)

# Base.getindex(word::AbstractWord, i) = Base.getindex(word.letters, i)
# Base.getindex(generator::AbstractGenerator, i) = (i==1) ? generator : error("Invalid index $i in a word that is a single generator $generator")

# Base.print(io::IO, word::AbstractWord) = print(io, join(gen.name for gen in word))
# Base.print(io::IO, gen::AbstractGenerator) = print(io, gen.name)

# Base.convert(::Type{AbstractWord}, x::AbstractGenerator) = AbstractWord([x])

# one(word::AbstractWord) = AbstractWord([])
# one(word::AbstractGenerator) = AbstractWord([]) # can't have an empty generator but an empty word means the same thing

const A = 'A'
const B = 'B'

one(char::Char) = ""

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

""" Converts the word to a rational and back to see if the same
word is obtained. i.e. compares the word to the christoffel word
of the same slope
"""
function is_christoffel_word(word)
    return word_from_rational(rational_from_word(word)) == word
end

""" Converts the given rational into a Christoffel word,
factorizes it, and returns the result as new rationals
"""
function factorize(rational::Rational)
    factors = factorize(word_from_rational(rational))
    return (rational_from_word(factors[1]), rational_from_word(factors[2]))
end

end