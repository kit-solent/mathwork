""" FareyWords.jl contains code to work with Farey Words.
"""
module FareyWords

export word_from_rational, is_farey_word, rational_from_word, one

using StaticArrays, LinearAlgebra

include("../common/Main.jl")
using .Main

include("./ChristoffelWords.jl")
import .ChristoffelWords

using Farey
using Farey.Monoids

f,g = FreeGen("f g")
Fw(Q) = farey_word(Q,f,g)

const A = 'A'
const B = 'B'
const a = 'a' # lower case for inverses
const b = 'b'

images = Dict(f => A, g => B,
    inv(f) => a, inv(g) => b)

one(char::Char) = ""

""" Uses the four global constants A, B, a = A^-1, b = B^-1
and the given rational to generate a Farey word. This assumes
that the given slope is ≤ 1.
"""
function word_from_rational(rational)
    prod(images[i] for i in Fw(rational))
end

""" Returns the sign of the given letter
"""
sign(letter) = letter in [A, B] ? 1 : -1

""" Counts the number of times the letters in the word switch
signs.
"""
function count_switches(word)
    count = 0

    for i in 2:length(word)
        if sign(word[i]) != sign(word[i-1])
            # if the sign differs from the previous letter
            count += 1
        end
    end

    return count
end

""" Returns the rational number associated with the given
Farey word. This assumes that the rational is ≤ 1
"""
function rational_from_word(word)
    run = length(word) ÷ 2
    rise = (count_switches(word) + 1) ÷ 2

    return rise//run
end


""" Converts the given Farey word to a rational, uses standard
Christoffel word factorization on it and returns the two
resulting Farey words.
"""
function factor_farey_maybe(word)
    rationals = ChristoffelWords.factorize(rational_from_word(word))
    return (word_from_rational(rationals[1]), word_from_rational(rationals[2]))
end

end