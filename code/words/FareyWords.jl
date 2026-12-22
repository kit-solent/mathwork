""" FareyWords.jl contains code to work with Farey Words.
"""
module FareyWords

export word_from_rational, is_farey_word, rational_from_word, one

using StaticArrays, LinearAlgebra

include("../Main.jl")
using .Main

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

""" Returns the rational number associated with the given
Farey word. This assumes that the rational is ≤ 1
"""
function rational_from_word(word)
    run = length(word)

end


end