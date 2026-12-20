include("ChristoffelWords.jl")
using .ChristoffelWords

println(is_christoffel_word("AABAABAABAABAABAB"))
println(word_from_rational(6//11))