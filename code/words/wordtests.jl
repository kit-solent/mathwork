using Revise

includet("ChristoffelWords.jl")
using .ChristoffelWords

includet("FareyWords.jl")
using .FareyWords

includet("../boxcounting/curves/RileySlice.jl")
using .RileySlice:farey_sequence

""" Prints word1 (without the newline) and highlights
each character red if its corresponding character in word2
is either different or non-existent (i.e. if word2 was
shorter)
"""
function print_different(word1, word2)
    for i in eachindex(word1)
        # check if word2 has the given index
        if i > length(word2)  || word2[i] != word1[i]
            printstyled(word1[i], color=:red)
        else
            print(word1[i])
        end
    end
end

#[1//2, 2//3, 1//5, 2//5, 3//5, 4//5, 1//7, 2//7, 3//7, 4//7]
for rational in [1//2, 3//4] #farey_sequence(9)[2:end] # the first one gives a 0//0 error when factorizing it
    if rational == 1 continue end # 1//1 gives an error when creating farey words from the factors

    println("Rational: $rational")

    farey = FareyWords.word_from_rational(rational)
    christoffel = ChristoffelWords.word_from_rational(rational)
    christoffel_factors = ChristoffelWords.factorize(christoffel)
    farey_factors = FareyWords.factor_farey_maybe(farey)

    print("\tFarey:   $(farey[1:length(farey_factors[1])]) $(farey[length(farey_factors[1])+1:end])")
    println()
    print("\tFactors: ")
    print_different("$(farey_factors[1]) $(farey_factors[2])", "$(farey[1:length(farey_factors[1])]) $(farey[length(farey_factors[1])+1:end])")
    println()

    println("\tChristoffel: $(christoffel[1:length(christoffel_factors[1])]) $(christoffel[length(christoffel_factors[1])+1:end])")
    print(  "\tFactors:     ")
    print_different("$(christoffel_factors[1]) $(christoffel_factors[2])", "$(christoffel[1:length(christoffel_factors[1])]) $(christoffel[length(christoffel_factors[1])+1:end])")
    println() # print_different doesn't use a newline at the end

    println("\tlengths are: $(length(farey)), $(length(christoffel))")
    println()
end

# for r in farey_sequence(9)
#     word = FareyWords.word_from_rational(r)
#     num = numerator(r)
#     switch = count_switches(word)
#     println("$r\t$switch\t$num\t$word")
# end
