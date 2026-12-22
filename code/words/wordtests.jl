include("ChristoffelWords.jl")
using .ChristoffelWords

include("FareyWords.jl")
using .FareyWords

println("4//17  ->  $(factorize(4//17))")
println("1//1   ->  $(factorize(1//1))")
println("1//2   ->  $(factorize(1//2))")
println("1//3   ->  $(factorize(1//3))")
println("2//3   ->  $(factorize(2//3))")
println("43//34 ->  $(factorize(43//34))")
# println("0//1 ->  $(factorize(0//1))") # 0//0 error
# println("1//0 ->  $(factorize(1//0))")
