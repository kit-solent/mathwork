using StaticArrays
using Plots
using LinearAlgebra

include("./Base.jl")
using .Base

include("./BoxCounting.jl")
using .BoxCounting:iterative_calculate_grid, iterative_calculate_grid2, recursive_calculate_grid

const TRIALS = 10

# Koch Snowflake
depth = 8
epsilon = 0.01
split_factor = 2
println("Benchmarking the three calculate_grid methods on a Koch curve")

include("./KochSnowflake.jl")
using .KochSnowflake

curve = KochSnowflake.dsegs2segments(generate_snowflake(depth))
box = Box((Vec2([-0.01, -0.01]), 1.02))

results = []
for calculate_grid in [iterative_calculate_grid, iterative_calculate_grid2, recursive_calculate_grid]
    result = 0
    for i in 1:TRIALS
        print("\r")
        print(i)
        trial = @timed calculate_grid(box, epsilon, split_factor, curve)
        result += trial.time
    end
    println("moving on")
    push!(results, result/TRIALS)
end

println("iterative_calculate_grid: $(results[1])")
println("iterative_calculate_grid2: $(results[2])")
println("recursive_calculate_grid: $(results[3])")
