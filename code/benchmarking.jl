using StaticArrays
using Plots
using LinearAlgebra

include("./Base.jl")
using .Base

include("./BoxCounting.jl")
using .BoxCounting:iterative_calculate_grid, iterative_calculate_grid3, recursive_calculate_grid, calculate_grid_f

const TRIALS = 20

# Koch Snowflake
println("Benchmarking the three calculate_grid methods on a Koch curve")

const depth = 8
const epsilon = 0.1
const split_factor = 2

include("./curves/KochSnowflake.jl")
using .KochSnowflake

curve = KochSnowflake.dsegs2segments(generate_snowflake(depth))
box = Box((Vec2([-0.01, -0.01]), 1.02))

results = []
for calculate_grid in [recursive_calculate_grid, iterative_calculate_grid, iterative_calculate_grid3, calculate_grid_f]
    result = 0
    for i in 1:TRIALS
        print("\r")
        print(i)
        trial = @timed calculate_grid(box, epsilon, split_factor, curve)
        result += trial.time
    end
    println(" :)")
    push!(results, result/TRIALS)
end

println("recursive_calculate_grid: $(results[1])")
println("iterative_calculate_grid: $(results[2])")
println("recursive_calculate_grid3: $(results[3])")
println("calculate_grid_f: $(results[4])")






# Mandelbrot Set
println("Benchmarking the three calculate_grid methods on the Mandelbrot Set boundary")

const r_min = -2.1
const r_max = 0.26
const i_min = -1.2
const i_max = 1.2
const delta = 0.001
const n = 20
const neighborhood = 0.001

include("./curves/MandelbrotSet.jl")
using .MandelbrotSet

curve2 = complex_to_points(generate_boundary_set(
    r_min,r_max,i_min,i_max,
    delta, n, neighborhood))

box = Box((Vec2((-2.01, -1.25)), 2.75))

results = []
for calculate_grid in [recursive_calculate_grid, iterative_calculate_grid, iterative_calculate_grid3, calculate_grid_f]
    result = 0
    for i in 1:TRIALS
        print("\r")
        print(i)
        trial = @timed calculate_grid(box, epsilon, split_factor, curve2)
        result += trial.time
    end
    println(" :)")
    push!(results, result/TRIALS)
end

println("recursive_calculate_grid: $(results[1])")
println("iterative_calculate_grid: $(results[2])")
println("recursive_calculate_grid3: $(results[3])")
println("calculate_grid_f: $(results[4])")