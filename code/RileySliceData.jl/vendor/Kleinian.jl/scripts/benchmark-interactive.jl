# Measure viewer construction and scripted updates in one warm Julia process.
# Usage: ./julia-project scripts/benchmark-interactive.jl [fractal|hull|all]
using GLMakie, Kleinian, Riley, Poincare

root = normpath(joinpath(@__DIR__, ".."))
include(joinpath(root, "examples", "riley_fractal_viewer.jl"))
include(joinpath(root, "examples", "riley_hull_explorer.jl"))

selected = isempty(ARGS) ? "all" : only(ARGS)
selected in ("fractal", "hull", "all") || error("expected fractal, hull, or all")
function measure(label, f)
    elapsed = @elapsed f()
    println(rpad(label, 34), round(elapsed; digits=3), " s")
end

if selected in ("fractal", "all")
    global fractal = riley_fractal_viewer(
        samples=2_000, previewpoints=100, background=false)
    measure("fractal construction", () -> riley_fractal_viewer(
        samples=2_000, previewpoints=100, background=false))
    measure("fractal preview update", () -> fractal.set_parameter!(2.2im; preview=true))
    measure("fractal refined update", () -> fractal.set_parameter!(2.0im))
end
if selected in ("hull", "all")
    global explorer = riley_hull_explorer(samples=1_000, hullsamples=32)
    measure("hull construction", () -> riley_hull_explorer(samples=1_000, hullsamples=32))
    measure("hull preview update", () -> explorer.set_parameter!(2.2im; preview=true))
    measure("hull refined update", () -> explorer.set_parameter!(2.0im))
    measure("hull model switch", () -> explorer.modelmenu.selection[] = :ball)
end
