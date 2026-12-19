# Executable specification for the everyday interactive Riley workflow.
#
# Run from the repository root:
#
#     ./julia-project examples/riley_api_workflow.jl
#
# Set RILEY_API_DISPLAY=1 to display both windows. The small budgets make this a
# smoke test, not a default-quality visualization. The includes are temporary:
# viewer implementations will move behind package extensions in the next stage,
# leaving the construction and scripted-update calls below unchanged.
using GLMakie, Kleinian, Riley, Poincare

isdefined(@__MODULE__, :riley_fractal_viewer) || include("riley_fractal_viewer.jl")
isdefined(@__MODULE__, :riley_hull_explorer) || include("riley_hull_explorer.jl")

function riley_api_workflow()
    fractal = riley_fractal_viewer(
        samples=2_000, previewpoints=100, background=false)
    @assert fractal.valid[]
    @assert fractal.set_parameter!(2.2im; preview=true)
    @assert fractal.valid[]
    @assert fractal.parameter[] == 2.2im
    @assert fractal.rendered[].parameter == 2.2im

    explorer = riley_hull_explorer(samples=1_000, hullsamples=32)
    @assert explorer.valid[]
    @assert explorer.set_parameter!(2.2im; preview=true)
    @assert explorer.valid[]
    @assert explorer.parameter[] == 2.2im
    @assert explorer.state[].hull.dimension >= 2

    if get(ENV, "RILEY_API_DISPLAY", "0") == "1"
        display(fractal.figure)
        display(explorer.figure)
    end
    (; fractal, explorer)
end

workflow = riley_api_workflow()
