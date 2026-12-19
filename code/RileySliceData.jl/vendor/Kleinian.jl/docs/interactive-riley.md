# Interactive Riley environment

The repository-root `./julia-project` launcher follows the layered-depot setup in
`../elliptic-pleating-julia`: the repository's disposable `.depot` is the first,
writable cache and the ordinary Julia depot remains available as fallback. The
launcher always activates `envs/interactive`, disables user startup files, and
defaults to one precompilation task.

The application environment develops the checkout's Kleinian, Poincare, and
Riley packages and pins GLMakie in its tracked manifest. Package manifests and
the broad research environment remain separate. Delete `.depot` to discard all
project-local caches; do not delete the tracked manifest to resolve a startup
problem.

## Setup and everyday use

From the repository root, using Julia 1.13.3 for the recorded setup:

```sh
./julia-project scripts/setup-interactive.jl
./julia-project examples/riley_fractal_interactive.jl
./julia-project examples/riley_interactive.jl
```

Run `./julia-project` without a script for a REPL in the same environment.
`GLMakie` supports the interactive windows. CairoMakie, Nemo, Farey, and the
broader research dependencies intentionally remain outside this environment.

## Executable API workflow

`examples/riley_api_workflow.jl` specifies the immediate ergonomic contract:
construct either viewer, inspect validity, and change its parameter through
`set_parameter!(ρ; preview=...)`. It uses small deterministic budgets and does
not display windows by default.

```sh
./julia-project examples/riley_api_workflow.jl
RILEY_API_DISPLAY=1 ./julia-project examples/riley_api_workflow.jl
```

The intended user-facing operations are:

```julia
using GLMakie, Kleinian, Riley, Poincare

fractal = riley_fractal_viewer()
fractal.set_parameter!(2.2im; preview=true)

explorer = riley_hull_explorer()
explorer.set_parameter!(2.2im; preview=true)
display(explorer.figure)
```

The example currently bootstraps viewer definitions with `include`. Moving those
definitions into optional package extensions is a later implementation step;
their construction and scripted-update contract should remain stable.

## Timing check

`scripts/benchmark-interactive.jl` measures repeated small-budget construction
and parameter updates in one process. Run it through the launcher after setup:

```sh
./julia-project scripts/benchmark-interactive.jl all
```

These timings deliberately separate viewer computation from shell-observed
process startup. Cold-cache timings also include dependency installation or
precompilation and should not be compared directly with warm-cache interaction.
Recorded measurements from the initial setup are kept below with their command,
Julia version, and sample budgets.

Initial local measurements used Julia 1.13.3, GLMakie 0.13.17, and the
existing desktop display. Setup reported 335 seconds to precompile 211
dependencies, with another 105 already precompiled. Later launches require no
comparable setup step.

The normal-entry measurements below are wall times until each noninteractive
script exits, not sustained user sessions or exact first-frame measurements.
The fractal viewer normally refines asynchronously. Both entry-point scripts
completed successfully through the launcher.

| Fresh-process command | First run | Warm repeat |
| --- | ---: | ---: |
| `examples/riley_fractal_interactive.jl` | 10.430 s | 11.194 s |
| `examples/riley_interactive.jl` | 20.069 s | 21.769 s |
| `examples/riley_api_workflow.jl` | 18.203 s | 19.088 s |
| `scripts/benchmark-interactive.jl all` | — | 20.179 s |

Within the final benchmark process, an initial warm-up construction preceded
the reported operations. Budgets were 2,000 fractal samples with a 100-point
preview, and 1,000 boundary samples with 32 hull samples. These numbers measure
small API checks, not the normal visualization budgets.

| Repeated operation | Time |
| --- | ---: |
| Fractal construction | 0.084 s |
| Fractal preview update | 0.012 s |
| Fractal refined update | 0.002 s |
| Hull construction | 0.182 s |
| Hull preview update | 0.019 s |
| Hull refined update | 0.007 s |
| Hull model switch | 0.041 s |

The contrast between fresh-process wall time and repeated operations indicates
that package loading and script/extension method JIT dominate these small warm
cache checks. Parameter generation and hull construction are not the main cost
at these budgets. This records a baseline only; it does not justify a sysimage
or additional precompilation workload yet.
