# Instantiate the pinned application environment and populate its persistent
# precompilation cache. Relative [sources] keep local package paths relocatable.
using Pkg

root = normpath(joinpath(@__DIR__, ".."))
Pkg.activate(joinpath(root, "envs", "interactive"))
Pkg.instantiate()
Pkg.precompile()
