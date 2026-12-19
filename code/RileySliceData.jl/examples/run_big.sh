export JULIA_DEPOT_PATH='/home/tcsiz/Projects/cusp_roots/julia-figs/.depot:/home/tcsiz/Projects/shape-parameters/julia-working/.depot:/home/tcsiz/Projects/phd-code/Kleinian.jl/.depot:/home/tcsiz/.julia';

export JULIA_LOAD_PATH='/home/tcsiz/Projects/phd-code/RileySliceData.jl:@:@stdlib';
julia --startup-file=no \
  --project=/home/tcsiz/Projects/cusp_roots/julia-figs \
  /home/tcsiz/Projects/phd-code/RileySliceData.jl/examples/plot_cusp_interpolation_detailed.jl
