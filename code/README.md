RileySliceData.jl/Project.toml, [compat] section, Nemo entry was
changed from 0.57 to 0.56 so it can be installed alongside Kleinian.jl

./boxcounting/ stores code to generate curves and compute
approximations to their fractal boxcounting dimension

./words/ stores code to generate and work with Christoffel and
Farey words so as to find connections between their properties

./common/ stores files used by both the boxcounting and words
projects

./RileySliceData.jl/ is Thomas's RileySliceData package storing
precomputed cusp points of the parabolic slice

RileySliceData.jl was installed with ]add RileySliceData.jl\\
Kleinian.jl was installed with ]add https://github.com/caliconphius/Kleinian.jl
Farey was installed with ]add https://github.com/caliconphius/Kleinian.jl.git:packages/Farey