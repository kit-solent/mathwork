# Detailed view of the current packaged-data resolution.
# Run in an environment containing both this package and CairoMakie.
using RileySliceData
using CairoMakie
using Printf

const MAX_DEN = 161
const NPOINTS = 3000

cache = Dict{Rational{Int},ComplexF64}()
function stored_cusp(s)
    return get!(cache, s) do
        cusp_point(s; polish=false)
    end
end

function interpolation_data(x)
    lower, upper = farey_interval(x; max_den=MAX_DEN)
    rho_lower = stored_cusp(lower)
    lower == upper && return (rho=rho_lower, lower=lower, upper=upper)
    rho_upper = stored_cusp(upper)
    lambda = Float64((x - lower) / (upper - lower))
    return (rho=(1 - lambda) * rho_lower + lambda * rho_upper,
            lower=lower, upper=upper)
end

xs = range(0.0, 1.0; length=NPOINTS)
data = interpolation_data.(xs)
points = getproperty.(data, :rho)
knots = unique(vcat(getproperty.(data, :lower), getproperty.(data, :upper)))
knot_points = stored_cusp.(knots)

fig = Figure(size=(1800, 700), fontsize=18)
ax = Axis(fig[1, 1];
    title="Packaged cusp interpolation: max_den = $MAX_DEN, $NPOINTS evenly spaced inputs",
    subtitle="$(length(cache)) distinct stored endpoints used; lines interpolate adjacent packaged slopes",
    xlabel=L"\mathrm{Re}\,\rho", ylabel=L"\mathrm{Im}\,\rho",
    aspect=DataAspect())
lines!(ax, real.(points), imag.(points);
    color=:royalblue, linewidth=1.0, label="interpolated samples")
# scatter!(ax, real.(points), imag.(points);
#     color=(:black, 0.35), markersize=2, label="500 input samples")
# scatter!(ax, real.(knot_points), imag.(knot_points);
#     color=:firebrick, markersize=1, label="stored cusp endpoints actually used")
axislegend(ax; position=:rb, framevisible=false, labelsize=13)
resize_to_layout!(fig)
output = joinpath(dirname(@__DIR__), "examples", "cusp_interpolation_detailed_161.png")
save(output, fig; px_per_unit=3)
println("Wrote $output")
@printf("%d slope inputs; %d bracket knots; %d distinct stored endpoints\n",
    NPOINTS, length(knots), length(cache))
maximum_gap = maximum(abs.(diff(sort(unique(points), by=real))))
@printf("Largest gap among consecutive distinct sampled points after real-coordinate sorting: %.6g\n",
    maximum_gap)
