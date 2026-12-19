# Plot evenly spaced slope inputs through bounded-denominator cusp interpolation.
# Run in an environment containing both this package and CairoMakie.
using RileySliceData
using CairoMakie
using Printf

# Stored seeds are sufficient for this overview and avoid repeatedly solving
# the same one-point Newton problem while assembling the panels.
cache = Dict{Rational{Int},ComplexF64}()
function stored_cusp(s)
    return get!(cache, s) do
        cusp_point(s; polish=false)
    end
end

function interpolated_point(x, max_den)
    lower, upper = farey_interval(x; max_den=max_den)
    rho_lower = stored_cusp(lower)
    lower == upper && return rho_lower
    lambda = Float64((x - lower) / (upper - lower))
    return (1 - lambda) * rho_lower + lambda * stored_cusp(upper)
end

xs = collect(range(0.0, 1.0; length=81))  # evenly spaced in input slope
max_dens = (4, 8, 16, 32, 81, 161)
series = [interpolated_point.(xs, max_den) for max_den in max_dens]

fig = Figure(size=(1600, 1050), fontsize=17)
axes = Axis[]
for (i, (max_den, points)) in enumerate(zip(max_dens, series))
    row = (i - 1) ÷ 3 + 1
    col = (i - 1) % 3 + 1
    ax = Axis(fig[row, col];
        title="max_den = $max_den",
        xlabel=col == 1 ? L"\mathrm{Re}\,\rho" : "",
        ylabel=row == 1 ? L"\mathrm{Im}\,\rho" : "",
        aspect=DataAspect())
    lines!(ax, real.(points), imag.(points); color=:royalblue, linewidth=1.6)
    scatter!(ax, real.(points), imag.(points);
        color=:black, markersize=3.5)
    push!(axes, ax)
end
linkaxes!(axes...)
Label(fig[0, 1:3], "Cusp interpolation at 81 evenly spaced slope inputs";
    fontsize=24)
Label(fig[3, 1:3],
    "Denominators are strictly below max_den; stored (unrefined) cusp seeds";
    fontsize=14, color=:gray30)
resize_to_layout!(fig)
output = joinpath(dirname(@__DIR__), "examples", "cusp_interpolation_max_den.png")
save(output, fig; px_per_unit=1.5)
println("Wrote $output")
println("Loaded $(length(cache)) distinct stored cusp endpoints")
for (max_den, points) in zip(max_dens, series)
    @printf("max_den=%3d: %2d distinct points, |rho| range %.4f .. %.4f\n",
        max_den, length(unique(points)), minimum(abs, points), maximum(abs, points))
end
