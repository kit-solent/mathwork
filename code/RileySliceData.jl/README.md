# RileySliceData.jl

A self-contained Julia library for loading, refining and computing with a
packaged dataset of candidate pleating rays of the fully parabolic Riley
slice. Built for data sharing: it ships the data it loads and contains no
validation or dataset-merging machinery.

Parameter convention throughout: `X(z) = z + 1`, `Y(z) = z / (rho*z + 1)`,
with `rho` in the upper half plane.

## Scope

**In scope**

- `cusp_point`: one-call Newton-refined numerical cusp endpoint for a slope.
- `cusp_polyline`: cusp points in a caller-specified order, ready to connect by line segments.
- `farey_interval` / `cusp_interpolate`: bounded-denominator Farey brackets and linear interpolation between their cusp points.
- `PleatingRay`: both stored branches for one slope.
- `load_ray` / `load_archive`: load packaged data.
- `polish_ray` / `newton_polish`: opt-in Newton refinement of the stored
  Float64 samples against the exact Farey trace polynomial `P_s(rho)`, in
  arbitrary-precision Acb arithmetic (Nemo), with optional `Complex{BigFloat}`
  output.
- `word_trace` / `word_matrix` / `commutator_trace`: raw ComplexF64 matrix
  computations in the Riley representation.
- `riley_generators` / `ray_isometry`: Kleinian isometries via the vendored
  `Kleinian`/`Riley` packages.

**Out of scope (deliberately absent)**

- No validation, verification or dataset-merging code.
- No plotting; no geometric certification of any kind.

## The dataset

`data/pleating_rays/` holds 2,298 gzip JSON records `p_q.json.gz`, one per
stored slope `s = p/q` with `1/2 <= s <= 1`, `q <= 160` (only the `[1/2,1]`
representative is stored; quadrant copies `s, 1-s, -(1-s), -s` are labels of
the same data). Each record contains:

- **outer branch** — the stored real-trace branch: trace `t` from far negative
  (|rho| >= 5 at the outermost sample) up to the trace `-2` cusp endpoint on
  the candidate slice boundary; 6,296,752 samples in total;
- **eye branch** — for 1,543 of the 2,298 slopes, the inside-eye continuation
  parameterised by cone angle `theta` in `[0, 2*pi]` with trace sweeping from
  `-2` to `+2` (1,206 samples each, plus Heckoid marks at the elliptic
  orders n = 2, 3, 4, 6, 10 and endpoint labels knot / 2-component link /
  exceptional); 1,860,858 samples in total;
- provenance fields (source run, sha256 of the source checkpoint, precision
  bits).

`data/trace_polynomials.json` holds the exact Farey-word trace polynomial
`P_s(rho)` for every packaged slope (ascending coefficients as integer
strings). 1,689 come from the consolidated polynomial caches of the source
run; the remaining 609 were derived by the exact Farey-diamond trace
recurrence and cross-checked against the caches where both exist (see
`scripts/extract_trace_polynomials.jl`).

Merged dataset size: about 247 MiB compressed (8.16 million samples).

## Provenance and status

The outer branches come from the dense fully-parabolic candidate ray archive
(`parabolic-riley-slice`, reference run; 2,288 rays by parent-polygon Newton
continuation, 10 seed rays). The eye branches come from the continuation runs
of 3 November 2026 (`riley-slice-build.jl/runs`, continuations-500 /
continuations-925 batches, up to 1,920-bit working precision).

**All data are numerical candidates.** Loading, refinement and small residual
values do not establish discreteness, faithfulness, geometric branchedness or
that a branch is a certified pleating ray or slice boundary.

## Usage

From a REPL with the package environment active:

```julia
julia> using RileySliceData

julia> rho = cusp_point(3//5)               # Newton-refined stored cusp endpoint
0.7733011742417981 + 1.4677115087102244im

julia> (real(rho), imag(rho))               # ordinary (x, y) coordinates
(0.7733011742417981, 1.4677115087102244)

julia> cusp_point(3//5; polish=false)       # raw stored seed instead
0.7733011742417981 + 1.4677115087102244im

julia> points = cusp_polyline([1//2, 3//5]) # preserves the supplied order
julia> segments = zip(points[1:end-1], points[2:end])

julia> farey_interval(0.57735026919; max_den=21)
(4//7, 11//19)

julia> a = cusp_interpolate(0.57735026919; max_den=21)
julia> (a.rho, a.lambda, a.lower, a.upper)
(0.4741445533379449 + 1.5107852595655047im, 0.7875858022700025, 4//7, 11//19)

julia> ray = load_ray(3//5)                 # both branches for one slope
PleatingRay(3/5, outer=91, eye=1206)

julia> length(ray), ray.eye_theta[end]      # total samples, cone angle span
(1297, 6.283175307179587)

julia> merged = merged_polyline(ray)        # one polyline, outer + eye

julia> word_trace(ray.outer_rho[end], 3//5) # raw matrix trace, ≈ -2

julia> polished = polish_ray(ray)           # opt-in Newton refinement
julia> residual_report(polished)

julia> polished_hi = polish_ray(ray; bits=512, tol=1e-40, rel_tol=0.0,
                                as_bigfloat=true)   # full-precision output
```

`cusp_point` uses the stored outer endpoint as a Newton seed and refines only
that one point to `P_s(rho) = -2`; it does not solve for all roots. The default
is `bits = 256`, `tol = 1e-30`, with `ComplexF64` output suitable for numerical
geometry. Use `as_bigfloat = true` for `Complex{BigFloat}` output.

`cusp_polyline(slopes)` preserves the supplied order. It does not infer
geometric adjacency: `archive_slopes` is sorted by `(q, p)`, which is not an
ordering along the Riley boundary.

For slopes in `[0, 1/2)`, `cusp_point` applies the parabolic reflection
`rho(s) = -conj(rho_stored(1-s))`; this conversion is used automatically by
`cusp_polyline` and `cusp_interpolate`.

`farey_interval(x; max_den=Q)` requires `0 <= x <= 1` and uses only slopes
with denominator strictly less than `Q`. Thus `Q = 161` covers the full
packaged `q <= 160` inventory. It brackets the input by adjacent **available
packaged slopes**, so it does not fail on reduced fractions omitted from the
dataset. Exact stored inputs give a degenerate interval `(p/q, p/q)`.
`cusp_interpolate` linearly interpolates the two numerical cusp endpoints in
slope and forwards refinement keywords to `cusp_point`.

Inputs below `1/2` are reflected through the `1-s` data and reordered to give
an increasing interval in the original input coordinate.

Command line: `julia --project examples/quickstart.jl 3/5`; see also
`julia --project examples/cusps.jl` and
`julia --project examples/interpolate_cusps.jl 0.57735026919 21`.
The optional `examples/plot_cusp_interpolation.jl` script requires
`CairoMakie`, which is intentionally not a dependency of this data package.

Refinement tolerance notes: the stored seeds already satisfy the default
absolute tolerance (1e-14); refining beyond Float64 requires tighter `tol`
(and `rel_tol = 0` near the cusp). See the `newton_polish` docstring.

## License

MIT — see [LICENSE](LICENSE). The vendored `Kleinian.jl` keeps its own
licensing under `vendor/Kleinian.jl`.

## Requirements

Julia >= 1.10 with the vendored `Kleinian.jl` (providing `Kleinian`, `Riley`
and `Farey`) under `vendor/`, plus registered `Nemo`, `CodecZlib`, `JSON`.
Instantiate with `julia --project=. -e 'using Pkg; Pkg.instantiate()'`.

## Layout

```
src/RileySliceData.jl     the library
data/pleating_rays/       2,298 merged ray records (gzip JSON)
data/trace_polynomials.json
data/provenance/          dataset provenance notes
scripts/                  data-extraction provenance script
examples/quickstart.jl
test/runtests.jl
vendor/Kleinian.jl        vendored Farey/Kleinian/Riley sources
```
