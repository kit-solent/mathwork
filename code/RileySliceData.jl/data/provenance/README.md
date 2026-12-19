# Dataset provenance for RileySliceData.jl

`pleating_rays/` — 2,298 merged records produced on 9 December from:

- the outer branches of `parabolic-riley-slice/data/reference_run/rays`
  (dense fully-parabolic candidate-ray archive; 2,288 rays by parent-polygon
  Newton continuation at 256-bit precision, 10 original seed rays);
- the inside-eye continuation curves of
  `phd-code/riley-slice-build.jl/runs` (continuations-500-20261103,
  continuations-925-resumed-20261103 and smaller batch/diagnostic runs,
  deduplicated by slope preferring complete runs and higher precision).

`merged_selection_summary.json` is the parameter record written when the
merged dataset was assembled.

`trace_polynomials.json` — exact Farey-word trace polynomials for every
packaged slope, extracted from the parabolic-riley-slice consolidated caches
with the diamond recurrence filling 609 slopes missing from the caches;
regenerate with `scripts/extract_trace_polynomials.jl` (run from the
parabolic-riley-slice project, which owns the caches).

All data are numerical candidates; no discreteness, faithfulness, or
geometric pleating certificate is claimed or implied.
