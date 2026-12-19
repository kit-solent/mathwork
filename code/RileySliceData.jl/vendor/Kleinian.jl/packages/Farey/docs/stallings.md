# Stallings graphs for `Farey.Monoids`

`Farey.Stallings` implements exact algorithms for finitely generated subgroups
of a free group. It uses the current `FreeGen`, `MonoidWord` and `eachgen` API;
it does not use the legacy `FreeGroupElement` representation or a bounded word
search.

```julia
using Farey, Farey.Monoids
using Farey.Stallings

f, g = FreeGen("f g")
H = stallings([f, f*g])
K = stallings([g*f^2*inv(g)])

accepts(H, g)
basis(H)
intersection(H, K)
same_subgroup(H, stallings([g, f]))
is_conjugate(stallings([f^2]), K)
```

## Representation and algorithms

A `StallingsGraph` is a connected, deterministic and co-deterministic involutive
directed graph with signed generator labels and a basepoint. A word belongs to
the subgroup exactly when its reduced signed-letter path returns to the
basepoint. The construction starts with the flower graph of the supplied words,
repeatedly folds equal outgoing or incoming labels, and prunes non-basepoint
spurs.

- `accepts`/`in`: exact subgroup membership by following one deterministic path.
- `basis`: the basis associated with a breadth-first spanning tree.
- `intersection`: the reachable, pruned product automaton.
- `same_subgroup`: rooted labelled-graph isomorphism.
- `core`: remove all spurs, including a basepoint spur.
- `is_conjugate`: labelled isomorphism of the unrooted cores.
- `rank`, `nvertices`, `nedges` and `edges`: finite graph invariants/inspection.

Graph isomorphism is exhaustive backtracking with local-degree and mapped-edge
consistency checks. It can be exponential in the number of vertices, but it is
not a probabilistic or bounded approximation. The package uses exact integer
vertex and generator identifiers and has no additional dependencies.

A successful computation proves these finitely generated free-subgroup
statements. It does not by itself establish geometric peripherality,
discreteness, faithfulness or convex-core properties of a matrix representation.

## Checks

`test/stallingstest.jl` covers folding, membership, spanning-tree bases,
`<f^2> ∩ <f^3> = <f^6>`, rooted versus conjugate subgroups and the slope-2/5
canonical peripheral pair. `examples/research_stallings.jl` is a compact usage
example. The Riley-specific certificate is
`riley-root-geometry/examples/07_stallings_canonical_pair.jl`.
