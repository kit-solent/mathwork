module Stallings

using ..Interfaces: AbstractMonoidElement
using ..Monoids: AbstractFreeGen, FreeGen, MonoidWord, eachgen, genName, id

export StallingsGraph, stallings, basepoint, nvertices, nedges, edges, rank,
       basis, accepts, intersection, same_subgroup, is_conjugate, isomorphic,
       core

const SignedLetter = Tuple{UInt64,Bool} # (generator id, is inverse)
const Edge = Tuple{Int,SignedLetter,Int}

"""A folded, connected, involutive labelled graph with a distinguished basepoint.

The represented language is a finitely generated subgroup of the free group on
the generator ids occurring in its words. Use `stallings` to construct a valid
graph; the fields are exposed for inspection, not for unchecked mutation.
"""
struct StallingsGraph
    transitions::Vector{Dict{SignedLetter,Int}}
    basepoint::Int
    function StallingsGraph(transitions::Vector{Dict{SignedLetter,Int}}, basepoint::Int)
        n = length(transitions)
        n > 0 || throw(ArgumentError("a Stallings graph needs a basepoint"))
        1 <= basepoint <= n || throw(ArgumentError("invalid basepoint"))
        incoming = Dict{Tuple{Int,SignedLetter},Int}()
        for source in 1:n, (letter, target) in transitions[source]
            1 <= target <= n || throw(ArgumentError("invalid edge target"))
            inverse = (letter[1], !letter[2])
            get(transitions[target], inverse, 0) == source ||
                throw(ArgumentError("edges must occur in inverse pairs"))
            key = (target, letter)
            get(incoming, key, source) == source ||
                throw(ArgumentError("graph is not co-deterministic"))
            incoming[key] = source
        end
        _reachable_vertices(transitions, basepoint) == Set(1:n) ||
            throw(ArgumentError("every vertex must be reachable from the basepoint"))
        new(transitions, basepoint)
    end
end

basepoint(graph::StallingsGraph) = graph.basepoint
nvertices(graph::StallingsGraph) = length(graph.transitions)

_inverse(letter::SignedLetter) = (letter[1], !letter[2])

function _reachable_vertices(transitions, start)
    reached = Set(start)
    queue = [start]
    cursor = 1
    while cursor <= length(queue)
        source = queue[cursor]
        cursor += 1
        for target in values(transitions[source])
            if !(target in reached)
                push!(reached, target)
                push!(queue, target)
            end
        end
    end
    reached
end

function _letters(word::AbstractMonoidElement)
    result = SignedLetter[]
    for letter in eachgen(word)
        current = (UInt64(id(letter)), letter.inv)
        if !isempty(result) && result[end] == _inverse(current)
            pop!(result)
        else
            push!(result, current)
        end
    end
    result
end

function _element(letters)
    reduced = SignedLetter[]
    for letter in letters
        if !isempty(reduced) && reduced[end] == _inverse(letter)
            pop!(reduced)
        else
            push!(reduced, letter)
        end
    end
    generators = [FreeGen{UInt64}(letter[1]; inv=letter[2]) for letter in reduced]
    isempty(generators) && return one(FreeGen{UInt64}(0))
    prod(generators; init=one(generators[1]))
end

function _collision(edges)
    outgoing = Dict{Tuple{Int,SignedLetter},Int}()
    incoming = Dict{Tuple{Int,SignedLetter},Int}()
    for (source, letter, target) in edges
        outkey = (source, letter)
        if haskey(outgoing, outkey) && outgoing[outkey] != target
            return (outgoing[outkey], target)
        end
        outgoing[outkey] = target
        inkey = (target, letter)
        if haskey(incoming, inkey) && incoming[inkey] != source
            return (incoming[inkey], source)
        end
        incoming[inkey] = source
    end
    nothing
end

function _merge_vertices(edges::Set{Edge}, n, first, second, basepoint)
    first == second && return (edges, n, basepoint)
    first, second = minmax(first, second)
    function renumber(vertex)
        vertex == second && return first
        vertex > second ? vertex - 1 : vertex
    end
    merged = Set{Edge}((renumber(source), letter, renumber(target))
                       for (source, letter, target) in edges)
    (merged, n - 1, renumber(basepoint))
end

function _graph_from_edges(edges::Set{Edge}, n, basepoint)
    transitions = [Dict{SignedLetter,Int}() for _ in 1:n]
    for (source, letter, target) in edges
        transitions[source][letter] = target
    end
    StallingsGraph(transitions, basepoint)
end

function _fold(edges::Set{Edge}, n, basepoint)
    while true
        collision = _collision(edges)
        isnothing(collision) && return _graph_from_edges(edges, n, basepoint)
        edges, n, basepoint = _merge_vertices(edges, n, collision..., basepoint)
    end
end

function _prune(edges::Set{Edge}, n, basepoint; include_basepoint=false)
    active = trues(n)
    active_count = n
    while active_count > 1
        degree = zeros(Int, n)
        for (source, _, target) in edges
            if active[source] && active[target]
                degree[source] += 1
            end
        end
        remove = [vertex for vertex in 1:n if active[vertex] && degree[vertex] <= 1 &&
                  (include_basepoint || vertex != basepoint)]
        isempty(remove) && break
        for vertex in remove
            active[vertex] = false
            active_count -= 1
            basepoint == vertex && (basepoint = 0)
        end
    end
    retained = findall(active)
    renumber = zeros(Int, n)
    for (new, old) in enumerate(retained)
        renumber[old] = new
    end
    pruned = Set{Edge}((renumber[source], letter, renumber[target])
                       for (source, letter, target) in edges
                       if active[source] && active[target])
    new_basepoint = basepoint == 0 ? 1 : renumber[basepoint]
    _graph_from_edges(pruned, length(retained), new_basepoint)
end

"""Construct the folded Stallings graph of `⟨words...⟩`.

Words may be `FreeGen` or `MonoidWord` values from `Farey.Monoids`. Signed
letters are freely reduced before the flower graph is folded and non-basepoint
spurs are pruned. This is an exact finite construction, not a word search.
"""
function stallings(words)
    collected = collect(words)
    edges = Set{Edge}()
    n = 1
    for word in collected
        word isa AbstractMonoidElement ||
            throw(ArgumentError("Stallings generators must be Farey.Monoids elements"))
        source = 1
        letters = _letters(word)
        for (index, letter) in enumerate(letters)
            target = index == length(letters) ? 1 : (n += 1)
            push!(edges, (source, letter, target))
            push!(edges, (target, _inverse(letter), source))
            source = target
        end
    end
    _prune_edges = _fold(edges, n, 1)
    all_edges = Set{Edge}((source, letter, target)
                          for source in 1:nvertices(_prune_edges)
                          for (letter, target) in _prune_edges.transitions[source])
    _prune(all_edges, nvertices(_prune_edges), basepoint(_prune_edges))
end

stallings(words::AbstractMonoidElement...) = stallings(collect(words))

"""Test membership of a freely reduced word in the represented subgroup."""
function accepts(graph::StallingsGraph, word::AbstractMonoidElement)
    vertex = basepoint(graph)
    for letter in _letters(word)
        vertex = get(graph.transitions[vertex], letter, 0)
        vertex == 0 && return false
    end
    vertex == basepoint(graph)
end

Base.in(word::AbstractMonoidElement, graph::StallingsGraph) = accepts(graph, word)

"""Return directed edges, or only positive-generator edges when `directed=false`."""
function edges(graph::StallingsGraph; directed=false)
    result = NamedTuple{(:source, :letter, :target),Tuple{Int,FreeGen{UInt64},Int}}[]
    for source in 1:nvertices(graph), (letter, target) in graph.transitions[source]
        (!directed && letter[2]) && continue
        push!(result, (source=source,
                       letter=FreeGen{UInt64}(letter[1]; inv=letter[2]),
                       target=target))
    end
    sort!(result, by=edge -> (edge.source, id(edge.letter), edge.letter.inv, edge.target))
    result
end

nedges(graph::StallingsGraph; directed=false) = length(edges(graph; directed))

"""Rank of the represented free subgroup, namely `E - V + 1`."""
rank(graph::StallingsGraph) = nedges(graph) - nvertices(graph) + 1

"""The Stallings basis determined by the graph's breadth-first spanning tree."""
function basis(graph::StallingsGraph)
    root = basepoint(graph)
    parent = zeros(Int, nvertices(graph))
    parent_letter = [(UInt64(0), false) for _ in 1:nvertices(graph)]
    tree_edges = Set{Edge}()
    queue = [root]
    cursor = 1
    while cursor <= length(queue)
        source = queue[cursor]
        cursor += 1
        for (letter, target) in sort(collect(graph.transitions[source]), by=first)
            (target == root || parent[target] != 0) && continue
            parent[target] = source
            parent_letter[target] = letter
            push!(queue, target)
            push!(tree_edges, (source, letter, target))
            push!(tree_edges, (target, _inverse(letter), source))
        end
    end
    function tree_path(vertex)
        path = SignedLetter[]
        while vertex != root
            pushfirst!(path, parent_letter[vertex])
            vertex = parent[vertex]
        end
        path
    end
    result = AbstractMonoidElement[]
    for source in 1:nvertices(graph), (letter, target) in sort(collect(graph.transitions[source]), by=first)
        letter[2] && continue
        (source, letter, target) in tree_edges && continue
        letters = [tree_path(source); [letter];
                   [_inverse(step) for step in reverse(tree_path(target))]]
        push!(result, _element(letters))
    end
    result
end

"""Folded product automaton representing the intersection of two subgroups."""
function intersection(first_graph::StallingsGraph, second_graph::StallingsGraph)
    pair_ids = Dict{Tuple{Int,Int},Int}((basepoint(first_graph), basepoint(second_graph)) => 1)
    pairs = [(basepoint(first_graph), basepoint(second_graph))]
    edges = Set{Edge}()
    cursor = 1
    while cursor <= length(pairs)
        (left, right) = pairs[cursor]
        source = cursor
        cursor += 1
        common = intersect(keys(first_graph.transitions[left]), keys(second_graph.transitions[right]))
        for letter in sort!(collect(common))
            pair = (first_graph.transitions[left][letter], second_graph.transitions[right][letter])
            target = get!(pair_ids, pair) do
                push!(pairs, pair)
                length(pairs)
            end
            push!(edges, (source, letter, target))
        end
    end
    _prune(edges, length(pairs), 1)
end

"""Remove all spurs, including one at the basepoint, to obtain an unrooted core."""
function core(graph::StallingsGraph)
    all_edges = Set{Edge}((source, letter, target)
                          for source in 1:nvertices(graph)
                          for (letter, target) in graph.transitions[source])
    _prune(all_edges, nvertices(graph), basepoint(graph); include_basepoint=true)
end

function _signature(graph::StallingsGraph, vertex)
    outgoing = sort([(letter[1], letter[2], target == vertex)
                     for (letter, target) in graph.transitions[vertex]])
    incoming = Tuple{UInt64,Bool,Bool}[]
    for source in 1:nvertices(graph), (letter, target) in graph.transitions[source]
        target == vertex && push!(incoming, (letter[1], letter[2], source == vertex))
    end
    (outgoing, sort!(incoming))
end

function _edge_labels(graph::StallingsGraph, source, target)
    sort([letter for (letter, destination) in graph.transitions[source] if destination == target])
end

function _isomorphism(first_graph::StallingsGraph, second_graph::StallingsGraph; rooted)
    n = nvertices(first_graph)
    n == nvertices(second_graph) || return nothing
    rank(first_graph) == rank(second_graph) || return nothing
    forward = zeros(Int, n)
    backward = zeros(Int, n)
    assigned = Int[]

    function compatible(left, right)
        _signature(first_graph, left) == _signature(second_graph, right) || return false
        vertices_left = [assigned; left]
        vertices_right = [forward[assigned]; right]
        for (index, left_source) in enumerate(vertices_left)
            for (other_index, left_target) in enumerate(vertices_left)
                _edge_labels(first_graph, left_source, left_target) ==
                    _edge_labels(second_graph, vertices_right[index], vertices_right[other_index]) ||
                    return false
            end
        end
        true
    end

    function search()
        length(assigned) == n && return copy(forward)
        left = if isempty(assigned) && rooted
            basepoint(first_graph)
        else
            candidates = [vertex for vertex in 1:n if forward[vertex] == 0]
            # Vertices adjacent to the mapped part constrain the next step most.
            sort!(candidates, by=vertex -> -sum((_edge_labels(first_graph, vertex, other) != [] ||
                                                 _edge_labels(first_graph, other, vertex) != [])
                                                for other in assigned; init=0))
            first(candidates)
        end
        for right in 1:n
            backward[right] == 0 || continue
            (!isempty(assigned) || !rooted || right == basepoint(second_graph)) || continue
            compatible(left, right) || continue
            forward[left] = right
            backward[right] = left
            push!(assigned, left)
            result = search()
            !isnothing(result) && return result
            pop!(assigned)
            forward[left] = 0
            backward[right] = 0
        end
        nothing
    end
    search()
end

"""Exact labelled-graph isomorphism, with basepoints respected when `rooted=true`."""
isomorphic(first_graph::StallingsGraph, second_graph::StallingsGraph; rooted=false) =
    !isnothing(_isomorphism(first_graph, second_graph; rooted))

"""Decide whether two folded graphs represent the same subgroup."""
same_subgroup(first_graph::StallingsGraph, second_graph::StallingsGraph) =
    isomorphic(first_graph, second_graph; rooted=true)

"""Decide conjugacy by labelled isomorphism of the two unrooted Stallings cores."""
is_conjugate(first_graph::StallingsGraph, second_graph::StallingsGraph) =
    isomorphic(core(first_graph), core(second_graph); rooted=false)

function Base.show(io::IO, graph::StallingsGraph)
    print(io, "StallingsGraph(", nvertices(graph), " vertices, ", nedges(graph),
          " positive edges, basepoint=", basepoint(graph), ", rank=", rank(graph), ")")
end

function Base.show(io::IO, ::MIME"text/plain", graph::StallingsGraph)
    show(io, graph)
    for edge in edges(graph)
        print(io, "\n  ", edge.source, " --", genName(edge.letter), "--> ", edge.target)
    end
end

end # module Stallings
