using Farey
using Farey.Monoids
using Farey.Stallings

f, g = FreeGen("f g")

# Folding a redundant generating set recovers the full free group F_2.
full = stallings([f, f*g])
@assert nvertices(full) == 1
@assert rank(full) == 2
@assert accepts(full, g) # g = f^-1(fg)
@assert same_subgroup(full, stallings(basis(full)))

# Product automata decide subgroup intersection exactly.
common = intersection(stallings([f^2]), stallings([f^3]))
@assert same_subgroup(common, stallings([f^6]))

# Conjugacy ignores the basepoint and compares the labelled Stallings cores.
@assert is_conjugate(stallings([f^2]), stallings([g*f^2*inv(g)]))
@assert !is_conjugate(stallings([f]), stallings([g]))

println("Full-subgroup basis: ", basis(full))
println("<f^2> intersection <f^3>: ", common)
println("Intersection basis: ", basis(common))
