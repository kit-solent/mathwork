using Kleinian

# Exact rational projective Lorentz data.
e0,e1,e2,e3 = (basisvector(i,big(1)//1) for i in 0:3)
origin = HyperbolicPoint(e0)
axis = Geodesic(e0∧e3)
H = Horosphere(e0+e3)

println("Axis and its reversal: ",unoriented(axis)==unoriented(reverse(axis)))
println("Plane through points: ",join(origin,HyperbolicPoint(2,1,0,0),HyperbolicPoint(2,0,1,0)))
println("Horosphere through origin: ",horospherethrough(IdealPoint(e0+e3),origin))

P,Q = HyperbolicPlane(e1),HyperbolicPlane(e2)
r = meet(P,Q)
println("Coordinate planes: ",kind(r),", ",resultvalue(r))

c,s = big(5)//4,big(3)//4
r = meet(P,HyperbolicPlane(s*e0+c*e1))
v = resultvalue(r)
println("Ultraparallel planes: axis=",v.axis,", separation=",v.separation)
println("Perpendicular feet = ",(v.leftfoot,v.rightfoot))

r = meet(axis,HyperbolicPlane(e3))
println("Line meets coordinate plane: ",kind(r),", ",resultvalue(r))
r = meet(P,Q,HyperbolicPlane(e3))
println("Three coordinate planes: ",kind(r),", ",resultvalue(r))
r = meet(Geodesic(e0∧e1),Geodesic(e0∧e2))
println("Two coordinate geodesics: ",kind(r),", ",resultvalue(r))

for h in (Horosphere((e0+e3)/2),H,Horosphere(2*(e0+e3)))
    r_loop = intersection(Geodesic(e0∧e1),h)
    println("Semicircle/horosphere at discriminant ",invariant(r_loop),": ",kind(r_loop))
end

r = intersection(H,Horosphere(e0-e3))
println("Distinct-centre horospheres with c=2: ",kind(r),", c=",invariant(r))
