using Farey
using Test

@testset "Farey.jl" begin
  # Write your tests here.
  include("continuedfractiontest.jl")
  include("evencontinuedfractionstest.jl")
  include("stallingstest.jl")
end
