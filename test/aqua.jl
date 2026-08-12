using Aqua
using ARLReader

@testset "Aqua.jl quality checks" begin
    Aqua.test_all(ARLReader)
end
