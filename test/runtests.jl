using Test
using ARLReader

@testset "ARLReader" begin
    include("aqua.jl")

    @testset "Meteorological utilities" begin
        # Potential temperature at surface
        θ = pottemp(293.15, 1000.0)
        @test θ ≈ 293.15 atol=0.01

        # Potential temperature at 850 hPa
        θ850 = pottemp(280.0, 850.0)
        @test θ850 > 280.0  # should be warmer than actual temp

        # Dewpoint from vapor pressure
        dp = dewpoint(6.112)  # saturation at 0°C
        @test dp ≈ 0.0 atol=0.1

        # Wind from components
        wdir, wspd = wind_from_components([0.0], [10.0])
        @test wspd[1] ≈ 10.0
    end

    @testset "Type constructors" begin
        grid = GridTup([1.0, 2.0], [3.0, 4.0])
        @test length(grid.lats) == 2
        @test length(grid.lons) == 2
    end
end
