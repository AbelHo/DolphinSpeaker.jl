using Test
module SoundSpeedTest
include(joinpath(@__DIR__, "../../src/clicker_calibration/sound_speed.jl"))
end
const S = SoundSpeedTest
@testset "sound speed equations" begin
    # Reference values: Mackenzie (1981) 25 °C, 35 ppt, surface ≈ 1534.3; Marczak (1997) 20 °C ≈ 1482.3.
    @test isapprox(S.sound_speed_mackenzie(25, 35), 1534.33; atol=0.05)
    @test isapprox(S.sound_speed_fresh(20), 1482.38; atol=0.05)
    @test S.sound_speed_mackenzie(25, 35; depth_m=10) > S.sound_speed_mackenzie(25, 35)
    @test S.sound_speed_mackenzie(28, 35) > S.sound_speed_mackenzie(20, 35)
    @test S.sound_speed_water(20, 0) == S.sound_speed_fresh(20)
    @test S.sound_speed_water(25, 33; depth_m=2) == S.sound_speed_mackenzie(25, 33; depth_m=2)
    @test_throws ArgumentError S.sound_speed_water(25, 10)
    @test 1400 <= S.sound_speed_water(30, 38) <= 1600   # within the v2 runtime bounds
end
