# Sound speed in water from temperature, salinity and depth, for the v2 runtime `c_m_s`.
# Usage, when measurements are available:
#     c = sound_speed_water(26.5, 33.0; depth_m=1.5)   # pool or sea water
#     run_contiguous_folders_calibrated(folder, :A; res_dir=..., c_m_s=c)
# Until then, the v2 default is CLICKER_SITE_SOUND_SPEED_M_S = 1530 m/s (warm sea water).

"""
    sound_speed_mackenzie(T_c, S_ppt; depth_m=0.0) -> m/s

Mackenzie (1981, J. Acoust. Soc. Am. 70, 807) nine-term equation for sea water.
Stated validity: 2–30 °C, 25–40 ppt, 0–8000 m, with a standard error of about 0.07 m/s.
Values outside that range give a warning but are still evaluated.
"""
function sound_speed_mackenzie(T_c::Real, S_ppt::Real; depth_m::Real=0.0)
    T, S, D = Float64(T_c), Float64(S_ppt), Float64(depth_m)
    (2 <= T <= 30 && 25 <= S <= 40 && 0 <= D <= 8000) ||
        @warn "Mackenzie (1981) applied outside its validity range (2–30 °C, 25–40 ppt, 0–8000 m)" T S D
    return 1448.96 + 4.591T - 5.304e-2T^2 + 2.374e-4T^3 + 1.340(S - 35) +
           1.630e-2D + 1.675e-7D^2 - 1.025e-2T*(S - 35) - 7.139e-13T*D^3
end

"""
    sound_speed_fresh(T_c) -> m/s

Pure water at atmospheric pressure, Marczak (1997, J. Acoust. Soc. Am. 102, 2776), 0–95 °C.
Shallow depths (a few metres) add under 0.1 m/s and are ignored.
"""
function sound_speed_fresh(T_c::Real)
    T = Float64(T_c)
    0 <= T <= 95 || @warn "Marczak (1997) applied outside 0–95 °C" T
    return 1.402385e3 + 5.038813T - 5.799136e-2T^2 + 3.287156e-4T^3 - 1.398845e-6T^4 + 2.787860e-9T^5
end

"""
    sound_speed_water(T_c, S_ppt; depth_m=0.0) -> m/s

Sea water with Mackenzie (1981) for S >= 25 ppt, pure water with Marczak (1997) for S == 0.
Brackish 0 < S < 25 ppt is outside both equations, so it throws rather than guess.
"""
function sound_speed_water(T_c::Real, S_ppt::Real; depth_m::Real=0.0)
    S_ppt == 0 && return sound_speed_fresh(T_c)
    S_ppt >= 25 && return sound_speed_mackenzie(T_c, S_ppt; depth_m=depth_m)
    throw(ArgumentError("salinity $(S_ppt) ppt is brackish (0–25 ppt); no validated equation implemented"))
end
