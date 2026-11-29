# Shared synthetic inputs for the T17 tests (acceptance, install, pixel status). Included by test_v2_acceptance.jl,
# test_v2_install.jl and test_v2_pixel_status.jl; safe to include twice. Loads the T17 files into ClickerCalibration
# when ClickerCalibration.jl does not include them yet.
include(joinpath(@__DIR__, "v2_common.jl"))
if !isdefined(@__MODULE__, :ClickerCalibration)
    include(joinpath(V2_REPO_ROOT, "src", "clicker_calibration", "ClickerCalibration.jl"))
end
for (sym, file) in ((:pixel_status_reasons_2, "pixel_status_2.jl"), (:acceptance_v2, "acceptance_v2.jl"), (:install_profile_v2_1, "install_v2.jl"))
    isdefined(ClickerCalibration, sym) || Base.include(ClickerCalibration, joinpath(V2_REPO_ROOT, "src", "clicker_calibration", file))
end

if !isdefined(@__MODULE__, :T17_FIXTURE)
    const T17_FIXTURE = joinpath(V2_FIXTURES, "clicker_v2_fixture_A.json")
    const T17_CASN = "C3441325988007"
    const T17_REGIONS = ("top_left", "top_centre", "top_right", "mid_left", "centre", "mid_right", "bottom_left", "bottom_centre", "bottom_right")

    t17_rotz(deg) = (c = cosd(deg); s = sind(deg); [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    """Copy of profile `src` rotated by `deg` about the camera z axis (rotation and Euler angles consistent)."""
    function t17_rotated(src, deg, dest)
        p = ClickerCalibration.read_json(src)
        p["rotation_array_to_camera"] = t17_rotz(deg); p["rotation_euler_xyz_rad"] = [0.0, 0.0, deg2rad(deg)]
        ClickerCalibration.write_json(dest, p)
        return dest
    end

    """A synthetic fit directory. Keyword overrides change the numbers the acceptance rules read."""
    function t17_fit_dir(dir; heldout=1.5, heldout_base=4.0, n_heldout=12, heldout_blocks=(3, 8), lobo=2.0, insample=1.4,
            insample_base=5.0, lens_low=String[], counts=Dict(r => 5 for r in T17_REGIONS), lens_casn=T17_CASN,
            rotation_deg=0.0, anomaly_block=nothing, write_evaluation=true, write_report=true, casn=T17_CASN, valid_from="2026-12-10")
        mkpath(dir)
        intr = joinpath(dir, "intrinsics.json")
        ClickerCalibration.write_json(intr, Dict("camera_identity" => Dict("CASN" => lens_casn), "eis_mode" => "HS Boost"))
        p = ClickerCalibration.read_json(T17_FIXTURE)
        p["lens"]["source"] = intr * " sha256:" * ClickerCalibration.sha256_file(intr)
        p["camera_identity"]["CASN"] = casn
        p["rotation_array_to_camera"] = t17_rotz(rotation_deg)
        p["rotation_euler_xyz_rad"] = [0.0, 0.0, deg2rad(rotation_deg)]
        p["valid_from"] = valid_from
        ClickerCalibration.write_json(joinpath(dir, "calibration_v2.json"), p)
        m(med; n=10) = Dict("penalized_median_deg" => med, "median_deg" => med, "n_eligible" => n)
        write_evaluation && ClickerCalibration.write_json(joinpath(dir, "evaluation.json"),
            Dict("v2_training_only" => m(heldout; n=n_heldout), "d3_baseline" => m(heldout_base; n=n_heldout)))
        regions = Dict(r => Dict("ok" => !(r in lens_low), "cells" => 12, "covered_cells" => 12, "corners" => 300) for r in T17_REGIONS)
        write_report && ClickerCalibration.write_json(joinpath(dir, "report.json"), Dict("metrics" => Dict(
            "lens_coverage" => Dict("regions" => regions, "events_per_region" => counts),
            "lobo_equal_block_mean_median_deg" => lobo,
            "deployment_in_sample" => m(insample), "d3_baseline_in_sample" => m(insample_base))))
        open(joinpath(dir, "predictions.csv"), "w") do io
            println(io, "event_id,split,block,v2_deploy_angle_deg,d3_baseline_angle_deg")
            k = 0
            for i in 1:n_heldout
                b = heldout_blocks[mod1(i, length(heldout_blocks))]
                bad = b == anomaly_block
                println(io, "h$i,heldout,$b,", bad ? 40.0 : 1.0, ",", bad ? 35.0 : 3.0)
            end
            for i in 1:30
                println(io, "t$i,train,", 100 + i % 5, ",1.0,4.0")
            end
        end
        return dir
    end
end
