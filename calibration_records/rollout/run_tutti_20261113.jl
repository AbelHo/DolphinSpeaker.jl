# Real-recording rollout of the v2 calibrated runner on Tutti 2026-11-13 (HS Boost, both rigs).
# A: automatic profile selection. B: auto refusal recorded (remount uncertain), then explicit provisional Nov B Boost profile.
cd(joinpath(@__DIR__, "../../src")) do
    include(joinpath(pwd(), "run_example.jl"))
end
include(joinpath(@__DIR__, "../../src/run_example_2.jl"))
const C = joinpath(get(ENV, "CALF_ROOT", "/media/spin/anas2/data/calf"), "upload/Single_dolphin_target/13_11_2026_Tutti")
const R = joinpath(get(ENV, "CALF_ROOT", "/media/spin/anas2/data/calf"), "upload/results/calibrated_v2_rollout_20261128/tutti_20261113")
mkpath(R)
log(msg) = (println(msg); flush(stdout); open(io -> println(io, msg), joinpath(R, "rollout_log.txt"), "a"))
for (dev, path) in ((:A, :auto), (:B, :auto), (:B, abspath(joinpath(@__DIR__, "../../src/clicker_calibration/calibrations/clicker_20261125_B_hs_boost_v2.json"))))
    tag = path === :auto ? "auto" : "explicit_provisional"
    t = time()
    try
        run_contiguous_folders_calibrated(joinpath(C, string(dev)), dev; res_dir=joinpath(R, "$(dev)_$(tag)"),
            c_m_s=1530.0, calibration_path=path)
        log("DONE $dev $tag in $(round(time() - t; digits=1)) s")
    catch e
        log("REFUSED_OR_FAILED $dev $tag after $(round(time() - t; digits=1)) s: " * first(sprint(showerror, e), 1500))
    end
end
