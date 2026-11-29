# CLI for the generic session preparation (T21, calibrate_rig). Launch through the job runner:
#   .venv/bin/python -I tools/run_clicker_job.py --job-dir <dir> --timeout-s 3600 --rss-limit-gib 12 -- \
#       julia --project=. --startup-file=no --threads=auto tools/run_calibrate_prepare_generic.jl PLAN.json
# PLAN.json:
#   {"cross_check": true, "mode": "light"|"full" (default for sessions without their own),
#    "session_tasks": 1 (sessions prepared at the same time),
#    "options": {...prepare_session_generic keywords, e.g. "extract_frames": false...},
#    "sessions": [{"session_dir": "...", "session": "Off", "mode": "light", "rig_path": "rig.json",
#                  "setting_id": null, "device": null, "audio": [...], "videos": [...],
#                  "sync": {"events": [{"t_video_s": 1.2, "t_rec_s": 3.4, "video_file": "..."}], "offset_s": null},
#                  "lens_prior": null, "rotation_prior": null}]}
# Writes <first session_dir>/../prepare_generic_summary.json (or "summary_path") and prints the summary.
include(joinpath(@__DIR__,"..","src","clicker_calibration","ClickerCalibration.jl"))
using .ClickerCalibration
const CC = ClickerCalibration

function main(args)
    length(args) == 1 || error("usage: run_calibrate_prepare_generic.jl PLAN.json")
    plan = CC.read_json(args[1])
    options = Dict{Symbol,Any}(Symbol(k)=>v for (k,v) in get(plan,"options",Dict()))
    t0 = time()
    results = CC.prepare_sessions_generic_2(plan["sessions"]; cross_check=get(plan,"cross_check",true),
        mode=get(plan,"mode","full"), session_tasks=get(plan,"session_tasks",1), options...)
    keys_ = ("status","mode","message","event_count","frame_count","mapped_count","gate_pass_count","sync_status","sync_method",
             "setting_id","elapsed_s","n_matched","fraction_a_matched","fraction_b_matched")
    summary = Dict(k=>Dict(q=>get(v,q,nothing) for q in keys_ if haskey(v,q)) for (k,v) in results)
    out = get(plan,"summary_path", joinpath(dirname(abspath(plan["sessions"][1]["session_dir"])),"prepare_generic_summary.json"))
    CC.write_json(out, Dict("plan"=>abspath(args[1]),"summary"=>summary,"elapsed_s"=>time()-t0,"threads"=>Threads.nthreads()))
    println(CC.JSON.json(summary, 2))
end

main(ARGS)
