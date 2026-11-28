# CLI for prepare v2 (T12). One JSON plan describes the sessions; launch through the job runner:
#   .venv/bin/python -I tools/run_clicker_job.py --job-dir calibration_runs/jobs/<name> --timeout-s 3600 \
#       --rss-limit-gib 12 -- julia --project=. --startup-file=no --threads=auto tools/run_clicker_prepare_v2.jl PLAN.json
# PLAN.json: {"output_root": "...", "cross_check": true, "options": {...prepare_session_v2 keywords...},
#             "sessions": [{"device":"A","session":"Off","wavs":[...],"videos":[...]}, ...]}
include(joinpath(@__DIR__,"..","src","clicker_calibration","ClickerCalibration.jl"))
using .ClickerCalibration
const CC = ClickerCalibration

function main(args)
    length(args) == 1 || error("usage: run_clicker_prepare_v2.jl PLAN.json")
    plan = CC.read_json(args[1])
    options = Dict{Symbol,Any}(Symbol(k)=>v for (k,v) in get(plan,"options",Dict()))
    haskey(options,:expect_size) && (options[:expect_size] = Tuple(options[:expect_size]))
    t0 = time()
    results = prepare_sessions_v2(plan["sessions"]; output_root=plan["output_root"],
        cross_check=get(plan,"cross_check",true), options...)
    summary = Dict(k=>Dict("status"=>get(v,"status",nothing),"event_count"=>get(v,"event_count",nothing),
        "frame_count"=>get(v,"frame_count",nothing),"mapped_count"=>get(v,"mapped_count",nothing),
        "sync_status"=>get(v,"sync_status",nothing),"elapsed_s"=>get(v,"elapsed_s",nothing),
        "timings_s"=>get(v,"timings_s",nothing),"n_matched"=>get(v,"n_matched",nothing),
        "fraction_a_matched"=>get(v,"fraction_a_matched",nothing)) for (k,v) in results)
    out = joinpath(plan["output_root"],"prepare_v2_summary.json")
    CC.write_json(out, Dict("plan"=>abspath(args[1]),"summary"=>summary,"elapsed_s"=>time()-t0,"threads"=>Threads.nthreads()))
    println(CC.JSON.json(summary, 2))
end

main(ARGS)
