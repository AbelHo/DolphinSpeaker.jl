# usage: julia --project=REPO run.jl REPO OUT.json [session ids...]
using JSON
repo = ARGS[1]
include(joinpath(repo, "src", "clicker_calibration", "ClickerCalibration.jl"))
const C = ClickerCalibration
const M = get(ENV, "OLDSYNC_MATS", "mats")
spec = JSON.parsefile(joinpath(repo, "rigs", "calf_hk_old.json"))["sync"]
spec = merge(Dict{String,Any}(spec), Dict{String,Any}("mode" => "continuous"))
results = Dict{String,Any}()
for sid in (length(ARGS) > 2 ? ARGS[3:end] : sort(readdir(M)))
    infos = Any[]; videos = Any[]
    for f in sort(filter(endswith(".mat"), readdir(joinpath(M, sid))))
        stem = f[1:end-4]; j = JSON.parsefile(joinpath(M, sid, stem * ".json"))
        info = C.pg_audio_info(joinpath(M, sid, f)); info["start_sample"] = 0
        v = Dict{String,Any}("path" => j["mka"], "has_audio" => true, "audio_start_s" => j["start"], "audio_duration_s" => j["duration"],
            "duration_s" => j["duration"], "audio_sample_rate_hz" => j["rate"], "fps" => 20.0)
        push!(infos, info); push!(videos, v)
        r = try
            C.pg_sync_from_tone_mf_2([info], [v], spec; prior = (0.0, 100.0, "study"))
        catch err
            Dict("status" => "error", "message" => sprint(showerror, err))
        end
        results["$sid/$stem"] = r
        t = get(r, "tone", Dict()); s = get(t, "start", Dict()); e = get(t, "end_tone", Dict())
        g(d, k) = haskey(d, k) ? round(d[k]; digits = 3) : "-"
        println(sid, " ", stem[10:17], " ", r["status"], " start ", g(s, "offset_s"), "/", g(s, "mf_snr"), "/", g(s, "mf_peak_ratio"),
            " end ", g(e, "offset_s"), "/", g(e, "mf_snr"), "/", g(e, "mf_peak_ratio"), " drift ", g(r, "drift_ppm"),
            get(r, "status", "") == "tone_not_found" && !haskey(s, "offset_s") ? " | " * first(r["message"], 160) : "")
        flush(stdout)
    end
end
open(ARGS[2], "w") do io; JSON.print(io, results); end

# whole sessions, as the rig runs them (per_recording)
full = merge(Dict{String,Any}(spec), Dict{String,Any}("mode" => "per_recording"))
sess = Dict{String,Any}()
for sid in (length(ARGS) > 2 ? ARGS[3:end] : sort(readdir(M)))
    infos = Any[]; videos = Any[]; t0 = 0
    for f in sort(filter(endswith(".mat"), readdir(joinpath(M, sid))))
        stem = f[1:end-4]; j = JSON.parsefile(joinpath(M, sid, stem * ".json"))
        info = C.pg_audio_info(joinpath(M, sid, f)); info["start_sample"] = t0; t0 += info["samples"]
        push!(infos, info); push!(videos, Dict{String,Any}("path" => j["mka"], "has_audio" => true, "audio_start_s" => j["start"],
            "audio_duration_s" => j["duration"], "duration_s" => j["duration"], "audio_sample_rate_hz" => j["rate"], "fps" => 20.0))
    end
    try
        s = C.pg_sync_per_recording_2(infos, videos, full)
        sess[sid] = s
        println(sid, " ", s["status"], " | ", join(["$(p["pair"]):$(p["status"]) n=$(p["n_anchors"]) " *
            (p["status"] == "valid" ? "$(round(p["local_offset_s"]; digits=3))s $(round(p["drift_ppm"]; digits=1))ppm" : "") for p in s["pieces"]], "; "))
    catch err
        println(sid, " ERROR ", sprint(showerror, err))
    end
end
open(replace(ARGS[2], ".json" => "_sessions.json"), "w") do io; JSON.print(io, sess); end
