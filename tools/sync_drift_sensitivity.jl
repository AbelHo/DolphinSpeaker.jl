# Limited waveform-window / frequency-band sensitivity, with no source writes.
include(joinpath(@__DIR__, "../src/clicker_calibration/ClickerCalibration.jl"))
using .ClickerCalibration, JSON, DSP
const C=ClickerCalibration
function study(path)
    d=JSON.parsefile(path); infos=d["recorder_infos"]; videos=d["video_infos"]; prod=d["production"]
    settings_path=joinpath(dirname(dirname(path)),"settings.json")
    settings=isfile(settings_path) ? JSON.parsefile(settings_path) : Dict{String,Any}()
    anchors=[q for q in d["dense_anchors"] if get(q,"fit_inlier",false)]
    length(anchors)>=8 || error("requires at least eight baseline inlier anchors")
    ids=unique(round.(Int,range(1,length(anchors),length=8)))
    result=Any[]; a=prod["offset_s"]; b=prod["scale"]
    for id in ids
        base=anchors[id]; t=base["recording_time_s"]; expect=a+b*t
        vi=findlast(v->v["global_start_s"]<=expect,videos); isnothing(vi) && continue
        v=videos[vi]; start=expect-v["global_start_s"]-0.3
        for (duration,hi) in ((3.0,2000.0),(3.0,10000.0),(9.0,2000.0),(9.0,10000.0))
            row=Dict{String,Any}("t_rec_s"=>t,"video_file"=>v["path"],"window_s"=>duration,"band_high_hz"=>hi,"baseline_time_s"=>base["video_global_time_s"],"baseline_window_s"=>get(base,"window_s",6.0),"baseline_band_high_hz"=>get(settings,"dense_band_high_hz",10000.0))
            if start<0 || start+duration+0.6>v["decoded_audio_duration_s"]
                row["status"]="window_crosses_chapter_boundary";push!(result,row);continue
            end
            try
                filter=digitalfilter(Bandpass(200,hi;fs=48000),Butterworth(3))
                cam=C._prep_decode_audio(v["path"],48000;ffmpeg=C.pg_ffmpeg(),start=start,duration=duration+0.6)
                rec=C._prep_recorder_segment(infos,t,duration;target_fs=48000,channel=1)
                warped=C.prep_warp_template(rec,b)
                hit=C.prep_wave_match(filtfilt(filter,cam),filtfilt(filter,warped);fs=48000,min_separation_s=0.05)
                row["score"]=hit.score;row["ambiguity_ratio"]=hit.ambiguity_ratio
                row["status"]=hit.score>=0.08 && hit.ambiguity_ratio>=1.15 && isfinite(hit.time_s) ? "accepted" : "rejected"
                row["video_global_time_s"]=v["global_start_s"]+start+hit.time_s
                row["difference_from_baseline_us"]=(row["video_global_time_s"]-base["video_global_time_s"])*1e6
            catch e
                C.log_failure("sync_drift sensitivity $path t=$t duration=$duration band=$hi",e,catch_backtrace())
                row["status"]="error";row["error"]=sprint(showerror,e)
            end
            push!(result,row)
        end
    end
    Dict("source"=>path,"results"=>result)
end
function main()
    output=ARGS[1]; mkpath(output)
    for path in ARGS[2:end]
        target=joinpath(output,basename(path)); isfile(target) && continue
        result=try study(path) catch e
            C.log_failure("sync_drift sensitivity $path",e,catch_backtrace());Dict("source"=>path,"error"=>sprint(showerror,e))
        end
        open(target*".tmp","w") do io; JSON.print(io,result,2);end
        mv(target*".tmp",target);println("finished sensitivity ",basename(path));flush(stdout)
    end
end
main()
