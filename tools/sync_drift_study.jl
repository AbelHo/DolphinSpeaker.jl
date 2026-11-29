# Read-only per-take waveform study; output only inside the study directory.
include(joinpath(@__DIR__, "../src/clicker_calibration/ClickerCalibration.jl"))
using .ClickerCalibration, JSON, DSP, Statistics, Dates
const C = ClickerCalibration
const CFG = length(ARGS)>=3 ? JSON.parsefile(ARGS[3]) : Dict{String,Any}()
const WINDOW = Float64(get(CFG,"window_s",6.0))
const SPACING = Float64(get(CFG,"spacing_s",25.0))
const HIGH = Float64(get(CFG,"dense_band_high_hz",10000.0))
const MIN_SCORE = Float64(get(CFG,"min_score",0.08))
const MIN_AMBIGUITY = Float64(get(CFG,"min_ambiguity",1.15))
const RESIDUAL_LIMIT = Float64(get(CFG,"residual_limit_s",0.015))
const CHANNEL = Int(get(CFG,"recorder_channel",1))
function do_study(job)
    videos = job["videos"]
    infos = C.prep_wav_info.(job["recorders"])
    length(unique(q["fs"] for q in infos)) == 1 || error("WAV sample rates differ")
    boundaries = C.prep_boundaries(infos)
    vinfo = Dict{String,Any}[]
    for path in videos
        p=C._prep_probe(path;ffprobe=C.pg_ffprobe())
        v=first(filter(s->s["codec_type"]=="video",p["streams"]))
        a=first(filter(s->s["codec_type"]=="audio",p["streams"]))
        push!(vinfo,Dict("path"=>path,"duration_s"=>parse(Float64,v["duration"]),
             "audio_duration_s"=>parse(Float64,a["duration"]), "audio_start_s"=>parse(Float64,get(a,"start_time","0")),
             "video_start_s"=>parse(Float64,get(v,"start_time","0"))))
    end
    segment(t,dur,fs)=C._prep_recorder_segment(infos,t,dur;target_fs=fs,channel=CHANNEL)
    prod = C.pg_synchronize(infos,vinfo,segment;ffmpeg=C.pg_ffmpeg(), anchor_window_s=WINDOW, sync_min_score=MIN_SCORE, sync_min_ambiguity=MIN_AMBIGUITY, sync_residual_limit_s=RESIDUAL_LIMIT, recorder_channel=CHANNEL)
    out=Dict{String,Any}("job"=>job,"recorder_infos"=>infos,"video_infos"=>vinfo,"boundaries"=>boundaries,"production"=>prod,"dense_anchors"=>Any[])
    haskey(prod,"scale") || return out
    a=prod["offset_s"]; b=prod["scale"]; total=sum(q["duration_s"] for q in infos)
    bp=digitalfilter(Bandpass(200,HIGH;fs=48000),Butterworth(3))
    for t in 3.0:SPACING:(total-WINDOW)
        expected=a+b*t
        idx=findlast(v->v["global_start_s"]<=expected,vinfo)
        isnothing(idx) && continue
        v=vinfo[idx]; localtime=expected-v["global_start_s"]; margin=0.3; begin_s=localtime-margin
        begin_s>=0 && begin_s+WINDOW+2margin<=v["decoded_audio_duration_s"] || continue
        try
            cam=C._prep_decode_audio(v["path"],48000;ffmpeg=C.pg_ffmpeg(),start=begin_s,duration=WINDOW+2margin)
            rec=segment(t,WINDOW,48000)
            warped=C.prep_warp_template(rec,b)
            length(cam)>=length(warped) || error("short camera window")
            hit=C.prep_wave_match(filtfilt(bp,cam),filtfilt(bp,warped);fs=48000,min_separation_s=0.05)
            qi=findlast(q->q["start_sample"]/q["fs"]<=t,infos)
            push!(out["dense_anchors"],Dict("recording_time_s"=>t,"video_global_time_s"=>v["global_start_s"]+begin_s+hit.time_s,
                 "audio_file"=>infos[qi]["path"],"video_file"=>v["path"],"window_s"=>WINDOW,"score"=>hit.score,
                 "ambiguity_ratio"=>hit.ambiguity_ratio,"alternate_time_s"=>hit.alternate_time_s,"alternate_score"=>hit.alternate_score,
                 "polarity"=>hit.polarity,"accepted"=>hit.score>=MIN_SCORE && hit.ambiguity_ratio>=MIN_AMBIGUITY && isfinite(hit.time_s),
                 "expected_video_s"=>expected,"template_clock_scale"=>b,"sample_precision_s"=>1/48000))
        catch e
            C.log_failure("sync_drift dense anchor $(job["id"]) t=$t",e,catch_backtrace())
            push!(out["dense_anchors"],Dict("recording_time_s"=>t,"accepted"=>false,"error"=>sprint(showerror,e)))
        end
    end
    out["dense_fit"]=C.prep_fit_sync(out["dense_anchors"];residual_limit_s=RESIDUAL_LIMIT)
    out["dense_diagnostics"]=C.prep_sync_diagnostics(out["dense_anchors"])
    out
end
function main()
    jobs=JSON.parsefile(ARGS[1]); outdir=ARGS[2]; mkpath(outdir)
    for job in jobs
        target=joinpath(outdir,job["id"]*".json")
        isfile(target) && continue
        start=time()
        result=try do_study(job) catch e
            C.log_failure("sync_drift recording $(job["id"])",e,catch_backtrace())
            Dict("job"=>job,"error"=>sprint(showerror,e))
        end
        result["wall_s"]=time()-start
        tmp=target*".tmp"; open(tmp,"w") do io; JSON.print(io,result,2); end; mv(tmp,target)
        println(job["id"]," wall_s=",round(result["wall_s"],digits=1)," status=",get(get(result,"production",Dict()),"status",get(result,"error","unknown"))," anchors=",length(get(result,"dense_anchors",[]))); flush(stdout)
    end
end
main()
