# Synthetic tests for prepare v2 (T12). Run from the repo root:
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_prepare_v2.jl
# Fixtures and outputs go under calibration_runs/t12_scratch/ (git-ignored), never /tmp.
using Test, Random, Statistics, LinearAlgebra
include(joinpath(@__DIR__,"..","..","src","clicker_calibration","ClickerCalibration.jl"))
using .ClickerCalibration
const CC = ClickerCalibration
using CSV, DataFrames, JSON, DSP, WAV

const ROOT = joinpath(@__DIR__,"..","..","calibration_runs","t12_scratch","test_prepare_v2")
mkpath(ROOT)
const FS = 192000
const TRUE_SCALE = 1 + 50e-6
const TRUE_OFFSET = 0.5
const DELAYS = (5.4, -3.2, 0.0)          # selected channels 3,4,5 (physical), samples, ref = selected 3

click(t) = exp(-(t/4e-5)^2) * cos(2pi*20000*t)

"""Two-file split take (20 s + 16 s), 5 channels, 24-bit; ch1/ch2 carry band-limited sync noise."""
function make_recording(dir; seed=7)
    rng = MersenneTwister(seed); total = 36*FS
    noise = filtfilt(digitalfilter(Lowpass(8000;fs=FS),Butterworth(6)), randn(rng,total)) .* 0.2
    x = zeros(total,5); x[:,1] .= noise; x[:,2] .= 0.5 .* noise
    x[:,3:5] .= 2e-4 .* randn(rng,total,3)
    times = Float64[]; t = 0.6
    while t < 35.3
        push!(times, t); t += 0.85 + 0.3*rand(rng)
    end
    filter!(t->abs(t-20.0) > 0.2, times)
    push!(times, 20.0 - 100/FS)                 # window crosses the file boundary; peak 100 samples before it
    sort!(times)
    for tc in times, (j,d) in enumerate(DELAYS)
        c = round(Int, tc*FS)
        for k in -200:200
            i = c+k; 1 <= i <= total || continue
            x[i,2+j] += 0.5*click((k - d)/FS)
            x[i,1] += 0.1*click(k/FS)
        end
    end
    x .= clamp.(x, -0.99, 0.99)
    w1 = joinpath(dir,"261125_004_0001.WAV"); w2 = joinpath(dir,"261125_004_0002.WAV")
    wavwrite(x[1:20FS,:], w1; Fs=FS, nbits=24, compression=WAV.WAVE_FORMAT_PCM); wavwrite(x[20FS+1:end,:], w2; Fs=FS, nbits=24, compression=WAV.WAVE_FORMAT_PCM)
    (wavs=[w1,w2], times=times, noise=noise)
end

"""Two camera chapters (20 s + 17 s) whose 48 kHz audio is recorder ch1 under the true affine map."""
function make_videos(dir, noise)
    camfs = 48000; n = 37*camfs; cam = zeros(n)
    for i in 1:n
        tv = (i-1)/camfs; tr = (tv - TRUE_OFFSET)/TRUE_SCALE; s = tr*FS
        0 <= s < length(noise)-1 || continue
        k = floor(Int,s); a = s-k; cam[i] = (1-a)*noise[k+1] + a*noise[k+2]
    end
    paths = String[]
    for (c,(lo,hi)) in enumerate(((0,20),(20,37)))
        wav = joinpath(dir,"cam$c.wav"); wavwrite(cam[lo*camfs+1:hi*camfs], wav; Fs=camfs, nbits=16, compression=WAV.WAVE_FORMAT_PCM)
        mp4 = joinpath(dir,"GH0$(c)0099.MP4")
        run(pipeline(`ffmpeg -v error -y -f lavfi -i testsrc2=size=320x180:rate=60000/1001 -i $wav -t $(hi-lo) -c:v libx264 -preset ultrafast -pix_fmt yuv420p -g 30 -c:a aac -b:a 192k -metadata creation_time=2026-11-25T15:39:23Z $mp4`))
        push!(paths, mp4)
    end
    paths
end

const FIX = joinpath(ROOT,"fixtures")
if !isfile(joinpath(FIX,"done.json"))
    mkpath(FIX)
    rec = make_recording(FIX); vids = make_videos(FIX, rec.noise)
    CC.write_json(joinpath(FIX,"done.json"), Dict("wavs"=>rec.wavs,"videos"=>vids,"times"=>rec.times))
end
const FIXTURE = CC.read_json(joinpath(FIX,"done.json"))

@testset "prepare v2" begin
    wavs = String.(FIXTURE["wavs"]); vids = String.(FIXTURE["videos"]); truth = Float64.(FIXTURE["times"])
    infos = CC.prep_wav_info.(wavs); CC.prep_boundaries(infos)

    @testset "PCM decoder equals WAV.jl normalisation" begin
        a = CC.prep_read_selected(wavs[1], infos[1]; first_sample=12345, samples=40000)
        b = CC.p2_read_pcm(infos[1]; first_sample=12345, samples=40000) ./ CC.p2_pcm_scale(24)
        @test a == b
        p16 = joinpath(ROOT,"pcm16.wav"); wavwrite(0.3 .* sin.(collect(1:5000) ./ 7 .* (1:5)'), p16; Fs=FS, nbits=16, compression=WAV.WAVE_FORMAT_PCM)
        i16 = CC.prep_wav_info(p16)
        @test CC.prep_read_selected(p16, i16) == CC.p2_read_pcm(i16) ./ CC.p2_pcm_scale(16)
    end

    @testset "blockwise detector reproduces prep_detect" begin
        pcm = CC.p2_read_pcm(infos[1]); x = pcm ./ CC.p2_pcm_scale(24)
        old = CC.prep_detect(x)
        new = CC.p2_detect(pcm; scale=CC.p2_pcm_scale(24), block_s=3.0)
        @test new.peaks == old.peaks
        @test isapprox(new.threshold, old.threshold; rtol=1e-5)
        @test maximum(abs.(new.heights .- old.heights) ./ old.heights) < 1e-4
        # local snippet filtering equals whole-file filtering away from file edges
        p = old.peaks[3]; g = p-1
        snip, status, peak = CC.p2_snippet(pcm, g, infos, 1; scale=CC.p2_pcm_scale(24))
        @test status == "complete" && peak == 300
        @test maximum(abs.(snip .- old.filtered[p-300:p+700,:])) < 1e-9*maximum(abs, snip)
    end

    @testset "envelope matches DSP.hilbert on fast lengths" begin
        y = randn(MersenneTwister(3), 2016)
        @test maximum(abs.(CC.p2_envelope(y) .- abs.(hilbert(y)))) < 1e-10
        z = randn(MersenneTwister(4), 1999)         # odd length, padded internally
        @test length(CC.p2_envelope(z)) == 1999
    end

    out = joinpath(ROOT,"session_A"); rm(out; force=true, recursive=true)
    spec = Dict("device"=>"A","session"=>"Off","wavs"=>wavs,"videos"=>vids)
    m = prepare_session_v2(spec; output_dir=out, expect_size=(320,180), frame_tasks=3)

    @testset "session outputs" begin
        @test m["status"] == "complete"
        sync = CC.read_json(joinpath(out,"sync_affine.json"))
        @test sync["status"] == "valid"
        @test abs(sync["scale"] - TRUE_SCALE)*1e6 < 5
        @test abs(sync["offset_s"] - TRUE_OFFSET) < 1e-3
        @test all(c->c["coverage"]=="covered", sync["chapters"])
        ev = CSV.read(joinpath(out,"events.csv"), DataFrame; stringtype=String)
        @test nrow(ev) == length(truth)
        @test maximum(abs.(sort(ev.recording_time_s) .- truth)) < 3/FS
        @test count(==("cross_file_context"), ev.window_status) == 1
        good = ev.window_status .== "complete"
        @test median(abs.(ev.gcc_d1[good] .- DELAYS[1])) < 0.2 && maximum(abs.(ev.gcc_d1[good] .- DELAYS[1])) < 0.6
        @test median(abs.(ev.gcc_d2[good] .- DELAYS[2])) < 0.2 && maximum(abs.(ev.gcc_d2[good] .- DELAYS[2])) < 0.6
        @test all(ev.gcc_d3 .== 0)
        est = CSV.read(joinpath(out,"event_estimates_v2.csv"), DataFrame)
        @test all(est.srp_valid)
        @test maximum(abs.(est.srp_d1 .- DELAYS[1])) < 0.8
        fr = CSV.read(joinpath(out,"frames.csv"), DataFrame; stringtype=String)
        mapped = ev[ev.sync_status .== "mapped",:]
        @test nrow(mapped) >= length(truth)-2
        @test all(s->s in ("mapped","ambiguous"), ev.sync_status)
        for r in eachrow(mapped)
            tv = TRUE_SCALE*r.recording_time_s + TRUE_OFFSET
            local_t = tv - (r.video_file == abspath(vids[1]) ? 0.0 : CC.read_json(joinpath(out,"videos.json"))[1]["audio_duration_s"])
            @test abs(r.frame_index - round(local_t*60000/1001)) <= 1
        end
        @test all(isfile, fr.image_path)
        @test all(p->CC.prep_png_dimensions(p)==(320,180), fr.image_path)
        # snippets authenticate through the existing reader
        for r in eachrow(ev)[1:5]
            s = CC.read_event_snippet(out, r; verify=true)
            @test size(s,2) == 3
        end
        split = CC.read_json(joinpath(out,"split.json"))
        @test split["annotations_sealed_at_creation"] == false
        @test length(split["train_event_ids"]) + length(split["heldout_event_ids"]) + length(split["purged_event_ids"]) == nrow(ev)
        @test split["rule_sha256"] == CC._p2_digest(CC.P2_SPLIT_RULE)
        session = CC.read_json(joinpath(out,"session.json"))
        @test session["sync_model"]["status"] == "valid" && isfile(session["iori"]["path"])
        iori = CSV.read(joinpath(out,"event_iori.csv"), DataFrame; stringtype=String)
        @test nrow(iori) == nrow(ev)            # synthetic clips carry no GPMF: status records it
        @test all(s->s in ("no_orientation_csv","no_frame"), iori.status)
    end

    @testset "resume reuses receipts; tampering reruns" begin
        before = Dict(n=>CC.read_json(joinpath(out,"stages",n*".json"))["completed_utc"] for n in ("audio","sync","map","frames"))
        t = @elapsed prepare_session_v2(spec; output_dir=out, expect_size=(320,180))
        after = Dict(n=>CC.read_json(joinpath(out,"stages",n*".json"))["completed_utc"] for n in keys(before))
        @test after == before
        @test t < 30
        open(joinpath(out,"frames.csv"),"a") do io; write(io,""); end   # touch: fingerprint changes
        touch(joinpath(out,"frames.csv"))
        prepare_session_v2(spec; output_dir=out, expect_size=(320,180))
        @test CC.read_json(joinpath(out,"stages","map.json"))["completed_utc"] != before["map"]
        @test CC.read_json(joinpath(out,"stages","audio.json"))["completed_utc"] == before["audio"]
    end

    @testset "annotation seal, estimator_review and _pf_load" begin
        fr = CSV.read(joinpath(out,"frames.csv"), DataFrame; stringtype=String)
        ann = DataFrame(frame_id=fr.frame_id, x=fill(160.0,nrow(fr)), y=fill(90.0,nrow(fr)), visibility=fill("visible",nrow(fr)),
            medium=fill("underwater",nrow(fr)), uncertainty_px=fill(5.0,nrow(fr)), note=fill("synthetic",nrow(fr)), annotator=fill("human:test",nrow(fr)))
        CSV.write(joinpath(out,"annotations.csv"), ann)
        py = joinpath(@__DIR__,"..","..",".venv","bin","python")
        run(pipeline(`$py -I $(joinpath(@__DIR__,"..","..","src","clicker_calibration","annotation_tools.py")) seal $out`; stdout=devnull))
        @test_throws ErrorException CC.p2_write_split(out, CSV.read(joinpath(out,"events.csv"), DataFrame)[1:3,:])
        r = p2_write_estimator_review(out)
        rev = CSV.read(joinpath(out,"estimator_review.csv"), DataFrame; stringtype=String)
        @test Set(rev.method) == Set(["minmax2","gcc","srp"])
        @test all(in(names(rev)), ["event_id","frame_id","method","fs","split","d1","d2","d3","estimator_valid","snippet_sha256"])
        @test Set(rev.split) <= Set(["train","heldout"])
        input = CC._pf_load(out, "gcc")
        @test length(input.data.x) > 10
        @test Set(input.split[input.data.event_row]) <= Set(["train","heldout"])
    end

    @testset "A/B cross-device matching" begin
        s = p2_cross_device_match(out, out; out_dir=joinpath(ROOT,"cross_self"))
        @test s["status"] == "matched"
        @test abs(s["offset_s"]) < 1e-3
        @test s["fraction_a_matched"] > 0.95
    end

    @testset "frame group retry after a transient ffmpeg crash" begin
        fr = CSV.read(joinpath(out,"frames.csv"), DataFrame; stringtype=String)[1:3,:]
        work = joinpath(ROOT,"retry"); mkpath(work)
        fr.image_path .= [joinpath(work, basename(p)) for p in fr.image_path]
        foreach(p->isfile(p) && rm(p), fr.image_path)
        flag = joinpath(work,"crashed_once"); isfile(flag) && rm(flag)
        fake = joinpath(work,"ffmpeg_crash_once.sh")
        write(fake, "#!/bin/sh\nif [ ! -f '$flag' ]; then touch '$flag'; kill -SEGV \$\$; fi\nexec /usr/bin/ffmpeg \"\$@\"\n"); chmod(fake, 0o755)
        withenv("CLICKER_ERROR_LOG"=>joinpath(work,"error.log")) do
            CC.CALIBRATION_ERROR_LOG[] = joinpath(work,"error.log")
            r = CC.p2_extract_frames(fr; ffmpeg=fake, ntasks=1)
            @test r.extracted == 3 && r.retried_groups == 1 && r.max_attempts == 2
        end
        @test all(isfile, fr.image_path)
        @test !any(n->startswith(n,".batch-"), readdir(work))
        @test isfile(joinpath(work,"error.log"))           # the crashed attempt is still logged
    end

    @testset "uncovered chapter does not invalidate a session" begin
        sync = CC.read_json(joinpath(out,"synchronization_approx.json"))
        videos = [Dict{String,Any}(v) for v in CC.read_json(joinpath(out,"videos.json"))]
        for (v,b) in zip(videos, CC.read_json(joinpath(out,"sync_affine.json"))["chapter_bases"]); v["global_start_s"] = b["stored_start_s"]; end
        extra = Dict{String,Any}(deepcopy(videos[end])); extra["path"] = "/nonexistent/GH030099.MP4"
        extra["global_start_s"] = videos[end]["global_start_s"] + videos[end]["audio_duration_s"]
        ex = CC.p2_exact_sync(sync, infos, vcat(videos, [extra]))
        @test ex["status"] == "valid"
        @test ex["chapters"][end]["coverage"] == "no_recorder_overlap"
        # a short chapter with exactly one inlier anchor counts as covered; a long one does not
        one = deepcopy(sync); keepk = findfirst(a->a["video_file"]==videos[2]["path"], one["anchors"])
        filter!(a->a["video_file"]!=videos[2]["path"] || a===one["anchors"][keepk], one["anchors"])
        short = [Dict{String,Any}(v) for v in videos]
        ex1 = CC.p2_exact_sync(one, infos, short)
        @test ex1["chapters"][2]["inlier_anchors"] == 1
        @test ex1["chapters"][2]["coverage"] == "uncovered" && ex1["status"] != "valid"   # 17 s chapter
        short[2]["audio_duration_s"] = 12.0
        ex2 = CC.p2_exact_sync(one, infos, short)
        @test ex2["chapters"][2]["coverage"] == "covered_short_single_anchor"
    end
end
