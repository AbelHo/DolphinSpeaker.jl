# Synthetic tests for the generic preparation (T21). Fixtures are generated at test time with
# ffmpeg (no committed media): a 4-channel FLAC from a NON-PLANAR array with clicks at exactly
# known fractional delays, and a non-GoPro test video whose audio is the recorder's channel 1
# delayed by a known offset (plus a silent copy for the marked-event / offset / refusal paths).
#   julia --project=. --startup-file=no --threads=auto test/calibrate_rig/prepare/test_prepare_generic.jl
# Scratch: $PG_TEST_SCRATCH or calibration_runs/test_prepare_generic (never /tmp).
using Test, LinearAlgebra, Random, Statistics
include(joinpath(@__DIR__,"..","..","..","src","clicker_calibration","ClickerCalibration.jl"))
using .ClickerCalibration
const CC = ClickerCalibration
using .CC: CSV, DataFrames, DataFrame, read_json, write_json
using .CC.DataFrames: nrow

const REPO = abspath(joinpath(@__DIR__,"..","..",".."))
const SCRATCH = get(ENV,"PG_TEST_SCRATCH", joinpath(REPO,"calibration_runs","test_prepare_generic"))
const FS = 48000; const C = 1500.0; const DUR = 50.0; const OFFSET = -3.0   # t_video = t_rec + OFFSET
const FPS = 10; const VSTART = 3.0; const VDUR = 44.0
const P4 = [0.0 0.0 0.0; 0.5 0.0 0.0; 0.0 0.5 0.0; 0.05 0.1 0.45]          # non-planar, metres

ffmpeg(args...) = run(pipeline(Cmd(["ffmpeg","-v","error","-nostdin","-y",args...]); stdout=devnull))

rig4(; sync=Dict("method"=>"camera_audio")) = Dict{String,Any}(
    "schema_version"=>"calibrate_rig/rig/1","rig_id"=>"synthetic_tetra","label"=>"synthetic 4-sensor test rig",
    "camera"=>Dict("name"=>"TestCam","match"=>Dict("make"=>"TestMaker"),
        "settings"=>[Dict("id"=>"default","label"=>"default","match"=>Dict("width"=>320,"height"=>240))]),
    "array"=>Dict("array_id"=>"tetra_0p5","sensors"=>[Dict("id"=>"s$i","position_m"=>P4[i,:],"recorder_channel"=>i) for i in 1:4],
        "reference"=>"s1","recorder"=>Dict("name"=>"synthetic","n_channels"=>4,"sample_rate_hz"=>nothing)),
    "source"=>Dict("kind"=>"clicker","band_hz"=>nothing,"threshold"=>nothing,"min_spacing_s"=>nothing),
    "sync"=>sync,"sound_speed_m_s"=>C,
    "frames"=>Dict("array"=>"x_right_y_up_z_forward","camera"=>"x_right_y_up_z_forward"))

"""Unit directions (array frame, front-ish) and click times; delays dt_i = -(p_i - p_ref)·u / c."""
function truth()
    rng = MersenneTwister(7); clicks = NamedTuple[]
    for (k,t) in enumerate(1.0:0.9:DUR-1.0)
        az = deg2rad(-50 + 100rand(rng)); el = deg2rad(-30 + 60rand(rng))
        u = [cos(el)*sin(az), sin(el), cos(el)*cos(az)]
        dt = [-(dot(P4[i,:] - P4[1,:], u))/C for i in 1:4]
        push!(clicks, (t=t, u=u, dt=dt))
    end
    clicks
end

function make_fixtures(dir)
    mkpath(dir)
    flac = joinpath(dir,"rec4.flac"); vid = joinpath(dir,"cam.mp4"); silent = joinpath(dir,"cam_silent.mp4")
    clicks = truth()
    # always rebuilt (seconds): a cached file can be truncated by a crash
    rng = MersenneTwister(11); n = round(Int, DUR*FS)
    amb = randn(rng, n); a = 0.0
    for i in eachindex(amb); a = 0.97a + 0.03amb[i]; amb[i] = a; end           # low-frequency ambience (sync content)
    amb .*= 0.02/std(amb)
    X = zeros(n, 4)
    for j in 1:4; X[:,j] .= (j == 1 ? amb : 0.0) .+ 0.002 .* randn(rng, n); end   # ambience (sync content) on the sync channel only
    σ = 0.15e-3; f0 = 9000.0
    for c in clicks, j in 1:4
        t0 = c.t + c.dt[j]; lo = max(1, floor(Int,(t0-0.002)*FS)); hi = min(n, ceil(Int,(t0+0.002)*FS))
        for s in lo:hi
            τ = (s-1)/FS - t0; X[s,j] += 0.6*exp(-(τ/σ)^2)*sin(2π*f0*τ)
        end
    end
    raw = joinpath(dir,"rec4.f32"); write(raw, Float32.(permutedims(X)))
    ffmpeg("-f","f32le","-ar",string(FS),"-ac","4","-i",raw,"-c:a","flac","-sample_fmt","s32",flac)
    sync = joinpath(dir,"cam_audio.f32"); a0 = round(Int, VSTART*FS); write(sync, Float32.(X[a0+1:a0+round(Int,VDUR*FS),1]))
    ffmpeg("-f","lavfi","-i","testsrc=size=320x240:rate=$FPS:duration=$VDUR","-f","f32le","-ar",string(FS),"-ac","1","-i",sync,
        "-c:v","libx264","-pix_fmt","yuv420p","-c:a","aac","-b:a","192k","-shortest","-movflags","use_metadata_tags",
        "-metadata","make=TestMaker","-metadata","model=X1","-metadata","creation_time=2026-11-29T10:00:00Z",vid)
    ffmpeg("-i",vid,"-an","-c:v","copy","-movflags","use_metadata_tags","-metadata","make=TestMaker","-metadata","model=X1",silent)
    rm(raw); rm(sync)
    (; flac, vid, silent, clicks)
end

angle_deg(a,b) = rad2deg(acos(clamp(dot(a,b)/(norm(a)*norm(b)), -1, 1)))

@testset "prepare_generic synthetic" begin
    fx = make_fixtures(joinpath(SCRATCH,"fixtures"))
    rig = rig4()

    @testset "rig, source defaults, audio reader" begin
        am = CC.pg_array(CC.pg_load_rig(rig))
        @test am.N == 4 && !am.planar && am.ref == 1 && !CC.pg_is_d3(am)
        @test CC.pg_source_config(rig, 192000).distance == 15000
        @test CC.pg_source_config(rig, 192000).window == -300:700
        info = CC.pg_audio_info(fx.flac)
        @test info["reader"] == "ffmpeg" && info["channels"] == 4 && info["fs"] == FS
        x = CC.pg_decode_audio(info, [2,4])
        @test size(x) == (round(Int,DUR*FS), 2)
        bad = deepcopy(rig); bad["array"]["sensors"] = bad["array"]["sensors"][1:2]
        @test_throws CC.PGRefusal CC.pg_load_rig(bad)
        @test occursin("At least 3", try CC.pg_load_rig(bad); "" catch e; e.message end)
        col = deepcopy(rig); for (i,s) in enumerate(col["array"]["sensors"]); s["position_m"] = [0.1i,0,0]; end
        @test CC.pg_array(col).collinear
    end

    @testset "full mode, camera-audio sync, known delays" begin
        out = joinpath(SCRATCH,"full_camera_audio")
        m = prepare_session_generic(Dict("rig"=>rig,"session"=>"syn","audio"=>[fx.flac],"videos"=>[fx.vid]); output_dir=out, mode="full", resume=false)
        @test m["status"] == "complete"
        @test m["sync_method"] == "camera_audio"
        s = read_json(joinpath(out,"sync_affine.json"))
        @test abs(s["offset_s"] - OFFSET) < 2e-3
        @test abs(s["scale"] - 1) < 1e-5
        ev = CSV.read(joinpath(out,"events.csv"), DataFrame)
        @test nrow(ev) == length(fx.clicks)
        errs = Float64[]
        for c in fx.clicks
            k = argmin(abs.(ev.recording_time_s .- c.t)); @test abs(ev.recording_time_s[k] - c.t) < 1e-3
            for j in 2:4; push!(errs, ev[k, Symbol("gcc_d$j")] - c.dt[j]*FS); end
            @test ev.gcc_d1[k] == 0
        end
        # samples, against exact fractional truth: unbiased; GCC-PHAT scatter ~0.3 samples at this SNR/band
        @test abs(median(errs)) < 0.1
        @test maximum(abs, errs) < 0.75
        inside = count(c->VSTART + 0.05 < c.t < VSTART + VDUR - 0.05, fx.clicks)
        @test count(==("mapped"), ev.sync_status) == inside
        mapped = ev[ev.sync_status .== "mapped", :]
        for r in eachrow(mapped)
            @test abs(r.frame_index - (r.recording_time_s + OFFSET)*FPS) <= 1
        end
        @test isfile(joinpath(out,"event_snippets.f64")) && isfile(joinpath(out,"split.json"))
        @test isfile(joinpath(out,"review_work","screening.csv"))
        @test !isfile(joinpath(out,"lens_chapters.json"))       # no GPMF → no lens stage
        ses = read_json(joinpath(out,"session.json"))
        @test ses["setting_id"] == "default" && ses["eis_mode"] == "Off"
        @test ses["camera_identity"][1]["source"] == "container"
        pre = CSV.read(joinpath(out,"precheck_events.csv"), DataFrame)
        for c in ("event_id","video","frame","t_s","rough_x","rough_y","rough_status","gate_pass","screening","image","level_db","width","height")
            @test c in names(pre)
        end
        ok = pre[pre.rough_status .== "ok", :]
        @test nrow(ok) > 0
        # rough direction = the truth direction (identity rotation, non-planar least squares)
        ang = [angle_deg([r.direction_x, r.direction_y, r.direction_z],
                fx.clicks[argmin(abs.([q.t for q in fx.clicks] .- r.recording_time_s))].u) for r in eachrow(ok)]
        @test median(ang) < 1.0
        @test maximum(ang) < 3.0
        # resume: a second call reuses every stage
        m2 = prepare_session_generic(Dict("rig"=>rig,"session"=>"syn","audio"=>[fx.flac],"videos"=>[fx.vid]); output_dir=out, mode="full")
        @test m2["status"] == "complete" && m2["timings_s"]["audio_s"] == m["timings_s"]["audio_s"]
    end

    @testset "light mode writes the pre-check table only" begin
        out = joinpath(SCRATCH,"light")
        m = prepare_session_generic(Dict("rig"=>rig,"session"=>"syn","audio"=>[fx.flac],"videos"=>[fx.vid]); output_dir=out, mode="light", resume=false)
        @test m["status"] == "light_complete"
        @test isfile(joinpath(out,"precheck_events.csv")) && isfile(joinpath(out,"precheck_session.json"))
        @test !isfile(joinpath(out,"event_snippets.f64")) && !isfile(joinpath(out,"split.json"))
        ps = read_json(joinpath(out,"precheck_session.json"))
        @test ps["rig_id"] == "synthetic_tetra" && ps["setting_id"] == "default" && occursin("pinhole", ps["rough_source"])
    end

    @testset "no camera audio: refusal, marked event, offset" begin
        r = prepare_session_generic(Dict("rig"=>rig,"session"=>"syn","audio"=>[fx.flac],"videos"=>[fx.silent]);
            output_dir=joinpath(SCRATCH,"refused"), mode="light", resume=false)
        @test r["status"] == "needs_sync"
        @test occursin("clap", r["message"]) && occursin("Next time", r["message"])
        # one marked clap: video time 10.0 s ↔ recorder time 13.0 s
        mk = prepare_session_generic(Dict("rig"=>rig,"session"=>"syn","audio"=>[fx.flac],"videos"=>[fx.silent],
                "sync"=>Dict("events"=>[Dict("t_video_s"=>10.0,"t_rec_s"=>10.0-OFFSET,"video_file"=>fx.silent)]));
            output_dir=joinpath(SCRATCH,"marked"), mode="light", resume=false)
        @test mk["status"] == "light_complete" && mk["sync_method"] == "marked_event"
        s = read_json(joinpath(SCRATCH,"marked","sync_affine.json"))
        @test s["offset_s"] ≈ OFFSET atol=1e-9
        ev = CSV.read(joinpath(SCRATCH,"marked","events.csv"), DataFrame)
        @test count(in(("mapped","ambiguous")), ev.sync_status) >= count(c->VSTART + 0.2 < c.t < VSTART + VDUR - 0.2, fx.clicks) - 2
        of = prepare_session_generic(Dict("rig"=>rig,"session"=>"syn","audio"=>[fx.flac],"videos"=>[fx.silent],
                "sync"=>Dict("offset_s"=>OFFSET)); output_dir=joinpath(SCRATCH,"offset"), mode="light", resume=false)
        @test of["status"] == "light_complete" && of["sync_method"] == "offset"
        bad = prepare_session_generic(Dict("rig"=>rig,"session"=>"syn","audio"=>[fx.flac],"videos"=>[fx.silent],
                "sync"=>Dict("offset_s"=>500.0)); output_dir=joinpath(SCRATCH,"offset_bad"), mode="light", resume=false)
        @test bad["status"] == "needs_sync" && occursin("Check the marked times", bad["message"]) && occursin("clap twice", bad["message"])
    end

    @testset "marks: drift fit and uncertainty" begin
        infos = [Dict{String,Any}("path"=>"r","duration_s"=>100.0,"fs"=>FS,"start_sample"=>0)]
        vids = [Dict{String,Any}("path"=>"v","audio_duration_s"=>100.0,"fps"=>25.0)]
        s = CC.pg_sync_from_marks([Dict("t_video_s"=>1.0+5.0*(1+50e-6),"t_rec_s"=>5.0), Dict("t_video_s"=>1.0+95.0*(1+50e-6),"t_rec_s"=>95.0)], infos, vids)
        @test s["status"] == "valid" && abs(s["drift_ppm"] - 50) < 1e-6
        @test CC.pg_sync_uncertainty(s, 50.0) ≈ 1/25
        one = CC.pg_sync_from_marks([Dict("t_video_s"=>1.0,"t_rec_s"=>0.0)], infos, vids)
        @test CC.pg_sync_uncertainty(one, 50.0) ≈ 1/25 + 50*100e-6
    end

    @testset "refusals are plain and actionable" begin
        wrong = deepcopy(rig); wrong["array"]["recorder"]["n_channels"] = 5
        r = prepare_session_generic(Dict("rig"=>wrong,"session"=>"syn","audio"=>[fx.flac],"videos"=>[fx.vid]); output_dir=joinpath(SCRATCH,"wrong_nch"), mode="light")
        @test r["status"] == "refused" && occursin("5 channels", r["message"])
        r = prepare_session_generic(Dict("rig"=>rig,"session"=>"syn","audio"=>String[],"videos"=>[fx.vid]); output_dir=joinpath(SCRATCH,"no_audio"), mode="light")
        @test r["status"] == "refused" && occursin("recorder", r["message"])
    end

    @testset "two rigs in one session: cross-check gates the pre-check" begin
        root = joinpath(SCRATCH,"two_rigs")
        specs = [Dict("rig"=>rig,"device"=>d,"session"=>"syn","mode"=>"light","audio"=>[fx.flac],"videos"=>[fx.vid],
                      "session_dir"=>joinpath(root,"syn",d)) for d in ("R1","R2")]
        res = prepare_sessions_generic(specs; resume=false)
        @test res["syn/R1"]["status"] == "light_complete" && res["syn/R2"]["status"] == "light_complete"
        @test res["syn/cross"]["status"] == "matched" && res["syn/cross"]["fraction_a_matched"] > 0.9
        pre = CSV.read(joinpath(root,"syn","R1","precheck_events.csv"), DataFrame)
        @test "heard_by_other_rig" in names(pre)
        @test all(pre.gate_pass .<= coalesce.(pre.heard_by_other_rig, false))
        @test read_json(joinpath(root,"syn","R1","precheck_session.json"))["cross_device"]["n_matched"] > 0
        @test_throws ErrorException pg_write_estimator_review(joinpath(SCRATCH,"full_camera_audio"))   # not sealed yet
    end

    @testset "cross-check side a is the first rig folder, whatever the spec order (T30c)" begin
        root = joinpath(SCRATCH,"two_rigs_reversed")
        specs = [Dict("rig"=>rig,"device"=>d,"session"=>"syn","mode"=>"light","audio"=>[fx.flac],"videos"=>[fx.vid],
                      "session_dir"=>joinpath(root,"syn",d)) for d in ("R2","R1")]
        res = prepare_sessions_generic(specs; resume=false)
        @test res["syn/cross"]["status"] == "matched"
        s = read_json(joinpath(root,"syn","cross_device_summary.json"))
        @test basename(s["dir_a"]) == "R1" && basename(s["dir_b"]) == "R2"
    end

    @testset "two rigs prepared at the same time == one after the other (T25)" begin
        root = joinpath(SCRATCH,"two_rigs_parallel")
        specs = [Dict("rig"=>rig,"device"=>d,"session"=>"syn","mode"=>"light","audio"=>[fx.flac],"videos"=>[fx.vid],
                      "session_dir"=>joinpath(root,"syn",d)) for d in ("R1","R2")]
        res = CC.prepare_sessions_generic_2(specs; session_tasks=2, resume=false)
        @test res["syn/R1"]["status"] == "light_complete" && res["syn/R2"]["status"] == "light_complete"
        @test res["syn/cross"]["status"] == "matched"
        for d in ("R1","R2"), f in ("events.csv","precheck_events.csv")
            a = CSV.read(joinpath(SCRATCH,"two_rigs","syn",d,f), DataFrame); b = CSV.read(joinpath(root,"syn",d,f), DataFrame)
            @test names(a) == names(b) && nrow(a) == nrow(b)
            @test all(isequal(a[!,c], b[!,c]) for c in names(a) if !occursin("path", c) && !occursin("image", c))
        end
    end

    @testset "lens prior: checkerboard intrinsics.json, bad prior falls back" begin
        intr = Dict{String,Any}("schema"=>"x","resolution"=>[640, 480],"pinhole"=>Dict("note"=>"no fx here"),
            "selection"=>Dict("selected_variant"=>"superview2d_pinhole",
                "variants_central_focal_px"=>Dict("superview2d_pinhole"=>Dict("horizontal"=>400.0,"vertical"=>390.0))))
        p = joinpath(SCRATCH,"intrinsics_test.json"); write_json(p, intr)
        cam = CC.pg_nominal_camera_2(320, 240; lens_prior=p)
        @test cam.model == "pinhole" && cam.fx ≈ 200.0 && cam.fy ≈ 195.0 && cam.cx ≈ 159.5 && occursin("superview2d_pinhole", cam.source)
        bad = joinpath(SCRATCH,"bad_prior.json"); write_json(bad, Dict("pinhole"=>Dict()))
        cb = CC.pg_nominal_camera_2(320, 240; lens_prior=bad, zfov_deg=120.0)
        @test cb.model == "equidistant" && occursin("not usable", cb.source)
        @test CC.pg_nominal_camera_2(320, 240).source == CC.pg_nominal_camera(320, 240).source
    end

    @testset "single / double clap and typed offset with a drift prior" begin
        infos = [Dict{String,Any}("path"=>"r","duration_s"=>1200.0,"fs"=>FS,"start_sample"=>0)]
        vids = [Dict{String,Any}("path"=>"v","audio_duration_s"=>1200.0,"fps"=>30.0)]
        drift = 61.7e-6; a0 = 1.0; tv(t) = a0 + (1 + drift)*t        # truth: t_video = a0 + (1+drift) t_rec
        rigA = Dict{String,Any}("rig_id"=>"gopro_d3_A"); rigU = Dict{String,Any}("rig_id"=>"someone_else")
        @test CC.pg_drift_prior_2(rigA, Dict())[1:2] == (61.7, 3.0)
        @test CC.pg_drift_prior_2(rigU, Dict())[1:2] == (0.0, 100.0)
        @test CC.pg_drift_prior_2(rigA, Dict("drift_ppm"=>50.0,"drift_ppm_bound"=>2.0))[1:2] == (50.0, 2.0)
        @test CC.pg_drift_prior_2(Dict{String,Any}("rig_id"=>"x","sync"=>Dict("drift_ppm"=>40.0)), Dict())[1] == 40.0
        err(s, t) = abs(s["offset_s"] + s["scale"]*t - tv(t))
        # single clap at 5 s: the device prior removes the drift error (61.7 ppm × 600 s = 37 ms without it)
        one = [Dict("t_video_s"=>tv(5.0),"t_rec_s"=>5.0)]
        sA = CC.pg_sync_from_marks_2(one, infos, vids; prior=CC.pg_drift_prior_2(rigA, Dict()))
        sU = CC.pg_sync_from_marks_2(one, infos, vids; prior=CC.pg_drift_prior_2(rigU, Dict()))
        @test sA["status"] == "valid" && sA["mark_kind"] == "single clap"
        @test err(sA, 605.0) < 1e-6 && err(sU, 605.0) > 0.03
        @test CC.pg_sync_uncertainty(sA, 605.0) < CC.pg_sync_uncertainty(sU, 605.0)          # tighter with the prior
        @test CC.pg_sync_uncertainty(sU, 605.0) >= err(sU, 605.0)
        # double clap 10 min apart on an unknown device measures the drift from the marks
        two = [Dict("t_video_s"=>tv(5.0),"t_rec_s"=>5.0), Dict("t_video_s"=>tv(605.0),"t_rec_s"=>605.0)]
        # (precise marks: the marks dominate the 0 ± 100 ppm prior)
        d2 = CC.pg_sync_from_marks_2(two, infos, vids; prior=CC.pg_drift_prior_2(rigU, Dict()), mark_uncertainty_s=1e-4)
        @test d2["status"] == "valid" && d2["mark_kind"] == "double clap" && abs(d2["drift_ppm"] - 61.7) < 0.1
        @test err(d2, 1100.0) < 1e-4
        # (frame-quantised marks, sd half a frame: drift known to ~39 ppm from the marks, so it is shrunk towards the
        #  0 ± 100 ppm prior by their precisions; the uncertainty still covers the error)
        d2q = CC.pg_sync_from_marks_2(two, infos, vids; prior=CC.pg_drift_prior_2(rigU, Dict()))
        @test 0 < d2q["drift_ppm"] < 61.7 && CC.pg_sync_uncertainty(d2q, 1100.0) >= err(d2q, 1100.0)
        # ... and with the device prior it stays at least as good
        d2A = CC.pg_sync_from_marks_2(two, infos, vids; prior=CC.pg_drift_prior_2(rigA, Dict()))
        @test err(d2A, 1100.0) < 1e-4
        # mis-marked second clap (1 s off): flagged in plain language, not silently fitted
        bad2 = [two[1], Dict("t_video_s"=>tv(605.0)+1.0,"t_rec_s"=>605.0)]
        b2 = CC.pg_sync_from_marks_2(bad2, infos, vids; prior=CC.pg_drift_prior_2(rigA, Dict()))
        @test b2["status"] == "marks_inconsistent" && occursin("two marked claps", b2["message"])
        three = [two..., Dict("t_video_s"=>tv(300.0)+0.5,"t_rec_s"=>300.0)]
        @test CC.pg_sync_from_marks_2(three, infos, vids; prior=CC.pg_drift_prior_2(rigU, Dict()))["status"] == "marks_inconsistent"
        # typed offset valid at a given recorder time, clock running at the prior from there
        o = CC.pg_sync_from_offset_2(tv(100.0)-100.0, infos, vids; prior=CC.pg_drift_prior_2(rigA, Dict()), at_recorder_s=100.0)
        @test o["status"] == "valid" && err(o, 700.0) < 1e-6
        # the session chooser uses the prior and accepts `claps`
        s2, _ = CC.pg_sync_session_2(infos, [Dict{String,Any}(vids[1]..., "has_audio"=>false)], Dict("claps"=>two); rig=rigA)
        @test s2["method_id"] == "marked_event" && s2["mark_kind"] == "double clap"
        n2, _ = CC.pg_sync_session_2(infos, [Dict{String,Any}(vids[1]..., "has_audio"=>false)], Dict(); rig=rigA)
        @test n2["status"] == "needs_sync" && occursin("clap twice", n2["message"])
    end

    @testset "missing ffmpeg is a plain refusal" begin
        withenv("FFMPEG"=>"/nonexistent/ffmpeg") do
            e = try CC.pg_ffmpeg(); nothing catch x; x end
            @test e isa CC.PGRefusal && occursin("FFMPEG", e.message)
        end
    end

    @testset "planar direction matches the D3 projection formula" begin
        am = CC.pg_array(Dict("array"=>Dict("sensors"=>[Dict("id"=>"h$(i+2)","position_m"=>CC.clicker_geometry()[i,:],"recorder_channel"=>i+2) for i in 1:3],"reference"=>"h5")))
        @test CC.pg_is_d3(am) && am.planar && am.normal ≈ [0,0,1]
        u = normalize([0.3,-0.2,0.9]); fs = 192000.0
        d = [-(dot(am.P[i,:]-am.P[3,:], u))/C*fs for i in 1:3]
        model = CC.rig_array(CC.load_rig(CC.rig_preset_path("A")))
        r = CC.pg_direction(model, d; fs=fs, c=C)
        @test r.status == "ok" && angle_deg(r.u, u) < 1e-9
        @test CC.pg_direction(model, [40.0, -40.0, 0.0]; fs=fs, c=C).status == "impossible_tdoa"
    end
end
