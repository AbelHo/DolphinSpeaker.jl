# T28 fixes of reviews/calibrate_rig_review_2026-12-01.md, calibrated multitdoa runtime: exact frame PTS and unfilmed
# rows (I10), sample-based recorder file starts (I11), sync cache key and the D3 fast path falling back to a given
# offset (I09), output folders never inside the recordings (I18). Small synthetic media made with ffmpeg.
#   julia --project=. --startup-file=no --threads=auto test/calibrate_rig/runtime/test_t28_runtime.jl
using Test
const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SCRATCH = joinpath(REPO, "calibration_runs", "test_t28_runtime")
rm(SCRATCH; recursive=true, force=true); mkpath(SCRATCH)
get!(ENV, "CLICKER_ERROR_LOG", joinpath(SCRATCH, "test_error.log"))
cd(joinpath(REPO, "src"))
include(joinpath(REPO, "src", "run_example.jl"))
cd(REPO)
include(joinpath(REPO, "src", "run_multitdoa_2.jl"))
_ensure_clicker_module()
const CC = ClickerCalibration
ff_run(args...) = run(pipeline(Cmd(["ffmpeg", "-v", "error", "-nostdin", "-y", args...]); stdout=devnull))
message(f) = try f(); "" catch err; sprint(showerror, err) end

@testset "T28 runtime" begin
    @testset "I10 frames from the exact PTS; unfilmed rows are not drawable" begin
        # one chapter with irregular frame times (ms): 0, 20, 40, 100, 120; nominal 30 fps
        tl = [(global_start_s=0.0, audio_start_s=0.0, first_pts_s=0.0, n_frames=5, cum_before=0)]
        model = (scale=1.0, offset=0.0, mode=:affine, timeline=tl)
        pts = [[0.0, 0.02, 0.04, 0.10, 0.12]]
        m = _mt2_frames_2(model, [0.05, 0.11, 0.135, 0.5, -0.01], 30.0, pts, 5)
        @test m.frame == [2, 3, 4, 4, 0]            # the nominal fps would put 0.05 s on frame 1
        @test m.filmed == [true, true, true, false, false]
        @test m.frame_pts_s[1:3] == [0.04, 0.10, 0.12] && all(isnan, m.frame_pts_s[4:5])
        @test m.chapter == [1, 1, 1, 1, 1]
        # two chapters: the second starts at 10 s on the video timeline; frames count on
        tl2 = [(global_start_s=0.0, audio_start_s=0.0, first_pts_s=0.0, n_frames=3, cum_before=0),
               (global_start_s=10.0, audio_start_s=0.0, first_pts_s=0.0, n_frames=3, cum_before=3)]
        m2 = _mt2_frames_2((scale=1.0, offset=0.0, mode=:affine, timeline=tl2), [0.15, 10.15, 5.0], 10.0,
            [[0.0, 0.1, 0.2], [0.0, 0.1, 0.2]], 6)
        @test m2.frame == [1, 4, 2] && m2.filmed == [true, true, false] && m2.chapter == [1, 2, 1]
        # constant fallback without a timeline: the flat mapping
        m3 = _mt2_frames_2((scale=1.0, offset=0.0, mode=:constant, timeline=nothing), [0.05, 9.0], 30.0, pts, 5)
        @test m3.frame == [1, 270] && m3.filmed == [true, false]
        rows = Any[1.0 2.0 3; 4.0 5.0 6]
        d = _mt2_drawable(rows, [true, false])
        @test d[1, 1:2] == [1.0, 2.0] && all(isnan, d[2, 1:2]) && d[2, 3] == 6 && rows[2, 1] == 4.0
        # the same as the nominal mapping for a constant frame rate (Impulse1 frames unchanged on CFR video)
        P = [collect(0:999) ./ 30]
        t = collect(0.0:0.0137:33.0)
        cfr = _mt2_frames_2((scale=1.0, offset=0.0, mode=:affine, timeline=[(global_start_s=0.0, audio_start_s=0.0,
            first_pts_s=0.0, n_frames=1000, cum_before=0)]), t, 30.0, P, 1000)
        @test cfr.frame == floor.(Int, t .* 30)
    end

    @testset "I11 recorder files placed by the sync's sample counts" begin
        aud = [joinpath(SCRATCH, "a_0001.flac"), joinpath(SCRATCH, "a_0002.flac")]
        info = Dict("recorder_timeline" => Dict("files" => [Dict("path" => aud[1], "start_s" => 0.0),
            Dict("path" => aud[2], "start_s" => 59.95)]))
        w = String[]
        @test _mt2_recorder_starts(info, aud, [60.0, 60.0], w) == [0.0, 59.95] && isempty(w)
        # another order or no timeline: the container durations, with a warning
        @test _mt2_recorder_starts(info, reverse(aud), [60.0, 60.0], w) == [0.0, 60.0] && length(w) == 1
        @test _mt2_recorder_starts(Dict(), aud[1:1], [60.0], String[]) == [0.0]
    end

    @testset "I18 output folder never inside the recordings" begin
        src = mkpath(joinpath(SCRATCH, "data", "Tutti"))
        write(joinpath(src, "x.wav"), "")
        @test occursin("same folder", message(() -> CC.assert_output_outside_sources_2(src, [src])))
        @test occursin("inside", message(() -> CC.assert_output_outside_sources_2(joinpath(src, "out", "Tutti"), [src])))
        @test occursin("inside", message(() -> CC.assert_output_outside_sources_2(joinpath(src, "new"), [joinpath(src, "x.wav")])))
        @test CC.assert_output_outside_sources_2(joinpath(SCRATCH, "results", "Tutti"), [src]) === nothing
        # a symlinked parent is resolved
        link = joinpath(SCRATCH, "link_to_data"); symlink(joinpath(SCRATCH, "data"), link)
        @test occursin("same folder", message(() -> CC.assert_output_outside_sources_2(joinpath(link, "Tutti"), [src])))
        # the runner refuses res_dir = the parent of the folder before creating anything
        set_device__ophk_acoustic_D3()
        msg = message(() -> run_contiguous_folders_multitdoa_2(src; res_dir=joinpath(SCRATCH, "data"), uncalibrated=true))
        @test occursin("Recordings are never written to", msg)
        @test readdir(src) == ["x.wav"]
        out = joinpath(SCRATCH, "data", "Tutti", "prep_out")
        msg = message(() -> CC.prepare_session_generic(Dict("rig" => Dict("rig_id" => "x"), "audio" => [joinpath(src, "x.wav")],
            "videos" => [joinpath(src, "x.wav")]); output_dir=out))
        @test !isdir(out)
    end

    @testset "I07 a non-GoPro serial is a hard mismatch" begin
        rig = Dict{String,Any}("camera" => Dict("match" => Dict("serial" => "S1"), "settings" => []),
            "array" => Dict("sensors" => [Dict("recorder_channel" => i) for i in 1:3], "recorder" => Dict("n_channels" => 3)))
        prof = Dict{String,Any}("width" => 320, "height" => 240, "setting_id" => "default",
            "camera_identity" => Dict("container" => Dict("serial" => "S1")), "estimator_spec" => Dict("sample_rate_hz" => 48000))
        ident(serial) = Dict{String,Any}("filename" => "cam.mp4", "camera_identity" => Dict("gpmf" => nothing,
            "container" => Dict("width" => 320, "height" => 240, "serial" => serial)))
        @test isempty(_rs21_hard_mismatches(rig, prof, [ident("S1")], Any[]))
        bad = _rs21_hard_mismatches(rig, prof, [ident("S2")], Any[])
        @test length(bad) == 1 && occursin("camera S2", bad[1])
    end

    @testset "I09 sync cache key and the D3 fast path falling back to a given offset" begin
        dir = mkpath(joinpath(SCRATCH, "take"))
        ff_run("-f", "lavfi", "-i", "testsrc=size=320x240:rate=10:duration=6", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-an",
            joinpath(dir, "cam.mp4"))
        ff_run("-f", "lavfi", "-i", "aevalsrc=0.01*sin(2*PI*440*t)|0.01*sin(2*PI*550*t)|0.01*sin(2*PI*660*t):s=48000:d=8",
            "-c:a", "pcm_s16le", joinpath(dir, "rec.wav"))
        ff, fp = CC.pg_ffmpeg(), CC.pg_ffprobe()
        k1 = _mt2_sync_key(Dict("offset_s" => 0.5), nothing, ff, fp)
        @test k1 == _mt2_sync_key(Dict("offset_s" => 0.5), nothing, ff, fp)
        @test k1 != _mt2_sync_key(Dict("offset_s" => 0.6), nothing, ff, fp)
        @test k1 != _mt2_sync_key(Dict("offset_s" => 0.5, "drift_ppm" => 60.0), nothing, ff, fp)
        vids, auds = [joinpath(dir, "cam.mp4")], [joinpath(dir, "rec.wav")]
        res = mkpath(joinpath(SCRATCH, "sync_res"))
        info, _, _ = _mt2_sync(vids, auds, res, nothing; refit=false, sync_spec=Dict("offset_s" => 0.5, "only" => "offset"),
            allow_constant_fallback=false, warnings=String[])
        @test info["status"] == "valid" && CC.read_json(joinpath(res, "sync_affine.json"))["runner_sync_key"] == info["runner_sync_key"]
        info2, _, _ = _mt2_sync(vids, auds, res, nothing; refit=false, sync_spec=Dict("offset_s" => 0.6, "only" => "offset"),
            allow_constant_fallback=false, warnings=String[])
        @test info2["runner_sync_key"] != info["runner_sync_key"]       # a corrected offset is fitted again, not reused
        @test abs((info2["offset_s"] - info["offset_s"]) - 0.1) < 1e-6 || abs((info2["offset_s"] - info["offset_s"]) + 0.1) < 1e-6
        # the D3 fast path (simulated: this camera is declared D3-like) fails on camera audio; the given offset is used
        @eval CC pg_folder_sync_is_d3(infos, videos; recorder_channel=1) = true
        r = CC.fit_folder_sync_affine_2(vids, auds; sync_spec=Dict("offset_s" => 0.5))
        @test r["status"] == "valid" && r["method_id"] == "offset"
        @test first(r["attempts"])["method"] == "camera_audio (D3 packets)"
        r = CC.fit_folder_sync_affine_2(vids, auds; sync_spec=Dict{String,Any}())   # nothing else given: the failure is returned
        @test r["status"] != "valid" && r["method_id"] == "camera_audio"
    end
end
