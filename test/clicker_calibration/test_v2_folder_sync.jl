# v2 drift-aware folder sync: helper convention, synthetic anchors, failure handling (tiny WAVs made at run time).
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_folder_sync.jl
using Test, Random, LinearAlgebra, JSON, WAV
include(joinpath(@__DIR__,"v2_common.jl"))
if !isdefined(@__MODULE__,:ClickerCalibration)
    include(joinpath(V2_REPO_ROOT,"src","clicker_calibration","ClickerCalibration.jl"))
end
const C=ClickerCalibration
@testset "v2 folder sync" begin
v2_scratch() do scratch
previous_log=C.CALIBRATION_ERROR_LOG[]
C.CALIBRATION_ERROR_LOG[]=joinpath(scratch,"t5_error.log")
try
@testset "T5 helper convention" begin
    sync = Dict("scale"=>1.0000614488198059, "offset_s"=>-10.03635704395856)
    @test C.video_time_from_recorder(100.0, sync) ≈ 1.0000614488198059*100 - 10.03635704395856
    @test C.video_time_from_recorder([0.0, 10.0], sync) ≈ [sync["offset_s"], 10*sync["scale"]+sync["offset_s"]]
    # constant-delay pipeline equivalent: scale=1, offset=delays
    @test C.video_time_from_recorder(5.0, Dict("scale"=>1, "offset_s"=>0.25)) == 5.25
    @test_throws ArgumentError C.video_time_from_recorder(1.0, Dict("status"=>"failed","scale"=>nothing,"offset_s"=>nothing))
    @test_throws ArgumentError C.video_time_from_recorder(1.0, Dict("scale"=>NaN,"offset_s"=>0.0))
    # JSON round trip keeps the helper usable
    rt = JSON.parse(JSON.json(sync)); @test C.video_time_from_recorder(3.0, rt) == C.video_time_from_recorder(3.0, sync)
end

# Real tiny WAVs -> prep_wav_info/prep_boundaries give the recorder timeline
fs = 8000
w1 = joinpath(scratch, "r1.wav"); w2 = joinpath(scratch, "r2.wav")
wavwrite(0.1randn(MersenneTwister(1), 3fs, 2), w1; Fs=fs); wavwrite(0.1randn(MersenneTwister(2), 2fs, 2), w2; Fs=fs)
infos = C.prep_wav_info.([w1, w2]); boundaries = C.prep_boundaries(infos)
fake_videos = [Dict{String,Any}("path"=>"/x/GH011574.MP4","width"=>2704,"height"=>1520,"pts"=>collect(0:1/60:9.9),
        "duration_s"=>10.0,"audio_duration_s"=>10.0,"audio_start_s"=>0.0,"video_start_s"=>0.0,"global_start_s"=>0.0,"decoded_audio_duration_s"=>10.0),
    Dict{String,Any}("path"=>"/x/GH021574.MP4","width"=>2704,"height"=>1520,"pts"=>collect(0:1/60:4.9),
        "duration_s"=>5.0,"audio_duration_s"=>5.0,"audio_start_s"=>0.0,"video_start_s"=>0.0,"global_start_s"=>10.0,"decoded_audio_duration_s"=>5.0)]

# Synthetic anchors through the real prep_fit_sync
function synth_anchors(scale, offset, ts; noise=5e-5, seed=3)
    r = MersenneTwister(seed)
    [Dict{String,Any}("recording_time_s"=>t, "video_global_time_s"=>scale*t+offset+noise*randn(r),
        "audio_file"=>t<895.9 ? w1 : w2, "video_file"=>"/x/GH011574.MP4", "accepted"=>true) for t in ts]
end
@testset "T5 synthetic anchors -> prep_fit_sync -> folder dict" begin
    scale, offset = 1+61.45e-6, -10.036
    ts = collect(range(74.5, 1348.8; length=17))
    anchors = synth_anchors(scale, offset, ts)
    anchors[5]["video_global_time_s"] += 0.4          # outlier rejected by the robust fit
    fit = C.prep_fit_sync(anchors)
    @test fit["status"] == "valid"
    d = C._fsync_assemble(infos, fake_videos, boundaries, fit)
    @test d["status"] == "valid"
    @test d["n_anchors"] == 16
    @test d["scale"] ≈ scale atol=2e-7
    @test d["offset_s"] ≈ offset atol=2e-4
    @test d["drift_ppm"] ≈ 61.45 atol=0.3
    @test d["anchor_min_time_s"] > 74 && d["anchor_max_time_s"] > 1348
    for k in ("rms_residual_s","max_residual_s","video_timeline","recorder_timeline","inputs","convention")
        @test haskey(d, k)
    end
    # recorded timelines
    rt = d["recorder_timeline"]
    @test rt["total_duration_s"] ≈ 5.0
    @test [f["start_s"] for f in rt["files"]] ≈ [0.0, 3.0]
    @test rt["sync_physical_channel"] == 1
    vt = d["video_timeline"]
    @test [f["global_start_s"] for f in vt["files"]] == [0.0, 10.0]
    @test vt["total_duration_s"] ≈ 15.0
    # helper recovers the true clock on held-out times, including beyond the anchors
    for t in (0.0, 500.0, 1500.0)
        @test abs(C.video_time_from_recorder(t, d) - (scale*t+offset)) < 3e-4
    end
    # JSON: writes and re-reads, NaN-safe
    p = joinpath(scratch, "sync.json"); C.write_json(p, d)
    back = JSON.parsefile(p); @test back["status"]=="valid" && back["n_anchors"]==16
    @test C.video_time_from_recorder(10.0, back) ≈ C.video_time_from_recorder(10.0, d)
end
@testset "T5 insufficient anchors" begin
    fit = C.prep_fit_sync(synth_anchors(1.0, 0.0, [10.0, 400.0]))
    d = C._fsync_assemble(infos, fake_videos, boundaries, fit)
    @test d["status"] == "insufficient_anchors" && d["prep_status"] == "insufficient_waveform_anchors"
    @test d["n_anchors"] == 0 && d["scale"] === nothing
    d2 = C._fsync_assemble(infos, fake_videos, boundaries, Dict{String,Any}("status"=>"coarse_sync_failed"))
    @test d2["status"] == "insufficient_anchors"
    @test_throws ArgumentError C.video_time_from_recorder(1.0, d)
end
@testset "T5 failure never throws, logs to error log" begin
    out = joinpath(scratch, "failed.json")
    d = C.fit_folder_sync_affine([joinpath(scratch,"nope.MP4")], [w1, w2]; out_path=out)
    @test d["status"] == "failed" && occursin("missing input file", d["error"])
    @test JSON.parsefile(out)["status"] == "failed"
    @test d["n_anchors"] == 0
    d = C.fit_folder_sync_affine(String[], [w1]); @test d["status"]=="failed"
    d = C.fit_folder_sync_affine([w1], [w1]; bogus=1); @test d["status"]=="failed" && occursin("unknown keywords", d["error"])
    # a non-MP4 "video" fails inside prep_video_info (ffprobe) and still returns a Dict
    d = C.fit_folder_sync_affine([w1], [w1, w2]); @test d["status"]=="failed"
    lines = readlines(C.CALIBRATION_ERROR_LOG[]); @test length(lines) >= 4
    rec = JSON.parse(lines[1]); @test rec["operation"] == "fit_folder_sync_affine" && haskey(rec, "timestamp")
end
finally
    C.CALIBRATION_ERROR_LOG[]=previous_log
end
end
end
