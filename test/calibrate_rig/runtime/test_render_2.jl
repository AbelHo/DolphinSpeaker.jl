# 2026-12-09: the rendered video's sound (src/run_multitdoa_2.jl: _mt2_output_map_2, _mt2_mux_cmd_2) and the
# per-recording guard of _mt2_frames_2 (_mt2_with_pieces_2). Synthetic; the last testset makes small files with ffmpeg.
#   julia --project=. --startup-file=no --threads=auto test/calibrate_rig/runtime/test_render_2.jl
using Test, Random, WAV
const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SCRATCH = joinpath(REPO, "calibration_runs", "test_render_2")
rm(SCRATCH; recursive=true, force=true); mkpath(SCRATCH)
get!(ENV, "CLICKER_ERROR_LOG", joinpath(SCRATCH, "test_error.log"))
cd(joinpath(REPO, "src"))
include(joinpath(REPO, "src", "run_example.jl"))
cd(REPO)
include(joinpath(REPO, "src", "run_multitdoa_2.jl"))
_ensure_clicker_module()
ff_run(args...) = run(pipeline(Cmd(["ffmpeg", "-v", "error", "-nostdin", "-y", args...]); stdout=devnull))

"""Every recorder time: a filmed one is heard during its CSV frame (frame k shown from k*b to (k+1)*b), an unfilmed one
is not in the sound. Returns the number of filmed times."""
function check_heard_on_marker_frame(model, segs, starts, durations, pts, fps, total; n=4000, rng=MersenneTwister(7))
    filmed = 0
    for i in eachindex(starts)
        t = starts[i] .+ durations[i] .* rand(rng, n)
        f = _mt2_frames_2(model, t, fps, pts, total)
        for k in eachindex(t)
            o = _mt2_out_time_2(segs, starts, i, t[k])
            if f.filmed[k]
                filmed += 1
                @test floor(Int, o * fps + 1e-9) == f.frame[k]
            else
                @test isnan(o)
            end
        end
    end
    return filmed
end

no_overlap(segs) = all(segs[k].out_s + segs[k].rate * (segs[k].to_s - segs[k].from_s) <= segs[k+1].out_s + 1e-9 for k in 1:length(segs)-1)

@testset "render sound placement (2026-12-09)" begin
    @testset "one drift fit over chapters (GoPro-like): heard on the marker's frame, nothing before 0" begin
        fps = 10.0; pts = [collect(0.0:0.1:9.9), collect(0.0:0.1:9.9)]
        tl = [(global_start_s=0.0, audio_start_s=0.0, first_pts_s=0.0, n_frames=100, cum_before=0),
              (global_start_s=10.011, audio_start_s=0.0, first_pts_s=0.0, n_frames=100, cum_before=100)]
        model = (scale=1 + 60e-6, offset=-2.0, mode=:affine, timeline=tl)
        starts = [0.0, 13.0]; durations = [13.0, 12.0]                      # two recorder files, the recorder ran longer
        segs = _mt2_output_map_2(model, starts, durations, pts, fps, 200)
        @test check_heard_on_marker_frame(model, segs, starts, durations, pts, fps, 200) > 3000
        @test minimum(s.out_s for s in segs) >= 0 && no_overlap(segs)
        @test isapprox(segs[1].from_s, 2.0 / model.scale; atol=1e-9) && isapprox(segs[1].out_s, 0; atol=1e-9)   # the first 2 s were not filmed
        @test all(s -> s.rate ≈ 1 + 60e-6, segs)
        @test length(segs) == 3                    # file 1 in chapters 1 and 2, file 2 in chapter 2
        # with lag the sound moves with the picture
        lagged = _mt2_with_lag_2(model, 0.25)
        sl = _mt2_output_map_2(lagged, starts, durations, pts, fps, 200)
        @test check_heard_on_marker_frame(lagged, sl, starts, durations, pts, fps, 200) > 3000
        @test _mt2_out_time_2(sl, starts, 1, 5.0) - _mt2_out_time_2(segs, starts, 1, 5.0) ≈ 0.25 atol = 1e-9
        # flat frames (constant-delay fallback, no chapter table)
        flat = (scale=1.0, offset=-2.0, mode=:constant, timeline=nothing)
        sf = _mt2_output_map_2(flat, starts, durations, pts, fps, 200)
        @test check_heard_on_marker_frame(flat, sf, starts, durations, pts, fps, 200) > 3000
    end

    @testset "per-recording pieces (old device): own video only, drift, lag" begin
        fps = 20.0; pts = [collect(0.0:0.05:4.95), collect(0.0:0.05:4.95)]
        tl = [(global_start_s=0.0, audio_start_s=0.0, first_pts_s=0.0, n_frames=100, cum_before=0),
              (global_start_s=5.08, audio_start_s=0.0, first_pts_s=0.0, n_frames=100, cum_before=100)]
        vids = ["/x/a.mkv", "/x/b.mkv"]
        info = Dict("status" => "valid", "pieces" => [
            Dict("recorder_start_s" => 0.0, "offset_s" => -0.3, "scale" => 1 - 50e-6, "video_file" => "/x/a.mkv"),
            Dict("recorder_start_s" => 5.6, "offset_s" => 5.08 - 0.1 - 5.6, "scale" => 1 - 40e-6, "video_file" => "/x/b.mkv")])
        base = (scale=1 - 50e-6, offset=-0.3, mode=:affine, timeline=tl)
        m2 = _mt2_with_lag_2(_mt2_with_pieces_2(base, info, vids), 0.207)
        @test [p.chapter for p in m2.pieces] == [1, 2]
        @test [p.chapter for p in _mt2_with_pieces_2(base, Dict("status" => "valid", "pieces" => [
            Dict("recorder_start_s" => 0.0, "offset_s" => 0.0, "scale" => 1.0)]), vids).pieces] == [0]
        starts = [0.0, 5.6]; durations = [5.6, 5.0]                        # file 1 runs 0.6 s past its own video
        segs = _mt2_output_map_2(m2, starts, durations, pts, fps, 200)
        @test check_heard_on_marker_frame(m2, segs, starts, durations, pts, fps, 200) > 4000
        @test no_overlap(segs) && [s.chapter for s in segs] == [1, 2] && [s.piece for s in segs] == [1, 2]
        # the guard: file 1's tail (recorder 5.5 s -> video 5.4 s, inside the gap/next file's time) is not filmed;
        # without it (pieces without their video file) it landed on file 2's first frames
        tail = [5.5]
        @test !_mt2_frames_2(m2, tail, fps, pts, 200).filmed[1]
        old = _mt2_with_lag_2(_mt2_with_pieces(base, info), 0.207)
        f_old = _mt2_frames_2(old, tail, fps, pts, 200)
        @test f_old.filmed[1] && f_old.chapter[1] == 2
        @test isnan(_mt2_out_time_2(segs, starts, 1, 5.5))
        # times inside their own video: the same frames as before the guard
        t_in = collect(0.5:0.37:5.0)
        @test _mt2_frames_2(m2, t_in, fps, pts, 200).frame == _mt2_frames_2(old, t_in, fps, pts, 200).frame
    end

    @testset "uneven frame times: the sound follows the chapter's straight line" begin
        rng = MersenneTwister(3)
        P = collect(0.0:0.05:9.95) .+ 0.0004 .* randn(rng, 200); P[1] = 0.0; sort!(P)
        ln = only(_mt2_chapter_lines_2([P], 20.0))
        @test isapprox(ln.b, 0.05; atol=1e-4) && abs(ln.a) < 1e-3
        @test only(_mt2_chapter_lines_2([[1.5]], 20.0)) == (a=1.5, b=0.05)
    end

    @testset "end to end with ffmpeg: clicks placed to the sample in the laid-out track" begin
        fs = 96000; fps = 20.0
        vid = joinpath(SCRATCH, "overlay.mkv")
        ff_run("-f", "lavfi", "-i", "color=c=black:s=160x120:r=20:d=10", "-c:v", "libx264", "-pix_fmt", "yuv420p", vid)
        P = only(_mt2_pts_tables([vid])); @test length(P) == 200
        pts = [P[1:100], P[101:200] .- P[101]]
        tl = [(global_start_s=0.0, audio_start_s=0.0, first_pts_s=0.0, n_frames=100, cum_before=0),
              (global_start_s=5.08, audio_start_s=0.0, first_pts_s=0.0, n_frames=100, cum_before=100)]
        vids = ["/x/a.mkv", "/x/b.mkv"]
        # strong drift (0.2 %) so a wrong speed shows; a different offset per recording; lag 0.2 s
        info = Dict("status" => "valid", "pieces" => [
            Dict("recorder_start_s" => 0.0, "offset_s" => -0.4, "scale" => 1.002, "video_file" => "/x/a.mkv"),
            Dict("recorder_start_s" => 5.0, "offset_s" => 5.08 - 0.3 - 1.002 * 5.0, "scale" => 1.002, "video_file" => "/x/b.mkv")])
        model = _mt2_with_lag_2(_mt2_with_pieces_2((scale=1.002, offset=-0.4, mode=:affine, timeline=tl), info, vids), 0.2)
        clicks = [[0.1, 0.9, 2.3, 4.05, 4.9], [0.15, 1.7, 3.33, 4.6]]       # s within each recorder file
        audlist = String[]
        for (i, cl) in enumerate(clicks)
            x = 1e-4 .* randn(MersenneTwister(i), 5 * fs, 2)
            for c in cl, s in 0:9
                x[round(Int, c * fs)+1+s, :] .= 0.8 * (1 - s / 10)
            end
            f = joinpath(SCRATCH, "rec_$i.wav"); wavwrite(x, f; Fs=fs, nbits=24, compression=WAV.WAVE_FORMAT_PCM); push!(audlist, f)
        end
        starts = [0.0, 5.0]; durations = [5.0, 5.0]
        line = only(_mt2_chapter_lines_2([P], fps))
        segs = _mt2_output_map_2(model, starts, durations, pts, fps, 200; out_line=line)
        @test length(segs) == 2 && no_overlap(segs)
        final = joinpath(SCRATCH, "final.mp4"); chk = joinpath(SCRATCH, "laid_out.wav")
        cmd, worst = _mt2_mux_cmd_2("ffmpeg", vid, audlist, [fs, fs], segs, 200 * line.b, final; out_rate=fs, copy_video=true, check_wav=chk)
        run(pipeline(cmd; stdout=devnull))
        @test worst < 1e-4 && !("-filter_complex_threads" in cmd.exec)  # full ffmpeg threading
        y, fy = wavread(chk); y = vec(maximum(abs.(y); dims=2))
        @test fy == fs && abs(length(y) / fs - 10.0) < 1e-3
        heard = Float64[]; k = 1
        while k <= length(y)
            if y[k] > 0.4; push!(heard, (k - 1) / fs); k += round(Int, 0.01fs); else k += 1; end
        end
        expected = sort!(filter(!isnan, [_mt2_out_time_2(segs, starts, i, starts[i] + c) for i in 1:2 for c in clicks[i]]))
        @test length(heard) == length(expected) && length(expected) >= 7          # unfilmed clicks are not heard
        @test maximum(abs.(heard .- expected)) < 2 / fs                           # to the sample
        # and each is heard during its marker's frame
        f = _mt2_frames_2(model, [starts[i] + c for i in 1:2 for c in clicks[i]], fps, pts, 200)
        @test sort(floor.(Int, heard .* fps .+ 1e-6)) == sort(f.frame[f.filmed])
        probe = read(`ffprobe -v error -show_entries stream=codec_type,codec_name,duration -of csv=p=0 $final`, String)
        @test occursin("video", probe) && occursin("aac", probe)
    end

    @testset "2026-12-10: sync_delay.csv and Audacity labels in video time (per-recording sync, drift, lag)" begin
        fps = 20.0; pts = [collect(0.0:0.05:4.95), collect(0.0:0.05:4.95)]
        tl = [(global_start_s=0.0, audio_start_s=0.0, first_pts_s=0.0, n_frames=100, cum_before=0),
              (global_start_s=5.08, audio_start_s=0.0, first_pts_s=0.0, n_frames=100, cum_before=100)]
        vids = ["/x/a.mkv", "/x/b.mkv"]
        info = Dict("status" => "valid", "pieces" => [
            Dict("recorder_start_s" => 0.0, "offset_s" => -0.3, "scale" => 1 - 50e-6, "video_file" => "/x/a.mkv"),
            Dict("recorder_start_s" => 5.0, "offset_s" => 0.4, "scale" => 1 - 40e-6, "video_file" => "/x/b.mkv")])
        m = _mt2_with_lag_2(_mt2_with_pieces_2((scale=1 - 50e-6, offset=-0.3, mode=:affine, timeline=tl), info, vids), 0.207)
        d = joinpath(SCRATCH, "syncdelay"); mkpath(d)
        aud = ["/r/a.flac", "/r/b.flac"]; starts = [0.0, 5.0]; durs = [5.0, 4.0]
        _mt2_sync_delay_csv_2(joinpath(d, "sync_delay.csv"), "/data/Old", info, m, aud, vids, starts, durs, pts, fps)
        sd = CSV.read(joinpath(d, "sync_delay.csv"), DataFrame)
        @test names(sd)[1:3] == ["foldername", "delay_s", "confidence"] && nrow(sd) == 2 && sd.foldername == ["Old", "Old"]
        @test sd.video_file == ["a.mkv", "b.mkv"] && sd.recorder_file == ["a.flac", "b.flac"] && all(sd.video_lag_s .== 0.207)
        @test sd.recorder_file_start_s == starts && sd.video_file_start_s == [0.0, 5.08]
        # old meaning of delay_s (joined timelines, camera sound): video = recorder + delay_s at the row's start
        for r in eachrow(sd)
            t = r.recorder_file_start_s + r.recorder_from_s
            @test t + r.delay_s ≈ only(_mt2_video_time(m, [t])) - 0.207 atol = 1e-9
        end
        # the file-local formula gives the picture time in the video file, for every recorder moment of the row;
        # recorder moments outside every row were not filmed
        filmed_rows = 0
        for t in range(0.0, 8.99; length=400)
            i = t < 5 ? 1 : 2; r = t - starts[i]
            row = findfirst(k -> sd.recorder_file[k] == basename(aud[i]) && sd.recorder_from_s[k] <= r < sd.recorder_to_s[k], 1:nrow(sd))
            f = _mt2_frames_2(m, [t], fps, pts, 200)
            if row === nothing
                @test !f.filmed[1] || abs(only(_mt2_video_time(m, [t])) - (f.chapter[1] == 1 ? 5.0 : 10.08)) < 0.06   # edge frames
            else
                filmed_rows += 1
                x = sd[row, :]
                v = x.offset_s + (1 + x.drift_ppm / 1e6) * r + x.video_lag_s
                @test v ≈ only(_mt2_video_time(m, [t])) - x.video_file_start_s atol = 1e-9
                @test f.filmed[1] && f.chapter[1] == (x.video_file == "a.mkv" ? 1 : 2)
            end
        end
        @test filmed_rows > 300
        # one sync over chapters (A/B): one row per (recorder file, video file) pair, all with the same drift
        one = (scale=1 + 60e-6, offset=-0.5, mode=:affine, timeline=tl)
        _mt2_sync_delay_csv_2(joinpath(d, "sync_one.csv"), "/data/B", Dict("status" => "valid"), one, ["/r/1.WAV", "/r/2.WAV"],
            vids, [0.0, 6.0], [6.0, 6.0], pts, fps)
        s1 = CSV.read(joinpath(d, "sync_one.csv"), DataFrame)
        @test s1.recorder_file == ["1.WAV", "1.WAV", "2.WAV"] && s1.video_file == ["a.mkv", "b.mkv", "b.mkv"]
        @test all(isapprox.(s1.drift_ppm, 60; atol=1e-6)) && s1.offset_s[1] ≈ -0.5 && s1.offset_s[2] ≈ -0.5 - 5.08
        @test s1.offset_s[3] ≈ -0.5 + (1 + 60e-6) * 6.0 - 5.08 && s1.delay_s[1] ≈ -0.5 + 60e-6 * s1.recorder_from_s[1]
        # Audacity labels in video time: mapped with drift, offsets and lag; unfilmed labels left out
        open(joinpath(d, "combined_impulse__audacity.txt"), "w") do io
            for (a, b, k) in ((0.1, 0.1, 1), (1.0, 1.0, 2), (5.05, 5.05, 3), (7.5, 7.6, 4)); println(io, "$a\t$b\t$k"); end
        end
        c = _mt2_audacity_video_2(d, m, fps, pts, 200)
        v = CSV.read(joinpath(d, "combined_impulse__audacity_video.txt"), DataFrame; header=false, delim='\t')
        f = _mt2_frames_2(m, [0.1, 1.0, 5.05, 7.5], fps, pts, 200)
        @test c["combined_impulse__audacity.txt"]["in_video"] == count(f.filmed) == nrow(v)
        @test v[!, 1] ≈ _mt2_video_time(m, [0.1, 1.0, 5.05, 7.5][f.filmed]) && v[!, 3] == [1, 2, 3, 4][f.filmed]
    end
end

