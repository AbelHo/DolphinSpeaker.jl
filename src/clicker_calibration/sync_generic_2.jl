# T29 (plan items 10 and 11, reviews/plans/calibrate-rig-generic-rigs-2026-12-01.md): two sync additions for generic rigs.
#  - sync tone (rig.json sync.method "sync_tone"): a tone fed to the camera audio and to one recorder channel. The onset
#    is found with the logic of findVidAudioBlip / findAudioBlip (src/synchronization.jl, as process_one_set uses them
#    with the band 2900-3100 Hz): band-pass (Butterworth 4, zero phase), the first sample above a fraction of the
#    maximum, then the largest sample within 0.5 s. Those functions stay untouched; this is a `_2` copy of their logic
#    for any file format and channel.
#  - per-recording sync (rig.json sync.mode "per_recording"): a session of several video files, each recorded with its
#    own recorder file (with gaps between them), is synced pair by pair; the result is one piecewise sync (`pieces`, one
#    affine per recorder file) that preparation, the runtime and the spot check use like a single affine.
# Included after prepare_generic.jl. Definitions only; loading does no I/O.

const PG_TONE_BAND_2 = (2900.0, 3100.0)           # process_one_set's band
const PG_TONE_THRESHOLD_2 = 0.5                    # envelope onset, the same for camera and recorder
const PG_TONE_RECORDER_SEARCH_S_2 = 4.0           # findAudioBlip reads the first 4 s

"""
    pg_find_trigger_2(x, fs; band, threshold=0.5, min_ratio=8.0, argmax_len_s=0.0) -> seconds or nothing

The tone onset, with findTrigger's logic (synchronization.jl) made exact for a steady tone: zero-phase Butterworth-4
band-pass, then the first sample whose ENVELOPE (|analytic signal|) exceeds `threshold` x its maximum. findTrigger then
moves to the largest sample within 0.5 s (`argmax_len_s`); for a steady tone that lands anywhere inside the tone, so it
is off by default here, and the camera and the recorder use the SAME threshold (the onset bias then cancels). `nothing`
when no tone stands out (envelope maximum < `min_ratio` x its median, or < 1% of the channel's peak: leakage; the
first and last 50 ms are ignored: filter transients). Time from the first sample.
"""
function pg_find_trigger_2(x::AbstractVector, fs; band, threshold=PG_TONE_THRESHOLD_2, min_ratio=8.0, argmax_len_s=0.0)
    length(x) > 30 || return nothing
    hi = min(Float64(band[2]), 0.49 * fs)
    hi > Float64(band[1]) || throw(PGRefusal("tone_band", "The sync tone band $(band[1])-$(band[2]) Hz does not fit a recording at $(fs) Hz. " *
        "Change the tone band in the rig settings."))
    y = filtfilt(digitalfilter(Bandpass(Float64(band[1]), hi; fs=fs), Butterworth(4)), Float64.(x))
    env = abs.(hilbert(y))
    k0 = min(round(Int, 0.05 * fs), length(env) ÷ 10)      # the filter's start-up and end transients are not a tone
    env[1:k0] .= 0; env[end-k0+1:end] .= 0
    m = maximum(env)
    # a tone stands out from the band's own noise AND is a real part of the channel (not filter leakage or ringing)
    (m > 0 && m >= min_ratio * median(env) && m >= 0.01 * maximum(abs, x)) || return nothing
    i = findfirst(>(m * threshold), env)
    i === nothing && return nothing
    if argmax_len_s > 0
        j = min(length(y), i + round(Int, fs * argmax_len_s)); i = argmax(view(y, i:j)) + i - 1
    end
    return (i - 1) / fs
end

"""One channel (1-based) of a sound file (or a video's sound) at its own sample rate, Float64, from `start` for `duration`."""
function _pg_decode_channel_2(path, channel, fs; ffmpeg=pg_ffmpeg(), start=nothing, duration=nothing)
    args = String[ffmpeg, "-v", "error", "-nostdin"]
    start === nothing || append!(args, ["-ss", string(max(0, start))])
    append!(args, ["-i", path])
    duration === nothing || append!(args, ["-t", string(duration)])
    append!(args, ["-map", "0:a:0", "-af", "pan=mono|c0=c$(channel-1)", "-ar", string(fs), "-f", "f64le", "pipe:1"])
    bytes = _prep_run(Cmd(args); operation="decode channel $channel of $(basename(path))", capture=true)
    return collect(reinterpret(Float64, bytes isa AbstractString ? collect(codeunits(bytes)) : bytes))
end

"""
    pg_sync_from_tone_2(infos, videos, spec; prior, ffmpeg=pg_ffmpeg()) -> Dict

Sync from a tone recorded by the camera (its sound track) and by recorder channel `spec["recorder_channel"]`: the
onset (`pg_find_trigger_2`, envelope threshold `tone_threshold`, default 0.5) in the first video's sound (whole
track, or `camera_search_s`) and in the recorder's first file (first `recorder_search_s`, default 4 s), band `spec["band_hz"]` (default 2900-3100 Hz). One mark (t_rec, t_video) with timing sd
`spec["tone_uncertainty_s"]` (default 2 ms) and the drift `prior`, as a marked event. Status `tone_not_found`
(plain message) when either onset is missing.
"""
function pg_sync_from_tone_2(infos, videos, spec; prior, ffmpeg=pg_ffmpeg())
    ch = get(spec, "recorder_channel", nothing)
    ch isa Integer || throw(PGRefusal("tone_channel", "The sync tone needs the recorder channel that carries it (sync.recorder_channel in the rig settings)."))
    band = Tuple(Float64.(something(get(spec, "band_hz", nothing), collect(PG_TONE_BAND_2))))
    v = videos[1]
    fail(msg) = Dict{String,Any}("method_id" => "sync_tone", "status" => "tone_not_found", "message" => msg,
        "tone" => Dict("band_hz" => collect(band), "recorder_channel" => ch))
    get(v, "has_audio", false) === true || return fail("The video $(basename(v["path"])) has no sound track, so the sync tone cannot be found in it. " *
        "Check that the tone cable goes into the camera, or mark a clap instead.")
    ch <= infos[1]["channels"] || throw(PGRefusal("tone_channel", "The sync tone is set on recorder channel $ch, but $(basename(infos[1]["path"])) has " *
        "only $(infos[1]["channels"]) channel(s). Correct the channel in the rig settings."))
    cam_fs = Int(something(get(v, "audio_sample_rate_hz", nothing), 48000))
    cam_search = get(spec, "camera_search_s", nothing)
    xc = _pg_decode_channel_2(v["path"], 1, cam_fs; ffmpeg=ffmpeg, duration=cam_search)
    tc = pg_find_trigger_2(xc, cam_fs; band=band, threshold=Float64(get(spec, "tone_threshold", PG_TONE_THRESHOLD_2)))
    rec_search = Float64(something(get(spec, "recorder_search_s", nothing), PG_TONE_RECORDER_SEARCH_S_2))
    fs = Int(infos[1]["fs"])
    xr = _pg_decode_channel_2(infos[1]["path"], ch, fs; ffmpeg=ffmpeg, duration=rec_search)
    tr = pg_find_trigger_2(xr, fs; band=band, threshold=Float64(get(spec, "tone_threshold", PG_TONE_THRESHOLD_2)))
    tc === nothing && return fail("The sync tone ($(band[1])-$(band[2]) Hz) was not found in the sound of $(basename(v["path"])). " *
        "Check the tone band in the rig settings, or mark a clap instead.")
    tr === nothing && return fail("The sync tone ($(band[1])-$(band[2]) Hz) was not found on recorder channel $ch in the first $(rec_search) s of " *
        "$(basename(infos[1]["path"])). Check the channel and the band in the rig settings.")
    t_rec = Float64(get(infos[1], "start_sample", 0)) / fs + tr
    t_vid = _pg_bases(videos)[1] + tc
    tone = Dict{String,Any}("band_hz" => collect(band), "recorder_channel" => ch, "t_camera_audio_s" => tc, "t_recorder_s" => t_rec,
        "camera_audio_rate_hz" => cam_fs, "recorder_search_s" => rec_search, "camera_search_s" => cam_search,
        "logic" => "findVidAudioBlip / findAudioBlip (synchronization.jl): band-pass, first sample above threshold x max (of the envelope; no argmax step)")
    anchors = [(t_rec, t_vid)]
    eband = get(spec, "end_band_hz", nothing)
    if eband !== nothing      # T29 phase 2: the second (end) tone gives a second anchor, so the drift is measured
        e = _pg_end_tone_2(xc, cam_fs, tc, infos[1], ch, fs, tr, Tuple(Float64.(eband)), spec; ffmpeg=ffmpeg)
        tone["end_tone"] = e.report
        e.found && push!(anchors, (Float64(get(infos[1], "start_sample", 0)) / fs + e.t_rec, _pg_bases(videos)[1] + e.t_cam))
    end
    _pg_manual_sync_2("sync_tone", anchors, infos, videos; sigma_s=Float64(get(spec, "tone_uncertainty_s", 0.002)), prior=prior,
        extra=Dict{String,Any}("tone" => tone, "method" => length(anchors) == 2 ?
            "sync tones (start and end) in the camera sound and on a recorder channel: offset and drift measured, with a drift prior" :
            "sync tone in the camera sound and on a recorder channel, with a drift prior"))
end

"""
The end tone (rig sync.end_band_hz, T29 phase 2: the old device plays 3 kHz at the start and 2 kHz near the end of every
recording): its onset in the camera sound after the start tone, then on the recorder channel within +-`end_search_s`
(default 2 s) of the time the start tone predicts. Same onset rule as the start tone. `found=false` (with the reason)
when either is missing; the sync then rests on the start tone and the drift prior, as without an end tone.
"""
function _pg_end_tone_2(xc, cam_fs, tc, info, ch, fs, tr, eband, spec; ffmpeg=pg_ffmpeg())
    thr = Float64(get(spec, "tone_threshold", PG_TONE_THRESHOLD_2))
    rep = Dict{String,Any}("band_hz" => collect(eband))
    i0 = min(length(xc), round(Int, (tc + 1.0) * cam_fs) + 1)          # after the start tone (its skirt leaks into nearby bands)
    tce = pg_find_trigger_2(view(xc, i0:length(xc)), cam_fs; band=eband, threshold=thr)
    if tce === nothing
        rep["status"] = "not found in the camera sound"; return (found=false, report=rep, t_cam=NaN, t_rec=NaN)
    end
    tce += (i0 - 1) / cam_fs
    w = Float64(get(spec, "end_search_s", 2.0))
    pred = tr + (tce - tc)                                              # recorder time of the end tone at zero drift
    dur = Float64(get(info, "duration_s", Inf))
    if !(pred - w >= 0 && pred + w <= dur)
        rep["status"] = "outside the recorder file"; rep["t_camera_audio_s"] = tce; return (found=false, report=rep, t_cam=tce, t_rec=NaN)
    end
    xr = _pg_decode_channel_2(info["path"], ch, fs; ffmpeg=ffmpeg, start=pred - w, duration=2w)
    tre = pg_find_trigger_2(xr, fs; band=eband, threshold=thr)
    if tre === nothing
        rep["status"] = "not found on the recorder channel"; rep["t_camera_audio_s"] = tce; return (found=false, report=rep, t_cam=tce, t_rec=NaN)
    end
    tre += pred - w
    merge!(rep, Dict{String,Any}("status" => "found", "t_camera_audio_s" => tce, "t_recorder_s" => tre,
        "drift_ppm_from_tones" => ((tce - tc) / (tre - tr) - 1) * 1e6, "recorder_search_s" => [pred - w, pred + w]))
    return (found=true, report=rep, t_cam=tce, t_rec=tre)
end

"""
    pg_sync_per_recording_2(infos, videos, spec; rig=nothing, ffmpeg=pg_ffmpeg(), kwargs...) -> Dict

Item 10: video file k was recorded with recorder file k (same number of files; in order). Each pair is synced on its
own with `pg_sync_session_2` (camera audio, sync tone, marks of that video, offset), and the pairs are joined into one
piecewise sync: `pieces[k]` = {recorder_start_s, recorder_end_s, offset_s, scale, ...} on the session's concatenated
recorder timeline and global video timeline (`t_video_global = offset_s + scale * t_recorder` inside the piece).
`offset_s`/`scale` of the result are the first piece's (for readers that know only one affine). Status `valid` when
every pair is valid, else the first failing pair's status and message (naming the files).
"""
function pg_sync_per_recording_2(infos, videos, spec; rig=nothing, ffmpeg=pg_ffmpeg(), kwargs...)
    n = length(videos)
    length(infos) == n || throw(PGRefusal("per_recording_pairs", "Per-recording sync needs one recorder file per video file, but there are " *
        "$(length(infos)) recorder file(s) and $n video file(s). Put each video with the recorder file made at the same time."))
    bases = _pg_bases(videos)
    inner = merge(spec, Dict{String,Any}("mode" => "continuous"))
    marks = something(get(spec, "events", nothing), get(spec, "claps", nothing), Any[])
    pieces = Any[]; chapters = Any[]; attempts = Any[]; failed = nothing
    function sync_pair(k, extra)
        q = Dict{String,Any}(infos[k]); r0 = Float64(get(q, "start_sample", 0)) / q["fs"]; q["start_sample"] = 0
        v = Dict{String,Any}(videos[k])
        sk = merge(inner, Dict{String,Any}("events" => [merge(Dict{String,Any}(m), Dict{String,Any}("t_rec_s" => Float64(m["t_rec_s"]) - r0))
            for m in marks if abspath(string(get(m, "video_file", ""))) == abspath(v["path"])]), extra)
        haskey(sk, "claps") && delete!(sk, "claps")
        s, att = pg_sync_session_2([q], [v], sk; rig=rig, ffmpeg=ffmpeg, kwargs...)
        return q, r0, v, s, att
    end
    results = Any[sync_pair(k, Dict{String,Any}()) for k in 1:n]
    # T29 phase 2: the pairs share the camera and recorder clocks, so a pair synced on one mark (no end tone) takes the
    # drift measured on the session's other pairs (two marks or more) as its prior, widened by 5 ppm for a clock that
    # changes between recordings, instead of the unknown-device 0 +- 100 ppm. Not when the drift is given (rig or session).
    measured = [(Float64(r[4]["drift_ppm"]), Float64(r[4]["clock_scale_uncertainty"]) / 2 * 1e6) for r in results
        if string(get(r[4], "status", "")) == "valid" && get(r[4], "n_anchors", 0) >= 2]
    given = get(spec, "drift_ppm", nothing) !== nothing || (rig !== nothing && get(get(rig, "sync", Dict()), "drift_ppm", nothing) !== nothing)
    session_prior = nothing
    if !isempty(measured) && !given
        w = [1 / max(sd, 0.1)^2 for (_, sd) in measured]; m = sum(w .* first.(measured)) / sum(w)
        spread = length(measured) > 1 ? maximum(abs(d - m) for (d, _) in measured) : 0.0
        bound = sqrt(1 / sum(w) + spread^2 + 5.0^2)
        session_prior = Dict{String,Any}("drift_ppm" => m, "drift_ppm_bound" => bound,
            "pairs" => [k for (k, r) in enumerate(results) if string(get(r[4], "status", "")) == "valid" && get(r[4], "n_anchors", 0) >= 2],
            "rule" => "weighted mean of the drifts measured on those pairs; bound = sqrt(its variance + their spread^2 + 5^2) ppm")
        for k in 1:n
            s = results[k][4]
            if string(get(s, "status", "")) == "valid" && get(s, "n_anchors", 2) < 2
                results[k] = sync_pair(k, Dict{String,Any}("drift_ppm" => m, "drift_ppm_bound" => bound,
                    "drift_ppm_source" => "drift measured on pair(s) $(join(session_prior["pairs"], ", ")) of this session (two marks or tones)"))
            end
        end
    end
    for k in 1:n
        q, r0, v, s, att = results[k]
        append!(attempts, [merge(Dict{String,Any}(a), Dict{String,Any}("pair" => k)) for a in att])
        st = string(get(s, "status", "?"))
        piece = Dict{String,Any}("pair" => k, "video_file" => v["path"], "audio_file" => q["path"], "status" => st,
            "method_id" => get(s, "method_id", nothing), "recorder_start_s" => r0, "recorder_end_s" => r0 + q["duration_s"],
            "video_global_start_s" => bases[k], "n_anchors" => get(s, "n_anchors", nothing), "drift_prior" => get(s, "drift_prior", nothing))
        haskey(s, "tone") && (piece["tone"] = s["tone"])
        if st == "valid"
            a = Float64(s["offset_s"]); b = Float64(s["scale"])
            merge!(piece, Dict{String,Any}("offset_s" => bases[k] + a - b * r0, "scale" => b, "drift_ppm" => (b - 1) * 1e6,
                "max_residual_s" => s["max_residual_s"], "clock_scale_uncertainty" => get(s, "clock_scale_uncertainty", 0.0),
                "template_scale_bias_bound_s" => get(s, "template_scale_bias_bound_s", 0.0),
                "anchor_min_time_s" => r0 + Float64(get(s, "anchor_min_time_s", 0.0)), "anchor_max_time_s" => r0 + Float64(get(s, "anchor_max_time_s", 0.0)),
                "local_offset_s" => a))
            for c in get(s, "chapters", Any[]); push!(chapters, c); end
        else
            failed === nothing && (failed = (k, s))
            push!(chapters, Dict("video_file" => v["path"], "coverage" => "sync_failed", "inlier_anchors" => 0))
        end
        push!(pieces, piece)
    end
    out = Dict{String,Any}("method_id" => "per_recording", "mode" => "per_recording", "pieces" => pieces, "chapters" => chapters,
        "chapter_bases" => [Dict("video_file" => v["path"], "stored_start_s" => bases[i], "exact_start_s" => bases[i],
            "declared_audio_duration_s" => v["audio_duration_s"]) for (i, v) in enumerate(videos)],
        "attempts" => attempts, "convention" => "t_video_global = scale * t_recorder + offset_s, per piece (recorder file)",
        "method" => "per-recording sync: each video file with its own recorder file (rig sync.mode per_recording)",
        "session_drift_prior" => session_prior)
    if failed === nothing
        p1 = pieces[1]
        merge!(out, Dict{String,Any}("status" => "valid", "offset_s" => p1["offset_s"], "scale" => p1["scale"], "drift_ppm" => p1["drift_ppm"],
            "max_residual_s" => maximum(p["max_residual_s"] for p in pieces), "clock_scale_uncertainty" => maximum(p["clock_scale_uncertainty"] for p in pieces),
            "anchor_min_time_s" => minimum(p["anchor_min_time_s"] for p in pieces), "anchor_max_time_s" => maximum(p["anchor_max_time_s"] for p in pieces)))
    else
        k, s = failed
        out["status"] = string(get(s, "status", "needs_sync"))
        out["status"] == "valid" && (out["status"] = "needs_sync")
        out["message"] = "Pair $k ($(basename(videos[k]["path"])) with $(basename(infos[k]["path"]))): " *
            string(something(get(s, "message", nothing), "could not be lined up ($(get(s, "status", "?")))."))
    end
    return out
end

"""The sync (or the piece of a per-recording sync) that holds recorder time `t`."""
function pg_sync_piece_2(sync, t)
    p = get(sync, "pieces", nothing)
    p isa AbstractVector && !isempty(p) || return sync
    i = searchsortedlast([Float64(q["recorder_start_s"]) for q in p], t)
    return p[clamp(i, 1, length(p))]
end

"""Global video time of recorder time `t` (one affine, or the piece that holds `t`)."""
pg_video_time_2(sync, t) = (q = pg_sync_piece_2(sync, t); Float64(q["offset_s"]) + Float64(q["scale"]) * t)

"""`pg_sync_uncertainty` of the piece that holds `t`."""
pg_sync_uncertainty_2(sync, t) = pg_sync_uncertainty(pg_sync_piece_2(sync, t), t)
