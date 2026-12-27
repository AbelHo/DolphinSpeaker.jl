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
const PG_TONE_TIMING_DEFAULT_2 = "matched_filter"  # T29 v4 (sync.timing); "onset" keeps the T29 phase-1 rule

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
    if pg_is_mat(path)
        from = start === nothing ? 1 : max(0, round(Int, start * fs)) + 1
        to = duration === nothing ? typemax(Int) : from + round(Int, duration * fs) - 1
        return vec(pg_read_mat(path, [channel], from, to))
    end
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
    # T29 v4: the bursts are timed with a matched filter unless the rig asks for the onset rule (sync.timing "onset")
    timing = string(get(spec, "timing", PG_TONE_TIMING_DEFAULT_2))
    timing in ("matched_filter", "onset") || throw(PGRefusal("tone_timing", "sync.timing must be \"matched_filter\" or \"onset\", not \"$timing\". " *
        "Correct it in the rig settings."))
    timing == "matched_filter" && return pg_sync_from_tone_mf_2(infos, videos, spec; prior=prior, ffmpeg=ffmpeg)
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
            piece["message"] = something(get(s, "message", nothing), "could not be lined up ($st)")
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

# ---- T29 v4: sync bursts timed with a matched filter -----------------------------------------------------------------
# Port of the core of scripts/flac_video_sync_drift.py (commit 62efea7): the old device feeds a 0.25 s Hann-windowed
# 3 kHz burst at the start and a 2 kHz burst ~27 s before the end to the camera's audio input and to one recorder
# channel. The camera audio is AC-coupled, clipped, AGC'd and carries 50 Hz hum whose harmonics sit on 2 and 3 kHz, so
# an onset threshold moves with the pre-filter; the matched filter does not. The template is an ideal Hann tone whose
# frequency and length are fitted on the clean recorder channel; the recorder time is the same filter on that channel.
# Camera-audio times come from the decoded audio-frame timestamps (gaps respected). Everything runs at 20 kHz.

const PG_MF_FS_2 = 20000
const PG_MF_DEFAULTS_2 = Dict{String,Any}("mf_band_halfwidth_hz" => 150.0, "start_window_s" => 30.0, "end_window_s" => 90.0,
    "min_tone_ratio" => 30.0, "tone_duration_s" => [0.15, 0.40], "tone_freq_tol_hz" => 15.0, "camera_search_s" => 30.0,
    "min_mf_snr" => 8.0, "min_mf_ratio" => 2.5, "faint_mf_snr" => 4.0, "faint_max_offset_s" => 5.0,
    "faint_max_drift_ppm" => 130.0)
_pg_mf_opt_2(spec, k) = something(get(spec, k, nothing), PG_MF_DEFAULTS_2[k])

_pg_mf_bp_2(x, fc, half) = filtfilt(digitalfilter(Bandpass(fc - half, fc + half; fs=PG_MF_FS_2), Butterworth(4)), Float64.(x))

function _pg_mf_parab_2(c, i)
    (i <= 1 || i >= length(c)) && return Float64(i)
    a, b, d = c[i-1], c[i], c[i+1]; den = a - 2b + d
    return i + (den != 0 ? 0.5 * (a - d) / den : 0.0)
end

"""Ideal Hann-windowed complex tone of length `T` s at `f0` Hz, sampled at 20 kHz (the matched-filter template)."""
function pg_mf_template_2(T, f0)
    n = round(Int, T * PG_MF_FS_2)
    tt = ((0:n-1) .- n / 2) ./ PG_MF_FS_2
    return hanning(n) .* cis.(2pi * f0 .* tt)
end

"""
    pg_mf_centre_2(x, tx0, t_exp, tm, half; tarr=nothing) -> (centre, peak, median, ratio)

|correlation| of `x` (starting at time `tx0`, uniform at 20 kHz unless `tarr` gives each sample's time) with the
complex template `tm` over `t_exp ± half`; the centre of the best match (parabolic peak), the peak, the median and
peak / second peak (> 0.2 s away). The centre is NaN when a timestamp gap lies inside the matched stretch.
"""
function pg_mf_centre_2(x, tx0, t_exp, tm, half; tarr=nothing)
    FS = PG_MF_FS_2; m = length(tm)
    if tarr === nothing
        i0 = max(round(Int, (t_exp - half - tx0) * FS), 0); i1 = min(round(Int, (t_exp + half - tx0) * FS), length(x))
    else
        i0 = searchsortedfirst(tarr, t_exp - half) - 1; i1 = searchsortedfirst(tarr, t_exp + half) - 1
    end
    i1 - i0 < m + 10 && return (NaN, 0.0, 1.0, 0.0)
    seg = ComplexF64.(view(x, i0+1:i1))
    c = abs.(conv(seg, reverse(conj.(tm)))[m:length(seg)])          # 'valid' correlation: sum_k x[n+k] conj(tm[k])
    k = argmax(c)
    far = abs.((1:length(c)) .- k) .> round(Int, 0.2 * FS)
    second = any(far) ? maximum(c[far]) : NaN
    pos = i0 + (_pg_mf_parab_2(c, k) - 1) + m / 2                    # 0-based sample position of the template centre
    if tarr === nothing
        centre = tx0 + pos / FS
    else
        j = i0 + k                                                   # 1-based first sample of the match
        uniform = abs((tarr[j+m-1] - tarr[j]) - (m - 1) / FS) < 0.002
        centre = uniform ? _pg_mf_interp_2(tarr, pos) : NaN
    end
    return (centre, c[k], median(c), second > 0 ? c[k] / second : Inf)
end

function _pg_mf_interp_2(tarr, pos)          # np.interp(pos, 0:len-1, tarr)
    i = clamp(floor(Int, pos), 0, length(tarr) - 2); w = pos - i
    return (1 - w) * tarr[i+1] + w * tarr[i+2]
end

"""
    pg_mf_find_burst_2(seg, ts0, fc, spec) -> NamedTuple (valid, why, t0, T, f0, ratio)

A Hann-windowed tone near `fc` Hz in the clean recorder segment `seg` (20 kHz, first sample at `ts0` s): band envelope
peak, its full width at half maximum (length = 2 x FWHM, centre = FWHM centre), frequency from the phase slope. Valid
when the peak is `min_tone_ratio` x the envelope median, the length within `tone_duration_s` and the frequency within
`tone_freq_tol_hz` of `fc`.
"""
function pg_mf_find_burst_2(seg, ts0, fc, spec)
    FS = PG_MF_FS_2
    out(; valid=false, why="", t0=NaN, T=NaN, f0=NaN, ratio=0.0) = (; valid, why, t0, T, f0, ratio)
    length(seg) < FS && return out(why="search window too short")
    an = hilbert(_pg_mf_bp_2(seg, fc, Float64(_pg_mf_opt_2(spec, "mf_band_halfwidth_hz"))))
    e = abs.(an)
    k0 = min(round(Int, 0.05FS), length(e) ÷ 10)   # resampling a channel with a DC level leaves a spike at both ends
    k = argmax(view(e, k0+1:length(e)-k0)) + k0
    e[k] > 0 || return out(why="the channel is silent in this band")
    ratio = e[k] / (median(e) + 1e-12)
    w = max(k - round(Int, 0.3FS), 1):min(k + round(Int, 0.3FS) - 1, length(e))
    t = ts0 .+ (w .- 1) ./ FS; ew = e[w]
    half = findall(>(0.5 * maximum(ew)), ew); fwhm = t[last(half)] - t[first(half)]
    m = findall(>(0.3 * maximum(ew)), ew)
    length(m) < 20 && return out(why="burst too short", ratio=ratio)
    ph = _pg_unwrap_2(angle.(an[w][m]))
    tm_ = t[m]; tb = tm_ .- mean(tm_)
    f0 = sum(tb .* (ph .- mean(ph))) / sum(tb .^ 2) / 2pi
    t0 = t[first(half)] + fwhm / 2; T = 2fwhm
    Tr = Float64.(_pg_mf_opt_2(spec, "tone_duration_s")); tol = Float64(_pg_mf_opt_2(spec, "tone_freq_tol_hz"))
    why = ratio < Float64(_pg_mf_opt_2(spec, "min_tone_ratio")) ? "envelope peak only $(round(ratio; digits=1))x its median" :
        !(Tr[1] <= T <= Tr[2]) ? "burst length $(round(T; digits=3)) s outside $(Tr[1])-$(Tr[2]) s" :
        abs(f0 - fc) > tol ? "frequency $(round(f0; digits=1)) Hz is not $(fc) Hz" : ""
    return out(valid=isempty(why), why=why, t0=t0, T=T, f0=f0, ratio=ratio)
end

function _pg_unwrap_2(p)
    q = copy(p)
    for i in 2:length(q)
        d = q[i] - q[i-1]; q[i] -= 2pi * round(d / 2pi)
    end
    return q
end

"""
    pg_camera_audio_2(path; ffmpeg) -> (; v, t0, tv, gaps)

The first audio track of a video, mono, resampled to 20 kHz, with every sample's container time: from the decoded
audio-frame timestamps (ffmpeg -copyts, ashowinfo). Regular timestamps: `tv = nothing`, sample i at `t0 + (i-1)/20000`.
"""
function pg_camera_audio_2(path; ffmpeg=pg_ffmpeg())
    cmd = Cmd(String[ffmpeg, "-hide_banner", "-v", "info", "-nostdin", "-nostats", "-copyts", "-i", path, "-map", "0:a:0", "-vn", "-sn", "-dn",
        "-af", "ashowinfo", "-ac", "1", "-f", "s16le", "-"])
    out = IOBuffer(); err = IOBuffer()
    ok = success(pipeline(cmd; stdout=out, stderr=err))
    bytes = take!(out); log_ = String(take!(err))
    ok && !isempty(bytes) || throw(PGRefusal("camera_audio", "The sound of $(basename(path)) could not be decoded. Check that the video file is complete."))
    x = Float64.(reinterpret(Int16, bytes[1:2*(length(bytes)÷2)])) ./ 32768
    rows = [(parse(Float64, m.captures[1]), parse(Int, m.captures[2])) for m in
        eachmatch(r"pts_time:\s*(-?[0-9.]+(?:e[-+]?[0-9]+)?).*?nb_samples:\s*([0-9]+)", log_)]
    isempty(rows) && throw(PGRefusal("camera_audio", "The sound of $(basename(path)) has no readable timestamps."))
    rate = let m = match(r"\brate:(\d+)\s+nb_samples", log_); m === nothing ? throw(PGRefusal("camera_audio", "The sound rate of $(basename(path)) is unknown.")) : parse(Int, m.captures[1]) end
    pts = first.(rows); ns = last.(rows)
    ok_ts = sum(ns) == length(x)
    v = resample(x, PG_MF_FS_2 // rate)
    starts = [0; cumsum(ns)[1:end-1]]
    regular = ok_ts && all(abs.(diff(pts) .- ns[1:end-1] ./ rate) .<= 1e-5)
    gaps = regular ? 0 : ok_ts ? count(abs.(diff(pts) .- ns[1:end-1] ./ rate) .> 1e-5) : -1
    if regular || !ok_ts
        return (; v, t0=pts[1], tv=nothing, gaps, rate)
    end
    idx = (0:length(v)-1) .* (rate / PG_MF_FS_2)
    k = clamp.(searchsortedlast.(Ref(starts), idx), 1, length(starts))
    tv = pts[k] .+ (idx .- starts[k]) ./ rate
    return (; v, t0=tv[1], tv, gaps, rate)
end

"""(segment, time of its first sample, per-sample times or nothing) of the camera audio between `lo` and `hi` s."""
function _pg_camera_cut_2(ca, lo, hi)
    FS = PG_MF_FS_2
    if ca.tv === nothing
        i0 = max(round(Int, (lo - ca.t0) * FS), 0); i1 = min(round(Int, (hi - ca.t0) * FS), length(ca.v))
        return view(ca.v, i0+1:max(i1, i0)), ca.t0 + i0 / FS, nothing
    end
    i0 = searchsortedfirst(ca.tv, lo) - 1; i1 = searchsortedfirst(ca.tv, hi) - 1
    seg_t = ca.tv[i0+1:i1]
    uniform = length(seg_t) > 2 && maximum(abs.(diff(seg_t) .- 1 / FS)) < 2e-5
    return view(ca.v, i0+1:i1), isempty(seg_t) ? lo : seg_t[1], uniform ? nothing : seg_t
end

"""One recorder channel between `lo` and `hi` s (file time), resampled to 20 kHz (zero delay); (signal, start time)."""
function _pg_recorder_window_2(info, ch, lo, hi; ffmpeg=pg_ffmpeg())
    lo = max(lo, 0.0); fs = Int(info["fs"])
    x = _pg_decode_channel_2(info["path"], ch, fs; ffmpeg=ffmpeg, start=lo, duration=hi - lo)
    return resample(x, PG_MF_FS_2 // fs), lo
end

"""
    pg_mf_time_burst_2(rec, rec_t0, ca, fc, burst, spec) -> Dict

Matched-filter times of one burst: on the recorder (±0.3 s around the burst found there) and in the camera audio
(±`camera_search_s` around the recorder time, in container time). `offset_s` = camera − recorder; `error` when the
camera audio does not match (window, timestamp gap, SNR < `min_mf_snr`, peak / second peak < `min_mf_ratio`).
"""
function pg_mf_time_burst_2(rec, rec_t0, ca, fc, b, spec)
    FS = PG_MF_FS_2; half = Float64(_pg_mf_opt_2(spec, "mf_band_halfwidth_hz"))
    tm = pg_mf_template_2(b.T, b.f0)
    i0 = max(round(Int, (b.t0 - 2 - rec_t0) * FS), 0); i1 = min(round(Int, (b.t0 + 2 - rec_t0) * FS), length(rec))
    xf = _pg_mf_bp_2(view(rec, i0+1:i1), fc, half)
    cf = pg_mf_centre_2(xf, rec_t0 + i0 / FS, b.t0, tm, 0.3)[1]
    search = Float64(_pg_mf_opt_2(spec, "camera_search_s"))
    vseg, tv0, tarr = _pg_camera_cut_2(ca, b.t0 - search - 1, b.t0 + search + 1)
    length(vseg) < 3FS && return Dict{String,Any}("error" => "no camera sound within $(search) s of the recorder's burst")
    xv = _pg_mf_bp_2(vseg, fc, half)
    cv, pk, med, ratio = pg_mf_centre_2(xv, tv0, b.t0, tm, search; tarr=tarr)
    isfinite(cv) || return Dict{String,Any}("error" => pk > 0 ? "a timestamp gap of the camera sound lies inside the burst" : "camera sound window too short")
    snr = pk / med
    d = Dict{String,Any}("t_recorder_s" => cf, "t_camera_s" => cv, "offset_s" => cv - cf, "mf_snr" => snr, "mf_peak_ratio" => ratio,
        "f0_hz" => b.f0, "length_s" => b.T, "recorder_peak_ratio" => b.ratio)
    (snr < Float64(_pg_mf_opt_2(spec, "min_mf_snr")) || ratio < Float64(_pg_mf_opt_2(spec, "min_mf_ratio"))) &&
        (d["error"] = "the burst does not stand out in the camera sound (matched-filter SNR $(round(snr; digits=1)), peak / second peak $(round(ratio; digits=2)))")
    return d
end

"""A burst below `min_mf_snr` that still stands alone: peak / second peak >= `min_mf_ratio`, SNR >= `faint_mf_snr` and
an offset within `faint_max_offset_s` (a chance peak can lie anywhere in ±`camera_search_s`)."""
_pg_mf_faint_2(d, spec) = haskey(d, "mf_peak_ratio") && d["mf_peak_ratio"] >= Float64(_pg_mf_opt_2(spec, "min_mf_ratio")) &&
    d["mf_snr"] >= Float64(_pg_mf_opt_2(spec, "faint_mf_snr")) && abs(d["offset_s"]) <= Float64(_pg_mf_opt_2(spec, "faint_max_offset_s"))

"""A start burst that was not accepted on its own but lies where the accepted end burst puts it: SNR >= `faint_mf_snr`
and the two offsets imply a clock drift within `faint_max_drift_ppm`."""
_pg_mf_agrees_2(s, e, spec) = haskey(s, "mf_snr") && s["mf_snr"] >= Float64(_pg_mf_opt_2(spec, "faint_mf_snr")) &&
    abs(e["offset_s"] - s["offset_s"]) <= 1e-6 * Float64(_pg_mf_opt_2(spec, "faint_max_drift_ppm")) * (e["t_recorder_s"] - s["t_recorder_s"])

"""
    pg_sync_from_tone_mf_2(infos, videos, spec; prior, ffmpeg) -> Dict

`pg_sync_from_tone_2` with matched-filter timing (rig sync.timing "matched_filter", the default since T29 v4): the start
burst (band `band_hz`, centre = its mid frequency) in the first `start_window_s` of the first recorder file and the end
burst (`end_band_hz`) in its last `end_window_s`, each timed in the camera sound of the first video. One or two marks
(t_recorder, t_video) with timing sd `tone_uncertainty_s` (default 2 ms) and the drift `prior`; an end burst that is
missing on either side leaves the start mark alone (the drift then comes from the prior). A start burst that is
missing on either side leaves the end mark alone; that end burst may be faint (`_pg_mf_faint_2`), and a start burst
that agrees with it still counts as a mark (`_pg_mf_agrees_2`). Status
`tone_not_found` with the start burst's plain message when neither burst can be used.
"""
function pg_sync_from_tone_mf_2(infos, videos, spec; prior, ffmpeg=pg_ffmpeg())
    ch = get(spec, "recorder_channel", nothing)
    ch isa Integer || throw(PGRefusal("tone_channel", "The sync tone needs the recorder channel that carries it (sync.recorder_channel in the rig settings)."))
    band = Tuple(Float64.(something(get(spec, "band_hz", nothing), collect(PG_TONE_BAND_2))))
    eband = get(spec, "end_band_hz", nothing)
    v = videos[1]; info = infos[1]
    tone = Dict{String,Any}("timing" => "matched_filter", "band_hz" => collect(band), "recorder_channel" => ch,
        "logic" => "matched filter with an ideal Hann tone fitted on the recorder channel (port of scripts/flac_video_sync_drift.py); " *
            "camera times from the decoded audio-frame timestamps")
    fail(msg) = Dict{String,Any}("method_id" => "sync_tone", "status" => "tone_not_found", "message" => msg, "tone" => tone)
    get(v, "has_audio", false) === true || return fail("The video $(basename(v["path"])) has no sound track, so the sync tone cannot be found in it. " *
        "Check that the tone cable goes into the camera, or mark a clap instead.")
    ch <= info["channels"] || throw(PGRefusal("tone_channel", "The sync tone is set on recorder channel $ch, but $(basename(info["path"])) has " *
        "only $(info["channels"]) channel(s). Correct the channel in the rig settings."))
    ca = pg_camera_audio_2(v["path"]; ffmpeg=ffmpeg)
    tone["camera_audio_rate_hz"] = ca.rate; tone["camera_timestamp_gaps"] = ca.gaps
    a0 = Float64(something(get(v, "audio_start_s", nothing), 0.0))          # container time of the chapter's audio start
    rec0 = Float64(get(info, "start_sample", 0)) / info["fs"]
    sw = Float64(_pg_mf_opt_2(spec, "start_window_s"))
    rec, rt0 = _pg_recorder_window_2(info, ch, 0.0, sw + 2; ffmpeg=ffmpeg)
    fc = (band[1] + band[2]) / 2
    bs = pg_mf_find_burst_2(view(rec, 1:min(length(rec), round(Int, sw * PG_MF_FS_2))), rt0, fc, spec)
    es = bs.valid ? pg_mf_time_burst_2(rec, rt0, ca, fc, bs, spec) : nothing
    es === nothing || (tone["start"] = Dict{String,Any}(k => v_ for (k, v_) in es))
    start_failure = !bs.valid ? "The start sync burst ($(round(Int, fc)) Hz) was not found on recorder channel $ch in the first $(sw) s of " *
            "$(basename(info["path"])) ($(bs.why)). Check the channel and the band in the rig settings, or mark a clap instead." :
        haskey(es, "error") ? "The start sync burst was found on the recorder but not in the sound of $(basename(v["path"])): " *
            "$(es["error"]). Check that the tone cable goes into the camera, or mark a clap instead." : nothing
    vid(tc) = _pg_bases(videos)[1] + tc - a0
    anchors = Tuple{Float64,Float64}[]
    if start_failure === nothing
        push!(anchors, (rec0 + es["t_recorder_s"], vid(es["t_camera_s"])))
        tone["t_recorder_s"] = rec0 + es["t_recorder_s"]; tone["t_camera_audio_s"] = es["t_camera_s"]
    end
    if eband !== nothing
        eb = Tuple(Float64.(eband)); efc = (eb[1] + eb[2]) / 2
        T = Float64(info["duration_s"]); ew = Float64(_pg_mf_opt_2(spec, "end_window_s"))
        rep = Dict{String,Any}("band_hz" => collect(eb))
        lo = max(T - ew - 2, 0.0)
        rec_e, rte = _pg_recorder_window_2(info, ch, lo, T; ffmpeg=ffmpeg)
        k0 = max(round(Int, (T - ew - rte) * PG_MF_FS_2), 0)
        be = pg_mf_find_burst_2(view(rec_e, k0+1:length(rec_e)), rte + k0 / PG_MF_FS_2, efc, spec)
        if !be.valid
            rep["status"] = "not found on the recorder channel ($(be.why))"
        else
            ee = pg_mf_time_burst_2(rec_e, rte, ca, efc, be, spec)
            if start_failure !== nothing && haskey(ee, "error") && _pg_mf_faint_2(ee, spec)
                delete!(ee, "error"); ee["faint"] = true
            end
            merge!(rep, Dict{String,Any}(k => v_ for (k, v_) in ee))
            if haskey(ee, "error")
                rep["status"] = "not matched in the camera sound ($(ee["error"]))"
            else
                rep["status"] = "found"
                push!(anchors, (rec0 + ee["t_recorder_s"], vid(ee["t_camera_s"])))
                if start_failure !== nothing && es !== nothing && _pg_mf_agrees_2(es, ee, spec)
                    delete!(es, "error"); es["faint"] = true; tone["start"] = copy(es)
                    pushfirst!(anchors, (rec0 + es["t_recorder_s"], vid(es["t_camera_s"])))
                    tone["t_recorder_s"] = rec0 + es["t_recorder_s"]; tone["t_camera_audio_s"] = es["t_camera_s"]
                    start_failure = nothing
                end
                if start_failure === nothing
                    rep["drift_ppm_from_tones"] = 1e6 * (ee["offset_s"] - es["offset_s"]) / (ee["t_recorder_s"] - es["t_recorder_s"])
                else
                    tone["start_not_used"] = start_failure
                    tone["t_recorder_s"] = rec0 + ee["t_recorder_s"]; tone["t_camera_audio_s"] = ee["t_camera_s"]
                end
            end
        end
        tone["end_tone"] = rep
    end
    isempty(anchors) && return fail(start_failure)
    _pg_manual_sync_2("sync_tone", anchors, infos, videos; sigma_s=Float64(get(spec, "tone_uncertainty_s", 0.002)), prior=prior,
        extra=Dict{String,Any}("tone" => tone, "method" => length(anchors) == 2 ?
            "sync bursts (start and end) timed with a matched filter in the camera sound and on a recorder channel: offset and drift measured, with a drift prior" :
            start_failure !== nothing ? "end sync burst only (the start burst could not be used), timed with a matched filter, with a drift prior" :
            "sync burst timed with a matched filter in the camera sound and on a recorder channel, with a drift prior"))
end
