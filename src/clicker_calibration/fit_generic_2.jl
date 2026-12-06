# T29 (review group B, I03/I08/item 9): the fit protocol for rigs that are not the GoPro + D3 presets, and its
# label-free event gate. Plan: reviews/plans/calibrate-rig-generic-rigs-2026-12-01.md. The preregistration file
# calibration_records/preregistration/preregistration_generic_v1.json holds `constrained_v2_protocol_generic_v1()`
# verbatim; the D3 presets keep protocol 6 (preregistration_v6.json) and acceptance_v1.
# Included after fit_v2_1.jl (uses its helpers at call time only). Definitions only; loading does no I/O.

const GENERIC_PROTOCOL_VERSION = "clicker-constrained-v2-protocol/generic-1.0"

"""
    constrained_v2_protocol_generic_v1() -> Dict{String,Any}

Protocol 6 (robust estimator, model ladder M0/M1, tail-guard selection, split, single held-out replay, deployment
refit) with the parts that were D3/GoPro-specific replaced for ANY rig: the rig's sound speed, the estimators the
rig has, focal bounds relative to the checkerboard lens, a gate from the rig's own geometry, the lens-family rule.
"""
function constrained_v2_protocol_generic_v1()
    P = constrained_v2_protocol_v6()
    P["version"] = GENERIC_PROTOCOL_VERSION
    P["generic"] = Dict{String,Any}(
        "applies_to" => "every rig fitted with fit_constrained_v2_1_session under this file: the driver's default for every rig " *
            "that is not a GoPro + D3 preset (gopro_d3_A, gopro_d3_B). The presets keep protocol 6 (preregistration_v6.json) and acceptance_v1.",
        "sound_speed" => Dict{String,Any}(
            "rule" => "c_fit = the speed measured for the calibration take (fit config sound_speed_m_s), else the rig's sound_speed_m_s, " *
                "else the site default CLICKER_SITE_SOUND_SPEED_M_S (1530 m/s); fixed, not fitted; recorded in the profile provenance. " *
                "The protocol-6 value sound_speed_m_s (1530) and c_sensitivity_m_s are not used. Deployment speed stays configurable per run.",
            "c_sensitivity_relative" => [-0.02, 0.0, 0.02],
            "c_sensitivity_rule" => "descriptive refits at c_fit*(1-0.02), c_fit, c_fit*(1+0.02)"),
        "estimators" => Dict{String,Any}(
            "rule" => "gcc (GCC-PHAT of every sensor against the rig's reference sensor, written by preparation for any array) is always a " *
                "candidate; srp only when estimator_review.csv holds srp rows for every eligible event with at least one valid row " *
                "(today: the D3 triangle). candidates_in_order of protocol 6 restricted to the available estimators.",
            "candidates_in_order" => ["M0/gcc", "M0/srp", "M1/gcc", "M1/srp"]),
        "model_ladder" => Dict{String,Any}(
            "candidates" => ["M0", "M1"], "diagnostics_only" => ["M2", "M3"],
            "M1_focal_scale" => "every focal length of the checkerboard lens multiplied by one factor (pinhole/brown_conrady: fx, fy; " *
                "fisheye: fx, fy; superview/superview2d: the inner fx, fy)",
            "focal_scale_bounds" => [0.8, 1.25],
            "focal_scale_bounds_rule" => "the M1 focal factor is searched in [0.8, 1.25] times the checkerboard lens (replaces protocol 6's " *
                "GoPro field-of-view bounds hfov_bounds_deg 60-100, which exclude narrow lenses)",
            "lens_families_fitted" => ["pinhole", "brown_conrady", "fisheye", "superview", "superview2d"]),
        "held_out_rule" => "unchanged from protocol 6: split.json fixed from recording time before sealing (30-s blocks, block mod 5 == 4 " *
            "held out, 2-s purge at block edges); selection on training blocks only; one held-out replay after the selection is " *
            "written; deployment refit on all eligible events",
        "event_gate" => Dict{String,Any}(
            "rule" => "label-free, applied to the eligible population before selection (primary result = gated, as protocol 5). " *
                "An event passes when (a) its GCC delays (events.csv gcc_d1..gcc_dN) give a valid far-field direction for the rig's " *
                "array at c_fit; (b) |gcc_closure_samples| < closure_threshold_samples (GCC pair closure: the D3 triplet closure, or for " *
                "any other array the signed largest |tau_ij - (d_i - d_j)| over the non-reference sensor pairs, tau_ij = the direct " *
                "GCC delay between sensors i and j; non-finite fails); (c) when the array has redundancy (planar with N >= 4, or " *
                "non-planar), the RMS delay misfit of that unit direction (click_quality residual_s * fs) <= residual_threshold_samples; " *
                "(d) when the session has a partner rig (../cross_device_matches.csv), it was heard by that rig too.",
            "closure_threshold_samples" => 0.5, "residual_threshold_samples" => 1.0,
            "no_partner_rule" => "without cross_device_matches.csv only (a)-(c) apply; the report says so"),
        "uncalibrated_baseline" => "identity mounting through the checkerboard lens, rays at c_fit",
        "lens_family_selection" => Dict{String,Any}(
            "where" => "S2 (tools/checkerboard_intrinsics.py), before any clicker fit",
            "candidates" => "every variant of the tool: brown_conrady (pinhole k1 k2 p1 p2 k3), fisheye (Kannala-Brandt k1..k4), " *
                "superview (pinhole or fisheye inner, 2 or 3 remap terms), superview2d; fx != fy variants are comparison only; the " *
                "generic central camera is the floor, not a candidate",
            "score" => "pooled held-out RMS (px) over the within-session whole-clip folds",
            "rule" => "the simplest family whose score is within 5% of the best score; simplicity order brown_conrady < fisheye < " *
                "superview-pinhole < superview-fisheye < superview2d, then fewer intrinsics, then the lower score",
            "no_camera_rule" => "no camera name, make or model decides the family",
            "reported" => "every family's score and the choice in intrinsics.json (selection) and in the report"),
        "acceptance" => "acceptance_v1 rules unchanged",
        "image_circle" => "required only for a camera and mode known to have one (GoPro, stabilisation Off) or when S2 detected one")
    return P
end

const GENERIC_PROTOCOL_VERSION_2 = "clicker-constrained-v2-protocol/generic-2.0"

"""
    constrained_v2_protocol_generic_v2() -> Dict{String,Any}

T29 phase 2 amendment of generic-1 (preregistration_generic_v2.json, the default generic protocol from then on): for a
camera that is not a GoPro, the lens-family choice may also pick brown_conrady with fx != fy, under the same "simplest
within 5%" rule (fx = fy first, so the fx != fy variant is chosen only when the fx = fy one is not within 5% of the best).
Everything else is generic-1 unchanged.
"""
function constrained_v2_protocol_generic_v2()
    P = constrained_v2_protocol_generic_v1()
    P["version"] = GENERIC_PROTOCOL_VERSION_2
    G = P["generic"]
    G["amends"] = "generic-1 (preregistration_generic_v1.json): only lens_family_selection changes (non-GoPro cameras may get " *
        "brown_conrady with fx != fy); generic-1 stays valid for fits declared under it"
    L = G["lens_family_selection"]
    L["candidates"] = "every variant of the tool: brown_conrady (pinhole k1 k2 p1 p2 k3) with fx = fy and, for a camera that is not " *
        "a GoPro, also with fx != fy; fisheye (Kannala-Brandt k1..k4); superview (pinhole or fisheye inner, 2 or 3 remap terms); " *
        "superview2d. fisheye fx != fy is comparison only, and so is brown_conrady fx != fy for a GoPro; the generic central " *
        "camera is the floor, not a candidate"
    L["gopro_rule"] = "a GoPro camera = the board clips carry GoPro GPMF metadata (CASN or ZFOV); metadata, not a camera name"
    L["rule"] = "the simplest family whose score is within 5% of the best score; simplicity order brown_conrady (fx = fy) < " *
        "brown_conrady (fx != fy, non-GoPro only) < fisheye < superview-pinhole < superview-fisheye < superview2d, then fewer " *
        "intrinsics, then the lower score. So fx = fy is kept whenever it is within 5% of the best; fx != fy is chosen only when " *
        "it is clearly better (the fx = fy variant more than 5% worse than the best) and itself within 5% of the best"
    L["contract_family"] = "brown_conrady fx != fy is written as the contract family brown_conrady (fx and fy kept apart); the " *
        "M1 focal factor scales fx and fy together"
    return P
end

const GENERIC_PROTOCOL_VERSION_3 = "clicker-constrained-v2-protocol/generic-3.0"
const GENERIC_CLOSURE_THRESHOLD_S_3 = 0.5 / 192000        # 0.5 sample at the D3 presets' 192 kHz = 2.604 us

"""
    constrained_v2_protocol_generic_v3() -> Dict{String,Any}

T29 phase 2 amendment of generic-2 (preregistration_generic_v3.json, the default generic protocol from then on): the
GCC pair-closure gate is a TIME, |closure| < 0.5/192000 s (2.6 us, 0.5 sample at the 192 kHz of the GoPro + D3 presets),
so it is as strict physically at any sample rate (a threshold of 0.5 SAMPLE is 1 us at the old device's 500 kHz).
Everything else is generic-2 unchanged (the residual threshold stays 1 sample; it applies only to arrays with
redundancy). The D3 presets keep protocol 6.
"""
function constrained_v2_protocol_generic_v3()
    P = constrained_v2_protocol_generic_v2()
    P["version"] = GENERIC_PROTOCOL_VERSION_3
    G = P["generic"]
    G["amends"] = "generic-2 (preregistration_generic_v2.json, itself amending generic-1): only the closure threshold of " *
        "event_gate changes, from 0.5 sample to 0.5/192000 s; generic-1 and generic-2 stay valid for fits declared under them"
    E = G["event_gate"]
    delete!(E, "closure_threshold_samples")
    E["closure_threshold_s"] = GENERIC_CLOSURE_THRESHOLD_S_3
    E["closure_threshold_rule"] = "|gcc_closure_samples| / fs < closure_threshold_s (0.5/192000 s = 2.604 us: 0.5 sample at the " *
        "GoPro + D3 presets' 192 kHz, the same physical strictness at any sample rate); non-finite fails"
    E["rule"] = replace(E["rule"], "|gcc_closure_samples| < closure_threshold_samples" => "|gcc_closure_samples| / fs < closure_threshold_s")
    E["residual_threshold_note"] = "residual_threshold_samples stays in samples (1 sample); it applies only to planar arrays " *
        "with N >= 4 and to non-planar arrays"
    return P
end

const GENERIC_PROTOCOL_VERSION_4 = "clicker-constrained-v2-protocol/generic-4.0"

"""
    constrained_v2_protocol_generic_v4() -> Dict{String,Any}

T29 v4 amendment of generic-3 (preregistration_generic_v4.json): (1) a rig whose sync is a sync tone is prepared with
the bursts timed by a matched filter (sync.timing "matched_filter"); (2) a rig that declares the picture lag of its
camera (camera.video_lag_s with video_lag_sd_s, an independent measurement) has the lag estimated from the clicker's
TRAINING blocks on a fixed grid with a fixed robust criterion; the declared value is a check: an estimate outside it
± 3 sd, or no estimate, falls back to the declared value and makes the profile provisional. Both values are recorded
in the profile, which the runtime uses. Everything else is generic-3 unchanged; the D3 presets keep protocol 6.
"""
function constrained_v2_protocol_generic_v4()
    P = constrained_v2_protocol_generic_v3()
    P["version"] = GENERIC_PROTOCOL_VERSION_4
    G = P["generic"]
    G["amends"] = "generic-3 (preregistration_generic_v3.json, amending generic-2 and generic-1): adds the sync-burst timing rule " *
        "and the video-lag estimate (below) and their two acceptance criteria; nothing else changes. Fits declared under " *
        "generic-1, -2 or -3 stay valid"
    G["sync_tone_timing"] = Dict{String,Any}(
        "applies_to" => "rigs whose sync.method is sync_tone",
        "rule" => "preparation times the start burst (band_hz) and the end burst (end_band_hz) with a matched filter: an ideal " *
            "Hann-windowed complex tone whose frequency (phase slope) and length (2 x FWHM of the band envelope) are fitted on the " *
            "recorder's sync channel; the recorder time is that filter's peak on the recorder channel, the camera time its peak in the " *
            "camera sound, with the camera-sound time axis from the decoded audio-frame timestamps; 20 kHz analysis, band-pass +-150 Hz " *
            "around the band's centre (Butterworth 4, zero phase); start burst searched in the first 30 s and the end burst in the last " *
            "90 s of the recorder file; the camera burst within +-30 s; a burst counts when its recorder envelope peak is >= 30 x the " *
            "median, its length 0.15-0.40 s, its frequency within 15 Hz of the band centre, and in the camera sound matched-filter peak " *
            ">= 8 x the median and >= 2.5 x the second peak (> 0.2 s away). Port of scripts/flac_video_sync_drift.py (commit 62efea7).",
        "drift" => "start and end burst give the pair's drift; a pair without an end burst takes the drift measured on the other pairs " *
            "of the same session (per-recording sync, T29 phase 2 rule unchanged); a drift is never taken from another session",
        "check_at_fit" => "the fit refuses a sync_tone session whose synchronization.json was not timed with the matched filter")
    G["video_lag"] = Dict{String,Any}(
        "definition" => "picture time minus camera-audio time (s): a sound heard by the camera at camera-audio time t is seen in the " *
            "frame shown at t + video_lag_s",
        "applies_to" => "rigs that declare camera.video_lag_s AND camera.video_lag_sd_s (the prior: an independent measurement, " *
            "camera.video_lag_source). Other rigs: no estimate; frames, fit and profile exactly as generic-3 (lag 0 unless declared, " *
            "a declared lag without sd is used as given and recorded)",
        "preparation" => "every click is mapped to the frame shown at its camera-audio time + the rig's declared lag (the prior); " *
            "the reviewed marks of those frames are the fit's labels, as in generic-3. The estimate does not move frames or labels",
        "estimation_data" => "TRAINING events only (split.json train_event_ids) that pass the event gate. Track = the reviewed marks " *
            "with visibility visible of frames that NO held-out event uses, per video file, at the frames' global PTS (frames.csv " *
            "video_global_time_s). Camera-audio time of an event = events.csv video_global_time_s minus the lag preparation used " *
            "(session.json video_lag.video_lag_s)",
        "grid_s" => Dict{String,Any}("from" => 0.0, "to" => 0.40, "step" => 0.01),
        "label_at_lag" => "for grid lag L the event's picture time is tau = t_audio + L; its label is the mark of a track frame at tau " *
            "(|PTS - tau| < 1e-6 s) or the linear interpolation in time between the last track frame before tau and the first after it, " *
            "when they are of the same video and at most 0.5 s apart; the event set is the events with a label at EVERY grid lag and a " *
            "valid acoustic direction (same set for all L)",
        "criterion" => "for each L: label rays through the checkerboard lens prior (the uncalibrated baseline's lens) and the events' " *
            "array-frame directions from their gcc delays at c_fit; the array-to-camera rotation R(L) minimising the sum of angles " *
            "(iteratively reweighted Kabsch from the least-squares Kabsch, weights 1/max(angle, 0.1 deg), 50 iterations); C(L) = " *
            "median angle (deg) between R(L) u_i and the label ray",
        "estimate" => "L_hat = the grid lag with the smallest C(L); ties (within 1e-9 deg) go to the lag nearest the prior",
        "min_events" => 20,
        "check" => "used lag = L_hat when |L_hat - prior| <= 3 x prior sd; otherwise, or with fewer than min_events events, the " *
            "used lag is the prior and the profile is provisional",
        "frame_rule" => "when |used lag - lag of preparation| > one frame interval (median difference of the session's frame PTS), the " *
            "profile is provisional and the next step is to prepare the session again with the used lag and review it again",
        "recorded" => "report.json metrics.video_lag and the profile's timing block: video_lag_s (the used lag, what the runtime " *
            "applies), video_lag_sd_s (the prior sd), the prior (value, sd, source), the estimate (L_hat, C(L) on the grid, n events), " *
            "the check, the lag of preparation, the frame rule",
        "heldout" => "no held-out event, frame or mark enters the estimate; the held-out replay uses the frames of preparation like " *
            "every other event")
    G["acceptance"] = "acceptance_v1 rules plus two criteria that can only make a profile provisional: video_lag_check (the " *
        "estimate fell back to the prior) and video_lag_frames (the used lag is more than one frame from the lag of preparation)"
    return P
end

"""`:d3` for a protocol of versions 1-6 (the D3 presets), `:generic` for the generic protocols (generic-1 to -4);
an error otherwise."""
function _cf21_protocol_kind(P)
    P in _cf_known_protocols() && return :d3
    any(f -> P == _cf_json_normal(f()), (constrained_v2_protocol_generic_v1, constrained_v2_protocol_generic_v2,
        constrained_v2_protocol_generic_v3, constrained_v2_protocol_generic_v4)) && return :generic
    error("The fit protocol in the preregistration file is not a known protocol (versions 1-6, $(GENERIC_PROTOCOL_VERSION), " *
        "$(GENERIC_PROTOCOL_VERSION_2), $(GENERIC_PROTOCOL_VERSION_3) or $(GENERIC_PROTOCOL_VERSION_4)).")
end

"""The closure threshold of a generic `event_gate` in samples at `fs`: closure_threshold_s x fs (generic-3), else
closure_threshold_samples (generic-1, -2)."""
_cf21_closure_threshold_samples(spec, fs) = haskey(spec, "closure_threshold_s") ? Float64(spec["closure_threshold_s"]) * Float64(fs) :
    Float64(spec["closure_threshold_samples"])

"""
    preregister_generic_v4(path; declared_before, disclosures=String[], reason) -> Dict

Write the generic-4 preregistration (`constrained_v2_protocol_generic_v4()` plus the declaration). An identical existing
file is returned unchanged; a different one is refused.
"""
function preregister_generic_v4(path::AbstractString; declared_before::AbstractString, reason::AbstractString, disclosures::AbstractVector=String[])
    protocol = _cf_json_normal(constrained_v2_protocol_generic_v4())
    if isfile(path)
        existing = read_json(path)
        get(existing, "protocol", nothing) == protocol || error("$path exists with a different protocol; declare a new file")
        return existing
    end
    record = Dict{String,Any}("schema_version" => "clicker-constrained-v2-preregistration/generic-4.0", "id" => "preregistration_generic_v4",
        "protocol_version" => "generic-4", "amends" => "preregistration_generic_v3.json",
        "declared_at_utc" => string(Dates.now(Dates.UTC)) * "Z", "declared_before" => String(declared_before),
        "reason" => String(reason), "disclosures" => collect(disclosures), "protocol" => protocol,
        "keeps" => "the D3 presets keep preregistration_v6.json (protocol 6), preregistration_v7.json (outlier study) and acceptance_v1.json; " *
            "fits declared under preregistration_generic_v1.json, _v2.json or _v3.json stay valid",
        "constrained_fit_source_sha256_at_declaration" => sha256_file(joinpath(@__DIR__, "constrained_fit.jl")),
        "fit_generic_source_sha256_at_declaration" => sha256_file(@__FILE__),
        "sync_generic_source_sha256_at_declaration" => sha256_file(joinpath(@__DIR__, "sync_generic_2.jl")))
    write_json(path, record)
    return record
end

"""
    preregister_generic_v3(path; declared_before, disclosures=String[], reason) -> Dict

Write the generic-3 preregistration (`constrained_v2_protocol_generic_v3()` plus the declaration). An identical existing
file is returned unchanged; a different one is refused.
"""
function preregister_generic_v3(path::AbstractString; declared_before::AbstractString, reason::AbstractString, disclosures::AbstractVector=String[])
    protocol = _cf_json_normal(constrained_v2_protocol_generic_v3())
    if isfile(path)
        existing = read_json(path)
        get(existing, "protocol", nothing) == protocol || error("$path exists with a different protocol; declare a new file")
        return existing
    end
    record = Dict{String,Any}("schema_version" => "clicker-constrained-v2-preregistration/generic-3.0", "id" => "preregistration_generic_v3",
        "protocol_version" => "generic-3", "amends" => "preregistration_generic_v2.json",
        "declared_at_utc" => string(Dates.now(Dates.UTC)) * "Z", "declared_before" => String(declared_before),
        "reason" => String(reason), "disclosures" => collect(disclosures), "protocol" => protocol,
        "keeps" => "the D3 presets keep preregistration_v6.json (protocol 6), preregistration_v7.json (outlier study) and acceptance_v1.json; " *
            "fits declared under preregistration_generic_v1.json or _v2.json stay valid",
        "constrained_fit_source_sha256_at_declaration" => sha256_file(joinpath(@__DIR__, "constrained_fit.jl")),
        "fit_generic_source_sha256_at_declaration" => sha256_file(@__FILE__))
    write_json(path, record)
    return record
end

"""
    preregister_generic_v2(path; declared_before, disclosures=String[], reason) -> Dict

Write the generic-2 preregistration (`constrained_v2_protocol_generic_v2()` plus the declaration). An identical existing
file is returned unchanged; a different one is refused.
"""
function preregister_generic_v2(path::AbstractString; declared_before::AbstractString, reason::AbstractString, disclosures::AbstractVector=String[])
    protocol = _cf_json_normal(constrained_v2_protocol_generic_v2())
    if isfile(path)
        existing = read_json(path)
        get(existing, "protocol", nothing) == protocol || error("$path exists with a different protocol; declare a new file")
        return existing
    end
    record = Dict{String,Any}("schema_version" => "clicker-constrained-v2-preregistration/generic-2.0", "id" => "preregistration_generic_v2",
        "protocol_version" => "generic-2", "amends" => "preregistration_generic_v1.json",
        "declared_at_utc" => string(Dates.now(Dates.UTC)) * "Z", "declared_before" => String(declared_before),
        "reason" => String(reason), "disclosures" => collect(disclosures), "protocol" => protocol,
        "keeps" => "the D3 presets keep preregistration_v6.json (protocol 6), preregistration_v7.json (outlier study) and acceptance_v1.json; " *
            "fits declared under preregistration_generic_v1.json stay valid",
        "constrained_fit_source_sha256_at_declaration" => sha256_file(joinpath(@__DIR__, "constrained_fit.jl")),
        "fit_generic_source_sha256_at_declaration" => sha256_file(@__FILE__))
    write_json(path, record)
    return record
end

"""
    preregister_generic_v1(path; declared_before, disclosures=String[], reason) -> Dict

Write the generic preregistration (`constrained_v2_protocol_generic_v1()` plus the declaration). An identical existing
file is returned unchanged; a different one is refused.
"""
function preregister_generic_v1(path::AbstractString; declared_before::AbstractString, reason::AbstractString, disclosures::AbstractVector=String[])
    protocol = _cf_json_normal(constrained_v2_protocol_generic_v1())
    if isfile(path)
        existing = read_json(path)
        get(existing, "protocol", nothing) == protocol || error("$path exists with a different protocol; declare a new file")
        return existing
    end
    record = Dict{String,Any}("schema_version" => "clicker-constrained-v2-preregistration/generic-1.0", "id" => "preregistration_generic_v1",
        "protocol_version" => "generic-1", "declared_at_utc" => string(Dates.now(Dates.UTC)) * "Z", "declared_before" => String(declared_before),
        "reason" => String(reason), "disclosures" => collect(disclosures), "protocol" => protocol,
        "keeps" => "the D3 presets keep preregistration_v6.json (protocol 6), preregistration_v7.json (outlier study) and acceptance_v1.json",
        "constrained_fit_source_sha256_at_declaration" => sha256_file(joinpath(@__DIR__, "constrained_fit.jl")),
        "fit_generic_source_sha256_at_declaration" => sha256_file(@__FILE__))
    write_json(path, record)
    return record
end

"""The sound speed of a generic fit and where it came from: the measured value, else the rig's, else the site default."""
function _cf21_fit_sound_speed(rig, measured)
    measured !== nothing && return (Float64(measured), "measured for the calibration take (fit config sound_speed_m_s)")
    c = get(rig, "sound_speed_m_s", nothing)
    c !== nothing && return (Float64(c), "rig.json sound_speed_m_s")
    return (Float64(CLICKER_SITE_SOUND_SPEED_M_S), "site default CLICKER_SITE_SOUND_SPEED_M_S")
end

"""Estimators the session has: gcc always; srp when estimator_review.csv holds srp rows with at least one valid."""
function _cf21_available_methods(dir)
    review = CSV.read(joinpath(dir, "estimator_review.csv"), DataFrame; stringtype=String)
    srp = review[review.method .== "srp", :]
    return nrow(srp) > 0 && any(x -> string(x) == "true", srp.estimator_valid) ? ("gcc", "srp") : ("gcc",)
end

"""A leave-block-out entry for an estimator the rig does not have: never finite, so never selected."""
_cf21_absent_lobo_entry() = (scores=Float64[], aggregate=NaN, folds=Any[], pooled_median=NaN, pooled_p90=NaN, pooled_within5=NaN, pooled_within10=NaN)

"""
Per-event pass/fail of the generic gate (protocol generic-1 `event_gate`): valid GCC direction at `c`, GCC pair closure,
the delay misfit where the array has redundancy, and the partner rig's match when one recorded the same session.
"""
function _cf21_generic_gate_mask(dir, events, rows, ids, am::ArrayModel, c, spec)
    N = length(am.ids)
    residual_thr = Float64(spec["residual_threshold_samples"])
    D = [_pf_number(hasproperty(events, Symbol("gcc_d$j")) ? events[r, Symbol("gcc_d$j")] : NaN) for r in rows, j in 1:N]
    fs = isempty(rows) ? 1.0 : Float64(events.fs[first(rows)])
    closure_thr = _cf21_closure_threshold_samples(spec, fs)           # generic-3: a time, in samples at this fs
    q = isempty(rows) ? nothing : click_quality(am, D; c=c, fs=fs)
    direction_ok = q === nothing ? Bool[] : [s == "ok" for s in q.status]
    closure = [hasproperty(events, :gcc_closure_samples) ? _pf_number(events.gcc_closure_samples[r]) : NaN for r in rows]
    pass_closure = [isfinite(x) && abs(x) < closure_thr for x in closure]
    informative = (am.kind === :planar ? N >= 4 : true)
    residual = q === nothing ? Float64[] : q.residual_s .* fs
    pass_residual = informative ? [isfinite(r) && r <= residual_thr for r in residual] : trues(length(rows))
    matches = joinpath(dirname(abspath(dir)), "cross_device_matches.csv")
    pass_match = trues(length(rows)); source = nothing; rule = "direction_closure_residual_no_partner_rig"
    if isfile(matches)
        table = CSV.read(matches, DataFrame; stringtype=String)
        own = Set(_pf_text.(events.event_id))
        col = findfirst(c_ -> c_ in names(table) && !isempty(intersect(own, Set(_pf_text.(table[!, c_])))), ["event_id_a", "event_id_b"])
        if col !== nothing
            matched = Set(_pf_text.(table[!, ["event_id_a", "event_id_b"][col]]))
            pass_match = [id in matched for id in ids]; rule = "direction_closure_residual_and_cross_device_match"
            source = Dict("path" => matches, "sha256" => sha256_file(matches), "column" => ["event_id_a", "event_id_b"][col])
        end
    end
    return (pass=direction_ok .& pass_closure .& pass_residual .& pass_match, closure_thr=closure_thr, direction_ok=direction_ok, pass_closure=pass_closure,
        pass_residual=pass_residual, pass_match=pass_match, closure=closure, residual=residual, informative=informative, rule=rule, matches=source)
end

"""`_cf_apply_event_gate` with the generic gate (same outputs and report keys, plus the generic counts)."""
function _cf21_apply_generic_gate(obs, loaded, events, am, c, spec; protocol_version=GENERIC_PROTOCOL_VERSION)
    ids = obs["gcc"].event_id; rows = obs["gcc"].event_row
    g = _cf21_generic_gate_mask(loaded.dir, events, rows, ids, am, c, spec)
    keep = findall(g.pass); train_set = Set(ids[loaded.train]); held_set = Set(ids[loaded.heldout])
    gated = Dict(m => _cf_take(obs[m], keep) for m in keys(obs)); kept = gated["gcc"].event_id
    train = findall(in(train_set), kept); heldout = findall(in(held_set), kept)
    loaded = merge(loaded, (train=train, heldout=heldout, train_blocks=sort(unique(gated["gcc"].block[train]))))
    report = Dict{String,Any}("rule" => g.rule, "protocol" => protocol_version,
        "closure_threshold_samples" => g.closure_thr, "closure_threshold_s" => get(spec, "closure_threshold_s", nothing),
        "residual_threshold_samples" => spec["residual_threshold_samples"],
        "residual_applies" => g.informative, "sound_speed_m_s" => c, "matches" => g.matches,
        "n_eligible" => length(ids), "n_pass" => length(keep), "n_fail_direction" => count(.!g.direction_ok),
        "n_fail_closure" => count(.!g.pass_closure), "n_fail_residual" => count(.!g.pass_residual), "n_fail_match" => count(.!g.pass_match),
        "n_train_pass" => length(train), "n_heldout_pass" => length(heldout), "n_train_eligible" => length(train_set),
        "n_heldout_eligible" => length(held_set), "label_free" => true)
    return gated, loaded, report
end

"""
I05: is an image circle required? Only for a camera and mode known to have one: a GoPro (GPMF identity or ZFOV in
the session or the lens prior) in stabilisation Off. A circle that S2 detected is in the prior anyway.
"""
function _cf21_needs_image_circle(session, prior_json)
    gopro = get(session, "zfov_deg", nothing) isa Real || get(session, "CASN", nothing) isa AbstractString ||
        get(prior_json, "zfov_deg", nothing) isa Real
    off = string(get(session, "eis_mode", "")) in ("Off", "N/A") || string(get(prior_json, "eis_mode", "")) in ("Off", "N/A")
    return gopro && off
end

"""Where the session's stabilisation label came from (I05): GPMF, a container tag, or the default "assumed off"."""
function _cf21_stabilisation_source(session)
    s = get(session, "stabilisation_source", nothing)
    s isa AbstractString && return s
    s isa AbstractVector && !isempty(s) && return join(unique(string.(s)), "; ")
    (get(session, "zfov_deg", nothing) isa Real || get(session, "CASN", nothing) isa AbstractString) && return "gpmf EISA"
    return "unknown (not recorded by preparation)"
end

# ---- T29 v4: video lag (picture time minus camera-audio time) from the clicker's training blocks --------------------

"""The generic-4 `video_lag` block of a protocol, or `nothing` (earlier protocols, D3 presets)."""
_cf21_video_lag_spec(P) = get(get(P, "generic", Dict()), "video_lag", nothing)

"""generic-4: refuse a sync_tone session whose bursts were not timed with the matched filter (prepare it again)."""
function _cf21_check_sync_timing_2(dir, rig)
    get(get(rig, "sync", Dict()), "method", nothing) == "sync_tone" || return nothing
    s = read_json(joinpath(dir, "synchronization.json"))
    tones = Any[get(s, "tone", nothing); [get(p, "tone", nothing) for p in get(s, "pieces", Any[])]]
    tones = filter(t -> t isa AbstractDict, tones)
    !isempty(tones) && all(t -> get(t, "timing", nothing) == "matched_filter", tones) || error("This session's sync tones were " *
        "timed with the onset rule, but the fit protocol (generic-4) needs the matched filter. What to do: prepare the session again " *
        "(the rig's sync.timing is matched_filter by default; delete sync.timing \"onset\" if it is set).")
    return nothing
end

"""Rotation R (3x3) maximising sum(w .* dot(r_i, R u_i)) for unit columns U (array frame) and Rr (camera rays)."""
function _cf21_kabsch_2(U, Rr, w)
    F = svd(U * Diagonal(w) * Rr')
    d = sign(det(F.V * F.U')); d == 0 && (d = 1.0)
    return F.V * Diagonal([1.0, 1.0, d]) * F.U'
end
_cf21_angles_2(R, U, Rr) = [_cf_angle(R * U[:, i], Rr[:, i]) for i in axes(U, 2)]

"""generic-4 criterion: the rotation minimising the sum of angles (IRLS Kabsch, weights 1/max(angle, 0.1 deg), 50
iterations from the least-squares Kabsch); returns the angles (deg) of that rotation."""
function _cf21_robust_rotation_angles_2(U, Rr; iters=50, floor_deg=0.1)
    R = _cf21_kabsch_2(U, Rr, ones(size(U, 2)))
    for _ in 1:iters
        R = _cf21_kabsch_2(U, Rr, 1 ./ max.(_cf21_angles_2(R, U, Rr), deg2rad(floor_deg)))
    end
    return rad2deg.(_cf21_angles_2(R, U, Rr)), R
end

"""Linear interpolation of a (sorted times, x, y) track at `tau`: the mark at tau, or between the frames around tau
when at most `max_gap` apart; `nothing` otherwise."""
function _cf21_track_at_2(tr, tau; max_gap=0.5)
    t = tr.t; isempty(t) && return nothing
    j = searchsortedlast(t, tau)
    j >= 1 && abs(t[j] - tau) < 1e-6 && return (tr.x[j], tr.y[j])
    j < length(t) && abs(t[j+1] - tau) < 1e-6 && return (tr.x[j+1], tr.y[j+1])
    (j >= 1 && j < length(t) && t[j+1] - t[j] <= max_gap) || return nothing
    w = (tau - t[j]) / (t[j+1] - t[j])
    return ((1 - w) * tr.x[j] + w * tr.x[j+1], (1 - w) * tr.y[j] + w * tr.y[j+1])
end

"""
    _cf21_estimate_video_lag_2(dir, obs, train, events, base, spec; prior, prior_sd, prior_source, prep_lag) -> Dict

generic-4 `video_lag` (see the protocol text): the lag estimated on the TRAINING events `train` (indices into the gated
`obs` of the gcc estimator) from the reviewed track of frames no held-out event uses, the check against the prior and the
frame rule. `used_lag_s` is what the profile records for the runtime.
"""
function _cf21_estimate_video_lag_2(dir, obs, train, events, base, spec; prior, prior_sd, prior_source, prep_lag)
    split = read_json(joinpath(dir, "split.json"))
    held_ids = Set(_pf_text.(split["heldout_event_ids"]))
    held_frames = Set(_pf_text(events.frame_id[r]) for r in 1:nrow(events) if _pf_text(events.event_id[r]) in held_ids && !ismissing(events.frame_id[r]))
    frames = CSV.read(joinpath(dir, "frames.csv"), DataFrame; stringtype=String)
    ann = CSV.read(joinpath(dir, "annotations.csv"), DataFrame; stringtype=String)
    mark = Dict{String,Tuple{Float64,Float64}}()
    for r in eachrow(ann)
        string(r.visibility) == "visible" && !ismissing(r.x) && !ismissing(r.y) && (mark[string(r.frame_id)] = (Float64(r.x), Float64(r.y)))
    end
    tracks = Dict{String,Any}()
    for g in groupby(frames, :video_file)
        rows = [r for r in eachrow(g) if haskey(mark, string(r.frame_id)) && !(string(r.frame_id) in held_frames)]
        sort!(rows; by=r -> Float64(r.video_global_time_s))
        tracks[string(g.video_file[1])] = (t=[Float64(r.video_global_time_s) for r in rows], x=[mark[string(r.frame_id)][1] for r in rows],
            y=[mark[string(r.frame_id)][2] for r in rows])
    end
    gs = spec["grid_s"]; n_grid = round(Int, (Float64(gs["to"]) - Float64(gs["from"])) / Float64(gs["step"]))
    grid = [round(Float64(gs["from"]) + k * Float64(gs["step"]); digits=9) for k in 0:n_grid]
    keep = Int[]; rays = Matrix{Float64}[]
    for i in train
        obs.acoustic_valid[i] || continue
        r = obs.event_row[i]
        tr = get(tracks, string(events.video_file[r]), nothing); tr === nothing && continue
        t_audio = Float64(events.video_global_time_s[r]) - prep_lag
        labels = [_cf21_track_at_2(tr, t_audio + L) for L in grid]
        any(isnothing, labels) && continue
        R = zeros(3, length(grid)); ok = true
        for (k, (x, y)) in enumerate(labels)
            v, good = _cf_pixel_ray(base, x, y); good || (ok = false; break); R[:, k] = v
        end
        ok || continue
        push!(keep, i); push!(rays, R)
    end
    frame_interval = let v = read_json(joinpath(dir, "videos.json")); median(reduce(vcat, [diff(Float64.(x["pts"])) for x in v])) end
    out = Dict{String,Any}("rule" => "generic-4 video_lag", "prior" => Dict("video_lag_s" => prior, "video_lag_sd_s" => prior_sd, "source" => prior_source),
        "preparation_lag_s" => prep_lag, "grid_s" => grid, "n_training_events" => length(train), "n_events" => length(keep),
        "n_track_frames" => sum(length(t.t) for t in values(tracks); init=0), "min_events" => Int(spec["min_events"]),
        "check_bound_s" => 3 * prior_sd, "frame_interval_s" => frame_interval)
    if length(keep) < Int(spec["min_events"])
        merge!(out, Dict{String,Any}("status" => "not_estimable", "estimate_s" => nothing, "criterion_median_deg" => nothing,
            "within_check" => false, "fallback" => true, "used_lag_s" => prior))
    else
        U = obs.U[:, keep]
        C = [median(_cf21_robust_rotation_angles_2(U, reduce(hcat, [R[:, k] for R in rays]))[1]) for k in eachindex(grid)]
        best = minimum(C)
        cand = findall(c -> c <= best + 1e-9, C)
        k = cand[argmin(abs.(grid[cand] .- prior))]
        L = grid[k]; within = abs(L - prior) <= 3 * prior_sd + 1e-12
        merge!(out, Dict{String,Any}("status" => "estimated", "estimate_s" => L, "criterion_median_deg" => C,
            "criterion_at_estimate_deg" => C[k], "criterion_at_prior_grid_deg" => C[argmin(abs.(grid .- prior))],
            "at_grid_edge" => k == 1 || k == length(grid), "within_check" => within, "fallback" => !within, "used_lag_s" => within ? L : prior))
    end
    out["frames_off"] = abs(out["used_lag_s"] - prep_lag) > frame_interval + 1e-9
    return out
end

"""The profile's `timing` block (T29 v4) from the fit's video-lag result, or from the rig's declared lag alone."""
function _cf21_timing_block_2(video_lag, rig_lag_record)
    if video_lag !== nothing && get(video_lag, "status", "") in ("estimated", "not_estimable")
        return Dict{String,Any}("video_lag_s" => video_lag["used_lag_s"], "video_lag_sd_s" => video_lag["prior"]["video_lag_sd_s"],
            "definition" => "picture time minus camera-audio time (s); the runtime maps a click to the frame shown at camera-audio time + video_lag_s",
            "rule" => "generic-4 video_lag", "status" => video_lag["fallback"] ? "prior (estimate fell back)" : "estimated from the clicker training blocks",
            "prior" => video_lag["prior"], "estimate_s" => video_lag["estimate_s"], "n_events" => video_lag["n_events"],
            "within_check" => video_lag["within_check"], "preparation_lag_s" => video_lag["preparation_lag_s"], "frames_off" => video_lag["frames_off"])
    end
    rig_lag_record === nothing && return nothing
    return Dict{String,Any}("video_lag_s" => rig_lag_record["video_lag_s"], "video_lag_sd_s" => rig_lag_record["video_lag_sd_s"],
        "definition" => "picture time minus camera-audio time (s); the runtime maps a click to the frame shown at camera-audio time + video_lag_s",
        "rule" => "declared in the rig (not estimated)", "status" => "declared", "prior" => rig_lag_record)
end
