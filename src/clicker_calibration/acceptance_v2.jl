# Acceptance of a candidate clicker-calibration profile (T17). Pre-registered rules:
# calibration_records/preregistration/acceptance_v1.json (+ .md). Reads one fit directory and writes acceptance.json.
# Included inside ClickerCalibration (needs read_json, write_json, sha256_file, CSV, DataFrames, Statistics,
# LinearAlgebra, Dates). Definitions only; loading does no I/O.

const CLICKER_ACCEPTANCE_SCHEMA = "clicker-acceptance/1.0"
const CLICKER_ACCEPTANCE_REGIONS = ("top_left", "top_centre", "top_right", "mid_left", "centre", "mid_right",
    "bottom_left", "bottom_centre", "bottom_right")

default_acceptance_preregistration_v2() =
    normpath(joinpath(@__DIR__, "..", "..", "calibration_records", "preregistration", "acceptance_v1.json"))

_acc_region_text(r) = replace(replace(string(r), "_" => " "), "mid " => "middle ")
_acc_list(xs) = isempty(xs) ? "none" : join(xs, ", ")
_acc_num(x) = x isa Real && isfinite(x) ? Float64(x) : nothing
_acc_fmt(x) = x === nothing ? "unknown" : string(round(x; digits=2))
_acc_get(d, keys...) = (for k in keys; (d isa AbstractDict && haskey(d, k)) || return nothing; d = d[k]; end; d)

function _acc_criterion(id, title; result, value=nothing, threshold=nothing, detail="", reason=nothing, action=nothing,
        source=nothing, warnings=String[])
    result in ("pass", "fail", "not_applicable", "missing_input") || error("bad acceptance result $result")
    return Dict{String,Any}("id" => id, "title" => title, "result" => result, "value" => value, "threshold" => threshold,
        "detail" => detail, "reason" => reason, "action" => action, "source" => source, "warnings" => warnings)
end

_acc_missing(id, title, what) = _acc_criterion(id, title; result="missing_input", detail=what,
    reason="The check \"$title\" could not be made: $what.",
    action="Run the calibration fit again (the fit results are incomplete), then repeat the acceptance step.")

"""Camera key of a profile or intrinsics file (contract 2.1 §2.1): GPMF CASN, else container serial, else make|model|name."""
function _acc_camera_key(d)
    id = get(d, "camera_identity", nothing)
    id isa AbstractDict || return nothing
    for k in ("CASN", "casn")
        v = _v21_str(get(id, k, nothing)); v === nothing || return v
    end
    # T29/I06: the canonical key camera_key_2_1 (GPMF CASN, else serial, else make|model|camera name, empty slots kept),
    # the same function the fit, install and runtime selection use; a board file of a camera without a serial carries the
    # rig's camera name (the driver passes the clips' identity to the lens tool)
    return camera_key_2_1(Dict{String,Any}(string(k) => v for (k, v) in id if !(string(k) in ("CASN", "casn"))))
end

"""Path of the intrinsics.json named in `lens.source` ("<path> sha256:<hex>"), or nothing."""
function _acc_lens_source_path(profile)
    src = _acc_get(profile, "lens", "source")
    src isa AbstractString || return nothing
    path = strip(first(split(src, " sha256:")))
    return isempty(path) ? nothing : String(path)
end

function _acc_lens_coverage(report, profile, setting_label; lens_coverage_verdict=nothing)
    id, title = "lens_coverage", "Checkerboard covers the whole image, and the lens was measured on this camera"
    low = String[]; source = ""
    if lens_coverage_verdict !== nothing
        v = lens_coverage_verdict isa AbstractString ? read_json(lens_coverage_verdict) : lens_coverage_verdict
        source = lens_coverage_verdict isa AbstractString ? abspath(lens_coverage_verdict) : "lens_coverage_verdict (in memory)"
        ok = get(v, "pass", nothing)
        ok === nothing && haskey(v, "verdict") && (ok = uppercase(string(v["verdict"])) == "PASS")
        ok === nothing && return _acc_missing(id, title, "the checkerboard coverage verdict has no 'pass' or 'verdict' field")
        low = [string(r) for r in get(v, "low_regions", String[])]
        ok || isempty(low) && (low = ["(regions not listed)"])
        ok && (low = String[])
    else
        regions = _acc_get(report, "metrics", "lens_coverage", "regions")
        regions isa AbstractDict || return _acc_missing(id, title, "the fit report has no checkerboard coverage (metrics.lens_coverage.regions)")
        source = "report.json metrics.lens_coverage.regions"
        # T28/I16: every one of the nine regions must be reported; an absent region is missing evidence, not a pass
        absent = [r for r in CLICKER_ACCEPTANCE_REGIONS if !haskey(regions, r)]
        isempty(absent) || return _acc_missing(id, title, "the checkerboard coverage lists no result for $(join(absent, ", "))")
        low = [r for r in CLICKER_ACCEPTANCE_REGIONS if haskey(regions, r) && get(regions[r], "ok", false) !== true]
        append!(low, [string(r) for r in keys(regions) if !(r in CLICKER_ACCEPTANCE_REGIONS) && get(regions[r], "ok", false) !== true])
    end
    lens_path = _acc_lens_source_path(profile)
    if lens_path === nothing || !isfile(lens_path)
        return _acc_missing(id, title, "the lens file named in the profile ($(something(lens_path, "none"))) cannot be read")
    end
    lens_key = _acc_camera_key(read_json(lens_path)); own_key = _acc_camera_key(profile)
    same_camera = lens_key !== nothing && own_key !== nothing && lens_key == own_key
    value = Dict{String,Any}("low_regions" => low, "lens_camera_key" => lens_key, "camera_key" => own_key, "lens_file" => lens_path)
    reasons = String[]; actions = String[]
    if !isempty(low)
        where = _acc_list(_acc_region_text.(low))
        push!(reasons, "The checkerboard video does not cover these parts of the picture: $where.")
        push!(actions, "Record a checkerboard video$(setting_label) with the same housing: hold the board still for about 3 s in each of these parts of the picture ($where), then sweep it slowly across them. Keep all board corners visible.")
    end
    if !same_camera
        push!(reasons, "The lens was measured on another camera ($(something(lens_key, "unknown"))), not on this one ($(something(own_key, "unknown"))).")
        push!(actions, "Record a checkerboard video with THIS camera$(setting_label): the board still in every corner and edge of the picture, plus one slow sweep across the whole picture.")
    end
    ok = isempty(reasons)
    return _acc_criterion(id, title; result=ok ? "pass" : "fail", value=value, threshold="all 9 regions ok; lens from the same camera",
        detail=ok ? "All 9 regions covered; lens measured on this camera." : join(reasons, " "),
        reason=ok ? nothing : join(reasons, " "), action=ok ? nothing : join(actions, " "), source=source)
end

"""Held-out blocks in which both the baseline and the deployment fit miss by more than `outlier_deg` (medians)."""
function _acc_anomaly_blocks(predictions, rule)
    min_events = Int(rule["min_events"]); outlier = Float64(rule["outlier_deg"])
    out = Dict{String,Any}[]
    predictions === nothing && return out
    held = predictions[string.(predictions.split) .== "heldout", :]
    for b in sort(unique(held.block))
        rows = held[held.block .== b, :]
        nrow(rows) >= min_events || continue
        pen(x) = [ismissing(v) || !(v isa Real) || !isfinite(v) ? Inf : Float64(v) for v in x]
        mb = median(pen(rows.d3_baseline_angle_deg)); mv = median(pen(rows.v2_deploy_angle_deg))
        mb > outlier && mv > outlier && push!(out, Dict{String,Any}("block" => b, "n_events" => nrow(rows),
            "baseline_median_deg" => isfinite(mb) ? mb : nothing, "v2_median_deg" => isfinite(mv) ? mv : nothing))
    end
    return out
end

# Plain names of the GoPro stabilisation settings, from the profile's eis_mode or the rig's setting_id.
const _ACC_SETTING_LABELS = Dict("hs boost" => "HyperSmooth Boost", "hs eis" => "HyperSmooth On", "hs" => "HyperSmooth On",
    "on" => "HyperSmooth On", "n/a" => "Stabilisation off", "off" => "Stabilisation off", "none" => "Stabilisation off",
    "hs_boost" => "HyperSmooth Boost", "hs_eis" => "HyperSmooth On")

"""
    acceptance_setting_phrase_v2(profile, setting_label=nothing) -> String

The words that name the camera setting in the actions, e.g. ` (camera setting: "Stabilisation off")`. Uses
`setting_label` (the rig file's label) when given; otherwise maps the profile's `eis_mode` ("N/A" and "Off" are
stabilisation off) or `setting_id`; an unknown value is quoted as is, and no value gives "".
"""
function acceptance_setting_phrase_v2(profile, setting_label=nothing)
    label = setting_label
    if label === nothing || isempty(strip(string(label)))
        raw = something(get(profile, "eis_mode", nothing), get(profile, "setting_id", nothing), Some(nothing))
        raw === nothing && return ""
        label = get(_ACC_SETTING_LABELS, lowercase(strip(string(raw))), string(raw))
    end
    return " (camera setting: \"$(strip(string(label)))\")"
end

"""
    acceptance_merge_actions_v2(actions) -> Vector{String}

The actions once each, in order. An action that is the start of a longer one (the same advice with a sentence
added) is merged into the longest one, which keeps the place where the advice first appears.
"""
function acceptance_merge_actions_v2(actions)
    a = unique(String.(strip.(string.(actions))))
    out = String[]
    for x in a
        longer = filter(y -> startswith(y, x), a)                    # x itself and the same advice with more added
        y = longer[argmax(length.(longer))]
        y in out || push!(out, y)
    end
    return [x for x in out if !any(y -> y != x && startswith(y, x), out)]
end

const _ACC_CLICKER_ACTION = "Record a new clicker session in this setting: hold the clicker still for a few seconds at many positions " *
    "across the picture (top, bottom, corners), 1 to 4 m from the array, in open water away from walls and the surface " *
    "so that the direct sound is the loudest."

function _acc_heldout(report, evaluation, predictions, prereg)
    id, title = "heldout_accuracy", "Held-out accuracy"
    c = only(x for x in prereg["criteria"] if x["id"] == id)
    thr = Float64(c["threshold_deg"]); min_n = Int(c["min_heldout_events"]); min_b = Int(c["min_heldout_blocks"])
    evaluation === nothing && return (_acc_missing(id, title, "evaluation.json (the held-out replay) is absent"), :none)
    v2 = _acc_num(_acc_get(evaluation, "v2_training_only", "penalized_median_deg"))
    n = _acc_get(evaluation, "v2_training_only", "n_eligible")
    v2 === nothing && return (_acc_missing(id, title, "evaluation.json has no v2_training_only.penalized_median_deg"), :none)
    # T28/I16: the minimum number of held-out blocks needs the block of every held-out click (predictions.csv)
    predictions === nothing && return (_acc_missing(id, title, "predictions.csv (which part of the session each held-out click " *
        "comes from) is absent or lacks the split/block columns, so the number of held-out blocks is unknown"), :none)
    blocks = predictions === nothing ? nothing : length(unique(predictions.block[string.(predictions.split) .== "heldout"]))
    anomalies = _acc_anomaly_blocks(predictions, prereg["anomaly_block_rule"])
    small = n === nothing || n < min_n || (blocks !== nothing && blocks < min_b)
    primary_pass = !small && v2 < thr
    value = Dict{String,Any}("heldout_penalized_median_deg" => v2, "n_heldout" => n, "n_heldout_blocks" => blocks,
        "anomaly_blocks" => anomalies, "statistic" => "heldout")
    primary_pass && return (_acc_criterion(id, title; result="pass", value=value, threshold=thr,
        detail="Clicks not used for fitting are missed by $(_acc_fmt(v2))° (median of $n); needs < $(thr)°.",
        source="evaluation.json v2_training_only"), :heldout)
    spoiled = small || !isempty(anomalies)
    if !spoiled
        return (_acc_criterion(id, title; result="fail", value=value, threshold=thr,
            detail="Held-out median $(_acc_fmt(v2))° over $n clicks.",
            reason="On clicks it was not fitted to, the calibration misses the clicker by $(_acc_fmt(v2))° (median of $n clicks); it should be below $(thr)°.",
            action=_ACC_CLICKER_ACTION, source="evaluation.json v2_training_only"), :heldout)
    end
    lobo = _acc_num(_acc_get(report, "metrics", "lobo_equal_block_mean_median_deg"))
    why = small ? "the held-out set is too small ($(something(n, 0)) clicks in $(something(blocks, 0)) blocks; needs $min_n in $min_b)" :
        "held-out block(s) $(join([string(a["block"]) for a in anomalies], ", ")) are acoustic anomalies (calibrated and uncalibrated both miss by more than $(prereg["anomaly_block_rule"]["outlier_deg"])°)"
    warning = "The held-out replay ($(_acc_fmt(v2))°) was replaced by the leave-block-out score because $why."
    value["statistic"] = "leave_block_out"; value["leave_block_out_median_deg"] = lobo
    lobo === nothing && return (_acc_missing(id, title, "$why, and the fit report has no leave-block-out score"), :lobo)
    ok = lobo < thr
    return (_acc_criterion(id, title; result=ok ? "pass" : "fail", value=value, threshold=thr,
        detail="Leave-block-out median $(_acc_fmt(lobo))° (held-out $(_acc_fmt(v2))° not used: $why).",
        reason=ok ? nothing : "Leaving out one part of the session at a time, the calibration misses the clicker by $(_acc_fmt(lobo))° (median); it should be below $(thr)°. (The held-out check could not be used: $why.)",
        action=ok ? nothing : _ACC_CLICKER_ACTION, source="report.json metrics.lobo_equal_block_mean_median_deg",
        warnings=[warning]), :lobo)
end

function _acc_baseline(report, evaluation, statistic)
    id, title = "beats_baseline", "Better than the uncalibrated array"
    statistic === :none && return _acc_missing(id, title, "the accuracy check had no data")
    if statistic === :heldout
        v2 = _acc_num(_acc_get(evaluation, "v2_training_only", "penalized_median_deg"))
        base = _acc_num(something(_acc_get(evaluation, "d3_baseline", "penalized_median_deg"),
            _acc_get(evaluation, "uncalibrated_baseline", "penalized_median_deg"), Some(nothing)))
        src = "evaluation.json (held-out clicks)"; warn = String[]
    else
        v2 = _acc_num(_acc_get(report, "metrics", "deployment_in_sample", "penalized_median_deg"))
        base = _acc_num(something(_acc_get(report, "metrics", "d3_baseline_in_sample", "penalized_median_deg"),
            _acc_get(report, "metrics", "uncalibrated_in_sample", "penalized_median_deg"), Some(nothing)))
        src = "report.json deployment_in_sample vs d3_baseline_in_sample (all gated clicks)"
        warn = ["Compared on all clicks, including the ones used for fitting: optimistic for the calibration."]
    end
    (v2 === nothing || base === nothing) && return _acc_missing(id, title, "the baseline comparison is absent from the fit results")
    ok = v2 < base
    return _acc_criterion(id, title; result=ok ? "pass" : "fail", value=Dict("v2_deg" => v2, "baseline_deg" => base),
        threshold="v2 < baseline", detail="Calibrated $(_acc_fmt(v2))° vs uncalibrated $(_acc_fmt(base))° on the same clicks.",
        reason=ok ? nothing : "The calibration is not more accurate than the uncalibrated array on the same clicks ($(_acc_fmt(v2))° vs $(_acc_fmt(base))°).",
        action=ok ? nothing : _ACC_CLICKER_ACTION * " Until then, results with this setting are no better than without calibration.",
        source=src, warnings=warn)
end

function _acc_regions(report, prereg; clicker_coverage=nothing)
    id, title = "clicker_regions", "Clicker positions spread over the image"
    c = only(x for x in prereg["criteria"] if x["id"] == id)
    need = Int(c["threshold_regions"]); per = Int(c["min_events_per_region"])
    verdict_text = nothing; t22_source = nothing; warn = String[]
    v = clicker_coverage === nothing ? nothing : clicker_coverage isa AbstractString ? read_json(clicker_coverage) : clicker_coverage
    if v !== nothing
        verdict_text = something(get(v, "status", nothing), get(v, "verdict", nothing), Some(nothing))
        t22_source = get(v, "position_source", nothing)
    end
    # The rule counts gated, MARKED clicks: T22's counts are used only when they come from marked positions.
    if v !== nothing && t22_source == "marked"
        counts = something(get(v, "events_per_region", nothing), get(v, "regions", nothing), Some(nothing))
        counts isa AbstractDict && any(x -> x isa AbstractDict, values(counts)) &&
            (counts = Dict(k => get(x, "good", get(x, "n_gated", get(x, "count", get(x, "n", 0)))) for (k, x) in counts))
        source = clicker_coverage isa AbstractString ? abspath(clicker_coverage) : "clicker_coverage (in memory)"
    else
        counts = _acc_get(report, "metrics", "lens_coverage", "events_per_region")
        source = "report.json metrics.lens_coverage.events_per_region"
        v === nothing || push!(warn, "The clicker coverage check of the data check uses $(something(t22_source, "unstated")) " *
            "positions, not the marked ones, so the marked clicks of the fit were counted instead.")
    end
    counts isa AbstractDict || return _acc_missing(id, title, "no per-region clicker counts")
    covered = [r for r in CLICKER_ACCEPTANCE_REGIONS if get(counts, r, 0) isa Real && get(counts, r, 0) >= per]
    thin = [r for r in CLICKER_ACCEPTANCE_REGIONS if !(r in covered)]
    ok = length(covered) >= need
    where = _acc_list(_acc_region_text.(thin))
    return _acc_criterion(id, title; result=ok ? "pass" : "fail",
        value=Dict{String,Any}("covered_regions" => covered, "thin_regions" => thin, "counts" => counts, "t22_verdict" => verdict_text,
            "t22_position_source" => t22_source),
        threshold="≥ $need of 9 regions with ≥ $per clicks",
        detail="$(length(covered)) of 9 regions have at least $per clicks; thin: $where.",
        reason=ok ? nothing : "Clicks were marked in only $(length(covered)) of the 9 parts of the picture (needs $need, with at least $per clicks each). Thin: $where.",
        action=ok ? nothing : "Record a clicker session in this setting and hold the clicker still in these parts of the picture: $where (a few seconds at each position, 1 to 4 m from the array).",
        source=source, warnings=warn)
end

_acc_matrix(rows) = rows isa AbstractMatrix ? Matrix{Float64}(rows) : reduce(vcat, [permutedims(Float64.(r)) for r in rows])

"""Rotation angle (deg) between two 3x3 rotations."""
acceptance_rotation_angle_deg(Ra, Rb) = rad2deg(acos(clamp((tr(_acc_matrix(Ra) * _acc_matrix(Rb)') - 1) / 2, -1.0, 1.0)))

function _acc_rotation(profile, prereg; previous_profile=nothing, remount_declared=false)
    id, title = "rotation_stability", "Array-to-camera rotation agrees with the rig's previous profile"
    thr = Float64(only(x for x in prereg["criteria"] if x["id"] == id)["threshold_deg"])
    remount_declared && return _acc_criterion(id, title; result="not_applicable", threshold=thr,
        detail="A remount was declared, so the rotation may differ from the previous profile.")
    previous_profile === nothing && return _acc_criterion(id, title; result="not_applicable", threshold=thr,
        detail="This rig has no earlier installed profile to compare with (first calibration).")
    prev_path = previous_profile isa AbstractString ? previous_profile : nothing
    if prev_path !== nothing && !isfile(prev_path)
        return _acc_missing(id, title, "the previous profile $prev_path cannot be read")
    end
    prev = prev_path === nothing ? previous_profile : read_json(prev_path)
    R = get(profile, "rotation_array_to_camera", nothing); Rp = get(prev, "rotation_array_to_camera", nothing)
    (R === nothing || Rp === nothing) && return _acc_missing(id, title, "a rotation is missing in the candidate or the previous profile")
    angle = acceptance_rotation_angle_deg(R, Rp)
    ok = angle <= thr
    name = prev_path === nothing ? "the previous profile" : basename(prev_path)
    return _acc_criterion(id, title; result=ok ? "pass" : "fail", value=Dict("angle_deg" => angle, "previous_profile" => prev_path),
        threshold=thr, detail="The rotation differs by $(_acc_fmt(angle))° from $name.",
        reason=ok ? nothing : "The array-to-camera angle differs by $(_acc_fmt(angle))° from the previous calibration ($name); it should be within $(thr)°.",
        action=ok ? nothing : "If the camera or the array was taken off and mounted again since the previous calibration, declare the remount in the rig settings and run the acceptance step again. Otherwise check that the mount is tight, then record a new clicker session.",
        source=prev_path)
end

"""The fit's candidate profile: `calibration_v2_1.json` (generic fit) when present, else `calibration_v2.json` (D3 fit)."""
acceptance_candidate_path_v2(fit_dir) = (p = joinpath(fit_dir, "calibration_v2_1.json"); isfile(p) ? p : joinpath(fit_dir, "calibration_v2.json"))

"""T29 v4 (preregistration_generic_v4): video_lag_check and video_lag_frames; each can only make a profile provisional."""
function _acc_video_lag_2(lag, label)
    ms(x) = x === nothing ? "unknown" : "$(round(Int, 1000 * x)) ms"
    prior = lag["prior"]; used = lag["used_lag_s"]
    est = get(lag, "estimate_s", nothing)
    check = if get(lag, "status", "") != "estimated"
        _acc_criterion("video_lag_check", "The picture delay was measured with the clicker"; result="fail", value=lag["n_events"],
            threshold="at least $(lag["min_events"]) clicks with marks around them", source="report.json metrics.video_lag",
            detail="Only $(lag["n_events"]) clicks had marked pictures around them; the camera's known delay ($(ms(prior["video_lag_s"]))) is used.",
            reason="The delay between the picture and the camera's sound could not be measured with the clicker (too few marked clicks).",
            action="Record a new clicker session in this setting with the clicker moving slowly and visible most of the time.")
    elseif !lag["within_check"]
        _acc_criterion("video_lag_check", "The picture delay was measured with the clicker"; result="fail", value=est,
            threshold="within $(ms(lag["check_bound_s"])) of $(ms(prior["video_lag_s"]))", source="report.json metrics.video_lag",
            detail="The clicker gives a picture delay of $(ms(est)); the camera's known delay is $(ms(prior["video_lag_s"])). They disagree, so the known delay is used.",
            reason="The picture delay measured with the clicker ($(ms(est))) disagrees with the camera's known delay ($(ms(prior["video_lag_s"]))).",
            action="Check that the sync tone cable and the camera were the usual ones; then record a new clicker session in this setting.")
    else
        _acc_criterion("video_lag_check", "The picture delay was measured with the clicker"; result="pass", value=est,
            threshold="within $(ms(lag["check_bound_s"])) of $(ms(prior["video_lag_s"]))", source="report.json metrics.video_lag",
            detail="The clicker gives a picture delay of $(ms(est)) (camera's known delay $(ms(prior["video_lag_s"]))); it is used.")
    end
    frames = lag["frames_off"] ?
        _acc_criterion("video_lag_frames", "The pictures were chosen with that delay"; result="fail", value=used - lag["preparation_lag_s"],
            threshold="within one frame ($(ms(lag["frame_interval_s"])))", source="report.json metrics.video_lag",
            detail="The pictures were chosen with a delay of $(ms(lag["preparation_lag_s"])), more than one frame away from the delay used ($(ms(used))).",
            reason="The pictures you marked were chosen with a delay ($(ms(lag["preparation_lag_s"]))) more than one frame away from the measured one ($(ms(used))).",
            action="Put the measured delay ($(round(used; digits=3)) s) in the rig settings (camera.video_lag_s), prepare the clicker session again and check the marks.") :
        _acc_criterion("video_lag_frames", "The pictures were chosen with that delay"; result="pass", value=used - lag["preparation_lag_s"],
            threshold="within one frame ($(ms(lag["frame_interval_s"])))", source="report.json metrics.video_lag",
            detail="The pictures were chosen with a delay of $(ms(lag["preparation_lag_s"])), within one frame of the delay used ($(ms(used))).")
    return [check, frames]
end

function _acc_predictions(path)
    isfile(path) || return nothing
    df = CSV.read(path, DataFrame)
    # the generic fit (fit_constrained_v2_1_session) names the baseline column uncalibrated_angle_deg
    !("d3_baseline_angle_deg" in names(df)) && "uncalibrated_angle_deg" in names(df) && (df.d3_baseline_angle_deg = df.uncalibrated_angle_deg)
    all(c -> c in names(df), ("split", "block", "v2_deploy_angle_deg", "d3_baseline_angle_deg")) || return nothing
    return df
end

"""
    acceptance_v2(fit_dir; preregistration=default_acceptance_preregistration_v2(), previous_profile=nothing,
                  remount_declared=false, lens_coverage_verdict=nothing, clicker_coverage=nothing,
                  setting_label=nothing, out_path=joinpath(fit_dir, "acceptance.json")) -> Dict

Apply the pre-registered acceptance criteria (`acceptance_v1.json`) to one fit directory (`report.json`,
`evaluation.json`, `predictions.csv`, and `calibration_v2_1.json` or `calibration_v2.json`) and write `acceptance.json` (`out_path=nothing`: no file).

- `previous_profile`: path (or Dict) of the rig's previous installed profile (see `previous_profile_v2_1` in
  install_v2.jl), or `nothing` for a first calibration; `remount_declared=true` skips the rotation check.
- `lens_coverage_verdict`: optional PC1/S1 verdict (path or Dict with `pass`/`verdict`, `low_regions`); else the
  fit report's lens coverage is used.
- `clicker_coverage`: optional T22 S3 coverage verdict (path or Dict with per-region counts); else the fit report's.

Returns `{schema_version, status ("fitted"|"provisional"), criteria, reasons, actions, warnings, ...}`. Every
failing or missing criterion carries a plain-language `reason` and an `action` (what to record or do next).
"""
function acceptance_v2(fit_dir::AbstractString; preregistration::AbstractString=default_acceptance_preregistration_v2(),
        previous_profile=nothing, remount_declared::Bool=false, lens_coverage_verdict=nothing, clicker_coverage=nothing,
        setting_label=nothing, out_path=joinpath(fit_dir, "acceptance.json"))
    prereg = read_json(preregistration)
    get(prereg, "schema_version", "") == "clicker-acceptance-preregistration/1.0" ||
        error("$preregistration is not an acceptance pre-registration")
    files = Dict(n => joinpath(fit_dir, n) for n in ("report.json", "evaluation.json", "predictions.csv"))
    files["calibration_v2.json"] = acceptance_candidate_path_v2(fit_dir)
    isfile(files["calibration_v2.json"]) || error("No candidate profile (calibration_v2_1.json or calibration_v2.json) in $fit_dir: run the fit first.")
    profile = read_json(files["calibration_v2.json"])
    report = isfile(files["report.json"]) ? read_json(files["report.json"]) : nothing
    evaluation = isfile(files["evaluation.json"]) ? read_json(files["evaluation.json"]) : nothing
    predictions = _acc_predictions(files["predictions.csv"])
    label = acceptance_setting_phrase_v2(profile, setting_label)
    criteria = Dict{String,Any}[]
    push!(criteria, report === nothing && lens_coverage_verdict === nothing ?
        _acc_missing("lens_coverage", "Checkerboard covers the whole image, and the lens was measured on this camera", "report.json is absent") :
        _acc_lens_coverage(report, profile, label; lens_coverage_verdict=lens_coverage_verdict))
    held, statistic = report === nothing ? (_acc_missing("heldout_accuracy", "Held-out accuracy", "report.json is absent"), :none) :
        _acc_heldout(report, evaluation, predictions, prereg)
    push!(criteria, held)
    push!(criteria, _acc_baseline(report, evaluation, statistic))
    push!(criteria, report === nothing && clicker_coverage === nothing ?
        _acc_missing("clicker_regions", "Clicker positions spread over the image", "report.json is absent") :
        _acc_regions(report, prereg; clicker_coverage=clicker_coverage))
    push!(criteria, _acc_rotation(profile, prereg; previous_profile=previous_profile, remount_declared=remount_declared))
    lag = report === nothing ? nothing : _acc_get(report, "metrics", "video_lag")      # T29 v4 (generic-4 fits only)
    lag isa AbstractDict && append!(criteria, _acc_video_lag_2(lag, label))
    failing = [c for c in criteria if c["result"] in ("fail", "missing_input")]
    status = isempty(failing) ? "fitted" : "provisional"
    inputs = Dict{String,Any}(n => (isfile(p) ? Dict("path" => abspath(p), "sha256" => sha256_file(p)) : nothing) for (n, p) in files)
    prev_path = previous_profile isa AbstractString ? previous_profile : nothing
    inputs["previous_profile"] = prev_path === nothing || !isfile(prev_path) ? prev_path : Dict("path" => abspath(prev_path), "sha256" => sha256_file(prev_path))
    for (k, v) in (("lens_coverage_verdict", lens_coverage_verdict), ("clicker_coverage", clicker_coverage))
        v isa AbstractString && isfile(v) && (inputs[k] = Dict("path" => abspath(v), "sha256" => sha256_file(v)))
    end
    summary = status == "fitted" ? "All acceptance checks passed: the calibration is installed as fitted." :
        "The calibration is installed as PROVISIONAL because $(length(failing)) check(s) did not pass: " *
        join([c["title"] for c in failing], "; ") * ". It can be used, but check the results, and record what is listed under 'what to do next'."
    result = Dict{String,Any}("schema_version" => CLICKER_ACCEPTANCE_SCHEMA, "fit_dir" => abspath(fit_dir),
        "preregistration" => Dict("id" => prereg["id"], "path" => abspath(preregistration), "sha256" => sha256_file(preregistration)),
        "status" => status, "summary" => summary, "criteria" => criteria,
        "reasons" => [c["reason"] for c in failing], "actions" => acceptance_merge_actions_v2([c["action"] for c in failing if c["action"] !== nothing]),
        "warnings" => reduce(vcat, [c["warnings"] for c in criteria]; init=String[]),
        "remount_declared" => remount_declared, "inputs" => inputs, "created_utc" => string(Dates.now(Dates.UTC)) * "Z")
    out_path === nothing || write_json(out_path, result)
    return result
end
