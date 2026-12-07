# Generic constrained fit entry (T20): fit_constrained_v2_1_session, the protocol-4..6 session fit of
# constrained_fit.jl with the array taken from the rig (any N ≥ 3 sensors, planar or not) and any camera.
# Contract: docs/calibrate_rig_contract.md (§5, §6). Same protocols, model ladder, selection, gate and replay as
# fit_constrained_v2_session; the D3 path reproduces it (equivalence test in test_v2_1_fit.jl and the 2026-11-25 refit).
#
# How the array enters without editing the existing fitter: the delays of every observation are an `ArrayDelays`
# matrix (one row per event, one column per sensor, seconds, reference column 0) that carries its ArrayModel, and
# `_cf_acoustic` gets a method for it. Every existing fitter function that turns delays into rays (`_cf_with_c`,
# the M3 offsets, `_cf_fit_angles`, `_cf_fit_pixels`) dispatches to the generic array model through it.
# Included after constrained_fit.jl, array_model.jl and calibration_v2_1.jl. Definitions only; loading does no I/O.

"""
    ArrayDelays <: AbstractMatrix{Float64}

Reference-relative delays (seconds), one row per event, one column per sensor (reference column 0), with the
ArrayModel that interprets them. Row selection `A[rows, :]` keeps the type (so `_cf_take` keeps the array).
"""
struct ArrayDelays <: AbstractMatrix{Float64}
    data::Matrix{Float64}
    array::ArrayModel
end
Base.size(A::ArrayDelays) = size(A.data)
Base.getindex(A::ArrayDelays, i::Int, j::Int) = A.data[i, j]
Base.getindex(A::ArrayDelays, I::AbstractVector{<:Integer}, ::Colon) = ArrayDelays(A.data[I, :], A.array)
Base.getindex(A::ArrayDelays, I::AbstractVector{Bool}, ::Colon) = ArrayDelays(A.data[I, :], A.array)
Base.IndexStyle(::Type{ArrayDelays}) = IndexCartesian()

"""Generic method of the fitter's acoustic step: array-frame rays 3×n, validity and status from the rig array.
`offsets` (the M3 diagnostic) are subtracted from the first non-reference delays, as in the D3 method."""
function _cf_acoustic(tau::ArrayDelays, c; offsets=(0.0, 0.0))
    off = all(iszero, offsets) ? nothing : Float64.(collect(offsets))
    r = delays_to_direction(tau.array, tau.data; c=Float64(c), units="seconds", offsets_s=off)
    return r.U, r.valid, r.status
end

# ---- generic loaders (copies of _pf_load / _cf_session_load with N delays) ---------------------------------------

"""Generic `_pf_load`: identical eligibility rules; delays `<method>_d1..d<N>` in sensor order (reference = 0)."""
function _cf21_pf_load(output_dir, method, am::ArrayModel)
    N = length(am.ids); ref = am.reference
    event_path = joinpath(output_dir, "events.csv"); annotation_path = joinpath(output_dir, "annotations.csv")
    frames_path = joinpath(output_dir, "frames.csv"); complete_path = joinpath(output_dir, "annotations.complete.json")
    for path in (event_path, annotation_path, frames_path, complete_path)
        isfile(path) || throw(ArgumentError("missing required input $path"))
    end
    completion = read_json(complete_path)
    hashes = Dict("events_sha256" => sha256_file(event_path), "annotations_sha256" => sha256_file(annotation_path),
        "frames_sha256" => sha256_file(frames_path), "annotations_complete_sha256" => sha256_file(complete_path),
        "physical_fit_source_sha256" => sha256_file(joinpath(@__DIR__, "physical_fit.jl")), "fit_v2_1_source_sha256" => sha256_file(@__FILE__))
    support_path = joinpath(@__DIR__, "support.jl")
    isfile(support_path) && (hashes["support_source_sha256"] = sha256_file(support_path))
    for key in ("frames_sha256", "annotations_sha256")
        get(completion, key, nothing) == hashes[key] || throw(ArgumentError("annotation completion hash mismatch: $key"))
    end
    policy_path = joinpath(output_dir, "fit_observation_policy.json")
    observation_policy = isfile(policy_path) ? _pf_validate_observation_policy(read_json(policy_path), hashes) : nothing
    observation_policy === nothing || (hashes["fit_observation_policy_sha256"] = sha256_file(policy_path))
    events = CSV.read(event_path, DataFrame; stringtype=String)
    annotations = CSV.read(annotation_path, DataFrame; stringtype=String)
    frames = CSV.read(frames_path, DataFrame; stringtype=String)
    dcols = [method * "_d" * string(j) for j in 1:N]
    required = vcat(["event_id", "device", "frame_id", "width", "height", "fs", "recording_time_s", "sync_status"], dcols)
    all(in(names(events)), required) || throw(ArgumentError("events.csv missing required fitting columns ($(join(setdiff(required, names(events)), ", ")))"))
    all(in(names(annotations)), ["frame_id", "x", "y", "visibility", "uncertainty_px", "medium"]) || throw(ArgumentError("annotations.csv missing required columns (including medium)"))
    all(value -> _pf_text(value) in ("underwater", "air", "mixed", "unknown"), annotations.medium) || throw(ArgumentError("invalid annotation medium; expected underwater/air/mixed/unknown"))
    length(unique(annotations.frame_id)) == nrow(annotations) || throw(ArgumentError("duplicate annotation frame_id"))
    Set(_pf_text.(frames.frame_id)) == Set(_pf_text.(annotations.frame_id)) || throw(ArgumentError("annotation rows must cover exactly frames.csv"))
    annotation_map = Dict(_pf_text(row.frame_id) => row for row in eachrow(annotations))
    widths = Int[]; heights = Int[]; rows = Int[]; blocks = Int[]; frame_ids = String[]; xs = Float64[]; ys = Float64[]; uncertainty = Float64[]
    tau = Vector{Vector{Float64}}(); reason = fill("", nrow(events)); split = fill("ineligible", nrow(events))
    annotated_x = fill(NaN, nrow(events)); annotated_y = fill(NaN, nrow(events))
    original_visibility = fill("", nrow(events)); original_uncertainty = fill(NaN, nrow(events))
    observation_admission = fill("no_annotation", nrow(events))
    for (i, row) in enumerate(eachrow(events))
        frame = _pf_text(row.frame_id)
        if !haskey(annotation_map, frame)
            reason[i] = "no_annotation"; continue
        end
        ann = annotation_map[frame]
        annotated_x[i] = _pf_number(ann.x); annotated_y[i] = _pf_number(ann.y)
        original_visibility[i] = _pf_text(ann.visibility); original_uncertainty[i] = _pf_number(ann.uncertainty_px)
        allowed = original_visibility[i] == "visible" || (observation_policy !== nothing && original_visibility[i] == "uncertain")
        valid_radius = _pf_finite(ann.uncertainty_px) && ann.uncertainty_px > 0
        valid_bounds = _pf_finite(row.width) && _pf_finite(row.height) && row.width >= 2 && row.height >= 2 &&
            _pf_finite(ann.x) && _pf_finite(ann.y) && 0 <= ann.x < row.width && 0 <= ann.y < row.height
        observation_admission[i] = !allowed ? "visibility_not_admitted" :
            _pf_text(ann.medium) != "underwater" ? "medium_" * _pf_text(ann.medium) :
            (!_pf_finite(ann.x) || !_pf_finite(ann.y)) ? "missing_or_nonfinite_coordinates" :
            observation_policy !== nothing && !valid_radius ? "invalid_original_uncertainty_radius" :
            !valid_bounds ? "invalid_image_or_annotation_bounds" :
            observation_policy === nothing ? "strict_visible" : "provisional_" * original_visibility[i]
        if _pf_text(row.sync_status) != "mapped"
            reason[i] = "sync_" * _pf_text(row.sync_status); continue
        elseif _pf_text(ann.medium) != "underwater"
            reason[i] = "medium_" * _pf_text(ann.medium); continue
        elseif !allowed || !_pf_finite(ann.x) || !_pf_finite(ann.y)
            reason[i] = "annotation_" * _pf_text(ann.visibility); continue
        elseif observation_policy !== nothing && !valid_radius
            reason[i] = "invalid_original_uncertainty_radius"; continue
        elseif !valid_bounds
            reason[i] = "invalid_image_or_annotation_bounds"; continue
        elseif !_pf_finite(row.fs) || row.fs <= 0 || !_pf_finite(row.recording_time_s) || row.recording_time_s < 0
            reason[i] = "invalid_time_or_fs"; continue
        end
        delays = [row[Symbol(col)] for col in dcols]
        if !all(_pf_finite, delays) || abs(Float64(delays[ref]) / row.fs) > 1e-12
            reason[i] = "invalid_tdoa_or_reference"; continue
        end
        t = Float64(row.recording_time_s); within = mod(t, 30.0)
        if within < 2.0 || within >= 28.0
            reason[i] = "boundary_purge"; split[i] = "purged"; continue
        end
        block = floor(Int, t / 30.0)
        push!(rows, i); push!(blocks, block); push!(frame_ids, frame); push!(xs, Float64(ann.x)); push!(ys, Float64(ann.y))
        push!(uncertainty, observation_policy === nothing ? max(1.0, _pf_number(ann.uncertainty_px, 1.0)) : Float64(ann.uncertainty_px))
        push!(tau, Float64.(delays) ./ Float64(row.fs)); push!(widths, Int(row.width)); push!(heights, Int(row.height))
        split[i] = mod(block, 5) == 4 ? "heldout" : "train"; reason[i] = "eligible"
    end
    length(unique(widths)) <= 1 && length(unique(heights)) <= 1 || throw(ArgumentError("one image resolution per device required"))
    length(unique(_pf_text.(events.device))) == 1 || throw(ArgumentError("fit_device requires one independent device"))
    leaked = Set{String}()
    for frame in unique(frame_ids)
        frame_splits = Set(split[rows[findall(==(frame), frame_ids)]])
        length(frame_splits) > 1 && push!(leaked, frame)
    end
    keep = findall(frame -> !(frame in leaked), frame_ids)
    for j in setdiff(collect(eachindex(rows)), keep)
        reason[rows[j]] = "shared_frame_across_outer_split"; split[rows[j]] = "ineligible"
    end
    frame_counts = Dict(frame => count(==(frame), frame_ids[keep]) for frame in unique(frame_ids[keep]))
    weight = [1 / (frame_counts[frame_ids[j]] * uncertainty[j]^2) for j in keep]
    tau_matrix = isempty(tau) ? zeros(0, N) : reduce(vcat, permutedims.(tau))
    data = (tau=ArrayDelays(tau_matrix[keep, :], am), x=xs[keep], y=ys[keep], weight=weight, block=blocks[keep],
        event_row=rows[keep], frame=frame_ids[keep])
    return (events=events, data=data, reason=reason, split=split, annotated_x=annotated_x, annotated_y=annotated_y,
        width=isempty(widths) ? 0 : first(widths), height=isempty(heights) ? 0 : first(heights),
        device=isempty(events.device) ? "" : _pf_text(first(events.device)), hashes=hashes,
        observation_policy=observation_policy, original_visibility=original_visibility,
        original_uncertainty=original_uncertainty, observation_admission=observation_admission)
end

"""Generic `_cf_session_load`: estimator_review.csv `d1..d<N>`; event_iori.csv is optional (no GoPro orientation).
`estimators`: the estimators to load (T29/I03: only those the rig has, `_cf21_available_methods`)."""
function _cf21_session_load(dir, am::ArrayModel; estimators=("gcc", "srp"))
    dir = abspath(dir); N = length(am.ids); ref = am.reference
    for name in ("split.json", "session.json", "estimator_review.csv")
        isfile(joinpath(dir, name)) || error("session input missing: $(joinpath(dir, name))")
    end
    input = _cf21_pf_load(dir, "minmax2", am); events = input.events; data = input.data
    split = read_json(joinpath(dir, "split.json"))
    split["events_sha256"] == sha256_file(joinpath(dir, "events.csv")) || error("split.json does not bind the current events.csv")
    train_ids = Set(_pf_text.(split["train_event_ids"])); heldout_ids = Set(_pf_text.(split["heldout_event_ids"]))
    isempty(intersect(train_ids, heldout_ids)) || error("split.json train and held-out IDs overlap")
    length(unique(events.event_id)) == nrow(events) || error("duplicate event IDs")
    ids = _pf_text.(events.event_id[data.event_row])
    for (i, id) in enumerate(ids)
        expected = id in train_ids ? "train" : id in heldout_ids ? "heldout" : "unassigned"
        input.split[data.event_row[i]] == expected || error("split.json and the loader disagree for $id ($expected vs $(input.split[data.event_row[i]]))")
    end
    train = findall(in(train_ids), ids); heldout = findall(in(heldout_ids), ids)
    review = CSV.read(joinpath(dir, "estimator_review.csv"), DataFrame; stringtype=String)
    dcols = ["d" * string(j) for j in 1:N]
    all(in(names(review)), vcat(["event_id", "frame_id", "method", "fs", "split", "estimator_valid", "snippet_sha256"], dcols)) ||
        error("estimator_review.csv lacks method/identity fields or the delay columns d1..d$N")
    methods = Dict{String,Any}()
    for method in estimators
        selected = review[review.method .== method, :]
        length(unique(selected.event_id)) == nrow(selected) || error("duplicate $method review rows")
        lookup = Dict(_pf_text(row.event_id) => row for row in eachrow(selected))
        tau = fill(NaN, length(data.x), N)
        for (i, index) in enumerate(data.event_row)
            event = events[index, :]; id = _pf_text(event.event_id)
            haskey(lookup, id) || error("estimator review lacks $method for eligible event $id")
            row = lookup[id]
            _pf_text(row.frame_id) == _pf_text(event.frame_id) && row.fs == event.fs && _pf_text(row.split) == input.split[index] &&
                _pf_text(row.snippet_sha256) == _pf_text(event.snippet_sha256) || error("method review identity mismatch for $id")
            delays = [row[Symbol(col)] for col in dcols]
            if string(row.estimator_valid) == "true" && all(_pf_finite, delays) && abs(Float64(delays[ref]) / event.fs) <= 1e-12
                tau[i, :] = Float64.(delays) ./ Float64(event.fs)
            end
        end
        methods[method] = merge(data, (tau=ArrayDelays(tau, am),))
    end
    session = read_json(joinpath(dir, "session.json"))
    files = [n for n in ("split.json", "session.json", "estimator_review.csv", "event_iori.csv") if isfile(joinpath(dir, n))]
    hashes = merge(Dict{String,Any}(string(k) => v for (k, v) in input.hashes), Dict{String,Any}(n => sha256_file(joinpath(dir, n)) for n in files))
    return (input=input, methods=methods, train=train, heldout=heldout, split=split, session=session, hashes=hashes, dir=dir,
        train_blocks=sort(unique(data.block[train])))
end

"""`_cf_observations` keeping the ArrayDelays type of `data.tau`."""
function _cf21_observations(data, events, c)
    U, valid, status = _cf_acoustic(data.tau, c)
    return (x=Float64.(data.x), y=Float64.(data.y), weight=Float64.(data.weight), block=collect(data.block),
        frame=collect(data.frame), event_row=collect(data.event_row), tau=data.tau,
        t=Float64.(events.recording_time_s[data.event_row]), event_id=_pf_text.(events.event_id[data.event_row]),
        c=Float64(c), U=U, acoustic_valid=valid, acoustic_status=status)
end

"""Uncalibrated baseline pixels: the D3 baseline of the 2.0 code for the D3 array; otherwise identity mounting through
the prior lens (rays at c = 1540 m/s as the D3 baseline)."""
function _cf21_baseline_pixels(obs, base, width, height; c=1540.0)
    am = obs.tau.array
    is_d3_array(am) && return _cf_baseline_pixels(obs, width, height)
    r = delays_to_direction(am, obs.tau.data; c=Float64(c), units="seconds")
    return [r.valid[i] ? _cf_ray_pixel(base, r.U[:, i]) : (NaN, NaN) for i in eachindex(obs.x)]
end
_cf21_baseline_kind(am; c=1540.0) = is_d3_array(am) ? "d3_baseline (2.0 definition)" : "identity mounting through the prior lens, c = $(c) m/s"

"""Camera identity block (§2.1) from session.json (GoPro fields when present, `container` when T21 provides it)."""
function _cf21_camera_identity(session, rig)
    chapters = get(session, "chapters", Any[]); first_chapter = isempty(chapters) ? Dict() : first(chapters)
    casn = get(session, "CASN", nothing)
    gpmf = casn === nothing && get(session, "zfov_deg", nothing) === nothing ? nothing :
        Dict{String,Any}("CASN" => casn, "LINF" => get(first_chapter, "LINF", nothing), "CAME" => get(first_chapter, "CAME", nothing),
            "EISA" => get(session, "eis_mode", nothing), "ZFOV" => get(session, "zfov_deg", nothing), "VFOV" => get(session, "lens_mode", nothing))
    container = get(session, "container", nothing)
    ident = get(session, "camera_identity", nothing)
    # T29/I06: generic preparation writes one identity per chapter; they must name the same camera (canonical key with
    # the rig's camera name), and the first one is the session's identity
    if ident isa AbstractVector && !isempty(ident) && all(x -> x isa AbstractDict, ident)
        named = [merge(Dict{String,Any}(string(k) => v for (k, v) in x), Dict{String,Any}("name" => rig["camera"]["name"])) for x in ident]
        keys_ = unique(camera_key_2_1.(named))
        length(keys_) == 1 || error("The videos of this session come from different cameras ($(join(string.(keys_), ", "))). " *
            "What to do: keep the videos of each camera in their own session.")
        out = first(named)
        haskey(out, "source") || (out["source"] = get(out, "gpmf", nothing) isa AbstractDict ? "gpmf" : get(out, "container", nothing) isa AbstractDict ? "container" : "user")
        return out
    end
    if ident isa AbstractDict && haskey(ident, "source")
        out = Dict{String,Any}(string(k) => v for (k, v) in ident)
        haskey(out, "name") || (out["name"] = rig["camera"]["name"])
        return out
    end
    source = gpmf !== nothing ? "gpmf" : container isa AbstractDict ? "container" : "user"
    return Dict{String,Any}("source" => source, "name" => rig["camera"]["name"], "gpmf" => gpmf, "container" => container)
end

"""The rig setting of a session: `setting_id` when given, else the unique setting whose match the identity satisfies."""
function _cf21_setting(rig, identity, setting_id)
    ids = [string(s["id"]) for s in rig["camera"]["settings"]]
    if setting_id !== nothing
        string(setting_id) in ids || error("Setting \"$setting_id\" is not one of this rig's camera settings ($(join(ids, ", "))).")
        return string(setting_id)
    end
    hits = [string(s["id"]) for s in rig["camera"]["settings"] if setting_matches_2_1(get(s, "match", Dict()), identity)]
    length(hits) == 1 || error(isempty(hits) ?
        "This recording matches none of the rig's camera settings ($(join(ids, ", "))). Choose the setting yourself (setting_id)." :
        "This recording matches several camera settings ($(join(hits, ", "))). Choose the setting yourself (setting_id).")
    return only(hits)
end

const CF21_FIT_FAMILIES = ("pinhole", "brown_conrady", "fisheye", "superview", "superview2d")   # brown_conrady: T29

"""
    fit_constrained_v2_1_session(dir; rig, out_dir, preregistration, lens_prior, setting_id=nothing,
        transfer_profiles=String[], fit_status_label=nothing, threads=true, event_gate=:none) -> Dict

The binding-free protocol-4..6 session fit of `fit_constrained_v2_session` for ANY rig: `rig` is a rig.json path or
Dict (§1), whose array (N ≥ 3 sensors) turns the delays into rays. Inputs in `dir`: the sealed `events.csv`
(`minmax2_d1..d<N>`, reference = 0), `annotations.csv`, `frames.csv`, `annotations.complete.json`, `split.json`,
`session.json`, `estimator_review.csv` (`d1..d<N>`) and, for GoPro cameras, `event_iori.csv`. Without
`event_iori.csv` stage B (EIS) is not applicable and the convention is "none". Same selection, single held-out
replay, deployment refit, transfer test (2.0 or 2.1 profiles of the same rig), coverage and sound-speed
sensitivity. Writes `selection.json`, `evaluation.json`, `calibration_v2_1.json` (schema 2.1), `report.json`,
`comparison.md`, `predictions.csv` in `out_dir`. The uncalibrated baseline is the 2.0 D3 baseline for the D3 array,
otherwise identity mounting through the prior lens. Lens priors: pinhole (radial), fisheye, superview, superview2d.
"""
function fit_constrained_v2_1_session(dir; rig, out_dir, preregistration, lens_prior, setting_id=nothing, transfer_profiles=String[],
        fit_status_label=nothing, threads=true, event_gate=:none, sound_speed_m_s=nothing)
    try
        rig = rig isa AbstractString ? load_rig(rig) : validate_rig(rig)
        am = rig_array(rig)
        prereg = read_json(preregistration); P = prereg["protocol"]
        kind = _cf21_protocol_kind(P)
        haskey(P, "new_session_protocol") || error("session fits need a protocol-4 preregistration")
        S = _cf_settings(P)
        # T29/I08: the generic protocol fits at the calibration take's sound speed; the D3 protocols keep their fixed 1530 m/s
        c_source = "protocol $(P["version"]) sound_speed_m_s (fixed)"
        if kind === :generic
            c_fit, c_source = _cf21_fit_sound_speed(rig, sound_speed_m_s)
            S = merge(S, (c=c_fit, c_sensitivity=c_fit .* (1 .+ Float64.(P["generic"]["sound_speed"]["c_sensitivity_relative"]))))
        elseif sound_speed_m_s !== nothing && Float64(sound_speed_m_s) != S.c
            error("The fit protocol $(P["version"]) fixes the sound speed at $(S.c) m/s, so a measured speed ($(sound_speed_m_s) m/s) cannot be used " *
                "with it. What to do: fit with the generic protocol (preregistration_generic_v3.json), or leave the speed out.")
        end
        methods = _cf21_available_methods(dir)               # T29/I03: only the estimators preparation produced
        loaded = _cf21_session_load(dir, am; estimators=methods); input = loaded.input; session = loaded.session
        m = match(r"^gopro_d3_([AB])$", rig["rig_id"]); preset_device = m === nothing ? nothing : String(m.captures[1])
        device = something(preset_device, rig["rig_id"])
        haskey(session, "device") && string(input.device) != string(session["device"]) && error("device mismatch: events $(input.device), session $(session["device"])")
        # generic prepare writes device = rig_id ("gopro_d3_A"); the D3 v2 prepare writes "A": accept both
        preset_device === nothing || string(input.device) in (preset_device, rig["rig_id"]) || error("the session is from device $(input.device), not rig $(rig["rig_id"])")
        haskey(session, "rig_id") && string(session["rig_id"]) != rig["rig_id"] && error("the session was prepared for rig $(session["rig_id"]), not $(rig["rig_id"])")
        W, H = input.width, input.height; events = input.events
        prior_json = read_json(lens_prior)
        family = string(get(get(prior_json, "model", Dict()), "family", ""))
        family in CF21_FIT_FAMILIES || error("The fit does not support the lens family \"$family\" of $lens_prior yet (supported: $(join(CF21_FIT_FAMILIES, ", "))).")
        base = _cf_lens_prior_from_intrinsics(lens_prior; width=W, height=H)
        zfov = get(session, "zfov_deg", nothing)
        zfov === nothing || !haskey(prior_json, "zfov_deg") || abs(Float64(prior_json["zfov_deg"]) - Float64(zfov)) <= 0.01 ||
            error("lens prior ZFOV $(prior_json["zfov_deg"]) differs from session ZFOV $zfov")
        # T29/I05: a circle is required only for a camera + mode known to have one (GoPro Off); a detected circle is in the prior
        _cf21_needs_image_circle(session, prior_json) && !haskey(prior_json, "image_circle") &&
            error("Off-mode session or prior without an image circle: protocol 4 refuses")
        identity = _cf21_camera_identity(session, rig)
        setting = _cf21_setting(rig, identity, setting_id)
        log_bounds = kind === :generic ? Tuple(log.(Float64.(P["generic"]["model_ladder"]["focal_scale_bounds"]))) :
            _cf_focal_bounds_2(base, W, H, S.hfov_bounds)      # T30e: Off-mode circle-safe HFOV
        obs = Dict(m => _cf21_observations(loaded.methods[m], events, S.c) for m in methods)
        gate = nothing
        if event_gate !== :none
            event_gate === :primary || throw(ArgumentError("event_gate must be :none or :primary"))
            haskey(P, "event_gate") || error("event_gate=:primary needs a protocol-5 preregistration")
            obs, loaded, gate = kind === :generic ? _cf21_apply_generic_gate(obs, loaded, events, am, S.c, P["generic"]["event_gate"]; protocol_version=P["version"]) :
                _cf_apply_event_gate(obs, loaded, events, string(device), P["event_gate"])
        end
        # T29 v4 (generic-4): the picture lag from the training blocks, for rigs that declare camera.video_lag_s and its sd
        rig_lag = pg_video_lag_2(rig); video_lag = nothing
        lagspec = kind === :generic ? _cf21_video_lag_spec(P) : nothing
        if lagspec !== nothing
            _cf21_check_sync_timing_2(loaded.dir, rig)
            lag_sd = get(get(rig, "camera", Dict()), "video_lag_sd_s", nothing)
            if rig_lag.declared && lag_sd !== nothing
                prep = get(session, "video_lag", nothing)
                video_lag = _cf21_estimate_video_lag_2(loaded.dir, obs["gcc"], loaded.train, events, base, lagspec; prior=rig_lag.video_lag_s,
                    prior_sd=Float64(lag_sd), prior_source=rig_lag.record["source"], prep_lag=prep isa AbstractDict ? Float64(prep["video_lag_s"]) : 0.0)
            end
        end
        timing = _cf21_timing_block_2(video_lag, rig_lag.record)
        training = Dict(m => _cf_take(obs[m], loaded.train) for m in keys(obs))
        blocks = loaded.train_blocks; length(blocks) >= 2 || error("fewer than two training blocks with eligible events")
        has_iori = isfile(joinpath(loaded.dir, "event_iori.csv"))
        ev = has_iori ? _cf_session_iori(loaded.dir, events, obs["gcc"].event_row) : nothing
        mkpath(out_dir)
        paths = Dict(name => joinpath(out_dir, name) for name in ("selection.json", "evaluation.json", "calibration_v2_1.json", "report.json", "comparison.md", "predictions.csv"))
        any(isfile, values(paths)) && error("$out_dir already holds session fit products; use a fresh out_dir")
        inputs = Dict{String,Any}("session_dir" => loaded.dir, "input_hashes" => loaded.hashes,
            "preregistration" => Dict("path" => abspath(preregistration), "sha256" => sha256_file(preregistration)),
            "lens_prior" => Dict("path" => abspath(lens_prior), "sha256" => sha256_file(lens_prior)), "source_sha256" => _cf_source_hashes(),
            "fit_v2_1_source_sha256" => Dict(f => sha256_file(joinpath(@__DIR__, f)) for f in ("fit_v2_1.jl", "array_model.jl", "calibration_v2_1.jl")),
            "rig" => Dict("rig_id" => rig["rig_id"], "sha256" => get(rig, "rig_sha256", nothing), "array" => string(am)),
            "protocol_kind" => string(kind), "estimators_available" => collect(methods),
            "sound_speed" => Dict("m_s" => S.c, "source" => c_source))

        # ---- (1) training-only selection: stage A then stage B ------------------------------
        lobo = _cf_lobo(training, blocks, base, W, H, S, log_bounds; methods=methods, threads=threads)
        # an estimator the rig does not have is never finite, so the protocol-6 rule never selects it (D3: both present)
        "srp" in methods || (lobo["srp"] = Dict{String,Any}(l => _cf21_absent_lobo_entry() for l in ("M0", "M1", "M2", "M3")))
        (model, method), rule = _cf_select(lobo, S)
        "srp" in methods || (rule["estimators_available"] = collect(methods))
        candidates = Dict{String,Any}(ladder * "/" * m => Dict{String,Any}("equal_block_mean_median_deg" => lobo[m][ladder].aggregate,
            "lobo_pooled_p90_deg" => lobo[m][ladder].pooled_p90, "fold_scores_deg" => lobo[m][ladder].scores,
            "fold_spread" => _cf_fold_spread([f.fits[ladder].fit for f in lobo[m][ladder].folds], W, H)) for m in methods for ladder in ("M0", "M1", "M2", "M3"))
        if has_iori
            stage_b = _cf_eis_stage(obs[method], loaded.train, blocks, model, base, W, H, S, log_bounds, ev; threads=threads)
            eis_name = stage_b.selected.name; eis_evidence = stage_b.evidence
            fit_train, fit_none, fit_other = stage_b.fit, stage_b.fit_none, stage_b.fit_best_other
            fold_spread = stage_b.evidence["selected_fold_spread"]
        else
            eis_name = "none"
            fit_train = _cf_fit_model(training[method], model, base, W, H, S; log_bounds=log_bounds); fit_none = fit_train; fit_other = nothing
            eis_evidence = Dict{String,Any}("applicable" => false, "selected" => "none", "model" => model,
                "reason" => "no event_iori.csv: the camera records no orientation (IORI), so stage B is not applicable")
            fold_spread = candidates[model * "/" * method]["fold_spread"]
        end
        selection = Dict{String,Any}("schema_version" => "clicker-constrained-v2-session-selection/1.0", "created_utc" => string(Dates.now(Dates.UTC)) * "Z",
            "device" => string(device), "rig_id" => rig["rig_id"], "setting_id" => setting, "protocol" => P, "inputs" => inputs, "uses_heldout_labels" => false,
            "prior_lens" => base, "train_blocks" => blocks, "rule" => rule, "selected_model" => model, "selected_estimator" => method, "candidates" => candidates,
            "event_gate" => gate, "train_event_ids" => training["gcc"].event_id,
            "eis_selection" => eis_evidence, "eis_selected_convention" => eis_name,
            "full_training_fit" => _cf_fit_dict(fit_train, W, H), "full_training_fit_without_eis" => _cf_fit_dict(fit_none, W, H),
            "full_training_fit_best_selectable_convention" => fit_other === nothing ? nothing : _cf_fit_dict(fit_other, W, H),
            "sequence" => "written before any held-out metric is computed")
        video_lag === nothing || (selection["video_lag"] = video_lag)          # T29 v4: training blocks only
        write_json(paths["selection.json"], selection); selection = read_json(paths["selection.json"]); selection_sha = sha256_file(paths["selection.json"])
        trainfit = _cf_fit_from_dict(selection["full_training_fit"])
        plain = obs[method]
        conv = has_iori ? _cf_obs_with_convention(plain, ev, S.eis, eis_name, loaded.train) : (obs=plain, mats=nothing, candidate=nothing)
        o = conv.obs

        # ---- (2) single held-out replay -----------------------------------------------------
        held = _cf_take(o, loaded.heldout)
        held_v2 = _cf_common(_cf_fit_pixels(trainfit, held), held.x, held.y, trainfit.lens, W, H)
        c_base = kind === :generic ? S.c : 1540.0
        held_base = _cf_common(_cf21_baseline_pixels(held, base, W, H; c=c_base), held.x, held.y, trainfit.lens, W, H)
        evaluation = Dict{String,Any}("schema_version" => "clicker-constrained-v2-session-evaluation/1.0", "created_utc" => string(Dates.now(Dates.UTC)) * "Z",
            "selection_sha256" => selection_sha, "selected" => model * "/" * method, "eis_convention" => eis_name,
            "heldout_event_ids" => held.event_id, "v2_training_only" => held_v2.summary, "uncalibrated_baseline" => held_base.summary,
            "baseline_kind" => _cf21_baseline_kind(am; c=c_base),
            "eis" => has_iori ? _cf_eis_heldout(selection, plain, ev, S, loaded, W, H) : nothing, "reference_lens" => "v2 training-only lens")
        is_d3_array(am) && (evaluation["d3_baseline"] = held_base.summary)
        write_json(paths["evaluation.json"], evaluation); evaluation_sha = sha256_file(paths["evaluation.json"])

        # ---- (3) deployment, baseline, transfer, coverage -----------------------------------
        deploy = _cf_fit_model(o, model, base, W, H, S; log_bounds=log_bounds)
        all_v2 = _cf_common(_cf_fit_pixels(deploy, o), o.x, o.y, deploy.lens, W, H)
        all_base = _cf_common(_cf21_baseline_pixels(o, base, W, H; c=c_base), o.x, o.y, deploy.lens, W, H)
        transfers = Any[]
        for path in transfer_profiles
            profile = validate_calibration_2_1(read_json(path)).data
            profile["rig_id"] == rig["rig_id"] || error("transfer profile $path is for rig $(profile["rig_id"]), not $(rig["rig_id"])")
            tfit, tconv = _cf_profile_fit(profile)
            (tconv != "none" && !has_iori) && error("transfer profile $path applies an EIS correction but this session has no IORI")
            to = has_iori ? _cf_obs_with_convention(plain, ev, S.eis, tconv, loaded.train).obs : plain
            t_all = _cf_common(_cf_fit_pixels(tfit, to), to.x, to.y, deploy.lens, W, H)
            th = _cf_take(to, loaded.heldout); t_held = _cf_common(_cf_fit_pixels(tfit, th), th.x, th.y, trainfit.lens, W, H)
            push!(transfers, Dict{String,Any}("profile" => abspath(path), "sha256" => sha256_file(path), "eis_convention" => tconv,
                "rotation_vs_this_session_deg" => rad2deg(_cf_rotation_distance(tfit.R, deploy.R)),
                "all_eligible_ref_v2_deploy_lens" => t_all.summary, "heldout_ref_v2_training_lens" => t_held.summary))
        end
        coverage = haskey(prior_json, "coverage") ? _cf_coverage_report(lens_prior, o, _cf_fit_angles(deploy, o), W, H) :
            Dict{String,Any}("status" => "no_checkerboard_coverage")
        haskey(coverage, "under_covered_event_ids") && (coverage["n_under_covered_heldout"] = count(in(Set(held.event_id)), coverage["under_covered_event_ids"]))
        c_rows = Any[]
        for c in S.c_sensitivity
            oc = _cf_with_c(o, c); fc = _cf_fit_model(oc, model, base, W, H, S; log_bounds=log_bounds)
            push!(c_rows, Dict("sound_speed_m_s" => c, "focal_px" => _cf_lens_focal(fc.lens), "rotation_change_vs_deployment_deg" => rad2deg(_cf_rotation_distance(fc.R, deploy.R)),
                "in_sample_median_deg" => _cf_quantile(filter(isfinite, _cf_fit_angles(fc, oc)), 0.5)))
        end
        pm3 = only(d for d in S.consensus if d["name"] == "pm3s")
        cons = _cf_consensus(plain, Float64(pm3["window_s"]), Float64(pm3["threshold_deg"]), Int(pm3["min_neighbours"]))
        keep = findall(.!cons.flag); fk = _cf_fit_model(_cf_take(o, intersect(loaded.train, keep)), model, base, W, H, S; log_bounds=log_bounds)
        hk = _cf_take(o, intersect(loaded.heldout, keep))
        consensus = Dict{String,Any}("n_flagged" => count(cons.flag), "heldout_unflagged" => _cf_common(_cf_fit_pixels(fk, hk), hk.x, hk.y, fk.lens, W, H).summary)

        # ---- profile ---------------------------------------------------------------------------
        eis_block = Dict{String,Any}("applied" => false, "evaluated" => has_iori, "selected" => "none",
            "best_selectable_convention" => get(eis_evidence, "best_selectable_convention", nothing),
            "selection" => has_iori ? "protocol 4 stage B, training leave-block-out" : "not applicable (no IORI)")
        rotation = deploy.R
        if conv.mats !== nothing
            rotation = conv.mats.E_ref * deploy.R; cand = conv.candidate
            eis_block = Dict{String,Any}("applied" => true, "source" => "GPMF IORI (prepare_v2 event_iori.csv)", "component_order" => cand.order,
                "exponent_s" => cand.s, "axis_map_gopro_to_camera" => cand.map, "axis_matrix_T" => _pf_rows(cand.T),
                "model" => "image-frame ray = E(t)*R_body*u, E(t) = (T*Q(q(t))*T')^s", "rotation_array_to_body" => _pf_rows(deploy.R),
                "reference_quaternion_wxyz" => conv.mats.q_ref, "E_ref" => _pf_rows(conv.mats.E_ref),
                "rotation_array_to_camera_meaning" => "E_ref*R_body: the image frame at the reference IORI, for consumers that do not apply EIS",
                "time_reference" => "frame PTS within the chapter", "interpolation" => "slerp", "missing_iori" => "use E_ref",
                "selection" => "protocol 4 stage B, training leave-block-out", "convention_confirmed_by_gopro_documentation" => false)
        end
        session_date = let files = get(session, "recorder_files", Any[]); isempty(files) ? nothing : get(first(files), "bext_date", nothing) end
        session_date === nothing && (session_date = get(session, "recording_date", nothing))
        valid_from = session_date !== nothing ? session_date : get(get(rig, "mount", Dict()), "mounted_on", nothing)
        metrics = Dict{String,Any}("angular_error_definition" => P["common_metric"], "heldout_reused_training_only" => held_v2.summary,
            "heldout_uncalibrated_baseline" => held_base.summary, "uncalibrated_in_sample" => all_base.summary, "baseline_kind" => _cf21_baseline_kind(am; c=c_base),
            "deployment_in_sample" => all_v2.summary,
            "lobo_equal_block_mean_median_deg" => candidates[model * "/" * method]["equal_block_mean_median_deg"],
            "fold_stability" => fold_spread, "transfer" => transfers, "c_sensitivity" => c_rows,
            "temporal_consensus_pm3s" => consensus, "lens_coverage" => Dict(k => v for (k, v) in coverage if k != "under_covered_event_ids"),
            "eis" => evaluation["eis"], "selection_rule" => rule, "fit_estimator" => method, "event_gate" => gate)
        if is_d3_array(am)
            metrics["heldout_d3_baseline"] = held_base.summary; metrics["d3_baseline_in_sample"] = all_base.summary
        end
        video_lag === nothing || (metrics["video_lag"] = video_lag)
        provenance = merge(inputs, Dict{String,Any}("selection_sha256" => selection_sha, "evaluation_sha256" => evaluation_sha,
            "software" => Dict("Julia" => string(VERSION), "Optim" => string(pkgversion(Optim))), "git_commit" => _cf_git_commit(),
            "created_utc" => string(Dates.now(Dates.UTC)) * "Z", "session" => Dict("eis_mode" => get(session, "eis_mode", nothing), "date" => session_date),
            "lens_family" => family,
            # T29/I05: where the stabilisation label came from, and the circle S2 detected (separately)
            "stabilisation_source" => _cf21_stabilisation_source(session),
            "image_circle_source" => haskey(prior_json, "image_circle") ? "detected by S2 (in the lens prior)" : "none",
            "image_circle_required" => _cf21_needs_image_circle(session, prior_json)))
        fs_hz = Float64(first(events.fs))
        write_calibration_v2_1(paths["calibration_v2_1.json"]; rig=rig, setting_id=setting, rotation=rotation, lens=deploy.lens, width=W, height=H,
            sound_speed_m_s=S.c, model_ladder_choice=model, metrics=metrics, provenance=provenance, camera_identity=identity, sample_rate_hz=fs_hz,
            valid_from=valid_from, lens_mode=get(session, "lens_mode", nothing), zfov_deg=zfov, eis_mode=get(session, "eis_mode", nothing),
            extra=merge(Dict{String,Any}("eis_correction" => eis_block, "fit_status" => something(fit_status_label, "fitted_constrained_session"),
                "deployment_fit" => _cf_fit_dict(deploy, W, H), "event_gate" => gate,
                "deployment_fit_scope" => "selected candidate refit on all eligible events after the frozen selection and the single held-out replay"),
                timing === nothing ? Dict{String,Any}() : Dict{String,Any}("timing" => timing)))       # T29 v4: the runtime's video lag
        n = length(o.x); dp = _cf_fit_pixels(deploy, o)
        predictions = DataFrame(event_id=o.event_id, frame_id=o.frame, split=[input.split[r] for r in o.event_row], block=o.block,
            annotation_x=o.x, annotation_y=o.y, estimator=fill(method, n), acoustic_status=o.acoustic_status,
            v2_deploy_x=first.(dp), v2_deploy_y=last.(dp), v2_deploy_angle_deg=all_v2.angles, uncalibrated_angle_deg=all_base.angles,
            consensus_pm3s=cons.status, iori_status=has_iori ? ev.status : fill("not_applicable", n), eis_convention=fill(eis_name, n))
        temporary = paths["predictions.csv"] * ".tmp." * string(getpid()); CSV.write(temporary, predictions); mv(temporary, paths["predictions.csv"]; force=true)
        report = Dict{String,Any}("schema_version" => "clicker-constrained-v2-1-session-report/1.0", "device" => string(device), "rig_id" => rig["rig_id"],
            "setting_id" => setting, "selected" => model * "/" * method, "eis_convention" => eis_name, "metrics" => metrics,
            "deployment_fit" => _cf_fit_dict(deploy, W, H), "event_gate" => gate, "protocol_version" => P["version"],
            "selection_sha256" => selection_sha, "evaluation_sha256" => evaluation_sha, "calibration_v2_1_sha256" => sha256_file(paths["calibration_v2_1.json"]),
            "outputs" => Dict(k => abspath(v) for (k, v) in paths))
        write_json(paths["report.json"], report)
        io = IOBuffer()
        println(io, "### Session $(basename(loaded.dir)) rig $(rig["rig_id"]) setting $(setting): v2 $(model)/$(method), EIS $(eis_name)"); println(io)
        cols = [("v2 training-only", held_v2.summary), ("uncalibrated", held_base.summary)]
        for t in transfers; push!(cols, ("transfer " * basename(t["profile"]), t["heldout_ref_v2_training_lens"])); end
        print(io, _cf_markdown_table("Held-out replay (reference = v2 training lens)", cols))
        cols = [("v2 deploy", all_v2.summary), ("uncalibrated", all_base.summary)]
        for t in transfers; push!(cols, ("transfer " * basename(t["profile"]), t["all_eligible_ref_v2_deploy_lens"])); end
        print(io, _cf_markdown_table("All eligible (reference = v2 deployment lens)", cols))
        has_iori && print(io, _cf_eis_markdown(eis_evidence))
        write(paths["comparison.md"], String(take!(io)))
        return report
    catch exception
        log_failure("fit_constrained_v2_1_session $(dir)", exception, catch_backtrace())
        rethrow()
    end
end
