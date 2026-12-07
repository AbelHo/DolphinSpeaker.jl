# T30c: merged multi-session fit (fit_constrained_v2_1_sessions_2). Several sealed sessions of ONE rig, ONE camera setting
# and ONE mounting are fitted together: one shared rotation (+ the focal scale of the model ladder), one lens prior.
# Rules: calibration_records/preregistration/preregistration_v8_merge.json (amends the session protocols v6 / generic_v4).
#
# Each session keeps its own label-free gate (its own partner file), sound speed, sync and sealed split.json. The
# observations are concatenated after the rays are computed; blocks are made session-qualified
# (block + (k-1) * FM2_BLOCK_STRIDE, k = 1 for the first session), so leave-block-out folds and the held-out set are the
# union of each session's own folds and held-out blocks. Times are offset the same way (k-1) * FM2_TIME_STRIDE_S so the
# temporal-consensus window never mixes sessions. With ONE session every number equals fit_constrained_v2_1_session
# (identity test); the runner keeps using the single-session function for one session.
# Included after fit_v2_1.jl and fit_generic_2.jl. Definitions only; loading does no I/O.

const FM2_BLOCK_STRIDE = 10_000
const FM2_TIME_STRIDE_S = 1.0e7
const FM2_MERGE_SCHEMA = "clicker-merge-preregistration/1.0"

"""The merge rules file the fit requires for more than one session (written by T30c; committed once agreed)."""
default_merge_preregistration_2() = normpath(joinpath(@__DIR__, "..", "..", "calibration_records", "preregistration", "preregistration_v8_merge.json"))

"""Read and check the merge rules: right schema, and they amend this fit protocol (its sha256 is listed)."""
function fm2_merge_rules_2(path, protocol_path)
    isfile(path) || error("Fitting several sessions together needs the pre-registered merge rules ($path), which were not found. " *
        "What to do: fit each session on its own (one session per setting), or ask the person who manages the calibrations to add the merge rules.")
    rules = read_json(path)
    get(rules, "schema_version", "") == FM2_MERGE_SCHEMA || error("$path is not a merge rules file (schema_version $FM2_MERGE_SCHEMA).")
    shas = [string(get(a, "sha256", "")) for a in get(rules, "amends", Any[])]
    sha256_file(protocol_path) in shas || error("The merge rules ($path) do not cover the fit protocol $(protocol_path) (its contents are not " *
        "among the protocols the rules amend). What to do: use the fit protocol the rules name, or fit each session on its own.")
    return rules
end

"""One session's date (recorder BEXT date, else recording_date), as in fit_constrained_v2_1_session."""
function _fm2_session_date(session)
    files = get(session, "recorder_files", Any[])
    d = isempty(files) ? nothing : get(first(files), "bext_date", nothing)
    return d === nothing ? get(session, "recording_date", nothing) : d
end

"""Concatenate per-session observation tuples (no E field) with session-qualified blocks and offset times."""
function _fm2_concat(parts)
    length(parts) == 1 && return only(parts)
    cat1(f) = reduce(vcat, [getfield(p, f) for p in parts])
    return (x=cat1(:x), y=cat1(:y), weight=cat1(:weight), block=cat1(:block), frame=cat1(:frame), event_row=cat1(:event_row),
        tau=ArrayDelays(reduce(vcat, [p.tau.data for p in parts]), first(parts).tau.array), t=cat1(:t), event_id=cat1(:event_id),
        c=first(parts).c, U=reduce(hcat, [p.U for p in parts]), acoustic_valid=cat1(:acoustic_valid), acoustic_status=cat1(:acoustic_status))
end

"""Shift one session's blocks and times by its position k (k = 1: unchanged)."""
_fm2_shift(o, k) = k == 1 ? o : merge(o, (block=o.block .+ (k - 1) * FM2_BLOCK_STRIDE, t=o.t .+ (k - 1) * FM2_TIME_STRIDE_S))

"""Concatenate per-session IORI records (same layout as _cf_session_iori)."""
function _fm2_concat_iori(evs)
    length(evs) == 1 && return only(evs)
    files = Dict{String,Any}(); for (k, e) in enumerate(evs), (n, v) in e.files; files["session$(k)/$(n)"] = v; end
    cat1(f) = reduce(vcat, [getfield(e, f) for e in evs])
    return (q0=reduce(hcat, [e.q0 for e in evs]), q1=reduce(hcat, [e.q1 for e in evs]), alpha=cat1(:alpha), available=cat1(:available),
        clip=cat1(:clip), time=cat1(:time), status=cat1(:status), frame_vs_event_time_gap_s=cat1(:frame_vs_event_time_gap_s),
        files=files, orientation_dir=first(evs).orientation_dir)
end

"""Rays of `o` with per-event sound speeds `cs` (events grouped by speed); returns `o` with new U/validity/status."""
function _fm2_with_cs(o, cs)
    U = fill(NaN, 3, length(o.x)); valid = falses(length(o.x)); status = fill("", length(o.x))
    for c in unique(cs)
        rows = findall(==(c), cs)
        u, v, s = _cf_acoustic(o.tau[rows, :], c)
        U[:, rows] = u; valid[rows] = v; status[rows] = s
    end
    return merge(o, (U=U, acoustic_valid=valid, acoustic_status=status))
end

"""Uncalibrated baseline pixels with each event's own session speed (one call when all speeds agree, as the single fit)."""
function _fm2_baseline_pixels(o, base, W, H, cs, c_base_of)
    cb = [c_base_of(c) for c in cs]
    length(unique(cb)) <= 1 && return _cf21_baseline_pixels(o, base, W, H; c=isempty(cb) ? 1540.0 : first(cb))
    px = Vector{Tuple{Float64,Float64}}(undef, length(o.x))
    for c in unique(cb)
        rows = findall(==(c), cb)
        px[rows] = _cf21_baseline_pixels(_cf_take(o, rows), base, W, H; c=c)
    end
    return px
end

"""
    fit_constrained_v2_1_sessions_2(dirs; rig, out_dir, preregistration, lens_prior, merge_rules=default_merge_preregistration_2(),
        setting_id=nothing, transfer_profiles=String[], fit_status_label=nothing, threads=true, event_gate=:none,
        sound_speeds_m_s=nothing) -> Dict

The protocol-4..6 session fit of `fit_constrained_v2_1_session` over SEVERAL sealed sessions of one rig, one camera setting
and one mounting (merge rules: `merge_rules`, required for more than one session). Refuses sessions that differ in rig
array, camera (camera key), setting (setting id, stabilisation, lens mode, field of view, image size), estimators, or
that were recorded before the rig's declared re-mount date. One `lens_prior` for all. Each session keeps its own gate,
sound speed (`sound_speeds_m_s[k]`, generic protocols only) and split. Writes the products of the single fit
(selection, evaluation, calibration_v2_1, report, comparison, predictions with a `session` column) with the held-out
replay overall AND per session (`evaluation.json` "per_session", `report.json` "sessions"). With one session the numbers
equal the single-session fit.
"""
function fit_constrained_v2_1_sessions_2(dirs; rig, out_dir, preregistration, lens_prior, merge_rules=default_merge_preregistration_2(),
        setting_id=nothing, transfer_profiles=String[], fit_status_label=nothing, threads=true, event_gate=:none, sound_speeds_m_s=nothing)
    dirs = [abspath(String(d)) for d in dirs]
    try
        isempty(dirs) && error("No session was given.")
        length(unique(dirs)) == length(dirs) || error("The same session folder was given twice.")
        sound_speeds_m_s === nothing || length(sound_speeds_m_s) == length(dirs) || error("Give one sound speed per session (or none).")
        rig = rig isa AbstractString ? load_rig(rig) : validate_rig(rig)
        am = rig_array(rig)
        prereg = read_json(preregistration); P = prereg["protocol"]
        kind = _cf21_protocol_kind(P)
        haskey(P, "new_session_protocol") || error("session fits need a protocol-4 preregistration")
        rules = length(dirs) > 1 ? fm2_merge_rules_2(merge_rules, preregistration) : nothing
        S = _cf_settings(P)
        prior_json = read_json(lens_prior)
        family = string(get(get(prior_json, "model", Dict()), "family", ""))
        family in CF21_FIT_FAMILIES || error("The fit does not support the lens family \"$family\" of $lens_prior yet (supported: $(join(CF21_FIT_FAMILIES, ", "))).")
        m = match(r"^gopro_d3_([AB])$", rig["rig_id"]); preset_device = m === nothing ? nothing : String(m.captures[1])
        device = something(preset_device, rig["rig_id"])
        mount = get(rig, "mount", Dict()); mounted_on = get(mount, "mounted_on", nothing)
        rig_lag = pg_video_lag_2(rig); lagspec = kind === :generic ? _cf21_video_lag_spec(P) : nothing
        lag_sd = get(get(rig, "camera", Dict()), "video_lag_sd_s", nothing)
        lagspec !== nothing && rig_lag.declared && lag_sd !== nothing &&
            error("This rig's picture lag is estimated from the clicker data, which a merged fit does not do yet. What to do: fit each session on its own.")

        # ---- each session on its own: load, check, rays at its own speed, its own gate ----------------------------------
        sess = Any[]; methods = nothing; ref = nothing
        for (k, dir) in enumerate(dirs)
            lagspec === nothing || _cf21_check_sync_timing_2(dir, rig)      # as the single fit (generic-4)
            mk = _cf21_available_methods(dir)
            methods === nothing && (methods = mk)
            mk == methods || error("The sessions do not have the same direction estimators ($(join(methods, ", ")) vs $(join(mk, ", ")) in $dir).")
            loaded = _cf21_session_load(dir, am; estimators=methods); input = loaded.input; session = loaded.session
            haskey(session, "device") && string(input.device) != string(session["device"]) && error("device mismatch: events $(input.device), session $(session["device"])")
            preset_device === nothing || string(input.device) in (preset_device, rig["rig_id"]) || error("the session $dir is from device $(input.device), not rig $(rig["rig_id"])")
            haskey(session, "rig_id") && string(session["rig_id"]) != rig["rig_id"] && error("the session $dir was prepared for rig $(session["rig_id"]), not $(rig["rig_id"])")
            rigfile = joinpath(dir, "rig.json")
            if isfile(rigfile)      # driver sessions carry the rig they were prepared with: same array = same hydrophone geometry
                string(rig_array(load_rig(rigfile))) == string(am) || error("The session $dir was prepared with another hydrophone array than this rig " *
                    "(a different mounting). What to do: fit it on its own, or declare the re-mount.")
            end
            zfov = get(session, "zfov_deg", nothing)
            zfov === nothing || !haskey(prior_json, "zfov_deg") || abs(Float64(prior_json["zfov_deg"]) - Float64(zfov)) <= 0.01 ||
                error("lens prior ZFOV $(prior_json["zfov_deg"]) differs from session ZFOV $zfov ($dir)")
            _cf21_needs_image_circle(session, prior_json) && !haskey(prior_json, "image_circle") &&
                error("Off-mode session or prior without an image circle: protocol 4 refuses")
            identity = _cf21_camera_identity(session, rig)
            setting = _cf21_setting(rig, identity, setting_id)
            date = _fm2_session_date(session)
            if get(mount, "remount_declared", false) === true && mounted_on !== nothing && date !== nothing
                string(date) >= string(mounted_on) || error("The session $dir was recorded on $date, before the re-mount on $mounted_on. " *
                    "What to do: leave it out of this calibration.")
            end
            key = (camera=camera_key_2_1(identity), setting=setting, eis=get(session, "eis_mode", nothing), lens_mode=get(session, "lens_mode", nothing),
                zfov=zfov, size=(input.width, input.height))
            if ref === nothing
                ref = key
            else
                key.camera == ref.camera || error("The sessions come from different cameras ($(ref.camera) vs $(key.camera)). What to do: fit each camera on its own.")
                key.setting == ref.setting || error("The sessions are in different camera settings ($(ref.setting) vs $(key.setting)).")
                (key.eis == ref.eis && key.lens_mode == ref.lens_mode && key.size == ref.size) ||
                    error("The sessions were filmed in different camera modes (stabilisation, lens mode or picture size differ): $dir.")
                (key.zfov === nothing) == (ref.zfov === nothing) && (key.zfov === nothing || abs(Float64(key.zfov) - Float64(ref.zfov)) <= 0.01) ||
                    error("The sessions have different fields of view ($(ref.zfov) vs $(key.zfov)).")
            end
            if kind === :generic
                c_k, c_src = _cf21_fit_sound_speed(rig, sound_speeds_m_s === nothing ? nothing : sound_speeds_m_s[k])
            else
                sound_speeds_m_s === nothing || sound_speeds_m_s[k] === nothing || Float64(sound_speeds_m_s[k]) == S.c ||
                    error("The fit protocol $(P["version"]) fixes the sound speed at $(S.c) m/s, so a measured speed cannot be used with it.")
                c_k, c_src = S.c, "protocol $(P["version"]) sound_speed_m_s (fixed)"
            end
            obs = Dict(mm => _cf21_observations(loaded.methods[mm], input.events, c_k) for mm in methods)
            gate = nothing
            if event_gate !== :none
                event_gate === :primary || throw(ArgumentError("event_gate must be :none or :primary"))
                haskey(P, "event_gate") || error("event_gate=:primary needs a protocol-5 preregistration")
                obs, loaded, gate = kind === :generic ? _cf21_apply_generic_gate(obs, loaded, input.events, am, c_k, P["generic"]["event_gate"]; protocol_version=P["version"]) :
                    _cf_apply_event_gate(obs, loaded, input.events, string(device), P["event_gate"])
            end
            has_iori = isfile(joinpath(loaded.dir, "event_iori.csv"))
            ev = has_iori ? _cf_session_iori(loaded.dir, input.events, obs["gcc"].event_row) : nothing
            push!(sess, (dir=loaded.dir, loaded=loaded, input=input, session=session, identity=identity, setting=setting, date=date,
                c=c_k, c_source=c_src, obs=obs, gate=gate, has_iori=has_iori, ev=ev, n=length(obs["gcc"].x)))
        end
        n_s = length(sess); first_s = first(sess)
        length(unique(s.has_iori for s in sess)) == 1 || error("Some sessions have the camera orientation (IORI) and some do not, so they cannot be fitted together.")
        has_iori = first_s.has_iori
        W, H = first_s.input.width, first_s.input.height
        base = _cf_lens_prior_from_intrinsics(lens_prior; width=W, height=H)
        setting = first_s.setting; identity = first_s.identity; session = first_s.session
        c_ref = first_s.c
        if kind === :generic
            S = merge(S, (c=c_ref, c_sensitivity=c_ref .* (1 .+ Float64.(P["generic"]["sound_speed"]["c_sensitivity_relative"]))))
        end
        log_bounds = kind === :generic ? Tuple(log.(Float64.(P["generic"]["model_ladder"]["focal_scale_bounds"]))) :
            _cf_focal_bounds_2(base, W, H, S.hfov_bounds)      # T30e: Off-mode circle-safe HFOV
        timing = _cf21_timing_block_2(nothing, rig_lag.record)

        # ---- merge: session-qualified blocks, offset times, one event vector per estimator ---------------------------
        obs = Dict(mm => _fm2_concat([_fm2_shift(s.obs[mm], k) for (k, s) in enumerate(sess)]) for mm in methods)
        offs = cumsum([0; [s.n for s in sess]])
        sidx = reduce(vcat, [fill(k, s.n) for (k, s) in enumerate(sess)])            # session of each merged event
        cs = [sess[k].c for k in sidx]
        train = reduce(vcat, [s.loaded.train .+ offs[k] for (k, s) in enumerate(sess)])
        heldout = reduce(vcat, [s.loaded.heldout .+ offs[k] for (k, s) in enumerate(sess)])
        length(unique(obs["gcc"].event_id)) == length(obs["gcc"].event_id) || error("Two sessions share event IDs: the same recording was given twice?")
        ev = has_iori ? _fm2_concat_iori([s.ev for s in sess]) : nothing
        split_of(i) = sess[sidx[i]].input.split[obs["gcc"].event_row[i]]
        training = Dict(mm => _cf_take(obs[mm], train) for mm in keys(obs))
        blocks = sort(unique(obs["gcc"].block[train])); length(blocks) >= 2 || error("fewer than two training blocks with eligible events")
        mkpath(out_dir)
        paths = Dict(name => joinpath(out_dir, name) for name in ("selection.json", "evaluation.json", "calibration_v2_1.json", "report.json", "comparison.md", "predictions.csv"))
        any(isfile, values(paths)) && error("$out_dir already holds session fit products; use a fresh out_dir")
        session_inputs = [Dict{String,Any}("index" => k, "session_dir" => s.dir, "input_hashes" => s.loaded.hashes, "date" => s.date,
            "sound_speed" => Dict("m_s" => s.c, "source" => s.c_source), "block_offset" => (k - 1) * FM2_BLOCK_STRIDE,
            "time_offset_s" => (k - 1) * FM2_TIME_STRIDE_S, "n_eligible_after_gate" => s.n, "event_gate" => s.gate,
            "eis_mode" => get(s.session, "eis_mode", nothing)) for (k, s) in enumerate(sess)]
        inputs = Dict{String,Any}("session_dir" => first_s.dir, "input_hashes" => first_s.loaded.hashes, "sessions" => session_inputs,
            "preregistration" => Dict("path" => abspath(preregistration), "sha256" => sha256_file(preregistration)),
            "lens_prior" => Dict("path" => abspath(lens_prior), "sha256" => sha256_file(lens_prior)), "source_sha256" => _cf_source_hashes(),
            "fit_v2_1_source_sha256" => Dict(f => sha256_file(joinpath(@__DIR__, f)) for f in ("fit_v2_1.jl", "array_model.jl", "calibration_v2_1.jl", "fit_multi_2.jl")),
            "rig" => Dict("rig_id" => rig["rig_id"], "sha256" => get(rig, "rig_sha256", nothing), "array" => string(am)),
            "protocol_kind" => string(kind), "estimators_available" => collect(methods),
            "sound_speed" => Dict("m_s" => c_ref, "source" => first_s.c_source, "per_session_m_s" => [s.c for s in sess]))
        merge_block = Dict{String,Any}("n_sessions" => n_s, "rules" => rules === nothing ? nothing :
                Dict("path" => abspath(merge_rules), "sha256" => sha256_file(merge_rules), "id" => get(rules, "id", nothing)),
            "block_stride" => FM2_BLOCK_STRIDE, "time_stride_s" => FM2_TIME_STRIDE_S, "lens_prior_for_all_sessions" => abspath(lens_prior),
            "shared" => "one rotation (+ focal scale of the model ladder), one lens prior, one EIS convention",
            "per_session" => "gate, sound speed, sync, sealed split, blocks")

        # ---- (1) training-only selection: stage A then stage B (identical calls to the single fit) -----------------------
        lobo = _cf_lobo(training, blocks, base, W, H, S, log_bounds; methods=methods, threads=threads)
        "srp" in methods || (lobo["srp"] = Dict{String,Any}(l => _cf21_absent_lobo_entry() for l in ("M0", "M1", "M2", "M3")))
        (model, method), rule = _cf_select(lobo, S)
        "srp" in methods || (rule["estimators_available"] = collect(methods))
        candidates = Dict{String,Any}(ladder * "/" * mm => Dict{String,Any}("equal_block_mean_median_deg" => lobo[mm][ladder].aggregate,
            "lobo_pooled_p90_deg" => lobo[mm][ladder].pooled_p90, "fold_scores_deg" => lobo[mm][ladder].scores,
            "fold_spread" => _cf_fold_spread([f.fits[ladder].fit for f in lobo[mm][ladder].folds], W, H)) for mm in methods for ladder in ("M0", "M1", "M2", "M3"))
        if has_iori
            stage_b = _cf_eis_stage(obs[method], train, blocks, model, base, W, H, S, log_bounds, ev; threads=threads)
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
        # per-session leave-block-out of the selected candidate (its folds, grouped by the session of the left-out block)
        sel_folds = lobo[method][model].folds
        lobo_per_session = [Dict{String,Any}("session" => k, "n_folds" => count(f -> div(f.block, FM2_BLOCK_STRIDE) == k - 1, sel_folds),
            "equal_block_mean_median_deg" => (sc = [f.fits[model].score for f in sel_folds if div(f.block, FM2_BLOCK_STRIDE) == k - 1];
                isempty(sc) ? nothing : mean(sc))) for k in 1:n_s]
        selection = Dict{String,Any}("schema_version" => "clicker-constrained-v2-session-selection/1.0", "created_utc" => string(Dates.now(Dates.UTC)) * "Z",
            "device" => string(device), "rig_id" => rig["rig_id"], "setting_id" => setting, "protocol" => P, "inputs" => inputs, "uses_heldout_labels" => false,
            "prior_lens" => base, "train_blocks" => blocks, "rule" => rule, "selected_model" => model, "selected_estimator" => method, "candidates" => candidates,
            "event_gate" => n_s == 1 ? first_s.gate : Dict{String,Any}("per_session" => [s.gate for s in sess]), "train_event_ids" => training["gcc"].event_id,
            "eis_selection" => eis_evidence, "eis_selected_convention" => eis_name,
            "full_training_fit" => _cf_fit_dict(fit_train, W, H), "full_training_fit_without_eis" => _cf_fit_dict(fit_none, W, H),
            "full_training_fit_best_selectable_convention" => fit_other === nothing ? nothing : _cf_fit_dict(fit_other, W, H),
            "merge" => merge_block, "lobo_per_session" => lobo_per_session,
            "sequence" => "written before any held-out metric is computed")
        write_json(paths["selection.json"], selection); selection = read_json(paths["selection.json"]); selection_sha = sha256_file(paths["selection.json"])
        trainfit = _cf_fit_from_dict(selection["full_training_fit"])
        plain = obs[method]
        conv = has_iori ? _cf_obs_with_convention(plain, ev, S.eis, eis_name, train) : (obs=plain, mats=nothing, candidate=nothing)
        o = conv.obs
        c_base_of(c) = kind === :generic ? c : 1540.0

        # ---- (2) single held-out replay, overall and per session ------------------------------------------------------
        held = _cf_take(o, heldout)
        held_v2 = _cf_common(_cf_fit_pixels(trainfit, held), held.x, held.y, trainfit.lens, W, H)
        held_base = _cf_common(_fm2_baseline_pixels(held, base, W, H, cs[heldout], c_base_of), held.x, held.y, trainfit.lens, W, H)
        per_session_held = Any[]
        for k in 1:n_s
            hk = [i for i in heldout if sidx[i] == k]; ok = _cf_take(o, hk)
            push!(per_session_held, Dict{String,Any}("session" => k, "session_dir" => sess[k].dir, "date" => sess[k].date, "n_heldout" => length(hk),
                "v2_training_only" => _cf_common(_cf_fit_pixels(trainfit, ok), ok.x, ok.y, trainfit.lens, W, H).summary,
                "uncalibrated_baseline" => _cf_common(_fm2_baseline_pixels(ok, base, W, H, cs[hk], c_base_of), ok.x, ok.y, trainfit.lens, W, H).summary))
        end
        evaluation = Dict{String,Any}("schema_version" => "clicker-constrained-v2-session-evaluation/1.0", "created_utc" => string(Dates.now(Dates.UTC)) * "Z",
            "selection_sha256" => selection_sha, "selected" => model * "/" * method, "eis_convention" => eis_name,
            "heldout_event_ids" => held.event_id, "v2_training_only" => held_v2.summary, "uncalibrated_baseline" => held_base.summary,
            "baseline_kind" => _cf21_baseline_kind(am; c=c_base_of(c_ref)),
            "eis" => has_iori ? _cf_eis_heldout(selection, plain, ev, S, (train=train, heldout=heldout), W, H) : nothing, "reference_lens" => "v2 training-only lens",
            "per_session" => per_session_held)
        is_d3_array(am) && (evaluation["d3_baseline"] = held_base.summary)
        write_json(paths["evaluation.json"], evaluation); evaluation_sha = sha256_file(paths["evaluation.json"])

        # ---- (3) deployment, baseline, transfer (overall and per session), coverage --------------------------------------
        deploy = _cf_fit_model(o, model, base, W, H, S; log_bounds=log_bounds)
        all_v2 = _cf_common(_cf_fit_pixels(deploy, o), o.x, o.y, deploy.lens, W, H)
        all_base = _cf_common(_fm2_baseline_pixels(o, base, W, H, cs, c_base_of), o.x, o.y, deploy.lens, W, H)
        transfers = Any[]
        for path in transfer_profiles
            profile = validate_calibration_2_1(read_json(path)).data
            profile["rig_id"] == rig["rig_id"] || error("transfer profile $path is for rig $(profile["rig_id"]), not $(rig["rig_id"])")
            tfit, tconv = _cf_profile_fit(profile)
            (tconv != "none" && !has_iori) && error("transfer profile $path applies an EIS correction but this session has no IORI")
            to = has_iori ? _cf_obs_with_convention(plain, ev, S.eis, tconv, train).obs : plain
            t_all = _cf_common(_cf_fit_pixels(tfit, to), to.x, to.y, deploy.lens, W, H)
            th = _cf_take(to, heldout); t_held = _cf_common(_cf_fit_pixels(tfit, th), th.x, th.y, trainfit.lens, W, H)
            per = Any[]
            for k in 1:n_s
                ak = findall(==(k), sidx); hk = [i for i in heldout if sidx[i] == k]
                tak = _cf_take(to, ak); thk = _cf_take(to, hk)
                push!(per, Dict{String,Any}("session" => k, "session_dir" => sess[k].dir, "date" => sess[k].date,
                    "all_eligible_ref_v2_deploy_lens" => _cf_common(_cf_fit_pixels(tfit, tak), tak.x, tak.y, deploy.lens, W, H).summary,
                    "heldout_ref_v2_training_lens" => _cf_common(_cf_fit_pixels(tfit, thk), thk.x, thk.y, trainfit.lens, W, H).summary))
            end
            push!(transfers, Dict{String,Any}("profile" => abspath(path), "sha256" => sha256_file(path), "eis_convention" => tconv,
                "rotation_vs_this_session_deg" => rad2deg(_cf_rotation_distance(tfit.R, deploy.R)),
                "all_eligible_ref_v2_deploy_lens" => t_all.summary, "heldout_ref_v2_training_lens" => t_held.summary, "per_session" => per))
        end
        coverage = haskey(prior_json, "coverage") ? _cf_coverage_report(lens_prior, o, _cf_fit_angles(deploy, o), W, H) :
            Dict{String,Any}("status" => "no_checkerboard_coverage")
        haskey(coverage, "under_covered_event_ids") && (coverage["n_under_covered_heldout"] = count(in(Set(held.event_id)), coverage["under_covered_event_ids"]))
        c_rows = Any[]
        same_c = length(unique(cs)) <= 1
        for c in S.c_sensitivity
            oc = same_c ? _cf_with_c(o, c) : _fm2_with_cs(o, cs .* (c / c_ref))
            fc = _cf_fit_model(oc, model, base, W, H, S; log_bounds=log_bounds)
            row = Dict{String,Any}("sound_speed_m_s" => c, "focal_px" => _cf_lens_focal(fc.lens), "rotation_change_vs_deployment_deg" => rad2deg(_cf_rotation_distance(fc.R, deploy.R)),
                "in_sample_median_deg" => _cf_quantile(filter(isfinite, _cf_fit_angles(fc, oc)), 0.5))
            same_c || (row["each_session_scaled_by"] = c / c_ref)      # sessions at different speeds: each scaled by the same factor
            push!(c_rows, row)
        end
        pm3 = only(d for d in S.consensus if d["name"] == "pm3s")
        cons = _cf_consensus(plain, Float64(pm3["window_s"]), Float64(pm3["threshold_deg"]), Int(pm3["min_neighbours"]))
        keep = findall(.!cons.flag); fk = _cf_fit_model(_cf_take(o, intersect(train, keep)), model, base, W, H, S; log_bounds=log_bounds)
        hk = _cf_take(o, intersect(heldout, keep))
        consensus = Dict{String,Any}("n_flagged" => count(cons.flag), "heldout_unflagged" => _cf_common(_cf_fit_pixels(fk, hk), hk.x, hk.y, fk.lens, W, H).summary)
        # mount check: the selected model fitted on each session alone vs the merged deployment rotation (descriptive)
        per_session_fit = Any[]
        if n_s > 1
            for k in 1:n_s
                ok = _cf_take(o, findall(==(k), sidx))
                fk1 = _cf_fit_model(ok, model, base, W, H, S; log_bounds=log_bounds)
                push!(per_session_fit, Dict{String,Any}("session" => k, "session_dir" => sess[k].dir, "date" => sess[k].date,
                    "rotation_vs_merged_deployment_deg" => rad2deg(_cf_rotation_distance(fk1.R, deploy.R)),
                    "focal_px" => _cf_lens_focal(fk1.lens), "n_events" => length(ok.x),
                    "merged_deployment_in_session" => _cf_common(_cf_fit_pixels(deploy, ok), ok.x, ok.y, deploy.lens, W, H).summary))
            end
        end

        # ---- profile ---------------------------------------------------------------------------------------------------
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
        dates = [s.date for s in sess if s.date !== nothing]
        session_date = n_s == 1 ? first_s.date : (isempty(dates) ? nothing : minimum(string.(dates)))
        valid_from = session_date !== nothing ? session_date : get(mount, "mounted_on", nothing)
        metrics = Dict{String,Any}("angular_error_definition" => P["common_metric"], "heldout_reused_training_only" => held_v2.summary,
            "heldout_uncalibrated_baseline" => held_base.summary, "uncalibrated_in_sample" => all_base.summary, "baseline_kind" => _cf21_baseline_kind(am; c=c_base_of(c_ref)),
            "deployment_in_sample" => all_v2.summary,
            "lobo_equal_block_mean_median_deg" => candidates[model * "/" * method]["equal_block_mean_median_deg"],
            "fold_stability" => fold_spread, "transfer" => transfers, "c_sensitivity" => c_rows,
            "temporal_consensus_pm3s" => consensus, "lens_coverage" => Dict(k => v for (k, v) in coverage if k != "under_covered_event_ids"),
            "eis" => evaluation["eis"], "selection_rule" => rule, "fit_estimator" => method,
            "event_gate" => selection["event_gate"])
        if is_d3_array(am)
            metrics["heldout_d3_baseline"] = held_base.summary; metrics["d3_baseline_in_sample"] = all_base.summary
        end
        n_s > 1 && (metrics["sessions"] = Dict{String,Any}("heldout" => per_session_held, "lobo" => lobo_per_session, "single_session_fits" => per_session_fit))
        provenance = merge(inputs, Dict{String,Any}("selection_sha256" => selection_sha, "evaluation_sha256" => evaluation_sha,
            "software" => Dict("Julia" => string(VERSION), "Optim" => string(pkgversion(Optim))), "git_commit" => _cf_git_commit(),
            "created_utc" => string(Dates.now(Dates.UTC)) * "Z", "session" => Dict("eis_mode" => get(session, "eis_mode", nothing), "date" => session_date),
            "lens_family" => family, "stabilisation_source" => _cf21_stabilisation_source(session),
            "image_circle_source" => haskey(prior_json, "image_circle") ? "detected by S2 (in the lens prior)" : "none",
            "image_circle_required" => _cf21_needs_image_circle(session, prior_json), "merge" => merge_block))
        events1 = first_s.input.events
        fs_hz = Float64(first(events1.fs))
        write_calibration_v2_1(paths["calibration_v2_1.json"]; rig=rig, setting_id=setting, rotation=rotation, lens=deploy.lens, width=W, height=H,
            sound_speed_m_s=c_ref, model_ladder_choice=model, metrics=metrics, provenance=provenance, camera_identity=identity, sample_rate_hz=fs_hz,
            valid_from=valid_from, lens_mode=get(session, "lens_mode", nothing), zfov_deg=get(session, "zfov_deg", nothing), eis_mode=get(session, "eis_mode", nothing),
            extra=merge(Dict{String,Any}("eis_correction" => eis_block,
                "fit_status" => something(fit_status_label, n_s == 1 ? "fitted_constrained_session" : "fitted_constrained_sessions_merged"),
                "deployment_fit" => _cf_fit_dict(deploy, W, H), "event_gate" => selection["event_gate"],
                "deployment_fit_scope" => "selected candidate refit on all eligible events after the frozen selection and the single held-out replay" *
                    (n_s == 1 ? "" : " (all sessions)")),
                timing === nothing ? Dict{String,Any}() : Dict{String,Any}("timing" => timing)))
        n = length(o.x); dp = _cf_fit_pixels(deploy, o)
        orig_block = [o.block[i] - (sidx[i] - 1) * FM2_BLOCK_STRIDE for i in 1:n]
        predictions = DataFrame(event_id=o.event_id, frame_id=o.frame, split=[split_of(i) for i in 1:n], block=o.block,
            annotation_x=o.x, annotation_y=o.y, estimator=fill(method, n), acoustic_status=o.acoustic_status,
            v2_deploy_x=first.(dp), v2_deploy_y=last.(dp), v2_deploy_angle_deg=all_v2.angles, uncalibrated_angle_deg=all_base.angles,
            consensus_pm3s=cons.status, iori_status=has_iori ? ev.status : fill("not_applicable", n), eis_convention=fill(eis_name, n),
            session=sidx, session_block=orig_block)
        temporary = paths["predictions.csv"] * ".tmp." * string(getpid()); CSV.write(temporary, predictions); mv(temporary, paths["predictions.csv"]; force=true)
        report = Dict{String,Any}("schema_version" => "clicker-constrained-v2-1-session-report/1.0", "device" => string(device), "rig_id" => rig["rig_id"],
            "setting_id" => setting, "selected" => model * "/" * method, "eis_convention" => eis_name, "metrics" => metrics,
            "deployment_fit" => _cf_fit_dict(deploy, W, H), "event_gate" => selection["event_gate"], "protocol_version" => P["version"],
            "selection_sha256" => selection_sha, "evaluation_sha256" => evaluation_sha, "calibration_v2_1_sha256" => sha256_file(paths["calibration_v2_1.json"]),
            "outputs" => Dict(k => abspath(v) for (k, v) in paths), "merge" => merge_block,
            "sessions" => [Dict{String,Any}("session" => k, "session_dir" => s.dir, "date" => s.date, "sound_speed_m_s" => s.c,
                "n_eligible_after_gate" => s.n, "heldout" => per_session_held[k], "lobo" => lobo_per_session[k],
                "single_session_fit" => n_s > 1 ? per_session_fit[k] : nothing) for (k, s) in enumerate(sess)])
        write_json(paths["report.json"], report)
        io = IOBuffer()
        println(io, "### $(n_s == 1 ? "Session $(basename(first_s.dir))" : "Merged fit of $n_s sessions") rig $(rig["rig_id"]) setting $(setting): v2 $(model)/$(method), EIS $(eis_name)"); println(io)
        for (k, s) in enumerate(sess)
            println(io, "- session $k: $(s.dir) ($(something(s.date, "date unknown")), c = $(s.c) m/s, $(s.n) gated events)")
        end
        println(io)
        cols = [("v2 training-only", held_v2.summary), ("uncalibrated", held_base.summary)]
        for t in transfers; push!(cols, ("transfer " * basename(t["profile"]), t["heldout_ref_v2_training_lens"])); end
        print(io, _cf_markdown_table("Held-out replay, all sessions (reference = v2 training lens)", cols))
        if n_s > 1
            for k in 1:n_s
                cols = [("v2 training-only", per_session_held[k]["v2_training_only"]), ("uncalibrated", per_session_held[k]["uncalibrated_baseline"])]
                for t in transfers; push!(cols, ("transfer " * basename(t["profile"]), t["per_session"][k]["heldout_ref_v2_training_lens"])); end
                print(io, _cf_markdown_table("Held-out replay, session $k ($(something(sess[k].date, "?")))", cols))
            end
        end
        cols = [("v2 deploy", all_v2.summary), ("uncalibrated", all_base.summary)]
        for t in transfers; push!(cols, ("transfer " * basename(t["profile"]), t["all_eligible_ref_v2_deploy_lens"])); end
        print(io, _cf_markdown_table("All eligible (reference = v2 deployment lens)", cols))
        has_iori && print(io, _cf_eis_markdown(eis_evidence))
        write(paths["comparison.md"], String(take!(io)))
        return report
    catch exception
        log_failure("fit_constrained_v2_1_sessions_2 $(join(dirs, ", "))", exception, catch_backtrace())
        rethrow()
    end
end
