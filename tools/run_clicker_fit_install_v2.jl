# S6/S7 of calibrate_rig: fit -> acceptance -> install for ONE (rig, setting) (T17).
#   julia --project=. --startup-file=no --threads=auto tools/run_clicker_fit_install_v2.jl CONFIG.json [CONFIG.json ...]
# CONFIG (schema "calibrate_rig/fit_install_config/1"; docs/calibrate_rig_contract.md, section sent by T17):
#   rig_path, rig_id, setting_id, device?, campaign, campaign_date, sessions [one dir, or several of one mounting: T30c
#   merged fit, needs rig_path], lens_prior | intrinsics_dir, merge_preregistration?, sound_speeds_m_s? (one per session),
#   fit_preregistration?, event_gate?, transfer_profiles?, precheck_verdict?, lens_coverage_verdict?, clicker_coverage?,
#   remount_declared?, out_dir, stages? | install?, redo?, registry?, valid_from?, note?, dry_run?
# Writes <out_dir>/fit/, acceptance.json, install.json and fit_install_log.json. Exit code 0 when the stages ran
# (fitted OR provisional), 1 on an error (the plain-language message is also in fit_install_log.json).
using Dates
const REPO = normpath(joinpath(@__DIR__, ".."))
isdefined(Main, :ClickerCalibration) || include(joinpath(REPO, "src", "clicker_calibration", "ClickerCalibration.jl"))
const C = ClickerCalibration
for (sym, file) in ((:pixel_status_reasons_2, "pixel_status_2.jl"), (:acceptance_v2, "acceptance_v2.jl"), (:install_profile_v2_1, "install_v2.jl"))
    isdefined(C, sym) || Base.include(C, joinpath(REPO, "src", "clicker_calibration", file))
end

const FIT_INSTALL_SCHEMA = "calibrate_rig/fit_install_config/1"
# the tracked protocol (T28/I04; byte-identical to the former default under the git-ignored calibration_runs/)
const DEFAULT_FIT_PREREG = joinpath(REPO, "calibration_records", "preregistration", "preregistration_v6.json")
# T29: rigs other than the GoPro + D3 presets default to the generic protocol (the driver passes the same)
const GENERIC_FIT_PREREG = joinpath(REPO, "calibration_records", "preregistration", "preregistration_generic_v4.json")  # T29 v4 (amends _v3)
default_fit_prereg(rig_id) = rig_id in ("gopro_d3_A", "gopro_d3_B") ? DEFAULT_FIT_PREREG : GENERIC_FIT_PREREG
const FIT_PRODUCTS = ("selection.json", "evaluation.json", "report.json", "comparison.md", "predictions.csv")   # + the profile
const FIT_PROFILES = ("calibration_v2_1.json", "calibration_v2.json")   # generic fit / D3 fit

struct PlainError <: Exception; msg::String; end
Base.showerror(io::IO, e::PlainError) = print(io, e.msg)
plain(msg) = throw(PlainError(msg))
_abs(p, base) = p === nothing ? nothing : isabspath(p) ? String(p) : normpath(joinpath(base, p))

function _redo_stages(cfg)
    redo = String.(something(get(cfg, "redo", nothing), String[]))
    "fit" in redo && plain("A finished fit is never redone in place. Use a new out_dir to fit again.")
    all(in(("acceptance", "install")), redo) || plain("\"redo\" may list only \"acceptance\" and \"install\".")
    return redo
end

"""Keep an earlier stage output (never deleted): <name>.<UTC stamp>.json beside it."""
function _archive(path)
    isfile(path) || return nothing
    stem = replace(path, r"\.json$" => "") * "." * Dates.format(now(UTC), "yyyymmddTHHMMSS") * "Z"
    dest = stem * ".json"; k = 1
    while ispath(dest); k += 1; dest = "$(stem)_$(k).json"; end   # two archives in one second (T28)
    mv(path, dest)
    return dest
end

"""Resolve and check a CONFIG dict. Paths are relative to the CONFIG file's folder."""
function fit_install_config(cfg::AbstractDict, base::AbstractString)
    get(cfg, "schema_version", get(cfg, "schema", nothing)) == FIT_INSTALL_SCHEMA ||
        plain("The settings file is not a fit/install configuration (schema_version must be \"$FIT_INSTALL_SCHEMA\").")
    for k in ("setting_id", "campaign_date", "sessions", "out_dir")
        haskey(cfg, k) && cfg[k] !== nothing || plain("The settings file is missing \"$k\".")
    end
    rig_path = _abs(get(cfg, "rig_path", nothing), base)
    rig = rig_path === nothing ? nothing : (isdefined(C, :load_rig) ? getfield(C, :load_rig)(rig_path) : C.read_json(rig_path))
    rig_id = something(get(cfg, "rig_id", nothing), rig === nothing ? nothing : get(rig, "rig_id", nothing), Some(nothing))
    rig_id === nothing && plain("The settings file names no rig (rig_id or rig_path).")
    rig !== nothing && get(rig, "rig_id", rig_id) != rig_id && plain("rig_id \"$rig_id\" differs from the rig file's \"$(rig["rig_id"])\".")
    device = get(cfg, "device", nothing)
    device === nothing && (m = match(r"^gopro_d3_([AB])$", rig_id); m === nothing || (device = m.captures[1]))
    sessions = [_abs(s, base) for s in cfg["sessions"]]
    isempty(sessions) && plain("The settings file lists no clicker session (\"sessions\").")
    length(unique(sessions)) == length(sessions) || plain("The same clicker session folder is listed twice in \"sessions\". List each session once.")
    for s in sessions
        isdir(s) || plain("The clicker session folder $s does not exist.")
    end
    # T30c: several sessions of one mounting are fitted together (generic array fit only)
    length(sessions) > 1 && rig_path === nothing && plain("Fitting several sessions together needs the rig file (rig_path).")
    speeds = get(cfg, "sound_speeds_m_s", nothing)
    speeds === nothing || length(speeds) == length(sessions) || plain("Give one sound speed per session in \"sound_speeds_m_s\".")
    lens = _abs(get(cfg, "lens_prior", nothing), base)
    lens === nothing && get(cfg, "intrinsics_dir", nothing) !== nothing && (lens = joinpath(_abs(cfg["intrinsics_dir"], base), "intrinsics.json"))
    stages = haskey(cfg, "stages") ? String.(cfg["stages"]) : get(cfg, "install", true) === false ? ["fit", "acceptance"] : ["fit", "acceptance", "install"]
    all(in(("fit", "acceptance", "install")), stages) || plain("Unknown stage in \"stages\": $(join(stages, ", ")).")
    remount = get(cfg, "remount_declared", nothing)
    remount === nothing && (remount = rig === nothing ? false : get(something(get(rig, "mount", nothing), Dict()), "remount_declared", false) === true)
    return (; cfg, rig, rig_path, rig_id=String(rig_id), device, setting_id=String(cfg["setting_id"]), session=first(sessions), sessions,
        merge_prereg=something(_abs(get(cfg, "merge_preregistration", nothing), base), C.default_merge_preregistration_2()),
        sound_speeds=speeds,
        lens_prior=lens, out_dir=_abs(cfg["out_dir"], base), stages, remount_declared=remount === true,
        campaign=get(cfg, "campaign", nothing), campaign_date=C._v2_registry_date(cfg["campaign_date"]),
        valid_from=C._v2_registry_date(something(get(cfg, "valid_from", nothing), cfg["campaign_date"])),
        fit_prereg=something(_abs(get(cfg, "fit_preregistration", nothing), base), default_fit_prereg(String(rig_id))),
        sound_speed=get(cfg, "sound_speed_m_s", nothing),
        event_gate=Symbol(something(get(cfg, "event_gate", nothing), "primary")),
        transfer=[_abs(p, base) for p in something(get(cfg, "transfer_profiles", nothing), String[])],
        transfer_prev=get(cfg, "transfer_previous_profile", false) === true,
        precheck=_abs(get(cfg, "precheck_verdict", nothing), base), lens_cov=_abs(get(cfg, "lens_coverage_verdict", nothing), base),
        clicker_cov=_abs(get(cfg, "clicker_coverage", nothing), base), registry=_abs(get(cfg, "registry", nothing), base),
        note=string(something(get(cfg, "note", nothing), "")), dry_run=get(cfg, "dry_run", false) === true,
        redo=_redo_stages(cfg))
end

_sha_or_nothing(p) = p !== nothing && isfile(p) ? C.sha256_file(p) : nothing

"""
    fit_inputs_mismatch(c, fit_dir) -> Vector{String}

T28/I02: what differs between the inputs recorded by a finished fit (selection.json `inputs`) and the inputs of
this run: the preregistration and lens contents, and the session files the fit hashed. Empty when they agree.
"""
function fit_inputs_mismatch(c, fit_dir)
    sel = C.read_json(joinpath(fit_dir, "selection.json"))
    inp = get(sel, "inputs", nothing)
    out = String[]
    inp isa AbstractDict || return out      # no record of the inputs: nothing to compare
    rec(k) = get(something(get(inp, k, nothing), Dict()), "sha256", nothing)
    r = rec("preregistration"); r === nothing || r == _sha_or_nothing(c.fit_prereg) || push!(out, "the fit protocol (preregistration)")
    r = rec("lens_prior"); r === nothing || r == _sha_or_nothing(c.lens_prior) || push!(out, "the lens measurement")
    recorded = get(inp, "sessions", nothing)        # T30c: a merged fit records every session
    if recorded isa AbstractVector
        [string(get(x, "session_dir", "")) for x in recorded] == c.sessions || push!(out, "the list of sessions")
        for x in recorded, (name, sha) in something(get(x, "input_hashes", nothing), Dict())
            p = joinpath(string(get(x, "session_dir", "")), string(name))
            sha isa AbstractString && isfile(p) && C.sha256_file(p) != sha && push!(out, "the session file $(name) of $(basename(dirname(p)))")
        end
        return out
    end
    length(c.sessions) == 1 || push!(out, "the list of sessions")
    for (name, sha) in something(get(inp, "input_hashes", nothing), Dict())
        p = joinpath(c.session, string(name))
        sha isa AbstractString && isfile(p) && C.sha256_file(p) != sha && push!(out, "the session file $(name)")
    end
    return out
end

"""
T30c: the transfer profiles of a fit: the configured ones, plus (`transfer_previous_profile`) the installed profile of the
same rig and setting valid the day before this campaign (e.g. the 2026-11-25 profile for a 2026-12-03 campaign). Its
numbers on the new session are the transfer test of the merge rules (preregistration_v8_merge.json); no refit.
"""
function transfer_profiles_2(c)
    out = copy(c.transfer)
    c.transfer_prev || return out
    m = c.rig === nothing ? Dict() : get(get(c.rig, "camera", Dict()), "match", Dict())
    key = something(get(m, "casn", nothing), get(m, "serial", nothing), Some(nothing))
    p = C.previous_profile_v2_1(; rig_id=c.rig_id, setting_id=c.setting_id, camera_key=key, before=c.valid_from, registry=c.registry)
    p === nothing && return out
    get(C.validate_calibration_2_1(C.read_json(p)).data, "setting_id", nothing) == c.setting_id && !(p in out) && push!(out, p)
    return out
end

function stage_fit(c, fit_dir)
    isfile(c.fit_prereg) || plain("The fit protocol $(c.fit_prereg) cannot be read. Point \"fit_preregistration\" at a readable " *
        "preregistration file (the default is calibration_records/preregistration/preregistration_v6.json in this program's folder).")
    have = [f for f in (FIT_PRODUCTS..., FIT_PROFILES...) if isfile(joinpath(fit_dir, f))]
    if length(intersect(have, FIT_PRODUCTS)) == length(FIT_PRODUCTS) && any(in(have), FIT_PROFILES)
        diff = fit_inputs_mismatch(c, fit_dir)
        isempty(diff) || plain("The folder $fit_dir holds a fit made from other inputs ($(join(diff, ", ")) changed). " *
            "A finished fit is never redone in place: use a new out_dir to fit again.")
        return "skipped: the fit results already exist in $fit_dir (same inputs)"
    end
    isempty(have) || plain("The folder $fit_dir holds an unfinished fit ($(join(have, ", "))). Move it away, then run this step again.")
    c.lens_prior !== nothing && isfile(c.lens_prior) || plain("No lens measurement (intrinsics.json) was found for this setting: " *
        "$(something(c.lens_prior, "none given")). Run the checkerboard step for this camera setting first.")
    if length(c.sessions) > 1
        C.fit_constrained_v2_1_sessions_2(c.sessions; rig=c.rig_path, setting_id=c.setting_id, out_dir=fit_dir, preregistration=c.fit_prereg,
            lens_prior=c.lens_prior, merge_rules=c.merge_prereg, transfer_profiles=transfer_profiles_2(c), event_gate=c.event_gate,
            sound_speeds_m_s=c.sound_speeds !== nothing ? c.sound_speeds : c.sound_speed === nothing ? nothing : fill(c.sound_speed, length(c.sessions)))
        return "fitted $(length(c.sessions)) sessions together (merged fit, fit_constrained_v2_1_sessions_2)"
    end
    if c.rig_path !== nothing && isdefined(C, :fit_constrained_v2_1_session)
        getfield(C, :fit_constrained_v2_1_session)(c.session; rig=c.rig_path, setting_id=c.setting_id, out_dir=fit_dir,
            preregistration=c.fit_prereg, lens_prior=c.lens_prior, transfer_profiles=c.transfer, event_gate=c.event_gate,
            sound_speed_m_s=c.sound_speed)
        return "fitted with the generic array fit (fit_constrained_v2_1_session)"
    end
    c.device in ("A", "B") || plain("Rig $(c.rig_id) needs the generic array fit, which is not available in this version yet.")
    C.fit_constrained_v2_session(c.session; device=c.device, out_dir=fit_dir, preregistration=c.fit_prereg, lens_prior=c.lens_prior,
        transfer_profiles=c.transfer, event_gate=c.event_gate)
    return "fitted with the D3 fit (fit_constrained_v2_session, device $(c.device))"
end

function camera_key_and_match(c, profile)
    key = nothing; match_ = nothing
    if c.rig !== nothing
        m = get(get(c.rig, "camera", Dict()), "match", Dict())
        key = something(get(m, "casn", nothing), get(m, "serial", nothing), Some(nothing))
        for s in get(get(c.rig, "camera", Dict()), "settings", [])
            get(s, "id", nothing) == c.setting_id && (match_ = get(s, "match", Dict()))
        end
    end
    key === nothing && (key = C._acc_camera_key(profile))
    if match_ === nothing
        match_ = Dict{String,Any}(k => profile[k] for k in ("eis_mode", "zfov_deg") if get(profile, k, nothing) !== nothing)
    end
    return key, match_
end

"""The rig file's label for this setting (e.g. "Stabilisation off"), or nothing (acceptance then maps eis_mode)."""
function setting_label(c)
    c.rig === nothing && return nothing
    for s in get(get(c.rig, "camera", Dict()), "settings", [])
        get(s, "id", nothing) == c.setting_id && return get(s, "label", nothing)
    end
    return nothing
end

"""T28/I02: what the acceptance result depends on (stored as `resume_inputs` in acceptance.json and compared on resume)."""
function acceptance_inputs(c, fit_dir, prev)
    Dict{String,Any}("candidate_sha256" => _sha_or_nothing(C.acceptance_candidate_path_v2(fit_dir)),
        "fit_files_sha256" => Dict(f => _sha_or_nothing(joinpath(fit_dir, f)) for f in FIT_PRODUCTS),
        "previous_profile" => prev === nothing ? nothing : Dict("path" => prev, "sha256" => C.sha256_file(prev)),
        "remount_declared" => c.remount_declared, "valid_from" => string(c.valid_from), "setting_label" => setting_label(c),
        "lens_coverage_verdict_sha256" => _sha_or_nothing(c.lens_cov), "clicker_coverage_sha256" => _sha_or_nothing(c.clicker_cov),
        "precheck_verdict_sha256" => _sha_or_nothing(c.precheck))
end

function stage_acceptance(c, fit_dir, path)
    profile = C.read_json(C.acceptance_candidate_path_v2(fit_dir))
    key, _ = camera_key_and_match(c, profile)
    prev = c.remount_declared ? nothing :
        C.previous_profile_v2_1(; rig_id=c.rig_id, setting_id=c.setting_id, camera_key=key, before=c.valid_from, registry=c.registry)
    inputs = acceptance_inputs(c, fit_dir, prev)
    changed = false
    if isfile(path) && !("acceptance" in c.redo)
        stored = get(C.read_json(path), "resume_inputs", nothing)
        # results written before T28 have no `resume_inputs`: kept as they are
        stored === nothing || stored == C.JSON.parse(C.JSON.json(C.json_safe(inputs))) && return "skipped: $path already exists (same inputs)"
        stored === nothing && return "skipped: $path already exists"
        changed = true
    end
    old = ("acceptance" in c.redo || changed) ? _archive(path) : nothing
    a = C.acceptance_v2(fit_dir; previous_profile=prev, remount_declared=c.remount_declared, lens_coverage_verdict=c.lens_cov,
        clicker_coverage=c.clicker_cov, setting_label=setting_label(c), out_path=nothing)
    a["precheck_verdict"] = c.precheck === nothing ? nothing :
        Dict("path" => c.precheck, "sha256" => isfile(c.precheck) ? C.sha256_file(c.precheck) : nothing)
    a["rig_id"] = c.rig_id; a["setting_id"] = c.setting_id; a["campaign"] = c.campaign
    a["previous_acceptance"] = old
    a["resume_inputs"] = inputs
    C.write_json(path, a)
    return a["summary"] * (old === nothing ? "" : " (acceptance redone$(changed ? " because its inputs changed" : ""); " *
        "the earlier result is kept as $(basename(old)))")
end

"""
T28/I02: a local install receipt counts only when the TARGET registry still lists its entry, active, with the
profile file's sha256 (a changed `registry`, a deleted profile or a superseded entry install again).
"""
function install_receipt_valid(c, r)
    get(r, "action", "") == "dry_run" && return false
    loc = C.registry_location_v2_1(c.registry)
    loc.v2_1_path !== nothing && get(r, "registry_path", nothing) == loc.v2_1_path || return false
    file = get(something(get(r, "entry", nothing), Dict()), "file", nothing)
    file === nothing && return false
    for x in C.registry_entries_v2_1(c.registry)
        x.origin == :v2_1 && x.lifted["file"] == file && C.registry_entry_active_v2_1(x) || continue
        return isfile(x.path) && C.sha256_file(x.path) == x.lifted["sha256"]
    end
    return false
end

function stage_install(c, fit_dir, acc_path, path)
    isfile(acc_path) || plain("The acceptance step has not run yet ($acc_path is missing); it must run before the install.")
    candidate = C.acceptance_candidate_path_v2(fit_dir)
    if isfile(path)
        r = C.read_json(path)
        same = get(r, "action", "") in ("installed", "already_installed") &&
            get(something(get(r, "candidate", nothing), Dict()), "sha256", nothing) == C.sha256_file(candidate) &&
            get(something(get(r, "acceptance", nothing), Dict()), "sha256", nothing) == C.sha256_file(acc_path)
        same && !("install" in c.redo) && install_receipt_valid(c, r) && return "skipped: already installed ($(r["profile_path"]))"
        get(r, "action", "") == "dry_run" || _archive(path)   # a new acceptance result: install again (supersedes this campaign's entry)
    end
    a = C.read_json(acc_path)
    key, match_ = camera_key_and_match(c, C.read_json(candidate))
    note = isempty(c.note) ? "calibrate_rig campaign $(something(c.campaign, "?")) $(c.campaign_date)" : c.note
    length(c.sessions) > 1 && (note *= "; merged fit of $(length(c.sessions)) sessions: " * join(c.sessions, ", "))   # T30c provenance
    r = C.install_profile_v2_1(candidate; rig_id=c.rig_id, setting_id=c.setting_id, camera_key=key, setting_match=match_,
        valid_from=c.valid_from, status=a["status"], reasons=String.(a["reasons"]), note=note, campaign=c.campaign, acceptance_path=acc_path,
        registry=c.registry, dry_run=c.dry_run, out_path=nothing)
    C.write_json(path, r)
    return get(r, "message", "install plan written (dry run, nothing installed)")
end

"""Run the configured stages; returns the log dict (also written to <out_dir>/fit_install_log.json)."""
function run_fit_install(config_path::AbstractString)
    config_path = abspath(config_path)
    log = Dict{String,Any}("config" => config_path, "started_utc" => string(now(UTC)) * "Z", "stages" => Dict{String,Any}())
    out_dir = nothing
    try
        cfg = C.read_json(config_path)
        out_dir = _abs(get(cfg, "out_dir", nothing), dirname(config_path))
        c = fit_install_config(cfg, dirname(config_path))
        mkpath(c.out_dir)
        fit_dir = joinpath(c.out_dir, "fit"); acc = joinpath(c.out_dir, "acceptance.json"); ins = joinpath(c.out_dir, "install.json")
        for stage in ("fit", "acceptance", "install")
            log["stages"][stage] = Dict{String,Any}("status" => stage in c.stages ? "pending" : "not_requested")
        end
        for stage in ("fit", "acceptance", "install")
            stage in c.stages || continue
            log["stages"][stage] = Dict("status" => "running")
            msg = stage == "fit" ? stage_fit(c, fit_dir) : stage == "acceptance" ? stage_acceptance(c, fit_dir, acc) : stage_install(c, fit_dir, acc, ins)
            log["stages"][stage] = Dict("status" => "done", "message" => msg)
            println("[$stage] ", msg)
        end
        isfile(acc) && (log["acceptance_status"] = C.read_json(acc)["status"])
        log["status"] = "done"
    catch err
        msg = err isa PlainError ? err.msg : "The fit/install step stopped with an error: " * sprint(showerror, err)
        log["status"] = "failed"; log["message"] = msg
        for (k, v) in log["stages"]; v["status"] == "running" && (v["status"] = "failed"; v["message"] = msg); end
        err isa PlainError || C.log_failure("run_clicker_fit_install_v2 $(config_path)", err, catch_backtrace())
        println(stderr, msg)
    finally
        log["finished_utc"] = string(now(UTC)) * "Z"
        out_dir === nothing || (mkpath(out_dir); C.write_json(joinpath(out_dir, "fit_install_log.json"), log))
    end
    return log
end

if abspath(PROGRAM_FILE) == @__FILE__
    # several CONFIGs run one after the other in this one process (Julia starts and compiles once); each writes its own
    # log, and one failure does not stop the others. Exit code 1 when any of them failed.
    isempty(ARGS) && (println(stderr, "usage: julia --project=. tools/run_clicker_fit_install_v2.jl CONFIG.json [CONFIG.json ...]"); exit(2))
    statuses = [run_fit_install(a)["status"] for a in ARGS]   # a list, not a generator: every CONFIG runs
    exit(all(==("done"), statuses) ? 0 : 1)
end
