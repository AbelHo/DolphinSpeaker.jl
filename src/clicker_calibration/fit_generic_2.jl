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

"""`:d3` for a protocol of versions 1-6 (the D3 presets), `:generic` for the generic protocols (generic-1, -2, -3);
an error otherwise."""
function _cf21_protocol_kind(P)
    P in _cf_known_protocols() && return :d3
    any(f -> P == _cf_json_normal(f()), (constrained_v2_protocol_generic_v1, constrained_v2_protocol_generic_v2,
        constrained_v2_protocol_generic_v3)) && return :generic
    error("The fit protocol in the preregistration file is not a known protocol (versions 1-6, $(GENERIC_PROTOCOL_VERSION), " *
        "$(GENERIC_PROTOCOL_VERSION_2) or $(GENERIC_PROTOCOL_VERSION_3)).")
end

"""The closure threshold of a generic `event_gate` in samples at `fs`: closure_threshold_s x fs (generic-3), else
closure_threshold_samples (generic-1, -2)."""
_cf21_closure_threshold_samples(spec, fs) = haskey(spec, "closure_threshold_s") ? Float64(spec["closure_threshold_s"]) * Float64(fs) :
    Float64(spec["closure_threshold_samples"])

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
