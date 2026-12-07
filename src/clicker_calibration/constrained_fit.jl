# Constrained, identifiable clicker refit and schema-2.0 profiles (plan Step 2, task T3).
# Included inside ClickerCalibration after physical_fit.jl and method_refinement.jl. The pinhole
# methods of _v2_lens_project/_v2_lens_unproject come from calibration_v2.jl (T4) and are needed
# only at call time. Definitions only: including this file performs no I/O or computation.
#
# Fixed physics: relative delay offsets b = 0 (simultaneous F6 sampling); ONE sound speed shared
# by A and B (site default 1530 m/s); lens shape from the prior (a square-pixel centred pinhole
# placeholder until the checkerboard lens model arrives). Free: the array-to-camera rotation R
# (robust weighted Wahba) and the focal scale (bounded 1-D golden search); M2 adds one lens-shape
# parameter. M3 (offsets with a 2 µs Gaussian prior) is a diagnostic and is never selected.
# Existing functions are reused, never edited: _pf_load/_mr_load (data, split, purge, weights),
# project_tdoas (acoustic ray equation), _pf_rotation (Euler convention), _pf_d3_baseline.

# --------------------------------------------------------------------------------------------
# Pre-declared protocol

"""
    constrained_v2_protocol() -> Dict{String,Any}

The complete pre-declared T3 protocol: fixed physics, robust estimator, model ladder, selection
rule, metric definitions and the temporal-consensus declarations. `fit_constrained_v2` runs only
against a preregistration file holding exactly this protocol.
"""
function constrained_v2_protocol()
    return Dict{String,Any}(
        "version"=>"clicker-constrained-v2-protocol/1.0",
        "sound_speed_m_s"=>1530.0,
        "sound_speed_note"=>"one value shared by A and B (same water, same day); fixed, not fitted; overridable at runtime",
        "c_sensitivity_m_s"=>[1500.0,1530.0,1560.0],
        "relative_delay_offsets_s"=>[0.0,0.0,0.0],
        "acoustic_ray"=>"u=[uv; sqrt(1-|uv|^2)], uv=-c*B^-1*tau (project_tdoas equation, offsets 0, +z front branch); |uv|>1 is invalid and counted, never clamped",
        "camera_ray"=>"annotation pixel through the inverse lens model, normalized [xn,yn,1]; an unprojection that fails or does not round-trip to 1e-6 px is invalid",
        "hfov_bounds_deg"=>[60.0,100.0],
        "prior_hfov_deg"=>80.0,
        "prior_reference_zfov_deg"=>122.113,
        "prior_rule"=>"PROVISIONAL placeholder until the checkerboard lens model: square-pixel centred pinhole, f = (width/2)/tan(80deg/2) * 122.113/zfov_device (GPMF ZFOV; equidistant-like rescaling; factor 1 when ZFOV is unknown)",
        "robust"=>Dict{String,Any}(
            "residual"=>"angle between the camera ray of the annotation and R*acoustic ray",
            "scale"=>"1.4826*median(residual) (MAD about the zero target), floored",
            "scale_floor_deg"=>0.5,"huber_k"=>1.345,"tukey_c"=>4.685,
            "sequence"=>"Huber IRLS (scale re-estimated each iteration unless fixed), then Tukey IRLS at the final Huber scale; Wahba/Kabsch SVD with determinant fix at every step",
            "starts"=>["base-weight Wahba","identity"],"start_choice"=>"lower Tukey objective at the common scale",
            "max_iterations"=>500,"rotation_tol_rad"=>1e-10),
        "base_weights"=>"1/(shared-frame count*(uncertainty_px/f)^2), i.e. the _pf_load weight; the common f^2 factor cancels in the normalized objective",
        "population_rule"=>"rays with a valid acoustic direction at b=0 and positive weight; a ray in this population that a candidate lens or offset makes unusable costs the Tukey maximum (no free cap: it can never cost less than a rejected outlier) and is excluded from R",
        "focal_search"=>Dict{String,Any}(
            "parameter"=>"log focal scale relative to the prior lens, bounded so that HFOV stays within hfov_bounds_deg for the prior shape",
            "grid_points"=>15,"golden_tol_log"=>1e-6,
            "objective"=>"population mean of base-weighted Tukey rho(residual/s_ref) at a FIXED reference scale s_ref",
            "scale_rule"=>"s_ref starts at the M0 Huber scale; after a search it is re-estimated at the optimum and the search is repeated while it changes by more than scale_change_rel",
            "scale_change_rel"=>0.05,"max_scale_rounds"=>3),
        "m2_shape"=>Dict{String,Any}(
            "rule"=>"pinhole prior without distortion: additive k1 in pinhole_k1_bounds; otherwise a multiplicative distortion scale in shape_scale_bounds (fisheye k1..k4; superview non-linear remap terms with a1 compensated to keep sum(a), or the inner distortion when the remap is linear)",
            "pinhole_k1_bounds"=>[-0.3,0.3],"shape_scale_bounds"=>[0.0,2.0],
            "search"=>"golden section over the shape parameter (grid then bracket), inner focal golden search",
            "grid_points"=>9,"golden_tol"=>1e-4),
        "m3"=>Dict{String,Any}(
            "rule"=>"M1 + relative offsets b1,b2 with independent Gaussian prior sigma; MAP = N_frames*population objective + |b|^2/(2 sigma^2); joint Nelder-Mead over (logistic-bounded log focal scale, b/sigma) from the M1 optimum at the M1 reference scale; population fixed at b=0",
            "offset_prior_sigma_s"=>2e-6,"max_iterations"=>600,"role"=>"diagnostic only; never selected for deployment"),
        "models"=>Dict{String,Any}("M0"=>"R only; focal from the prior","M1"=>"R + focal scale",
            "M2"=>"M1 + one lens-shape parameter","M3"=>"M1 + offsets with Gaussian prior (diagnostic)"),
        "estimators"=>["gcc","srp"],
        "selection"=>Dict{String,Any}(
            "folds"=>"leave-one-training-block-out exactly as _mr_select: validation = one frozen training block, fold training = other training blocks minus any frame in the validation block",
            "fold_score"=>"median angular error over the validation block's events, each model in its own lens; an event without a usable ray scores invalid_score_deg",
            "aggregate"=>"equal-block mean of fold scores","invalid_score_deg"=>180.0,
            "candidates_in_order"=>["M0/gcc","M0/srp","M1/gcc","M1/srp","M2/gcc","M2/srp"],
            "rule"=>"the first candidate in order whose aggregate <= minimum aggregate + max(tie_abs_deg, tie_rel*minimum); M3 is never a candidate",
            "tie_abs_deg"=>0.1,"tie_rel"=>0.02,"uses_heldout"=>false),
        "sequence"=>"(1) selection and the full-training fit are written to selection.json from training blocks only; (2) the reused held-out block is replayed once into evaluation.json; (3) deployment refit on all eligible events; (4) descriptive reports",
        "common_metric"=>"predicted pixel and annotated pixel back-projected through the SAME reference lens (the lens of the compared v2 model: fold lens for leave-block-out, training-only lens for held-out, deployment lens for in-sample) and the angle between the rays; a prediction without a pixel is invalid; pixel errors only for in-frame predictions; v1, v2 and the uncalibrated D3 baseline use identical events",
        "metrics"=>["median/p80/p90 angle (deg) over valid predictions","% within 5 and 10 deg of ELIGIBLE events (invalid = miss)","coverage valid/eligible and in-frame","median/p90 px for in-frame predictions","fold spread: max pairwise rotation angle, focal and HFOV range","c sensitivity: refits at c_sensitivity_m_s"],
        "temporal_consensus"=>[
            Dict{String,Any}("name"=>"pm1s","role"=>"primary","window_s"=>1.0,"threshold_deg"=>10.0,"min_neighbours"=>2),
            Dict{String,Any}("name"=>"pm3s","role"=>"secondary","window_s"=>3.0,"threshold_deg"=>10.0,"min_neighbours"=>2)],
        "temporal_consensus_rule"=>"acoustic direction (fixed c, b=0, same estimator) versus the normalized coordinate-wise median of the OTHER eligible events' valid directions with |dt|<=window_s; flagged when the angle exceeds threshold_deg; fewer than min_neighbours valid neighbours means not flagged (insufficient_neighbours); annotations never enter; truth is never relabelled",
        "temporal_consensus_use"=>"the selected candidate (selection not repeated) is refit without flagged events for training and deployment and evaluated on unflagged events; reported next to the unflagged primary results",
        "declared_note"=>"clicker rate about 1/s: the median eligible event has one neighbour within 1 s, hence the secondary 3 s window")
end

"""
    constrained_v2_protocol_v2() -> Dict{String,Any}

Protocol version 2 (lead amendment, declared before any SuperView/checkerboard-prior fit). It is
version 1 plus: (a) the primary rule is still the leave-block-out median; (b) a tail guard: among
candidates within 0.25 deg of the best primary score, the lowest leave-block-out p90 wins; (c) every
model and estimator is reported with and without the ±3 s consensus flag; plus the lens-prior source.
"""
function constrained_v2_protocol_v2()
    P=constrained_v2_protocol()
    P["version"]="clicker-constrained-v2-protocol/2.0"
    selection=P["selection"]
    selection["rule_version_1"]=selection["rule"]
    selection["rule"]="primary score unchanged (equal-block mean of fold medians). Tail guard: G = candidates (M0..M2 x gcc/srp, never M3) whose primary score <= minimum primary score + tail_guard_window_deg; choose the member of G with the lowest leave-block-out p90; p90 values within max(tie_abs_deg, tie_rel*lowest p90) of the lowest are ties, broken by candidates_in_order (simplest first)"
    selection["tail_guard_window_deg"]=0.25
    selection["lobo_p90"]="90th percentile of the pooled validation angular errors over all leave-block-out folds (each training event is validated exactly once; an event without a usable ray scores invalid_score_deg); pooled because one block holds only about 9-20 events"
    P["all_models_consensus_report"]=Dict{String,Any}("consensus"=>"pm3s","models"=>["M0","M1","M2","M3"],"estimators"=>["gcc","srp"],
        "variants"=>["all","unflagged_pm3s"],
        "content"=>"for every model and estimator, with and without the pm3s flag (flag from that estimator's own acoustic directions; flagged events removed from fitting AND evaluation): leave-block-out equal-block mean median, pooled median/p90 and % within 5/10 deg; the training-only fit on the reused held-out block; the deployment fit in-sample. Descriptive; computed after the frozen selection and the single held-out replay")
    P["lens_prior_rule"]="checkerboard intrinsics.json model block from tools/checkerboard_intrinsics.py (T2): A from calibration_runs/intrinsics/A/intrinsics.json, B from calibration_runs/intrinsics/B/intrinsics.json (prior derived from A and ZFOV-rescaled by T2); path and SHA-256 recorded in provenance; no further ZFOV rescaling is applied to a supplied prior"
    return P
end

"""
    constrained_v2_protocol_v3() -> Dict{String,Any}

Protocol version 3 (lead amendment, declared before the final checkerboard-lens fit): version 2 plus
a per-frame GoPro EIS image-rotation correction as a model factor, camera ray = E(t)*R*u with
E(t) = (T*Q(q_IORI(t))*T')^s. The convention (component order, exponent s, axis map T) and the
with/without choice are selected on training blocks only, before the held-out replay.
"""
function constrained_v2_protocol_v3()
    P=constrained_v2_protocol_v2()
    P["version"]="clicker-constrained-v2-protocol/3.0"
    maps=["(x,y,z)","(-x,-y,z)","(-y,x,z)","(y,-x,z)","(x,-y,-z)","(-x,y,-z)","(y,x,-z)","(-y,-x,-z)"]
    orders=["wxyz","xyzw"];exponents=[1,-1]
    P["eis_correction"]=Dict{String,Any}(
        "model"=>"camera ray in the recorded (stabilized) image frame = E(t)*R*u, E(t) = (T*Q(q(t))*T')^s, Q = rotation matrix of the unit quaternion q (w,x,y,z after the component-order mapping); fitted as body-frame annotation ray E(t)'*v = R*u",
        "source"=>"GPMF IORI per clip: calibration_runs/intrinsics/orientation/<video basename>_orientation.csv, columns iori_w,iori_x,iori_y,iori_z as stored (T1c, tools/gpmf_lens_info.py --orientation-dir), extracted from the /media/spin/anas/data/calf copies; events are matched to clips by the basename of events.csv video_file (whose paths point to anas2)",
        "time"=>"frame_pts_s of the annotated frame (chapter-local), i.e. the stabilized image the annotation was made on; orientation t_s = packet pts + i*dur/n (chapter-local); |video_time_s - frame_pts_s| is reported",
        "interpolation"=>"slerp (shortest arc) between the bracketing samples, after the component-order mapping",
        "missing"=>"an event without an orientation CSV or outside the sampled time range gets E = E_ref (no per-frame information) and is counted",
        "reference"=>"E_ref = (T*Q(q_ref)*T')^s, q_ref = normalized sign-aligned mean of the training events' q; deviation of an event = rotation angle between q and q_ref (2 acos|q.q_ref|)",
        "component_orders"=>orders,"exponents"=>exponents,"axis_maps"=>maps,
        "axis_map_meaning"=>"v_ours = T*v_gopro, written ours=(a,b,c) in GoPro components, e.g. (y,x,-z): ours_x=gopro_y, ours_y=gopro_x, ours_z=-gopro_z; these are the 8 proper z-preserving signed permutations; the 8 improper ones give identical conjugations (T and -T), e.g. OpenCV (x,-y,z) equals (-x,y,-z)",
        "candidates_in_order"=>vcat(["none"],["$(o)/s$(e>0 ? "+1" : "-1")/$(m)" for o in orders for e in exponents for m in maps]),
        "selection"=>"stage B, after the protocol-2 model/estimator selection (stage A, no correction): for the selected model and estimator, leave-block-out over candidates_in_order with the protocol-2 rule (primary equal-block mean of fold medians; tail guard 0.25 deg on pooled p90; p90 ties within max(0.1 deg, 2%) to the earlier candidate); 'none' is the simplest; a convention flagged too_good_to_be_physical is reported and NOT selectable",
        "too_good_to_be_physical"=>"any of: (i) primary improvement over 'none' > median deviation of the training events + 0.05 deg (numerical/optimizer margin); (ii) median |validation residual change| over validation events with deviation < 1 deg > 0.5 deg; (iii) the full-training image-frame rotation E_ref*R differs from the 'none' rotation by > 2 deg",
        "report"=>"training leave-block-out for every candidate with the physicality diagnostics; after the frozen selection, the held-out replay of the selected model with and without the correction (and of the best selectable convention when 'none' is selected); in-sample with per-frame E and with E_ref only",
        "profile"=>"if a convention is selected: rotation_array_to_camera = E_ref*R (image frame at the reference IORI, so consumers that ignore EIS keep the average mapping) and an eis_correction block (field proposed to the lead)")
    return P
end

"""
    constrained_v2_protocol_v4() -> Dict{String,Any}

Protocol version 4 (lead amendment, 2026-11-28, before any checkerboard-prior fit): version 3 plus
the checkerboard lens-prior rules (T2 superview2d per stabilization mode, exact ZFOV match), the
ladder restricted to M0/M1 with such a prior, the lens-coverage report, and the protocol for new
binding-free sessions (`fit_constrained_v2_session`).
"""
function constrained_v2_protocol_v4()
    P=constrained_v2_protocol_v3()
    P["version"]="clicker-constrained-v2-protocol/4.0"
    P["lens_prior_v4"]=Dict{String,Any}(
        "source"=>"tools/checkerboard_intrinsics.py (T2, c51ae19) calibration_runs/intrinsics/<device>/<eis_mode_slug>/intrinsics.json, the `model` block (superview2d_pinhole in every A mode); `fallback_model` is not fitted",
        "old_sessions_20260209"=>Dict("A"=>"A/hs_boost__2025-09 (HS Boost, ZFOV 122.113, the checkerboard closest in date)",
            "B"=>"A/hs_eis (A's HS EIS lens shape; ZFOV 138.034 equals B's 2026-02 sessions); M1 fits the focal scale; profile labelled provisional until B checkerboards exist"),
        "new_sessions"=>"session.json eis_mode -> <device>/<slug>/intrinsics.json when that device has checkerboards in that mode; otherwise A's same-mode file (provisional label)",
        "zfov_rule"=>"the prior's zfov_deg must equal the session's GPMF ZFOV within 0.01 deg, otherwise the fit refuses; checkerboard priors are never ZFOV-rescaled",
        "off_mode_image_circle"=>"Off mode only: rays outside the housing port's visible image circle are invalid; until T2 writes the circle into intrinsics.json, Off-mode fits refuse",
        "coverage_report"=>"events whose annotation pixel lies in a region that fails tools/checkerboard_coverage_check.py (defaults: 5 corners per covered cell, 150 corners and 60% covered cells per region, 3x3 regions on the 16x9 occupancy grid) or in a cell with fewer than 5 corners; angular error summaries for covered vs under-covered events (descriptive, no exclusion)")
    P["selection"]["ladder_models"]=["M0","M1"]
    P["selection"]["ladder_note"]="with a checkerboard lens prior only R (M0) and R + focal scale (M1) are candidates; M2 (lens-shape scale) and M3 (offsets) are computed as diagnostics only"
    P["selection"]["candidates_in_order"]=["M0/gcc","M0/srp","M1/gcc","M1/srp"]
    P["new_session_protocol"]=Dict{String,Any}(
        "entry"=>"fit_constrained_v2_session(dir; device, out_dir, preregistration, lens_prior, transfer_profiles)",
        "inputs"=>"the _pf_load files with sealed annotations; estimator_review.csv (superset of events; joined by event_id with identity checks on frame_id, fs, split and snippet_sha256); split.json (fixed from recording time before sealing; it must bind the current events.csv and agree with _pf_load's split for every eligible event); session.json (device, eis_mode, zfov_deg, CASN); event_iori.csv (per-event IORI at frame_pts_s, stored w,x,y,z)",
        "no_v1"=>"no v1 profile and no refinement_v1 binding; the comparisons are the uncalibrated D3 baseline and cross-session transfer",
        "selection"=>"exactly as this protocol: stage A {M0,M1} x {gcc,srp} on split.json training blocks, stage B EIS convention, single held-out replay, deployment refit",
        "transfer_test"=>"each supplied same-rig v2 profile from another session is applied without refit to this session's eligible events (its rotation_array_to_camera and lens; per-frame E under its eis_correction when applied) and scored with the common metric through this session's selected v2 lens; descriptive")
    return P
end

"""
    constrained_v2_protocol_v5() -> Dict{String,Any}

Protocol version 5 (lead amendment, 2026-11-28 evening): version 4 plus a LABEL-FREE acoustic event
gate applied to the eligible population before selection (cross-device match and GCC closure).
"""
function constrained_v2_protocol_v5()
    P=constrained_v2_protocol_v4()
    P["version"]="clicker-constrained-v2-protocol/5.0"
    P["event_gate"]=Dict{String,Any}(
        "rule"=>"label-free; applied to the eligible population (training and held-out alike) before selection, the held-out replay and the deployment fit. An event passes if (a) it is cross-device matched, i.e. its event_id appears in prepare_v2/<Mode>/cross_device_matches.csv (column event_id_a for A, event_id_b for B), AND (b) |gcc_closure_samples| < closure_threshold_samples (events.csv; GCC pair-closure residual in samples; non-finite fails)",
        "closure_threshold_samples"=>0.5,"match_columns"=>Dict("A"=>"event_id_a","B"=>"event_id_b"),
        "no_partner_rule"=>"if the session has no cross_device_matches.csv (no partner rig), only (b) applies (closure-only gate), and the report says so",
        "primary"=>"gated fits are the primary result; ungated results (the protocol-4 fits) are reported side by side, and both are scored on the gated and on all held-out events",
        "selection"=>"otherwise exactly protocol 4",
        "rescoring_20260209"=>"the 2026-02-09 v2 profiles are not refitted; their training-only fits are re-scored on the held-out events that pass the closure-only gate (no cross-device match file exists for those sessions)",
        "medium_note"=>"visible annotations with medium unknown/mixed remain excluded by the strict underwater rule; the report counts how many gate-passing events that removes")
    return P
end

"""
    constrained_v2_protocol_v6() -> Dict{String,Any}

Protocol version 6 (user decision via the lead, 2026-11-28): version 5 with the marked-only label
policy. The reviewer does not judge medium; a marked clicker (visible with coordinates) is eligible.
"""
function constrained_v2_protocol_v6()
    P=constrained_v2_protocol_v5()
    P["version"]="clicker-constrained-v2-protocol/6.0"
    P["label_policy"]=Dict{String,Any}(
        "rule"=>"user-requested: a marked clicker (visibility visible with coordinates) is eligible; everything else is excluded; the reviewer does not judge medium",
        "implementation"=>"the lead re-sealed all six 2026-11-25 sessions: marked frames carry medium=underwater; the previous medium is kept in the annotation note (human_confirmation.json medium_policy); estimator_review.csv rewritten. The fitter's strict underwater rule is unchanged and so admits exactly the marked frames",
        "decided"=>"by the user before any fit under this policy was seen",
        "supersedes"=>"protocol 5 event_gate.medium_note (the medium-rule cost report no longer applies; the report gives the eligible and gate-passing events gained instead)")
    P["event_gate"]["medium_note"]="superseded by label_policy (protocol 6)"
    return P
end

function _cf_settings(P::AbstractDict)
    r=P["robust"];f=P["focal_search"];m2=P["m2_shape"];m3=P["m3"];s=P["selection"]
    return (c=Float64(P["sound_speed_m_s"]),floor=deg2rad(Float64(r["scale_floor_deg"])),
        huber_k=Float64(r["huber_k"]),tukey_c=Float64(r["tukey_c"]),maxiter=Int(r["max_iterations"]),
        rot_tol=Float64(r["rotation_tol_rad"]),hfov_bounds=Float64.(P["hfov_bounds_deg"]),
        prior_hfov=Float64(P["prior_hfov_deg"]),prior_zfov=Float64(P["prior_reference_zfov_deg"]),
        ngrid=Int(f["grid_points"]),gtol=Float64(f["golden_tol_log"]),
        scale_change=Float64(f["scale_change_rel"]),scale_rounds=Int(f["max_scale_rounds"]),
        k1_bounds=Float64.(m2["pinhole_k1_bounds"]),shape_bounds=Float64.(m2["shape_scale_bounds"]),
        shape_grid=Int(m2["grid_points"]),shape_tol=Float64(m2["golden_tol"]),
        offset_sigma=Float64(m3["offset_prior_sigma_s"]),m3_iterations=Int(m3["max_iterations"]),
        tie_abs=Float64(s["tie_abs_deg"]),tie_rel=Float64(s["tie_rel"]),invalid_score=Float64(s["invalid_score_deg"]),
        tail_window=haskey(s,"tail_guard_window_deg") ? Float64(s["tail_guard_window_deg"]) : nothing,
        eis=get(P,"eis_correction",nothing),ladder=haskey(s,"ladder_models") ? String.(s["ladder_models"]) : nothing,
        lens_v4=get(P,"lens_prior_v4",nothing),
        c_sensitivity=Float64.(P["c_sensitivity_m_s"]),consensus=P["temporal_consensus"])
end

_cf_known_protocols()=(_cf_json_normal(constrained_v2_protocol()),_cf_json_normal(constrained_v2_protocol_v2()),
    _cf_json_normal(constrained_v2_protocol_v3()),_cf_json_normal(constrained_v2_protocol_v4()),_cf_json_normal(constrained_v2_protocol_v5()),
    _cf_json_normal(constrained_v2_protocol_v6()))

_cf_json_normal(x)=JSON.parse(JSON.json(json_safe(x)))

"""
    preregister_constrained_v2(path; reason) -> Dict

Write the pre-declared protocol (`constrained_v2_protocol()`), with a UTC timestamp and this
source's SHA-256, BEFORE any constrained fit. An existing file is returned unchanged when it holds
the same protocol; a different protocol is refused (declare a new path instead).
"""
function preregister_constrained_v2(path::AbstractString; reason::AbstractString)
    protocol=_cf_json_normal(constrained_v2_protocol())
    if isfile(path)
        existing=read_json(path)
        get(existing,"protocol",nothing)==protocol || error("preregistration $path exists with a different protocol; declare a new path")
        return existing
    end
    isempty(strip(reason)) && throw(ArgumentError("an explicit preregistration reason is required"))
    record=Dict{String,Any}("schema_version"=>"clicker-constrained-v2-preregistration/1.0",
        "declared_at_utc"=>string(Dates.now(Dates.UTC))*"Z","declared_before_any_constrained_fit"=>true,
        "reason"=>String(reason),"protocol"=>protocol,
        "constrained_fit_source_sha256_at_declaration"=>sha256_file(@__FILE__))
    write_json(path,record)
    return record
end

"""
    preregister_constrained_v2_amendment(path; supersedes, reason, amendments, disclosures,
        declared_before) -> Dict

Write protocol version 2 (`constrained_v2_protocol_v2()`) to a NEW file `path`, with a UTC
timestamp, the superseded preregistration's path and SHA-256 (that file is never modified), the
amendment list and disclosures of what was already run and seen. An identical existing file is
returned unchanged; a different one is refused.
"""
function preregister_constrained_v2_amendment(path::AbstractString;supersedes::AbstractString,reason::AbstractString,
        amendments::AbstractVector,disclosures::AbstractVector,declared_before::AbstractString,
        protocol_version::Integer=2,bound_inputs::AbstractDict=Dict{String,Any}())
    protocol_version in (2,3,4,5,6) || throw(ArgumentError("amendments exist for protocol versions 2 to 6"))
    protocols=Dict(1=>constrained_v2_protocol,2=>constrained_v2_protocol_v2,3=>constrained_v2_protocol_v3,4=>constrained_v2_protocol_v4,
        5=>constrained_v2_protocol_v5,6=>constrained_v2_protocol_v6)
    protocol=_cf_json_normal(protocols[protocol_version]())
    abspath(path)==abspath(supersedes) && throw(ArgumentError("the amendment must be a new file; the earlier preregistration is never edited"))
    if isfile(path)
        existing=read_json(path)
        get(existing,"protocol",nothing)==protocol || error("amendment $path exists with a different protocol; declare a new path")
        return existing
    end
    isfile(supersedes) || throw(ArgumentError("superseded preregistration $supersedes not found"))
    get(read_json(supersedes),"protocol",nothing)==_cf_json_normal(protocols[protocol_version-1]()) || error("superseded file does not hold protocol version $(protocol_version-1)")
    isempty(strip(reason)) && throw(ArgumentError("an explicit amendment reason is required"))
    record=Dict{String,Any}("schema_version"=>"clicker-constrained-v2-preregistration/$(protocol_version).0",
        "protocol_version"=>protocol_version,"declared_at_utc"=>string(Dates.now(Dates.UTC))*"Z",
        "declared_before"=>String(declared_before),"reason"=>String(reason),
        "supersedes"=>Dict("path"=>abspath(supersedes),"sha256"=>sha256_file(supersedes),"protocol_version"=>protocol_version-1),
        "amendments"=>collect(amendments),"disclosures"=>collect(disclosures),"protocol"=>protocol,
        "bound_inputs"=>bound_inputs,"constrained_fit_source_sha256_at_declaration"=>sha256_file(@__FILE__))
    write_json(path,record)
    return record
end

# --------------------------------------------------------------------------------------------
# Small geometry helpers

_cf_unit(v)=(n=norm(v); n>0 && isfinite(n) ? v./n : fill(NaN,length(v)))
_cf_angle(a,b)=atan(norm(cross(a,b)),dot(a,b))
# Exact for rotations: ||A-B||_F = 2*sqrt(2)*sin(theta/2); precise for tiny angles.
_cf_rotation_distance(A,B)=2asin(min(1.0,norm(A-B)/(2sqrt(2.0))))
_cf_identity3()=Matrix{Float64}(I,3,3)

"""Euler angles [x,y,z] (radians) with `_pf_rotation(angles) == R` (R = Rz*Ry*Rx)."""
function _cf_euler_xyz(R::AbstractMatrix)
    y=asin(clamp(-R[3,1],-1.0,1.0))
    return [atan(R[3,2],R[3,3]),y,atan(R[2,1],R[1,1])]
end

_cf_huber_w(r,k)=r<=k ? 1.0 : k/r
_cf_tukey_w(r,c)=r<c ? (1-(r/c)^2)^2 : 0.0
_cf_tukey_rho(r,c)=r<c ? (c^2/6)*(1-(1-(r/c)^2)^3) : c^2/6

function _cf_residuals!(theta,R,V,U,use)
    @inbounds for i in eachindex(use)
        if use[i]
            ax=R[1,1]*U[1,i]+R[1,2]*U[2,i]+R[1,3]*U[3,i]
            ay=R[2,1]*U[1,i]+R[2,2]*U[2,i]+R[2,3]*U[3,i]
            az=R[3,1]*U[1,i]+R[3,2]*U[2,i]+R[3,3]*U[3,i]
            vx,vy,vz=V[1,i],V[2,i],V[3,i]
            cx=ay*vz-az*vy;cy=az*vx-ax*vz;cz=ax*vy-ay*vx
            theta[i]=atan(sqrt(cx*cx+cy*cy+cz*cz),ax*vx+ay*vy+az*vz)
        else
            theta[i]=NaN
        end
    end
    return theta
end

"""Weighted Wahba/Kabsch: R maximizing sum w_i v_i'R u_i, by SVD with a determinant fix."""
function _cf_wahba(V,U,w,use)
    B=zeros(3,3)
    @inbounds for i in eachindex(use)
        (use[i] && w[i]>0) || continue
        for a in 1:3,b in 1:3
            B[a,b]+=w[i]*V[a,i]*U[b,i]
        end
    end
    F=svd(B)
    d=det(F.U)*det(F.Vt)<0 ? -1.0 : 1.0
    return F.U*Diagonal([1.0,1.0,d])*F.Vt
end

_cf_scale(theta,use,floor)=max(1.4826*median(theta[use]),floor)

function _cf_rho_mean(theta,w,use,s,c)
    num=0.0;den=0.0
    @inbounds for i in eachindex(use)
        use[i] || continue
        num+=w[i]*_cf_tukey_rho(theta[i]/s,c);den+=w[i]
    end
    return den>0 ? num/den : Inf
end

function _cf_irls(V,U,w,use,R0,S;scale=nothing)
    n=length(w);theta=fill(NaN,n);wt=zeros(n);R=Matrix{Float64}(R0)
    _cf_residuals!(theta,R,V,U,use)
    s=scale===nothing ? _cf_scale(theta,use,S.floor) : Float64(scale)
    huber_iterations=0;huber_converged=false
    for it in 1:S.maxiter
        @inbounds for i in 1:n
            wt[i]=use[i] ? w[i]*_cf_huber_w(theta[i]/s,S.huber_k) : 0.0
        end
        Rn=_cf_wahba(V,U,wt,use);step=_cf_rotation_distance(Rn,R);R=Rn;huber_iterations=it
        _cf_residuals!(theta,R,V,U,use)
        scale===nothing && (s=_cf_scale(theta,use,S.floor))
        step<S.rot_tol && (huber_converged=true;break)
    end
    tukey_iterations=0;tukey_converged=false
    for it in 1:S.maxiter
        @inbounds for i in 1:n
            wt[i]=use[i] ? w[i]*_cf_tukey_w(theta[i]/s,S.tukey_c) : 0.0
        end
        sum(wt)>0 || break
        Rn=_cf_wahba(V,U,wt,use);step=_cf_rotation_distance(Rn,R);R=Rn;tukey_iterations=it
        _cf_residuals!(theta,R,V,U,use)
        step<S.rot_tol && (tukey_converged=true;break)
    end
    return (R=R,residuals=theta,scale=s,objective=_cf_rho_mean(theta,w,use,s,S.tukey_c),
        huber_iterations=huber_iterations,tukey_iterations=tukey_iterations,converged=huber_converged && tukey_converged)
end

"""Robust rotation from two deterministic starts; returns `nothing` with fewer than 3 usable rays."""
function _cf_robust_rotation(V,U,w,use,S;scale=nothing)
    count(i->use[i] && w[i]>0,eachindex(use))>=3 || return nothing
    a=_cf_irls(V,U,w,use,_cf_wahba(V,U,w,use),S;scale=scale)
    b=_cf_irls(V,U,w,use,_cf_identity3(),S;scale=a.scale)
    return b.objective<a.objective ? merge(b,(start="identity",)) : merge(a,(start="base_weight_wahba",))
end

# --------------------------------------------------------------------------------------------
# Lens families: fisheye and superview methods of the shared _v2_lens_* dispatch (contract)

_cf_num(p,k,default=0.0)=Float64(get(p,k,default))

"""Safeguarded Newton for an increasing g with g(lo)<=0<=g(hi)."""
function _cf_newton_bracketed(g,dg,lo,hi,x0;maxiter=200)
    x=clamp(x0,lo,hi)
    for _ in 1:maxiter
        gx=g(x)
        gx==0 && return x
        gx<0 ? (lo=x) : (hi=x)
        d=dg(x);xn=x-gx/d
        (d>0 && lo<xn<hi) || (xn=(lo+hi)/2)
        abs(xn-x)<=4eps(max(1.0,abs(x))) && return xn
        x=xn
    end
    return x
end

function _cf_fisheye_poly(p,theta)
    k1,k2,k3,k4=_cf_num(p,"k1"),_cf_num(p,"k2"),_cf_num(p,"k3"),_cf_num(p,"k4")
    t2=theta*theta
    value=theta*(1+t2*(k1+t2*(k2+t2*(k3+t2*k4))))
    derivative=1+t2*(3k1+t2*(5k2+t2*(7k3+t2*9k4)))
    return value,derivative
end

"""OpenCV equidistant fisheye with +y up: theta=atan(r), thd=theta(1+k1θ²+k2θ⁴+k3θ⁶+k4θ⁸)."""
function _v2_lens_project(::Val{:fisheye},p,xn,yn)
    (isfinite(xn) && isfinite(yn)) || return nothing
    r=hypot(xn,yn);theta=atan(r)
    thd,derivative=_cf_fisheye_poly(p,theta)
    derivative>0 || return nothing
    t2=theta*theta;k1,k2,k3,k4=_cf_num(p,"k1"),_cf_num(p,"k2"),_cf_num(p,"k3"),_cf_num(p,"k4")
    ratio=r>1e-8 ? theta/r : 1-r*r/3
    scale=ratio*(1+t2*(k1+t2*(k2+t2*(k3+t2*k4))))
    x=_cf_num(p,"cx")+_cf_num(p,"fx",NaN)*scale*xn
    y=_cf_num(p,"cy")-_cf_num(p,"fy",NaN)*scale*yn
    return isfinite(x) && isfinite(y) ? (x,y) : nothing
end

function _v2_lens_unproject(::Val{:fisheye},p,x_px,y_px)
    xd=(x_px-_cf_num(p,"cx"))/_cf_num(p,"fx",NaN);yd=-(y_px-_cf_num(p,"cy"))/_cf_num(p,"fy",NaN)
    (isfinite(xd) && isfinite(yd)) || return (NaN,NaN)
    thd=hypot(xd,yd)
    thd==0 && return (0.0,0.0)
    # Monotone branch only: stop at the first non-increasing point before 90 degrees.
    hi=pi/2-1e-9
    for k in 1:256
        theta=hi*k/256
        _,derivative=_cf_fisheye_poly(p,theta)
        derivative>0 || (hi=hi*(k-1)/256;break)
    end
    hi>0 && first(_cf_fisheye_poly(p,hi))>=thd || return (NaN,NaN)
    theta=_cf_newton_bracketed(t->first(_cf_fisheye_poly(p,t))-thd,t->last(_cf_fisheye_poly(p,t)),0.0,hi,min(thd,hi))
    scale=tan(theta)/thd
    return (xd*scale,yd*scale)
end

function _cf_sv_poly(a,s)
    t=0.0;dt=0.0;s2=s*s;power=s;dpower=1.0
    for (k,ak) in enumerate(a)
        t+=ak*power;dt+=(2k-1)*ak*dpower
        power*=s2;dpower*=s2
    end
    return t,dt
end

"""Solve the odd remap t=sum a_(2k-1) s^(2k-1) on its monotone branch around 0; NaN if none."""
function _cf_sv_solve(a,t)
    isfinite(t) || return NaN
    target=abs(t);target==0 && return 0.0
    last(_cf_sv_poly(a,0.0))>0 || return NaN
    hi=NaN;step=0.01;s=0.0
    while s<1e3
        sn=s+step
        _,dt=_cf_sv_poly(a,sn)
        dt>0 || (hi=s;break)
        first(_cf_sv_poly(a,sn))>=target && (hi=sn;break)
        s=sn;step*=1.05
    end
    (isfinite(hi) && first(_cf_sv_poly(a,hi))>=target) || return NaN
    root=_cf_newton_bracketed(x->first(_cf_sv_poly(a,x))-target,x->last(_cf_sv_poly(a,x)),0.0,hi,target/a[1])
    return sign(t)*root
end

_cf_sv_inner_family(p)=(family=Symbol(_pf_text(get(p,"inner_family","")));family in (:pinhole,:fisheye) ? family : nothing)

"""
SuperView (contract definition): inner pinhole/fisheye onto a 4:3 sensor frame sharing the
output height, then x = (W-1)/2 + W/2 * sum a_(2k-1) s^(2k-1) with s = (xs-(Ws-1)/2)/(Ws/2).
"""
function _v2_lens_project(::Val{:superview},p,xn,yn)
    family=_cf_sv_inner_family(p);family===nothing && return nothing
    xy=_v2_lens_project(Val(family),p["inner"],xn,yn);xy===nothing && return nothing
    Ws=_cf_num(p,"sensor_width_px",NaN);W=_cf_num(p,"output_width_px",NaN);a=Float64.(p["remap_coeffs"])
    (Ws>0 && W>0 && !isempty(a)) || return nothing
    s=(Float64(xy[1])-(Ws-1)/2)/(Ws/2)
    t,dt=_cf_sv_poly(a,s)
    dt>0 || return nothing
    x=(W-1)/2+t*W/2;y=Float64(xy[2])
    return isfinite(x) && isfinite(y) ? (x,y) : nothing
end

function _v2_lens_unproject(::Val{:superview},p,x_px,y_px)
    family=_cf_sv_inner_family(p);family===nothing && return (NaN,NaN)
    Ws=_cf_num(p,"sensor_width_px",NaN);W=_cf_num(p,"output_width_px",NaN);a=Float64.(p["remap_coeffs"])
    (Ws>0 && W>0 && !isempty(a)) || return (NaN,NaN)
    s=_cf_sv_solve(a,(x_px-(W-1)/2)/(W/2))
    isfinite(s) || return (NaN,NaN)
    return _v2_lens_unproject(Val(family),p["inner"],(Ws-1)/2+s*Ws/2,y_px)
end

"""
superview2d (contract bullet, T2 2026-11-28): inner square pinhole on the 4:3 sensor, then
t = (a1 + c*ty^2)*s + a3*s^3 horizontally and y = (H-1)/2 + (H/2)*ty*(1 + b3*ty^2 + b5*ty^4)
vertically, with s = (xs-(Ws-1)/2)/(Ws/2), ty = (vi-(H-1)/2)/(H/2). Scalar per point.
"""
function _v2_lens_project(::Val{:superview2d},p,xn,yn)
    _pf_text(get(p,"inner_family",""))=="pinhole" || return nothing
    xy=_v2_lens_project(Val(:pinhole),p["inner"],xn,yn);xy===nothing && return nothing
    Ws=_cf_num(p,"sensor_width_px",NaN);W=_cf_num(p,"output_width_px",NaN);H=_cf_num(p,"output_height_px",NaN)
    (Ws>0 && W>0 && H>0) || return nothing
    a1,a3=Float64.(p["remap_coeffs"]);c=_cf_num(p,"remap_y2_coeff");b3,b5=Float64.(p["vremap_coeffs"])
    s=(Float64(xy[1])-(Ws-1)/2)/(Ws/2);ty=(Float64(xy[2])-(H-1)/2)/(H/2)
    a1e=a1+c*ty*ty;t2=ty*ty
    (a1e+3a3*s*s>0 && 1+3b3*t2+5b5*t2*t2>0) || return nothing
    x=(W-1)/2+(a1e*s+a3*s^3)*W/2;y=(H-1)/2+(H/2)*ty*(1+b3*t2+b5*t2*t2)
    return isfinite(x) && isfinite(y) ? (x,y) : nothing
end

function _v2_lens_unproject(::Val{:superview2d},p,x_px,y_px)
    _pf_text(get(p,"inner_family",""))=="pinhole" || return (NaN,NaN)
    Ws=_cf_num(p,"sensor_width_px",NaN);W=_cf_num(p,"output_width_px",NaN);H=_cf_num(p,"output_height_px",NaN)
    (Ws>0 && W>0 && H>0) || return (NaN,NaN)
    a1,a3=Float64.(p["remap_coeffs"]);c=_cf_num(p,"remap_y2_coeff");b3,b5=Float64.(p["vremap_coeffs"])
    ty=_cf_sv_solve([1.0,b3,b5],(y_px-(H-1)/2)/(H/2))      # monotone branch of the vertical remap
    isfinite(ty) || return (NaN,NaN)
    a1e=a1+c*ty*ty;a1e>0 || return (NaN,NaN)
    s=_cf_sv_solve([a1e,a3],(x_px-(W-1)/2)/(W/2))           # monotone branch |s| < sqrt(-a1e/(3a3))
    isfinite(s) || return (NaN,NaN)
    return _v2_lens_unproject(Val(:pinhole),p["inner"],(Ws-1)/2+s*Ws/2,(H-1)/2+ty*H/2)
end

# Internal lens representation: {"family","params","camera"(pinhole),"source"}.
_cf_lens_params(lens)=lens["family"]=="pinhole" ? lens["camera"] : lens["params"]

function _cf_project_px(lens,xn,yn)
    xy=_v2_lens_project(Val(Symbol(lens["family"])),_cf_lens_params(lens),xn,yn)
    xy===nothing && return (NaN,NaN)
    return (Float64(xy[1]),Float64(xy[2]))
end

_cf_unproject_px(lens,x,y)=_v2_lens_unproject(Val(Symbol(lens["family"])),_cf_lens_params(lens),Float64(x),Float64(y))

"""Image-circle check (Off mode): true without a circle; otherwise T13's `_v2_inside_image_circle(circle,
x_px, y_px)::Bool` (image_circle.jl; true = valid). A circle-bearing prior errors if it is not loaded, so
Off never runs unmasked."""
function _cf_circle_ok(lens,x,y)
    circle=get(lens,"image_circle",nothing);circle===nothing && return true
    isdefined(@__MODULE__,:_v2_inside_image_circle) || error("lens carries an image_circle but _v2_inside_image_circle (T13, image_circle.jl) is not loaded")
    return getfield(@__MODULE__,:_v2_inside_image_circle)(circle,Float64(x),Float64(y))===true
end

"""Camera ray of a pixel through `lens`; invalid unless it round-trips to 1e-6 px and lies inside the image circle."""
function _cf_pixel_ray(lens,x,y)
    _cf_circle_ok(lens,x,y) || return (fill(NaN,3),false)
    xn,yn=_cf_unproject_px(lens,x,y)
    (isfinite(xn) && isfinite(yn)) || return (fill(NaN,3),false)
    px,py=_cf_project_px(lens,xn,yn)
    (isfinite(px) && hypot(px-x,py-y)<=1e-6) || return (fill(NaN,3),false)
    return (_cf_unit([xn,yn,1.0]),true)
end

function _cf_ray_pixel(lens,v)
    (all(isfinite,v) && v[3]>1e-9) || return (NaN,NaN)
    x,y=_cf_project_px(lens,v[1]/v[3],v[2]/v[3])
    (isfinite(x) && _cf_circle_ok(lens,x,y)) || return (NaN,NaN)   # outside the image circle: invalid, never clamped
    return (x,y)
end

function _cf_pinhole_lens(width,height,f;k1=0.0,k2=0.0,source="clicker_fit_only")
    return Dict{String,Any}("family"=>"pinhole","params"=>Dict{String,Any}(),"source"=>source,
        "camera"=>Dict{String,Any}("fx"=>Float64(f),"fy"=>Float64(f),"cx"=>(width-1)/2,"cy"=>(height-1)/2,"k1"=>Float64(k1),"k2"=>Float64(k2)))
end

_cf_zero_distortion(lens)=lens["family"]=="pinhole" && get(lens["camera"],"k1",0.0)==0 && get(lens["camera"],"k2",0.0)==0
_cf_shape_name(base)=_cf_zero_distortion(base) ? "k1" : "distortion_scale"
_cf_shape_bounds(base,S)=_cf_zero_distortion(base) ? S.k1_bounds : S.shape_bounds

function _cf_scale_inner!(p,focal_scale)
    p["fx"]=Float64(p["fx"])*focal_scale;p["fy"]=Float64(p["fy"])*focal_scale
    return p
end

function _cf_scale_distortion!(p,keys,shape)
    for key in keys
        haskey(p,key) && (p[key]=Float64(p[key])*shape)
    end
    return p
end

"""Prior lens with all focal lengths scaled and (optionally) one shape parameter applied."""
function _cf_scaled_lens(base,focal_scale,shape)
    lens=deepcopy(base);family=lens["family"]
    if family=="pinhole"
        camera=_cf_scale_inner!(lens["camera"],focal_scale)
        if shape!==nothing
            _cf_zero_distortion(base) ? (camera["k1"]=Float64(shape)) : _cf_scale_distortion!(camera,("k1","k2"),shape)
        end
    elseif family=="fisheye"
        _cf_scale_inner!(lens["params"],focal_scale)
        shape===nothing || _cf_scale_distortion!(lens["params"],("k1","k2","k3","k4"),shape)
    elseif family=="brown_conrady"   # T29: focal scale on fx, fy; the shape scale on the radial terms (p1, p2 kept)
        _cf_scale_inner!(lens["params"],focal_scale)
        shape===nothing || _cf_scale_distortion!(lens["params"],("k1","k2","k3"),shape)
    elseif family in ("superview","superview2d")
        # superview2d: the shape scale acts on the horizontal odd remap [a1,a3] exactly as for superview
        p=lens["params"];_cf_scale_inner!(p["inner"],focal_scale)
        if shape!==nothing
            a=Float64.(p["remap_coeffs"])
            if length(a)>1
                tail=sum(a[2:end]);a[2:end].*=shape;a[1]+=(1-shape)*tail;p["remap_coeffs"]=a
            else
                _cf_scale_distortion!(p["inner"],("k1","k2","k3","k4"),shape)
            end
        end
    else
        throw(ArgumentError("unknown lens family $family"))
    end
    return lens
end

_cf_lens_focal(lens)=lens["family"]=="pinhole" ? Float64(lens["camera"]["fx"]) :
    lens["family"] in ("fisheye","brown_conrady") ? Float64(lens["params"]["fx"]) : Float64(lens["params"]["inner"]["fx"])

function _cf_fov_deg(lens,width,height)
    yc=(height-1)/2;xc=(width-1)/2
    l,okl=_cf_pixel_ray(lens,-0.5,yc);r,okr=_cf_pixel_ray(lens,width-0.5,yc)
    t,okt=_cf_pixel_ray(lens,xc,-0.5);b,okb=_cf_pixel_ray(lens,xc,height-0.5)
    return (okl && okr ? rad2deg(_cf_angle(l,r)) : NaN, okt && okb ? rad2deg(_cf_angle(t,b)) : NaN)
end

"""
Lens prior from a checkerboard `intrinsics.json` (tools/checkerboard_intrinsics.py, T2): its
contract-format `model` block (`family`, `params`; pinhole also `camera`). The source records the
path and SHA-256. Pinhole tangential/k3 terms are not representable in the v2 `camera` block and
must be zero.
"""
function _cf_lens_prior_from_intrinsics(path::AbstractString;width,height)
    j=read_json(path);model=j["model"];family=string(model["family"])
    resolution=get(j,"resolution",Dict());(Int(get(resolution,"width",width)),Int(get(resolution,"height",height)))==(Int(width),Int(height)) ||
        error("intrinsics resolution $(resolution) differs from the clicker frames $(width)x$(height)")
    lens=Dict{String,Any}("family"=>family,"params"=>Dict{String,Any}(string(k)=>v for (k,v) in get(model,"params",Dict())),
        "source"=>abspath(path)*" sha256:"*sha256_file(path))
    haskey(j,"image_circle") && (lens["image_circle"]=j["image_circle"])   # Off mode (T13): rays outside it are invalid
    if family=="pinhole"
        camera=model["camera"]
        for key in ("p1","p2","k3")
            abs(Float64(get(camera,key,0.0)))<1e-12 || error("pinhole prior term $key is not representable in the v2 camera block")
        end
        lens["camera"]=Dict{String,Any}(k=>Float64(get(camera,k,0.0)) for k in ("fx","fy","cx","cy","k1","k2"))
        lens["params"]=Dict{String,Any}()
    end
    return lens
end

"""Log focal-scale bounds keeping the prior-shape HFOV within `hfov_bounds` (degrees)."""
function _cf_focal_bounds(base,width,height,hfov_bounds)
    hfov(ls)=first(_cf_fov_deg(_cf_scaled_lens(base,exp(ls),nothing),width,height))
    function solve(target)
        lo,hi=-4.0,4.0   # HFOV decreases with the focal scale; NaN means "too wide"
        for _ in 1:200
            mid=(lo+hi)/2;h=hfov(mid)
            (!isfinite(h) || h>target) ? (lo=mid) : (hi=mid)
        end
        return (lo+hi)/2
    end
    return (solve(hfov_bounds[2]),solve(hfov_bounds[1]))
end

"""
    _cf_fov_deg_2(lens, width, height) -> (hfov, vfov)

T30e: as `_cf_fov_deg` (the angle between the rays of the two edge pixels of the centre row / column), but an edge
pixel that is invalid only because it lies outside the image circle (Off mode) is measured through the lens map
without the circle mask. The protocol's HFOV bounds are about the field of view across the frame; the circle only
says which pixels carry picture. Unchanged result whenever the masked edge rays are valid.
"""
function _cf_fov_deg_2(lens,width,height)
    hfov,vfov=_cf_fov_deg(lens,width,height)
    (isfinite(hfov) && isfinite(vfov)) && return (hfov,vfov)
    haskey(lens,"image_circle") || return (hfov,vfov)
    open_lens=Dict{String,Any}(k=>v for (k,v) in lens if k!="image_circle")
    h2,v2=_cf_fov_deg(open_lens,width,height)
    return (isfinite(hfov) ? hfov : h2, isfinite(vfov) ? vfov : v2)
end

"""
    _cf_focal_bounds_2(base, width, height, hfov_bounds) -> (lo, hi)

T30e: `_cf_focal_bounds` with the HFOV from `_cf_fov_deg_2`. The old function read the HFOV of an Off-mode prior
whose right edge pixel lies just outside the image circle (B's Off lens, 2026-12-01 boards: 0.2 px) as NaN = "too
wide" at every focal scale, so both bounds ran to log scale 4 (focal x 54.6) and M1/M2 could never compete.
Identical to `_cf_focal_bounds` for every lens whose edge pixels are valid.
"""
function _cf_focal_bounds_2(base,width,height,hfov_bounds)
    hfov(ls)=first(_cf_fov_deg_2(_cf_scaled_lens(base,exp(ls),nothing),width,height))
    function solve(target)
        lo,hi=-4.0,4.0   # HFOV decreases with the focal scale; NaN means "too wide"
        for _ in 1:200
            mid=(lo+hi)/2;h=hfov(mid)
            (!isfinite(h) || h>target) ? (lo=mid) : (hi=mid)
        end
        return (lo+hi)/2
    end
    return (solve(hfov_bounds[2]),solve(hfov_bounds[1]))
end

"""Pinhole/radial `camera` view of a lens: exact for pinhole; otherwise central focal lengths and
least-squares k1,k2 over a grid of in-frame pixels (an approximation for legacy consumers)."""
function _cf_pinhole_view(lens,width,height)
    lens["family"]=="pinhole" && return Dict{String,Any}(k=>Float64(get(lens["camera"],k,0.0)) for k in ("fx","fy","cx","cy","k1","k2"))
    cx,cy=_cf_project_px(lens,0.0,0.0);e=1e-6
    fx=(first(_cf_project_px(lens,e,0.0))-cx)/e;fy=-(last(_cf_project_px(lens,0.0,e))-cy)/e
    rows=Vector{Vector{Float64}}();rhs=Float64[]
    for x in range(0,width-1;length=17),y in range(0,height-1;length=11)
        xn,yn=_cf_unproject_px(lens,x,y)
        (isfinite(xn) && isfinite(yn)) || continue
        r2=xn*xn+yn*yn
        push!(rows,[fx*xn*r2,fx*xn*r2*r2]);push!(rhs,x-cx-fx*xn)
        push!(rows,[fy*yn*r2,fy*yn*r2*r2]);push!(rhs,-(y-cy)-fy*yn)
    end
    k=length(rows)>=2 ? reduce(vcat,permutedims.(rows))\rhs : [0.0,0.0]
    return Dict{String,Any}("fx"=>fx,"fy"=>fy,"cx"=>cx,"cy"=>cy,"k1"=>k[1],"k2"=>k[2])
end

# --------------------------------------------------------------------------------------------
# Observations, rays and robust fits

"""Acoustic array-frame rays via project_tdoas (identity mounting): 3×N, validity and status."""
function _cf_acoustic(tau::AbstractMatrix,c;offsets=(0.0,0.0))
    calibration=Dict{String,Any}("geometry_m"=>_pf_rows(clicker_geometry()),
        "relative_delay_offsets_s"=>[Float64(offsets[1]),Float64(offsets[2]),0.0],"sound_speed_m_s"=>Float64(c),
        "rotation_array_to_camera"=>_pf_rows(_cf_identity3()),"width"=>1,"height"=>1,
        "camera"=>Dict{String,Any}("fx"=>1.0,"fy"=>1.0,"cx"=>0.0,"cy"=>0.0,"k1"=>0.0,"k2"=>0.0))
    n=size(tau,1);U=fill(NaN,3,n);valid=falses(n);status=fill("",n)
    for i in 1:n
        record=project_tdoas(calibration,[tau[i,1],tau[i,2],0.0];units="seconds")
        if all(isfinite,record.direction_array)
            U[:,i]=record.direction_array;valid[i]=true;status[i]="ok"
        else
            status[i]=record.status
        end
    end
    return U,valid,status
end

function _cf_observations(data,events,c)
    U,valid,status=_cf_acoustic(data.tau,c)
    return (x=Float64.(data.x),y=Float64.(data.y),weight=Float64.(data.weight),block=collect(data.block),
        frame=collect(data.frame),event_row=collect(data.event_row),tau=Matrix{Float64}(data.tau),
        t=Float64.(events.recording_time_s[data.event_row]),event_id=_pf_text.(events.event_id[data.event_row]),
        c=Float64(c),U=U,acoustic_valid=valid,acoustic_status=status)
end

function _cf_take(obs,index)
    index=collect(index)
    taken=(x=obs.x[index],y=obs.y[index],weight=obs.weight[index],block=obs.block[index],frame=obs.frame[index],
        event_row=obs.event_row[index],tau=obs.tau[index,:],t=obs.t[index],event_id=obs.event_id[index],c=obs.c,
        U=obs.U[:,index],acoustic_valid=obs.acoustic_valid[index],acoustic_status=obs.acoustic_status[index])
    E=_cf_eis(obs)
    return E===nothing ? taken : merge(taken,(E=E[:,:,index],))
end

"""Per-event image-rotation correction E (3×3×N) of `obs`, or `nothing` (no EIS correction)."""
_cf_eis(obs)=hasproperty(obs,:E) ? obs.E : nothing

function _cf_with_c(obs,c)
    U,valid,status=_cf_acoustic(obs.tau,c)
    return merge(obs,(c=Float64(c),U=U,acoustic_valid=valid,acoustic_status=status))
end

_cf_population(obs)=obs.acoustic_valid .& (obs.weight .> 0)

"""Robust R at a fixed lens. The population objective charges unusable population rays the Tukey maximum."""
function _cf_fit_at_lens(obs,lens,S;scale=nothing,U=obs.U,acoustic_ok=obs.acoustic_valid,population=_cf_population(obs))
    n=length(obs.x);V=fill(NaN,3,n);camera_ok=falses(n)
    E=_cf_eis(obs)
    for i in 1:n
        population[i] || continue
        v,ok=_cf_pixel_ray(lens,obs.x[i],obs.y[i])
        # image-frame ray v = E*R*u  <=>  body-frame ray E'*v = R*u (E orthogonal; angles preserved)
        ok && (V[:,i]=E===nothing ? v : E[:,:,i]'*v;camera_ok[i]=true)
    end
    use=population .& camera_ok .& acoustic_ok
    rotation=_cf_robust_rotation(V,U,obs.weight,use,S;scale=scale)
    denominator=sum(obs.weight[population]);rho_max=S.tukey_c^2/6
    if rotation===nothing
        return (R=_cf_identity3(),residuals=fill(NaN,n),scale=scale===nothing ? NaN : Float64(scale),objective=Inf,
            converged=false,start="none",use=use,n_population=count(population),n_used=count(use),n_lost=count(population .& .!use))
    end
    numerator=0.0
    for i in 1:n
        population[i] || continue
        numerator+=obs.weight[i]*(use[i] ? _cf_tukey_rho(rotation.residuals[i]/rotation.scale,S.tukey_c) : rho_max)
    end
    return (R=rotation.R,residuals=rotation.residuals,scale=rotation.scale,objective=denominator>0 ? numerator/denominator : Inf,
        converged=rotation.converged,start=rotation.start,use=use,n_population=count(population),n_used=count(use),
        n_lost=count(population .& .!use))
end

_cf_finite_or_inf(v)=isfinite(v) ? Float64(v) : Inf

"""Bounded 1-D minimization: uniform grid, then golden section inside the best grid bracket."""
function _cf_golden(fun,lo,hi;ngrid=15,tol=1e-6,maxiter=300)
    lo<hi || return (x=lo,value=_cf_finite_or_inf(fun(lo)),evaluations=1,at_lower=true,at_upper=true)
    xs=collect(range(lo,hi;length=max(ngrid,3)));values=[_cf_finite_or_inf(fun(x)) for x in xs]
    k=argmin(values);best_x,best_v=xs[k],values[k];n=length(xs)
    a=xs[max(k-1,1)];b=xs[min(k+1,length(xs))];phi=(sqrt(5.0)-1)/2
    x1=b-phi*(b-a);x2=a+phi*(b-a);f1=_cf_finite_or_inf(fun(x1));f2=_cf_finite_or_inf(fun(x2));n+=2
    if f1<best_v
        best_x=x1;best_v=f1
    end
    if f2<best_v
        best_x=x2;best_v=f2
    end
    while b-a>tol && n<maxiter
        if f1<=f2
            b=x2;x2=x1;f2=f1;x1=b-phi*(b-a);f1=_cf_finite_or_inf(fun(x1))
            if f1<best_v
                best_x=x1;best_v=f1
            end
        else
            a=x1;x1=x2;f1=f2;x2=a+phi*(b-a);f2=_cf_finite_or_inf(fun(x2))
            if f2<best_v
                best_x=x2;best_v=f2
            end
        end
        n+=1
    end
    edge=1e-3*(hi-lo)
    return (x=best_x,value=best_v,evaluations=n,at_lower=best_x<=lo+edge,at_upper=best_x>=hi-edge)
end

function _cf_search_focal(obs,base,shape,s_ref,S,log_bounds,population)
    objective(ls)=_cf_fit_at_lens(obs,_cf_scaled_lens(base,exp(ls),shape),S;scale=s_ref,population=population).objective
    g=_cf_golden(objective,log_bounds[1],log_bounds[2];ngrid=S.ngrid,tol=S.gtol)
    lens=_cf_scaled_lens(base,exp(g.x),shape)
    return (fit=_cf_fit_at_lens(obs,lens,S;scale=s_ref,population=population),lens=lens,log_scale=g.x,
        evaluations=g.evaluations,at_lower=g.at_lower,at_upper=g.at_upper)
end

function _cf_pack(fit,model,lens,log_scale,shape,offsets,history,s_ref;at_lower=false,at_upper=false,shape_at_bound=false,extra=Dict{String,Any}())
    return (model=model,R=fit.R,lens=lens,log_scale=log_scale,focal_scale=exp(log_scale),shape=shape,offsets=offsets,
        scale=s_ref,scale_history=history,objective=fit.objective,converged=fit.converged,start=fit.start,
        n_population=fit.n_population,n_used=fit.n_used,n_lost=fit.n_lost,at_lower=at_lower,at_upper=at_upper,
        shape_at_bound=shape_at_bound,extra=extra)
end

"""Fit one ladder model (M0..M3) to `obs` with the prior lens `base`."""
function _cf_fit_model(obs,model,base,width,height,S;log_bounds=_cf_focal_bounds(base,width,height,S.hfov_bounds),m1=nothing)
    model in ("M0","M1","M2","M3") || throw(ArgumentError("unknown ladder model $model"))
    population=_cf_population(obs)
    if model=="M3"
        m1=m1===nothing ? _cf_fit_model(obs,"M1",base,width,height,S;log_bounds=log_bounds) : m1
        return _cf_fit_m3(obs,m1,base,S,log_bounds,population)
    end
    m0=_cf_fit_at_lens(obs,base,S;population=population)
    model=="M0" && return _cf_pack(m0,"M0",base,0.0,nothing,(0.0,0.0),[m0.scale],m0.scale)
    s_ref=m0.scale;history=[s_ref];result=nothing;shape=nothing;shape_edge=false
    isfinite(s_ref) || return _cf_pack(m0,model,base,0.0,nothing,(0.0,0.0),history,s_ref)
    for _ in 1:S.scale_rounds
        if model=="M1"
            result=_cf_search_focal(obs,base,nothing,s_ref,S,log_bounds,population)
        else
            bounds=_cf_shape_bounds(base,S)
            g=_cf_golden(sh->_cf_search_focal(obs,base,sh,s_ref,S,log_bounds,population).fit.objective,bounds[1],bounds[2];
                ngrid=S.shape_grid,tol=S.shape_tol)
            shape=g.x;shape_edge=g.at_lower || g.at_upper
            result=_cf_search_focal(obs,base,shape,s_ref,S,log_bounds,population)
        end
        own=_cf_fit_at_lens(obs,result.lens,S;population=population)
        push!(history,own.scale)
        abs(own.scale-s_ref)<=S.scale_change*s_ref && break
        s_ref=own.scale
    end
    return _cf_pack(result.fit,model,result.lens,result.log_scale,shape,(0.0,0.0),history,s_ref;
        at_lower=result.at_lower,at_upper=result.at_upper,shape_at_bound=shape_edge)
end

function _cf_fit_m3(obs,m1,base,S,log_bounds,population)
    lo,hi=log_bounds;s_ref=m1.scale
    frames=length(unique(obs.frame[population]))
    fraction=clamp((m1.log_scale-lo)/(hi-lo),1e-6,1-1e-6);z0=[log(fraction/(1-fraction)),0.0,0.0]
    lscale(z)=lo+(hi-lo)/(1+exp(-z))
    function evaluate(z)
        b=(S.offset_sigma*z[2],S.offset_sigma*z[3])
        U,ok,_=_cf_acoustic(obs.tau,obs.c;offsets=b)
        lens=_cf_scaled_lens(base,exp(lscale(z[1])),nothing)
        fit=_cf_fit_at_lens(obs,lens,S;scale=s_ref,U=U,acoustic_ok=ok,population=population)
        return fit,lens,b,frames*fit.objective+0.5*(z[2]^2+z[3]^2)
    end
    result=Optim.optimize(z->_cf_finite_or_inf(evaluate(z)[4]),z0,Optim.NelderMead(),
        Optim.Options(iterations=S.m3_iterations,f_abstol=1e-10,x_abstol=1e-9,show_trace=false))
    z=Optim.minimizer(result);fit,lens,b,map_value=evaluate(z)
    extra=Dict{String,Any}("map_objective"=>map_value,"prior_term"=>0.5*(z[2]^2+z[3]^2),"n_effective_frames"=>frames,
        "m1_map_objective"=>frames*m1.objective,"nelder_mead_converged"=>Optim.converged(result),
        "nelder_mead_iterations"=>Optim.iterations(result),"rotation_change_from_m1_deg"=>rad2deg(_cf_rotation_distance(fit.R,m1.R)),
        "n_population_rays_invalidated_by_offsets"=>fit.n_lost-m1.n_lost)
    return _cf_pack(fit,"M3",lens,lscale(z[1]),nothing,b,[s_ref],s_ref;extra=extra)
end

"""Per-event own-lens angular error (deg) of a fit; NaN where no usable ray exists."""
function _cf_fit_angles(fit,obs)
    U,ok=fit.offsets==(0.0,0.0) ? (obs.U,obs.acoustic_valid) : _cf_acoustic(obs.tau,obs.c;offsets=fit.offsets)[1:2]
    angles=fill(NaN,length(obs.x));E=_cf_eis(obs)
    for i in eachindex(obs.x)
        ok[i] || continue
        v,camera_ok=_cf_pixel_ray(fit.lens,obs.x[i],obs.y[i]);camera_ok || continue
        d=fit.R*U[:,i];E===nothing || (d=E[:,:,i]*d)
        angles[i]=rad2deg(_cf_angle(v,d))
    end
    return angles
end

"""Predicted pixels of a v2 fit; NaN where the ray is invalid, behind the camera or unprojectable."""
function _cf_fit_pixels(fit,obs)
    U,ok=fit.offsets==(0.0,0.0) ? (obs.U,obs.acoustic_valid) : _cf_acoustic(obs.tau,obs.c;offsets=fit.offsets)[1:2]
    E=_cf_eis(obs)
    return [ok[i] ? _cf_ray_pixel(fit.lens,E===nothing ? fit.R*U[:,i] : E[:,:,i]*(fit.R*U[:,i])) : (NaN,NaN) for i in eachindex(obs.x)]
end

_cf_score(angles,S)=isempty(angles) ? NaN : median([isfinite(a) ? a : S.invalid_score for a in angles])

function _cf_fit_dict(fit,width,height)
    hfov,vfov=_cf_fov_deg(fit.lens,width,height)
    return Dict{String,Any}("model"=>fit.model,"rotation_array_to_camera"=>_pf_rows(fit.R),
        "rotation_euler_xyz_rad"=>_cf_euler_xyz(fit.R),"lens"=>fit.lens,"focal_scale"=>fit.focal_scale,
        "log_focal_scale"=>fit.log_scale,"focal_px"=>_cf_lens_focal(fit.lens),"hfov_deg"=>hfov,"vfov_deg"=>vfov,
        "shape"=>fit.shape,"offsets_s"=>collect(fit.offsets),"robust_scale_deg"=>rad2deg(fit.scale),
        "scale_history_deg"=>rad2deg.(fit.scale_history),"objective"=>fit.objective,"irls_converged"=>fit.converged,
        "rotation_start"=>fit.start,"n_population"=>fit.n_population,"n_used"=>fit.n_used,"n_lost"=>fit.n_lost,
        "at_focal_lower_bound"=>fit.at_lower,"at_focal_upper_bound"=>fit.at_upper,"shape_at_bound"=>fit.shape_at_bound,
        "extra"=>fit.extra)
end

"""Rebuild the projection-relevant part of a fit from its stored record."""
function _cf_fit_from_dict(d)
    lens=Dict{String,Any}(string(k)=>v for (k,v) in d["lens"])
    offsets=Float64.(d["offsets_s"])
    return (model=d["model"],R=_pf_matrix(d["rotation_array_to_camera"]),lens=lens,offsets=(offsets[1],offsets[2]),
        log_scale=Float64(d["log_focal_scale"]),focal_scale=Float64(d["focal_scale"]),shape=d["shape"],
        scale=deg2rad(Float64(d["robust_scale_deg"])))
end

# --------------------------------------------------------------------------------------------
# Leave-one-training-block-out (training data ONLY) and selection

"""Fold indices exactly as _mr_select: validation block, and training without its frames."""
function _cf_fold_indices(obs,block)
    validation=findall(==(block),obs.block);frames=Set(obs.frame[validation])
    training=findall(i->obs.block[i]!=block && !(obs.frame[i] in frames),eachindex(obs.x))
    return training,validation
end

function _cf_fold(obs,block,models,base,width,height,S,log_bounds)
    training,validation=_cf_fold_indices(obs,block)
    train=_cf_take(obs,training);check=_cf_take(obs,validation)
    fits=Dict{String,Any}();m1=nothing
    for model in models
        fit=_cf_fit_model(train,model,base,width,height,S;log_bounds=log_bounds,m1=m1)
        model=="M1" && (m1=fit)
        angles=_cf_fit_angles(fit,check)
        fits[model]=(fit=fit,angles=angles,score=_cf_score(angles,S))
    end
    return (block=block,n_training=length(training),n_validation=length(validation),validation=validation,fits=fits)
end

function _cf_map_tasks(f,tasks;threads=true)
    out=Vector{Any}(undef,length(tasks))
    if threads && Threads.nthreads()>1
        Threads.@threads for k in eachindex(tasks)
            out[k]=f(tasks[k])
        end
    else
        for k in eachindex(tasks)
            out[k]=f(tasks[k])
        end
    end
    return out
end

function _cf_lobo(training::AbstractDict,blocks,base,width,height,S,log_bounds;methods=("gcc","srp"),models=("M0","M1","M2","M3"),threads=true)
    tasks=[(method,block) for method in methods for block in blocks]
    folds=_cf_map_tasks(t->_cf_fold(training[t[1]],t[2],models,base,width,height,S,log_bounds),tasks;threads=threads)
    result=Dict{String,Any}()
    for method in methods
        method_folds=[folds[k] for k in eachindex(tasks) if tasks[k][1]==method]
        result[method]=Dict{String,Any}(model=>_cf_lobo_entry(method_folds,model,S) for model in models)
    end
    return result
end

"""Leave-block-out aggregate of one model: equal-block mean of fold medians and pooled quantiles."""
function _cf_lobo_entry(folds,model,S)
    scores=[f.fits[model].score for f in folds]
    pooled=isempty(folds) ? Float64[] : reduce(vcat,[f.fits[model].angles for f in folds])
    penalized=[isfinite(a) ? a : S.invalid_score for a in pooled]
    return (scores=scores,aggregate=isempty(scores) ? NaN : mean(scores),folds=folds,
        pooled_median=isempty(penalized) ? NaN : median(penalized),pooled_p90=isempty(penalized) ? NaN : quantile(penalized,0.9),
        pooled_within5=isempty(pooled) ? NaN : 100*count(<=(5.0),filter(isfinite,pooled))/length(pooled),
        pooled_within10=isempty(pooled) ? NaN : 100*count(<=(10.0),filter(isfinite,pooled))/length(pooled))
end

function _cf_select(lobo,S)
    order=[("M0","gcc"),("M0","srp"),("M1","gcc"),("M1","srp"),("M2","gcc"),("M2","srp")]
    S.ladder===nothing || (order=[c for c in order if c[1] in S.ladder])   # protocol 4: M0/M1 only
    scores=Dict(c=>lobo[c[2]][c[1]].aggregate for c in order)
    p90=Dict(c=>lobo[c[2]][c[1]].pooled_p90 for c in order)
    finite=[v for v in values(scores) if isfinite(v)]
    isempty(finite) && error("every candidate failed leave-block-out selection")
    best=minimum(finite);tolerance=max(S.tie_abs,S.tie_rel*best)
    evidence=Dict{String,Any}("scores_equal_block_mean_median_deg"=>Dict(c[1]*"/"*c[2]=>scores[c] for c in order),
        "lobo_pooled_p90_deg"=>Dict(c[1]*"/"*c[2]=>p90[c] for c in order),
        "minimum_deg"=>best,"order"=>[c[1]*"/"*c[2] for c in order])
    if S.tail_window===nothing          # protocol version 1: simplest within the tie tolerance
        selected=first(c for c in order if isfinite(scores[c]) && scores[c]<=best+tolerance)
        evidence["tie_tolerance_deg"]=tolerance;evidence["protocol_rule"]="version 1"
    else                                # protocol version 2: tail guard on the leave-block-out p90
        guard=[c for c in order if isfinite(scores[c]) && scores[c]<=best+S.tail_window]
        guarded=[c for c in guard if isfinite(p90[c])]
        if isempty(guarded)
            selected=first(guard)
        else
            lowest=minimum(p90[c] for c in guarded);p90_tolerance=max(S.tie_abs,S.tie_rel*lowest)
            selected=first(c for c in guarded if p90[c]<=lowest+p90_tolerance)
            evidence["lowest_p90_deg"]=lowest;evidence["p90_tie_tolerance_deg"]=p90_tolerance
        end
        evidence["tail_guard_window_deg"]=S.tail_window
        evidence["tail_guard_set"]=[c[1]*"/"*c[2] for c in guard];evidence["protocol_rule"]="version 2 (tail guard)"
    end
    evidence["selected"]=selected[1]*"/"*selected[2]
    return selected,evidence
end

function _cf_fold_spread(fits,width,height)
    isempty(fits) && return Dict{String,Any}("status"=>"no_folds")
    pairwise=0.0
    for a in fits,b in fits
        pairwise=max(pairwise,rad2deg(_cf_rotation_distance(a.R,b.R)))
    end
    focal=[_cf_lens_focal(f.lens) for f in fits];hfov=[first(_cf_fov_deg(f.lens,width,height)) for f in fits]
    shapes=[f.shape for f in fits if f.shape!==nothing]
    return Dict{String,Any}("n_folds"=>length(fits),"max_pairwise_rotation_deg"=>pairwise,
        "focal_px_range"=>[minimum(focal),maximum(focal)],"hfov_deg_range"=>[minimum(hfov),maximum(hfov)],
        "shape_range"=>isempty(shapes) ? nothing : [minimum(shapes),maximum(shapes)],
        "robust_scale_deg_range"=>[minimum(rad2deg.([f.scale for f in fits])),maximum(rad2deg.([f.scale for f in fits]))],
        "n_focal_bound_hits"=>count(f->f.at_lower || f.at_upper,fits),
        "interpretation"=>"fold-to-fold variation is a stability diagnostic, not a confidence interval")
end

# --------------------------------------------------------------------------------------------
# Common angular metric (identical events, same reference lens) and summaries

function _cf_quantile(x,p)
    isempty(x) && return nothing
    return quantile(x,p)
end

function _cf_summary(angles,inframe,pixel_error)
    n=length(angles);ok=isfinite.(angles);a=angles[ok];px=pixel_error[inframe .& isfinite.(pixel_error)]
    return Dict{String,Any}("n_eligible"=>n,"n_valid"=>count(ok),"coverage"=>n==0 ? nothing : count(ok)/n,
        "n_in_frame"=>count(inframe),"in_frame_coverage"=>n==0 ? nothing : count(inframe)/n,
        "median_deg"=>_cf_quantile(a,0.5),"p80_deg"=>_cf_quantile(a,0.8),"p90_deg"=>_cf_quantile(a,0.9),
        "pct_within_5_deg"=>n==0 ? nothing : 100*count(<=(5.0),a)/n,"pct_within_10_deg"=>n==0 ? nothing : 100*count(<=(10.0),a)/n,
        "penalized_median_deg"=>n==0 ? nothing : median([isfinite(v) ? v : 180.0 for v in angles]),
        "median_px_in_frame"=>_cf_quantile(px,0.5),"p90_px_in_frame"=>_cf_quantile(px,0.9))
end

"""Angles (deg) between predicted and annotated pixels, both back-projected through `reference`."""
function _cf_common(pixels,ax,ay,reference,width,height)
    n=length(pixels);angles=fill(NaN,n);inframe=falses(n);pixel_error=fill(NaN,n)
    for i in 1:n
        x,y=pixels[i]
        (isfinite(x) && isfinite(y)) || continue
        rp,okp=_cf_pixel_ray(reference,x,y);ra,oka=_cf_pixel_ray(reference,ax[i],ay[i])
        (okp && oka) && (angles[i]=rad2deg(_cf_angle(rp,ra)))
        if 0<=x<width && 0<=y<height
            inframe[i]=true;pixel_error[i]=hypot(x-ax[i],y-ay[i])
        end
    end
    return (angles=angles,inframe=inframe,pixel_error=pixel_error,summary=_cf_summary(angles,inframe,pixel_error))
end

function _cf_v1_pixels(calibration,obs)
    return [begin
            record=project_tdoas(calibration,[obs.tau[i,1],obs.tau[i,2],0.0];units="seconds")
            record.valid ? (record.x,record.y) : (NaN,NaN)
        end for i in eachindex(obs.x)]
end

function _cf_baseline_pixels(obs,width,height)
    return [begin
            record=_pf_d3_baseline([obs.tau[i,1],obs.tau[i,2],0.0],width,height;units="seconds")
            record.valid ? (record.x,record.y) : (NaN,NaN)
        end for i in eachindex(obs.x)]
end

"""v1, v2 and the uncalibrated D3 baseline on identical events through one reference lens."""
function _cf_compare(v2fit,v2obs,v1calibration,v1obs,width,height;reference=v2fit.lens)
    v2obs.event_id==v1obs.event_id || error("v1/v2 comparison requires identical events")
    v2=_cf_common(_cf_fit_pixels(v2fit,v2obs),v2obs.x,v2obs.y,reference,width,height)
    v1=_cf_common(_cf_v1_pixels(v1calibration,v1obs),v1obs.x,v1obs.y,reference,width,height)
    baseline=_cf_common(_cf_baseline_pixels(v1obs,width,height),v1obs.x,v1obs.y,reference,width,height)
    both=isfinite.(v1.angles) .& isfinite.(v2.angles)
    return (v2=v2,v1=v1,baseline=baseline,summary=Dict{String,Any}("v2"=>v2.summary,"v1"=>v1.summary,"d3_baseline"=>baseline.summary,
        "paired_common_valid"=>Dict("n"=>count(both),"v2_median_deg"=>_cf_quantile(v2.angles[both],0.5),
            "v1_median_deg"=>_cf_quantile(v1.angles[both],0.5))))
end

# --------------------------------------------------------------------------------------------
# Temporal consensus (acoustic only, pre-declared)

function _cf_consensus(obs,window_s,threshold_deg,min_neighbours)
    n=length(obs.x);flag=falses(n);status=fill("",n);deviation=fill(NaN,n);neighbours=zeros(Int,n)
    for i in 1:n
        obs.acoustic_valid[i] || (status[i]="invalid_ray";continue)
        J=[j for j in 1:n if j!=i && obs.acoustic_valid[j] && abs(obs.t[j]-obs.t[i])<=window_s]
        neighbours[i]=length(J)
        length(J)>=min_neighbours || (status[i]="insufficient_neighbours";continue)
        centre=_cf_unit([median(obs.U[k,J]) for k in 1:3])
        deviation[i]=rad2deg(_cf_angle(obs.U[:,i],centre))
        flag[i]=deviation[i]>threshold_deg;status[i]=flag[i] ? "flagged" : "consistent"
    end
    return (flag=flag,status=status,deviation_deg=deviation,neighbours=neighbours)
end

# --------------------------------------------------------------------------------------------
# Provenance, bindings and camera identity

const _CF_DEFAULT_CHAIN=Dict("A"=>"gamma_1265-2051","B"=>"beta_0059-0133")
const _CF_DEFAULT_VALID_FROM=Dict("A"=>"2025-09-01","B"=>"2026-02-01")

_cf_repo_root()=abspath(joinpath(@__DIR__,"..",".."))
_cf_default_manifest()=joinpath(_cf_repo_root(),"calibration_runs","intrinsics","lens_manifest.csv")

function _cf_git_commit()
    isdefined(@__MODULE__,:_v2_git_commit) && return getfield(@__MODULE__,:_v2_git_commit)()
    try
        return String(strip(read(pipeline(Cmd(`git rev-parse HEAD`;dir=_cf_repo_root());stderr=devnull),String)))
    catch
        return nothing
    end
end

function _cf_source_hashes()
    names=("constrained_fit.jl","physical_fit.jl","method_refinement.jl","support.jl","calibration_v2.jl","prepare.jl","srp_review.jl")
    return Dict{String,Any}("source/"*name=>(isfile(joinpath(@__DIR__,name)) ? sha256_file(joinpath(@__DIR__,name)) : nothing) for name in names)
end

"""Verify the device directory is the exact input of the committed v1 profile (data hashes),
and build the binding `_mr_load` needs from plan.json and heldout_evaluation.json."""
function _cf_binding(output_dir,v1_profile)
    output_dir=abspath(output_dir);v1=read_json(v1_profile)
    plan_path=joinpath(output_dir,"refinement_v1","plan.json");plan=_mr_plan(read_json(plan_path))
    checked=Dict{String,Any}();mismatches=String[];source_differences=Dict{String,Any}()
    for (name,digest) in v1["hashes"]
        if startswith(name,"source/")
            path=joinpath(@__DIR__,split(name,"/")[2]);current=isfile(path) ? sha256_file(path) : nothing
            current==digest || (source_differences[name]=Dict("v1_fit"=>digest,"current"=>current))
            continue
        end
        path=name=="plan_sha256" ? plan_path : joinpath(output_dir,name)
        actual=isfile(path) ? sha256_file(path) : nothing
        checked[name]=actual
        actual==digest || push!(mismatches,name)
        haskey(plan["canonical_input_sha256"],name) && plan["canonical_input_sha256"][name]!=digest && push!(mismatches,"plan:"*name)
    end
    refinement=joinpath(output_dir,"refinement_v1")
    for (key,name) in (("selection_sha256","selection.json"),("evaluation_sha256","evaluation.json"))
        actual=sha256_file(joinpath(refinement,name));checked["refinement_v1/"*name]=actual
        actual==v1[key] || push!(mismatches,"refinement_v1/"*name)
    end
    isempty(mismatches) || error("input directory $output_dir is not the exact v1 input; mismatched: $(join(sort(mismatches),", "))")
    return (plan=plan,firstfit=read_json(joinpath(output_dir,"heldout_evaluation.json")),v1=v1,
        v1_selection=read_json(joinpath(refinement,"selection.json")),v1_evaluation=read_json(joinpath(refinement,"evaluation.json")),
        hashes=checked,source_differences=source_differences,output_dir=output_dir,
        v1_profile=Dict("path"=>abspath(v1_profile),"sha256"=>sha256_file(v1_profile)))
end

function _cf_calf_suffix(path)
    p=replace(string(path),'\\'=>'/');k=findlast("/calf/",p)
    return k===nothing ? basename(p) : p[last(k)+1:end]
end

"""Lens mode, ZFOV and camera identity of the clicker videos from T1's GPMF manifest."""
function _cf_camera_identity(manifest,events)
    isfile(manifest) || return Dict{String,Any}("status"=>"manifest_missing","manifest"=>manifest,"lens_mode"=>nothing,"zfov_deg"=>nothing,"camera_identity"=>Dict{String,Any}())
    table=CSV.read(manifest,DataFrame;stringtype=String,types=Dict(:CAME=>String,:CASN=>String,:LINF=>String,:VFOV=>String,:ZFOV=>String))
    wanted=Set(_cf_calf_suffix.(unique(_pf_text.(events.video_file))))
    rows=[row for row in eachrow(table) if _cf_calf_suffix(row.path) in wanted]
    found=Set(_cf_calf_suffix(row.path) for row in rows)
    column_values(column)=unique([_pf_text(row[column]) for row in rows])
    single(column)=(v=column_values(column);length(v)==1 && !isempty(v[1]) ? v[1] : nothing)
    consistent=all(column->length(column_values(column))==1,(:VFOV,:ZFOV,:CAME,:CASN,:LINF))
    zfov=single(:ZFOV)
    return Dict{String,Any}("status"=>isempty(setdiff(wanted,found)) && consistent ? "ok" : "incomplete_or_inconsistent",
        "manifest"=>manifest,"manifest_sha256"=>sha256_file(manifest),"videos"=>sort(collect(found)),
        "missing_videos"=>sort(collect(setdiff(wanted,found))),"lens_mode"=>single(:VFOV),
        "zfov_deg"=>zfov===nothing ? nothing : parse(Float64,zfov),
        "camera_identity"=>Dict{String,Any}("CAME"=>single(:CAME),"CASN"=>single(:CASN),"LINF"=>single(:LINF)))
end

# --------------------------------------------------------------------------------------------
# Schema 2.0 profile

"""
    calibration_v2_profile(; device, rotation, lens, width, height, sound_speed_m_s,
        model_ladder_choice, metrics, provenance, lens_mode=nothing, zfov_deg=nothing,
        camera_identity=Dict(), camera_chain=default, valid_from=default, valid_until=nothing,
        sample_rate_hz=192000.0, extra=Dict()) -> Dict{String,Any}

Build a `clicker-physical-calibration/2.0` profile per docs/clicker_calibration_v2_contract.md.
`lens` is `{"family","params","source"}` (pinhole also carries `"camera"`); `camera` is the exact
pinhole view for the pinhole family and a central radial approximation otherwise. Validated with
`validate_calibration_2` when calibration_v2.jl is loaded.
"""
function calibration_v2_profile(;device,rotation,lens,width,height,sound_speed_m_s,model_ladder_choice,metrics,provenance,
        lens_mode=nothing,zfov_deg=nothing,camera_identity=Dict{String,Any}(),camera_chain=get(_CF_DEFAULT_CHAIN,string(device),nothing),
        valid_from=get(_CF_DEFAULT_VALID_FROM,string(device),nothing),valid_until=nothing,sample_rate_hz=192000.0,extra=Dict{String,Any}())
    R=Matrix{Float64}(_pf_matrix(rotation));euler=_cf_euler_xyz(R)
    norm(_pf_rotation(euler)-R)<1e-9 || error("rotation is not representable in the Rz*Ry*Rx convention (gimbal lock)")
    family=string(lens["family"])
    params=family=="pinhole" ? Dict{String,Any}() : lens["params"]
    hfov,vfov=_cf_fov_deg(lens,width,height)
    profile=Dict{String,Any}("schema_version"=>"clicker-physical-calibration/2.0","device"=>string(device),
        "method"=>"agnostic","estimator_spec"=>Dict{String,Any}("method"=>"agnostic","sample_rate_hz"=>Float64(sample_rate_hz)),
        "physical_channels"=>[3,4,5],"reference_channel"=>3,"reference_physical_channel"=>5,
        "geometry_m"=>_pf_rows(clicker_geometry()),"relative_delay_offsets_s"=>[0.0,0.0,0.0],
        "sound_speed_m_s"=>Float64(sound_speed_m_s),"sound_speed_role"=>"runtime_environment",
        "rotation_array_to_camera"=>_pf_rows(R),"rotation_euler_xyz_rad"=>euler,
        "width"=>Int(width),"height"=>Int(height),"camera"=>_cf_pinhole_view(lens,width,height),
        "lens"=>Dict{String,Any}("family"=>family,"params"=>params,"source"=>string(get(lens,"source","clicker_fit_only"))),
        "lens_mode"=>lens_mode,"zfov_deg"=>zfov_deg,"camera_identity"=>camera_identity,"camera_chain"=>camera_chain,
        "valid_from"=>valid_from,"valid_until"=>valid_until,"model_ladder_choice"=>string(model_ladder_choice),
        "fov_degrees"=>[hfov,vfov],"metrics"=>metrics,"provenance"=>provenance)
    if haskey(lens,"image_circle")   # T13 runtime reads the top-level key (same object as intrinsics.json)
        profile["image_circle"]=lens["image_circle"]
        provenance isa AbstractDict && (provenance["image_circle_source"]=string(get(lens,"source","lens prior")))
    end
    merge!(profile,extra)
    if isdefined(@__MODULE__,:validate_calibration_2)
        checked=_cf_json_normal(profile)
        families=isdefined(@__MODULE__,:CLICKER_V2_FAMILIES) ? getfield(@__MODULE__,:CLICKER_V2_FAMILIES) : ()
        if family=="superview2d" && !("superview2d" in families)
            # T4's validator does not list superview2d yet: validate every other rule with the
            # superview label (superview2d params carry every superview key), and record that.
            checked["lens"]["family"]="superview"
            profile["schema_validation"]="all rules except lens.family: validate_calibration_2 does not list superview2d yet (T4)"
        end
        getfield(@__MODULE__,:validate_calibration_2)(checked;device=string(device))
    end
    return profile
end

"""
    write_calibration_v2(path; kwargs...) -> Dict

Build a schema-2.0 profile with `calibration_v2_profile(; kwargs...)`, validate it and write it
atomically to `path` (JSON). Returns the profile.
"""
function write_calibration_v2(path::AbstractString;kwargs...)
    profile=calibration_v2_profile(;kwargs...)
    write_json(path,profile)
    return profile
end

# --------------------------------------------------------------------------------------------
# Reports

_cf_fmt(x;digits=2)=x===nothing || (x isa Real && !isfinite(x)) ? "–" : string(round(Float64(x);digits=digits))

function _cf_markdown_table(title,columns)
    rows=[("median angle (deg)","median_deg",2),("p80 angle (deg)","p80_deg",2),("p90 angle (deg)","p90_deg",2),
        ("within 5 deg (% of eligible)","pct_within_5_deg",1),("within 10 deg (% of eligible)","pct_within_10_deg",1),
        ("coverage valid/eligible","coverage",3),("in frame / eligible","in_frame_coverage",3),
        ("median px (in frame)","median_px_in_frame",1),("p90 px (in frame)","p90_px_in_frame",1)]
    io=IOBuffer()
    println(io,"#### ",title);println(io)
    println(io,"| metric | ",join(first.(columns)," | ")," |");println(io,"|---|",repeat("---:|",length(columns)))
    n=first(columns)[2]["n_eligible"];println(io,"| eligible events | ",join([string(c[2]["n_eligible"]) for c in columns]," | ")," |")
    for (label,key,digits) in rows
        println(io,"| ",label," | ",join([_cf_fmt(get(c[2],key,nothing);digits=digits) for c in columns]," | ")," |")
    end
    println(io)
    return String(take!(io))
end

# --------------------------------------------------------------------------------------------
# Per-frame EIS image-rotation correction (protocol version 3)

"""Stored IORI components (as labelled w,x,y,z by T1c) -> (w,x,y,z) under a component-order hypothesis."""
_cf_quat_order(raw,order)=order=="wxyz" ? collect(Float64.(raw)) : order=="xyzw" ? Float64[raw[4],raw[1],raw[2],raw[3]] :
    throw(ArgumentError("unknown quaternion component order $order"))

function _cf_slerp(a,b,alpha)
    a=a./norm(a);b=b./norm(b);d=dot(a,b)
    d<0 && (b=-b;d=-d)
    d>0.9995 && return _cf_unit(a .+ alpha .* (b .- a))
    theta=acos(clamp(d,-1.0,1.0))
    return (sin((1-alpha)*theta).*a .+ sin(alpha*theta).*b)./sin(theta)
end

"""Rotation matrix of a unit quaternion (w,x,y,z), active right-handed convention."""
function _cf_quat_matrix(q)
    w,x,y,z=q./norm(q)
    return [1-2(y*y+z*z) 2(x*y-w*z) 2(x*z+w*y);
            2(x*y+w*z) 1-2(x*x+z*z) 2(y*z-w*x);
            2(x*z-w*y) 2(y*z+w*x) 1-2(x*x+y*y)]
end

"""Signed permutation T with v_ours = T*v_gopro from a spec like "(y,x,-z)"."""
function _cf_axis_map(spec)
    parts=strip.(split(strip(spec,['(',')',' ']),','))
    length(parts)==3 || throw(ArgumentError("axis map $spec needs three components"))
    T=zeros(3,3)
    for (row,part) in enumerate(parts)
        column=findfirst(==(last(part)),('x','y','z'));column===nothing && throw(ArgumentError("bad axis map $spec"))
        T[row,column]=startswith(part,"-") ? -1.0 : 1.0
    end
    (sort(vec(sum(abs.(T);dims=1)))==[1.0,1.0,1.0] && abs(abs(det(T))-1)<1e-12) || throw(ArgumentError("axis map $spec is not a signed permutation"))
    return T
end

function _cf_orientation_table(path)
    table=CSV.read(path,DataFrame)
    raw=permutedims(hcat(Float64.(table.iori_w),Float64.(table.iori_x),Float64.(table.iori_y),Float64.(table.iori_z)))
    t=Float64.(table.t_s)
    issorted(t) || error("orientation times are not sorted in $path")
    return (t=t,raw=raw)
end

_cf_default_orientation_dir()=joinpath(_cf_repo_root(),"calibration_runs","intrinsics","orientation")

"""Bracketing IORI samples of each event (aligned with `rows`), at the annotated frame's PTS."""
function _cf_event_iori(events,rows,orientation_dir)
    n=length(rows);q0=fill(NaN,4,n);q1=fill(NaN,4,n);alpha=zeros(n);available=falses(n)
    clip=fill("",n);time=fill(NaN,n);status=fill("",n);gap=fill(NaN,n)
    cache=Dict{String,Any}();files=Dict{String,Any}()
    for (i,row) in enumerate(rows)
        name=splitext(basename(_pf_text(events.video_file[row])))[1];clip[i]=name
        t=_pf_number(events.frame_pts_s[row]);time[i]=t
        gap[i]=abs(_pf_number(events.video_time_s[row])-t)
        path=joinpath(orientation_dir,name*"_orientation.csv")
        table=get!(cache,name) do
            isfile(path) ? _cf_orientation_table(path) : nothing
        end
        table===nothing && (status[i]="no_orientation_csv";continue)
        haskey(files,name) || (files[name]=Dict("path"=>abspath(path),"sha256"=>sha256_file(path),"n_samples"=>length(table.t)))
        isfinite(t) || (status[i]="nonfinite_time";continue)
        k=searchsortedlast(table.t,t)
        1<=k<length(table.t) || (status[i]="outside_samples";continue)
        q0[:,i]=table.raw[:,k];q1[:,i]=table.raw[:,k+1]
        alpha[i]=(t-table.t[k])/(table.t[k+1]-table.t[k]);available[i]=true;status[i]="ok"
    end
    return (q0=q0,q1=q1,alpha=alpha,available=available,clip=clip,time=time,status=status,
        frame_vs_event_time_gap_s=gap,files=files,orientation_dir=abspath(orientation_dir))
end

function _cf_eis_candidates(spec)
    out=Any[(name="none",order="",s=0,map="",T=_cf_identity3())]
    for order in spec["component_orders"],s in spec["exponents"],m in spec["axis_maps"]
        push!(out,(name="$(order)/s$(s>0 ? "+1" : "-1")/$(m)",order=String(order),s=Int(s),map=String(m),T=_cf_axis_map(m)))
    end
    [c.name for c in out]==spec["candidates_in_order"] || error("declared EIS candidate order differs from the generated list")
    return out
end

"""Per-event E (3×3×N), E_ref, q_ref and deviations (deg) for one convention; reference from `reference_rows`."""
function _cf_eis_matrices(ev,candidate,reference_rows)
    n=length(ev.alpha);E=zeros(3,3,n);deviation=fill(NaN,n);q=fill(NaN,4,n)
    candidate.name=="none" && return (E=nothing,E_ref=_cf_identity3(),q_ref=[1.0,0,0,0],deviation=deviation,q=q)
    for i in 1:n
        ev.available[i] || continue
        q[:,i]=_cf_slerp(_cf_quat_order(ev.q0[:,i],candidate.order),_cf_quat_order(ev.q1[:,i],candidate.order),ev.alpha[i])
    end
    rows=[j for j in reference_rows if ev.available[j]]
    isempty(rows) && error("no training event has IORI coverage")
    anchor=q[:,rows[1]];total=zeros(4)
    for j in rows
        total.+=dot(q[:,j],anchor)<0 ? -q[:,j] : q[:,j]
    end
    q_ref=total./norm(total)
    conjugate(Q)=(M=candidate.T*Q*candidate.T';candidate.s==1 ? M : Matrix(M'))
    E_ref=conjugate(_cf_quat_matrix(q_ref))
    for i in 1:n
        if ev.available[i]
            E[:,:,i]=conjugate(_cf_quat_matrix(q[:,i]))
            deviation[i]=rad2deg(2acos(min(1.0,abs(dot(q[:,i],q_ref)))))
        else
            E[:,:,i]=E_ref
        end
    end
    return (E=E,E_ref=E_ref,q_ref=q_ref,deviation=deviation,q=q)
end

"""Protocol-2 rule over an ordered candidate list (earlier = simpler); `selectable` masks candidates."""
function _cf_select_list(names,scores,p90,selectable,S)
    idx=[k for k in eachindex(names) if selectable[k] && isfinite(scores[k])]
    isempty(idx) && return (index=1,evidence=Dict{String,Any}("status"=>"no_finite_candidate"))
    best=minimum(scores[k] for k in idx)
    window=S.tail_window===nothing ? max(S.tie_abs,S.tie_rel*best) : S.tail_window
    guard=[k for k in idx if scores[k]<=best+window]
    guarded=[k for k in guard if isfinite(p90[k])]
    if S.tail_window===nothing || isempty(guarded)
        chosen=first(guard)
    else
        lowest=minimum(p90[k] for k in guarded);tolerance=max(S.tie_abs,S.tie_rel*lowest)
        chosen=first(k for k in guarded if p90[k]<=lowest+tolerance)
    end
    return (index=chosen,evidence=Dict{String,Any}("minimum_primary_deg"=>best,"guard_set"=>names[guard],"selected"=>names[chosen]))
end

"""Stage B (training blocks only): choose the EIS convention for the selected model and estimator."""
function _cf_eis_stage(obs,train_rows,blocks,model,base,width,height,S,log_bounds,ev;threads=true)
    candidates=_cf_eis_candidates(S.eis)
    mats=[_cf_eis_matrices(ev,c,train_rows) for c in candidates]
    trains=[c.name=="none" ? _cf_take(obs,train_rows) : _cf_take(merge(obs,(E=mats[k].E,)),train_rows) for (k,c) in enumerate(candidates)]
    tasks=[(k,b) for k in eachindex(candidates) for b in blocks]
    folds=_cf_map_tasks(t->_cf_fold(trains[t[1]],t[2],(model,),base,width,height,S,log_bounds),tasks;threads=threads)
    fulls=_cf_map_tasks(k->_cf_fit_model(trains[k],model,base,width,height,S;log_bounds=log_bounds),collect(eachindex(candidates));threads=threads)
    folds_of(k)=[folds[i] for i in eachindex(tasks) if tasks[i][1]==k]
    entries=[_cf_lobo_entry(folds_of(k),model,S) for k in eachindex(candidates)]
    none=entries[1];none_angles=reduce(vcat,[f.fits[model].angles for f in folds_of(1)])
    rows=Any[];flagged=falses(length(candidates))
    for (k,c) in enumerate(candidates)
        row=Dict{String,Any}("candidate"=>c.name,"order"=>c.order,"exponent"=>c.s,"axis_map"=>c.map,
            "lobo_equal_block_mean_median_deg"=>entries[k].aggregate,"lobo_pooled_median_deg"=>entries[k].pooled_median,
            "lobo_pooled_p90_deg"=>entries[k].pooled_p90,"lobo_pooled_pct_within_5_deg"=>entries[k].pooled_within5,
            "fold_scores_deg"=>entries[k].scores,"improvement_vs_none_deg"=>none.aggregate-entries[k].aggregate,
            "full_training_fit"=>_cf_fit_dict(fulls[k],width,height))
        if c.name!="none"
            train_dev=mats[k].deviation[train_rows]
            median_dev=median(filter(isfinite,train_dev))
            pooled_dev=reduce(vcat,[train_dev[f.validation] for f in folds_of(k)])
            angles=reduce(vcat,[f.fits[model].angles for f in folds_of(k)])
            change=abs.(none_angles.-angles)
            small=[i for i in eachindex(change) if isfinite(change[i]) && isfinite(pooled_dev[i]) && pooled_dev[i]<1.0]
            large=[i for i in eachindex(change) if isfinite(change[i]) && isfinite(pooled_dev[i]) && pooled_dev[i]>2.0]
            image_rotation=rad2deg(_cf_rotation_distance(mats[k].E_ref*fulls[k].R,fulls[1].R))
            small_change=isempty(small) ? 0.0 : median(change[small])
            checks=Dict{String,Any}("i_improvement_gt_median_deviation"=>row["improvement_vs_none_deg"]>median_dev+0.05,
                "ii_small_deviation_events_move_gt_0p5deg"=>small_change>0.5,"iii_image_rotation_change_gt_2deg"=>image_rotation>2.0)
            flagged[k]=any(values(checks))
            merge!(row,Dict{String,Any}("too_good_to_be_physical"=>flagged[k],"physicality_checks"=>checks,
                "median_training_deviation_deg"=>median_dev,"p90_training_deviation_deg"=>quantile(filter(isfinite,train_dev),0.9),
                "median_change_small_deviation_events_deg"=>small_change,"n_small_deviation_events"=>length(small),
                "median_change_large_deviation_events_deg"=>isempty(large) ? nothing : median(change[large]),"n_large_deviation_events"=>length(large),
                "image_frame_rotation_change_vs_none_deg"=>image_rotation,"q_ref_wxyz"=>mats[k].q_ref))
        end
        push!(rows,row)
    end
    choice=_cf_select_list([c.name for c in candidates],[e.aggregate for e in entries],[e.pooled_p90 for e in entries],.!flagged,S)
    k=choice.index
    best_other=_cf_select_list([c.name for c in candidates],[e.aggregate for e in entries],[e.pooled_p90 for e in entries],
        [j>1 && !flagged[j] for j in eachindex(candidates)],S)
    selected_folds=[Dict{String,Any}("validation_block"=>f.block,"n_training"=>f.n_training,"n_validation"=>f.n_validation,
        "score_deg"=>f.fits[model].score,"fit"=>_cf_fit_dict(f.fits[model].fit,width,height)) for f in folds_of(k)]
    deviation_wxyz=_cf_eis_matrices(ev,candidates[2],train_rows).deviation
    evidence=Dict{String,Any}("stage"=>"B (training blocks only)","model"=>model,"rule"=>choice.evidence,
        "selected"=>candidates[k].name,"best_selectable_convention"=>candidates[best_other.index].name,
        "candidates"=>rows,"n_flagged_too_good"=>count(flagged),
        "selected_folds"=>selected_folds,"selected_fold_spread"=>_cf_fold_spread([f.fits[model].fit for f in folds_of(k)],width,height),
        "iori_coverage"=>Dict("n_events"=>length(ev.alpha),"n_available"=>count(ev.available),
            "status_counts"=>Dict(s=>count(==(s),ev.status) for s in unique(ev.status)),
            "max_frame_vs_event_time_gap_s"=>maximum(filter(isfinite,ev.frame_vs_event_time_gap_s);init=0.0),
            "deviation_wxyz_deg"=>Dict("median"=>median(filter(isfinite,deviation_wxyz)),
                "pct_gt_2deg"=>100*count(>(2.0),filter(isfinite,deviation_wxyz))/max(1,count(isfinite,deviation_wxyz)),
                "pct_gt_5deg"=>100*count(>(5.0),filter(isfinite,deviation_wxyz))/max(1,count(isfinite,deviation_wxyz))),
            "files"=>ev.files,"orientation_dir"=>ev.orientation_dir))
    return (selected=candidates[k],index=k,evidence=evidence,fit=fulls[k],fit_none=fulls[1],
        best_other=candidates[best_other.index],fit_best_other=fulls[best_other.index])
end

"""Observations carrying the per-event E of a named convention (reference from `train_rows`)."""
function _cf_obs_with_convention(obs,ev,spec,name,train_rows)
    name=="none" && return (obs=obs,mats=nothing,candidate=nothing)
    candidate=only(c for c in _cf_eis_candidates(spec) if c.name==name)
    mats=_cf_eis_matrices(ev,candidate,train_rows)
    return (obs=merge(obs,(E=mats.E,)),mats=mats,candidate=candidate)
end

"""Held-out replay of the frozen stage-B fits: selected, same model without EIS, best selectable convention."""
function _cf_eis_heldout(selection,plain,ev,S,loaded,width,height)
    name=get(selection,"eis_selected_convention",nothing)
    (S.eis===nothing || name===nothing) && return nothing
    out=Dict{String,Any}("selected_convention"=>name)
    for (label,key,convention) in (("without_eis","full_training_fit_without_eis","none"),
            ("selected","full_training_fit",name),
            ("best_selectable_convention","full_training_fit_best_selectable_convention",selection["eis_selection"]["best_selectable_convention"]))
        fit=_cf_fit_from_dict(selection[key])
        o=_cf_take(_cf_obs_with_convention(plain,ev,S.eis,convention,loaded.train).obs,loaded.heldout)
        out[label]=merge(_cf_common(_cf_fit_pixels(fit,o),o.x,o.y,fit.lens,width,height).summary,Dict("convention"=>convention))
    end
    return out
end

# --------------------------------------------------------------------------------------------
# Lens-coverage report (protocol 4): which events lie where the checkerboard lens is extrapolated

const _CF_COVERAGE_REGIONS=(("top_left",0:2,0:3),("top_centre",0:2,4:11),("top_right",0:2,12:15),
    ("mid_left",3:5,0:3),("centre",3:5,4:11),("mid_right",3:5,12:15),
    ("bottom_left",6:8,0:3),("bottom_centre",6:8,4:11),("bottom_right",6:8,12:15))

"""Per-region pass/fail exactly as tools/checkerboard_coverage_check.py (defaults 5/150/0.6)."""
function _cf_coverage_regions(intrinsics_path;min_cell=5,min_region=150,min_cell_fraction=0.6)
    occ=read_json(intrinsics_path)["coverage"]["occupancy"]          # 9 rows (top->bottom) x 16 columns
    out=Dict{String,Any}()
    for (name,rows,cols) in _CF_COVERAGE_REGIONS
        cells=[Int(occ[r+1][c+1]) for r in rows for c in cols]
        out[name]=Dict("corners"=>sum(cells),"covered_cells"=>count(>=(min_cell),cells),"cells"=>length(cells),
            "ok"=>sum(cells)>=min_region && count(>=(min_cell),cells)/length(cells)>=min_cell_fraction)
    end
    return occ,out
end

"""Count events (annotation pixel) in failing regions or thin cells; angular summaries for each group."""
function _cf_coverage_report(intrinsics_path,obs,angles,width,height;min_cell=5)
    (intrinsics_path===nothing || !isfile(intrinsics_path)) && return Dict{String,Any}("status"=>"no_checkerboard_coverage")
    occ,regions=_cf_coverage_regions(intrinsics_path;min_cell=min_cell)
    n=length(obs.x);region=fill("",n);thin=falses(n);low=falses(n)
    for i in 1:n
        c=clamp(floor(Int,obs.x[i]/width*16),0,15);r=clamp(floor(Int,obs.y[i]/height*9),0,8)
        region[i]=first(name for (name,rows,cols) in _CF_COVERAGE_REGIONS if r in rows && c in cols)
        low[i]=!regions[region[i]]["ok"];thin[i]=Int(occ[r+1][c+1])<min_cell
    end
    under=low .| thin
    summary(mask)=_cf_summary(angles[mask],falses(count(mask)),fill(NaN,count(mask)))
    return Dict{String,Any}("intrinsics"=>abspath(intrinsics_path),"regions"=>regions,
        "n_events"=>n,"n_in_failing_region"=>count(low),"n_in_thin_cell"=>count(thin),"n_under_covered"=>count(under),
        "events_per_region"=>Dict(name=>count(==(name),region) for (name,_,_) in _CF_COVERAGE_REGIONS),
        "angles_covered"=>summary(.!under),"angles_under_covered"=>summary(under),
        "under_covered_event_ids"=>obs.event_id[under],
        "note"=>"annotation pixels against the checkerboard corner coverage of the prior's intrinsics.json; descriptive, no exclusion")
end

function _cf_eis_markdown(evidence)
    io=IOBuffer()
    println(io,"#### EIS (IORI) convention, stage B on training blocks (model $(evidence["model"]); selected: $(evidence["selected"]))");println(io)
    println(io,"| candidate | LOBO mean-median | pooled p90 | improvement vs none | median train dev | small-dev change | image rot change | too good |")
    println(io,"|---|---:|---:|---:|---:|---:|---:|---|")
    for r in evidence["candidates"]
        println(io,"| ",r["candidate"]," | ",_cf_fmt(r["lobo_equal_block_mean_median_deg"];digits=3)," | ",_cf_fmt(r["lobo_pooled_p90_deg"])," | ",
            _cf_fmt(r["improvement_vs_none_deg"];digits=3)," | ",_cf_fmt(get(r,"median_training_deviation_deg",nothing))," | ",
            _cf_fmt(get(r,"median_change_small_deviation_events_deg",nothing))," | ",_cf_fmt(get(r,"image_frame_rotation_change_vs_none_deg",nothing))," | ",
            get(r,"too_good_to_be_physical","")," |")
    end
    println(io)
    return String(take!(io))
end

# --------------------------------------------------------------------------------------------
# All models x estimators, with and without one consensus flag (protocol version 2)

function _cf_all_models_report(obs,loaded,blocks,base,width,height,S,log_bounds,declaration;threads=true)
    models=("M0","M1","M2","M3");window=Float64(declaration["window_s"])
    threshold=Float64(declaration["threshold_deg"]);minimum_neighbours=Int(declaration["min_neighbours"])
    sets=Dict{Tuple{String,String},Any}()
    for method in ("gcc","srp")
        cons=_cf_consensus(obs[method],window,threshold,minimum_neighbours)
        for (variant,keep) in (("all",collect(eachindex(obs[method].x))),("unflagged_"*declaration["name"],findall(.!cons.flag)))
            sets[(method,variant)]=(train=_cf_take(obs[method],intersect(loaded.train,keep)),
                heldout=_cf_take(obs[method],intersect(loaded.heldout,keep)),all=_cf_take(obs[method],keep),
                n_flagged=count(cons.flag),n_flagged_train=count(cons.flag[loaded.train]),n_flagged_heldout=count(cons.flag[loaded.heldout]))
        end
    end
    keys_=sort(collect(keys(sets)))
    fold_tasks=[(k,b) for k in keys_ for b in blocks if b in sets[k].train.block]
    folds=_cf_map_tasks(t->_cf_fold(sets[t[1]].train,t[2],models,base,width,height,S,log_bounds),fold_tasks;threads=threads)
    fit_tasks=[(k,which,model) for k in keys_ for which in (:train,:all) for model in ("M0","M1","M2")]
    fits=_cf_map_tasks(t->_cf_fit_model(getfield(sets[t[1]],t[2]),t[3],base,width,height,S;log_bounds=log_bounds),fit_tasks;threads=threads)
    fitted=Dict((fit_tasks[i][1],fit_tasks[i][2],fit_tasks[i][3])=>fits[i] for i in eachindex(fit_tasks))
    m3_tasks=[(k,which) for k in keys_ for which in (:train,:all)]
    m3=_cf_map_tasks(t->_cf_fit_model(getfield(sets[t[1]],t[2]),"M3",base,width,height,S;log_bounds=log_bounds,m1=fitted[(t[1],t[2],"M1")]),m3_tasks;threads=threads)
    for i in eachindex(m3_tasks); fitted[(m3_tasks[i][1],m3_tasks[i][2],"M3")]=m3[i]; end
    out=Dict{String,Any}()
    for k in keys_,model in models
        method,variant=k;set=sets[k]
        entry=_cf_lobo_entry([folds[i] for i in eachindex(fold_tasks) if fold_tasks[i][1]==k],model,S)
        trainfit=fitted[(k,:train,model)];deploy=fitted[(k,:all,model)]
        held=_cf_common(_cf_fit_pixels(trainfit,set.heldout),set.heldout.x,set.heldout.y,trainfit.lens,width,height)
        insample=_cf_common(_cf_fit_pixels(deploy,set.all),set.all.x,set.all.y,deploy.lens,width,height)
        out[model*"/"*method*"/"*variant]=Dict{String,Any}("model"=>model,"estimator"=>method,"variant"=>variant,
            "n_train"=>length(set.train.x),"n_heldout"=>length(set.heldout.x),"n_all"=>length(set.all.x),
            "n_flagged"=>set.n_flagged,"n_flagged_train"=>set.n_flagged_train,"n_flagged_heldout"=>set.n_flagged_heldout,
            "lobo_equal_block_mean_median_deg"=>entry.aggregate,"lobo_pooled_median_deg"=>entry.pooled_median,
            "lobo_pooled_p90_deg"=>entry.pooled_p90,"lobo_pooled_pct_within_5_deg"=>entry.pooled_within5,
            "lobo_pooled_pct_within_10_deg"=>entry.pooled_within10,
            "heldout_training_only"=>held.summary,"in_sample_deployment"=>insample.summary,
            "training_fit"=>_cf_fit_dict(trainfit,width,height),"deployment_fit"=>_cf_fit_dict(deploy,width,height))
    end
    return out
end

function _cf_all_models_markdown(all_models)
    io=IOBuffer()
    println(io,"#### All models, with and without the consensus flag (descriptive; own-lens angles, deg)");println(io)
    println(io,"| model/estimator/variant | n train/held | LOBO mean-median | LOBO pooled p90 | LOBO ≤5° % | held-out median | held-out p90 | held-out ≤5° % | in-sample median | in-sample p90 |")
    println(io,"|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for key in sort(collect(keys(all_models)))
        e=all_models[key];h=e["heldout_training_only"];i=e["in_sample_deployment"]
        println(io,"| ",key," | ",e["n_train"],"/",e["n_heldout"]," | ",_cf_fmt(e["lobo_equal_block_mean_median_deg"])," | ",
            _cf_fmt(e["lobo_pooled_p90_deg"])," | ",_cf_fmt(e["lobo_pooled_pct_within_5_deg"];digits=1)," | ",
            _cf_fmt(h["median_deg"])," | ",_cf_fmt(h["p90_deg"])," | ",_cf_fmt(h["pct_within_5_deg"];digits=1)," | ",
            _cf_fmt(i["median_deg"])," | ",_cf_fmt(i["p90_deg"])," |")
    end
    println(io)
    return String(take!(io))
end

# --------------------------------------------------------------------------------------------
# Binding-free sessions (protocol 4 new_session_protocol): loader, IORI table, transfer profiles

"""Load a prepare_v2 session directory: `_pf_load` (eligibility, purge, weights), checked against
split.json (fixed before sealing), plus gcc/srp delays joined from the superset estimator_review.csv
with the same identity checks as `_mr_load`."""
function _cf_session_load(dir)
    dir=abspath(dir)
    for name in ("split.json","session.json","estimator_review.csv","event_iori.csv")
        isfile(joinpath(dir,name)) || error("session input missing: $(joinpath(dir,name))")
    end
    input=_pf_load(dir,"minmax2");events=input.events;data=input.data
    split=read_json(joinpath(dir,"split.json"))
    split["events_sha256"]==sha256_file(joinpath(dir,"events.csv")) || error("split.json does not bind the current events.csv")
    train_ids=Set(_pf_text.(split["train_event_ids"]));heldout_ids=Set(_pf_text.(split["heldout_event_ids"]))
    isempty(intersect(train_ids,heldout_ids)) || error("split.json train and held-out IDs overlap")
    length(unique(events.event_id))==nrow(events) || error("duplicate event IDs")
    ids=_pf_text.(events.event_id[data.event_row])
    for (i,id) in enumerate(ids)
        expected=id in train_ids ? "train" : id in heldout_ids ? "heldout" : "unassigned"
        input.split[data.event_row[i]]==expected || error("split.json and _pf_load disagree for $id ($expected vs $(input.split[data.event_row[i]]))")
    end
    train=findall(in(train_ids),ids);heldout=findall(in(heldout_ids),ids)
    review=CSV.read(joinpath(dir,"estimator_review.csv"),DataFrame;stringtype=String)
    all(in(names(review)),["event_id","frame_id","method","fs","split","d1","d2","d3","estimator_valid","snippet_sha256"]) || error("estimator_review.csv lacks method/identity fields")
    methods=Dict{String,Any}()
    for method in ("gcc","srp")
        selected=review[review.method.==method,:]
        length(unique(selected.event_id))==nrow(selected) || error("duplicate $method review rows")
        lookup=Dict(_pf_text(row.event_id)=>row for row in eachrow(selected))
        tau=fill(NaN,length(data.x),2)
        for (i,index) in enumerate(data.event_row)
            event=events[index,:];id=_pf_text(event.event_id)
            haskey(lookup,id) || error("estimator review lacks $method for eligible event $id")
            row=lookup[id]
            _pf_text(row.frame_id)==_pf_text(event.frame_id) && row.fs==event.fs && _pf_text(row.split)==input.split[index] &&
                _pf_text(row.snippet_sha256)==_pf_text(event.snippet_sha256) || error("method review identity mismatch for $id")
            delays=[row.d1,row.d2,row.d3]
            if string(row.estimator_valid)=="true" && all(_pf_finite,delays) && abs(Float64(delays[3])/event.fs)<=1e-12
                tau[i,:]=Float64.(delays[1:2])./Float64(event.fs)
            end
        end
        methods[method]=merge(data,(tau=tau,))
    end
    session=read_json(joinpath(dir,"session.json"))
    hashes=merge(Dict{String,Any}(string(k)=>v for (k,v) in input.hashes),Dict{String,Any}(name=>sha256_file(joinpath(dir,name))
        for name in ("split.json","session.json","estimator_review.csv","event_iori.csv")))
    return (input=input,methods=methods,train=train,heldout=heldout,split=split,session=session,hashes=hashes,dir=dir,
        train_blocks=sort(unique(data.block[train])))
end

"""Per-event IORI from a session's event_iori.csv (already slerped at frame_pts_s by prepare_v2)."""
function _cf_session_iori(dir,events,rows)
    table=CSV.read(joinpath(dir,"event_iori.csv"),DataFrame;stringtype=String)
    lookup=Dict(_pf_text(r.event_id)=>r for r in eachrow(table))
    n=length(rows);q=fill(NaN,4,n);available=falses(n);status=fill("",n);clip=fill("",n);time=fill(NaN,n)
    for (i,row) in enumerate(rows)
        id=_pf_text(events.event_id[row]);r=get(lookup,id,nothing)
        r===nothing && (status[i]="no_iori_row";continue)
        clip[i]=splitext(basename(_pf_text(r.video_file)))[1];time[i]=_pf_number(r.frame_pts_s)
        v=[_pf_number(r.iori_w),_pf_number(r.iori_x),_pf_number(r.iori_y),_pf_number(r.iori_z)]
        if _pf_text(r.status)=="ok" && all(isfinite,v) && norm(v)>0
            q[:,i]=v;available[i]=true;status[i]="ok"
        else
            status[i]="iori_"*_pf_text(r.status)
        end
    end
    return (q0=q,q1=q,alpha=zeros(n),available=available,clip=clip,time=time,status=status,
        frame_vs_event_time_gap_s=zeros(n),files=Dict{String,Any}("event_iori.csv"=>sha256_file(joinpath(dir,"event_iori.csv"))),
        orientation_dir=abspath(dir))
end

"""Per-event pass/fail of the protocol-5 gate (label-free): cross-device match and GCC closure."""
function _cf_event_gate_mask(dir,events,rows,ids,device,spec)
    threshold=Float64(spec["closure_threshold_samples"])
    closure=[hasproperty(events,:gcc_closure_samples) ? _pf_number(events.gcc_closure_samples[r]) : NaN for r in rows]
    pass_closure=[isfinite(x) && abs(x)<threshold for x in closure]
    matches=joinpath(dirname(abspath(dir)),"cross_device_matches.csv")
    if isfile(matches)
        table=CSV.read(matches,DataFrame;stringtype=String)
        matched=Set(_pf_text.(table[!,Symbol(spec["match_columns"][device])]))
        pass_match=[id in matched for id in ids];rule="cross_device_match_and_closure"
        source=Dict("path"=>matches,"sha256"=>sha256_file(matches))
    else
        pass_match=trues(length(ids));rule="closure_only_no_partner_rig";source=nothing
    end
    return (pass=pass_closure .& pass_match,pass_closure=pass_closure,pass_match=pass_match,closure=closure,rule=rule,matches=source)
end

function _cf_apply_event_gate(obs,loaded,events,device,spec)
    ids=obs["gcc"].event_id;rows=obs["gcc"].event_row
    g=_cf_event_gate_mask(loaded.dir,events,rows,ids,device,spec)
    keep=findall(g.pass);train_set=Set(ids[loaded.train]);held_set=Set(ids[loaded.heldout])
    gated=Dict(m=>_cf_take(obs[m],keep) for m in keys(obs));kept=gated["gcc"].event_id
    train=findall(in(train_set),kept);heldout=findall(in(held_set),kept)
    loaded=merge(loaded,(train=train,heldout=heldout,train_blocks=sort(unique(gated["gcc"].block[train]))))
    report=Dict{String,Any}("rule"=>g.rule,"closure_threshold_samples"=>spec["closure_threshold_samples"],"matches"=>g.matches,
        "n_eligible"=>length(ids),"n_pass"=>length(keep),"n_fail_match"=>count(.!g.pass_match),"n_fail_closure"=>count(.!g.pass_closure),
        "n_train_pass"=>length(train),"n_heldout_pass"=>length(heldout),"n_train_eligible"=>length(train_set),"n_heldout_eligible"=>length(held_set),
        "label_free"=>true)
    return gated,loaded,report
end

"""A schema-2.0 profile as a fit-like record for the transfer test (no refit)."""
function _cf_profile_fit(profile)
    family=string(profile["lens"]["family"])
    lens=Dict{String,Any}("family"=>family,"params"=>profile["lens"]["params"],"camera"=>profile["camera"],"source"=>"transfer profile")
    eis=get(profile,"eis_correction",nothing)
    if eis isa AbstractDict && get(eis,"applied",false)===true
        name="$(eis["component_order"])/s$(Int(eis["exponent_s"])>0 ? "+1" : "-1")/$(eis["axis_map_gopro_to_camera"])"
        return (model="transfer",R=_pf_matrix(eis["rotation_array_to_body"]),lens=lens,offsets=(0.0,0.0)),name
    end
    return (model="transfer",R=_pf_matrix(profile["rotation_array_to_camera"]),lens=lens,offsets=(0.0,0.0)),"none"
end

"""
    fit_constrained_v2_session(dir; device, out_dir, preregistration, lens_prior,
        transfer_profiles=String[], fit_status_label=nothing, threads=true) -> Dict

Binding-free constrained fit of ONE new prepare_v2 session (protocol 4 `new_session_protocol`):
no v1 profile. Inputs are the sealed `_pf_load` files, `estimator_review.csv`, `split.json`,
`session.json` and `event_iori.csv` in `dir`. The selection is protocol 4 (stage A {M0,M1} x
{gcc,srp}, stage B EIS) on split.json's training blocks; `selection.json` is written before the
single held-out replay (`evaluation.json`); then the deployment refit, the uncalibrated D3
baseline, the cross-session transfer test of each `transfer_profiles` JSON (same rig, no refit),
the lens-coverage report and a candidate schema-2.0 `calibration_v2.json` in `out_dir`.
"""
function fit_constrained_v2_session(dir;device,out_dir,preregistration,lens_prior,transfer_profiles=String[],
        fit_status_label=nothing,threads=true,event_gate=:none)
    try
        prereg=read_json(preregistration);P=prereg["protocol"]
        (P in _cf_known_protocols() && haskey(P,"new_session_protocol")) || error("session fits need a protocol-4 preregistration")
        S=_cf_settings(P)
        loaded=_cf_session_load(dir);input=loaded.input;session=loaded.session
        string(input.device)==string(device)==string(session["device"]) || error("device mismatch: input $(input.device), session $(session["device"]), requested $device")
        W,H=input.width,input.height;events=input.events
        zfov=Float64(session["zfov_deg"])
        base=_cf_lens_prior_from_intrinsics(lens_prior;width=W,height=H);prior_json=read_json(lens_prior)
        abs(Float64(get(prior_json,"zfov_deg",NaN))-zfov)<=0.01 || error("lens prior ZFOV $(get(prior_json,"zfov_deg",nothing)) differs from session ZFOV $zfov")
        (string(get(session,"eis_mode",""))=="Off" || string(get(prior_json,"eis_mode",""))=="Off") && !haskey(prior_json,"image_circle") &&
            error("Off-mode session or prior without an image circle: protocol 4 refuses")
        log_bounds=_cf_focal_bounds(base,W,H,S.hfov_bounds)
        obs=Dict(m=>_cf_observations(loaded.methods[m],events,S.c) for m in ("gcc","srp"))
        gate=nothing
        if event_gate!==:none   # protocol 5: label-free gate on the eligible population, before selection
            event_gate===:primary || throw(ArgumentError("event_gate must be :none or :primary"))
            haskey(P,"event_gate") || error("event_gate=:primary needs a protocol-5 preregistration")
            obs,loaded,gate=_cf_apply_event_gate(obs,loaded,events,string(device),P["event_gate"])
        end
        training=Dict(m=>_cf_take(obs[m],loaded.train) for m in keys(obs))
        blocks=loaded.train_blocks;length(blocks)>=2 || error("fewer than two training blocks with eligible events")
        ev=_cf_session_iori(loaded.dir,events,obs["gcc"].event_row)
        mkpath(out_dir)
        paths=Dict(name=>joinpath(out_dir,name) for name in ("selection.json","evaluation.json","calibration_v2.json","report.json","comparison.md","predictions.csv"))
        any(isfile,values(paths)) && error("$out_dir already holds session fit products; use a fresh out_dir")
        inputs=Dict{String,Any}("session_dir"=>loaded.dir,"input_hashes"=>loaded.hashes,
            "preregistration"=>Dict("path"=>abspath(preregistration),"sha256"=>sha256_file(preregistration)),
            "lens_prior"=>Dict("path"=>abspath(lens_prior),"sha256"=>sha256_file(lens_prior)),"source_sha256"=>_cf_source_hashes())

        # ---- (1) training-only selection: stage A then stage B ------------------------------
        lobo=_cf_lobo(training,blocks,base,W,H,S,log_bounds;threads=threads)
        (model,method),rule=_cf_select(lobo,S)
        stage_b=_cf_eis_stage(obs[method],loaded.train,blocks,model,base,W,H,S,log_bounds,ev;threads=threads)
        eis_name=stage_b.selected.name
        candidates=Dict{String,Any}(ladder*"/"*m=>Dict{String,Any}("equal_block_mean_median_deg"=>lobo[m][ladder].aggregate,
            "lobo_pooled_p90_deg"=>lobo[m][ladder].pooled_p90,"fold_scores_deg"=>lobo[m][ladder].scores,
            "fold_spread"=>_cf_fold_spread([f.fits[ladder].fit for f in lobo[m][ladder].folds],W,H)) for m in ("gcc","srp") for ladder in ("M0","M1","M2","M3"))
        selection=Dict{String,Any}("schema_version"=>"clicker-constrained-v2-session-selection/1.0","created_utc"=>string(Dates.now(Dates.UTC))*"Z",
            "device"=>string(device),"protocol"=>P,"inputs"=>inputs,"uses_heldout_labels"=>false,"prior_lens"=>base,
            "train_blocks"=>blocks,"rule"=>rule,"selected_model"=>model,"selected_estimator"=>method,"candidates"=>candidates,
            "event_gate"=>gate,"train_event_ids"=>training["gcc"].event_id,
            "eis_selection"=>stage_b.evidence,"eis_selected_convention"=>eis_name,
            "full_training_fit"=>_cf_fit_dict(stage_b.fit,W,H),"full_training_fit_without_eis"=>_cf_fit_dict(stage_b.fit_none,W,H),
            "full_training_fit_best_selectable_convention"=>_cf_fit_dict(stage_b.fit_best_other,W,H),
            "sequence"=>"written before any held-out metric is computed")
        write_json(paths["selection.json"],selection);selection=read_json(paths["selection.json"]);selection_sha=sha256_file(paths["selection.json"])
        trainfit=_cf_fit_from_dict(selection["full_training_fit"])
        plain=obs[method];conv=_cf_obs_with_convention(plain,ev,S.eis,eis_name,loaded.train);o=conv.obs

        # ---- (2) single held-out replay -----------------------------------------------------
        held=_cf_take(o,loaded.heldout)
        held_v2=_cf_common(_cf_fit_pixels(trainfit,held),held.x,held.y,trainfit.lens,W,H)
        held_base=_cf_common(_cf_baseline_pixels(held,W,H),held.x,held.y,trainfit.lens,W,H)
        evaluation=Dict{String,Any}("schema_version"=>"clicker-constrained-v2-session-evaluation/1.0","created_utc"=>string(Dates.now(Dates.UTC))*"Z",
            "selection_sha256"=>selection_sha,"selected"=>model*"/"*method,"eis_convention"=>eis_name,
            "heldout_event_ids"=>held.event_id,"v2_training_only"=>held_v2.summary,"d3_baseline"=>held_base.summary,
            "eis"=>_cf_eis_heldout(selection,plain,ev,S,loaded,W,H),"reference_lens"=>"v2 training-only lens")
        write_json(paths["evaluation.json"],evaluation);evaluation_sha=sha256_file(paths["evaluation.json"])

        # ---- (3) deployment, baseline, transfer, coverage -----------------------------------
        deploy=_cf_fit_model(o,model,base,W,H,S;log_bounds=log_bounds)
        all_v2=_cf_common(_cf_fit_pixels(deploy,o),o.x,o.y,deploy.lens,W,H)
        all_base=_cf_common(_cf_baseline_pixels(o,W,H),o.x,o.y,deploy.lens,W,H)
        transfers=Any[]
        for path in transfer_profiles
            profile=read_json(path);tfit,tconv=_cf_profile_fit(profile)
            string(get(profile,"device",""))==string(device) || error("transfer profile $path is for device $(profile["device"])")
            to=_cf_obs_with_convention(plain,ev,S.eis,tconv,loaded.train).obs
            t_all=_cf_common(_cf_fit_pixels(tfit,to),to.x,to.y,deploy.lens,W,H)
            th=_cf_take(to,loaded.heldout);t_held=_cf_common(_cf_fit_pixels(tfit,th),th.x,th.y,trainfit.lens,W,H)
            push!(transfers,Dict{String,Any}("profile"=>abspath(path),"sha256"=>sha256_file(path),"eis_convention"=>tconv,
                "rotation_vs_this_session_deg"=>rad2deg(_cf_rotation_distance(tfit.R,deploy.R)),
                "all_eligible_ref_v2_deploy_lens"=>t_all.summary,"heldout_ref_v2_training_lens"=>t_held.summary))
        end
        coverage=_cf_coverage_report(lens_prior,o,_cf_fit_angles(deploy,o),W,H)
        haskey(coverage,"under_covered_event_ids") && (coverage["n_under_covered_heldout"]=count(in(Set(held.event_id)),coverage["under_covered_event_ids"]))
        c_rows=Any[]
        for c in S.c_sensitivity
            oc=_cf_with_c(o,c);fc=_cf_fit_model(oc,model,base,W,H,S;log_bounds=log_bounds)
            push!(c_rows,Dict("sound_speed_m_s"=>c,"focal_px"=>_cf_lens_focal(fc.lens),"rotation_change_vs_deployment_deg"=>rad2deg(_cf_rotation_distance(fc.R,deploy.R)),
                "in_sample_median_deg"=>_cf_quantile(filter(isfinite,_cf_fit_angles(fc,oc)),0.5)))
        end
        pm3=only(d for d in S.consensus if d["name"]=="pm3s")
        cons=_cf_consensus(plain,Float64(pm3["window_s"]),Float64(pm3["threshold_deg"]),Int(pm3["min_neighbours"]))
        keep=findall(.!cons.flag);fk=_cf_fit_model(_cf_take(o,intersect(loaded.train,keep)),model,base,W,H,S;log_bounds=log_bounds)
        hk=_cf_take(o,intersect(loaded.heldout,keep))
        consensus=Dict{String,Any}("n_flagged"=>count(cons.flag),"heldout_unflagged"=>_cf_common(_cf_fit_pixels(fk,hk),hk.x,hk.y,fk.lens,W,H).summary)

        # ---- profile ---------------------------------------------------------------------------
        eis_block=Dict{String,Any}("applied"=>false,"evaluated"=>true,"selected"=>"none",
            "best_selectable_convention"=>stage_b.evidence["best_selectable_convention"],"selection"=>"protocol 4 stage B, training leave-block-out")
        rotation=deploy.R
        if conv.mats!==nothing
            rotation=conv.mats.E_ref*deploy.R;cand=conv.candidate
            eis_block=Dict{String,Any}("applied"=>true,"source"=>"GPMF IORI (prepare_v2 event_iori.csv)","component_order"=>cand.order,
                "exponent_s"=>cand.s,"axis_map_gopro_to_camera"=>cand.map,"axis_matrix_T"=>_pf_rows(cand.T),
                "model"=>"image-frame ray = E(t)*R_body*u, E(t) = (T*Q(q(t))*T')^s","rotation_array_to_body"=>_pf_rows(deploy.R),
                "reference_quaternion_wxyz"=>conv.mats.q_ref,"E_ref"=>_pf_rows(conv.mats.E_ref),
                "rotation_array_to_camera_meaning"=>"E_ref*R_body: the image frame at the reference IORI, for consumers that do not apply EIS",
                "time_reference"=>"frame PTS within the chapter","interpolation"=>"slerp","missing_iori"=>"use E_ref",
                "selection"=>"protocol 4 stage B, training leave-block-out","convention_confirmed_by_gopro_documentation"=>false)
        end
        chapters=get(session,"chapters",Any[]);first_chapter=isempty(chapters) ? Dict() : first(chapters)
        identity=Dict{String,Any}("CASN"=>get(session,"CASN",nothing),"LINF"=>get(first_chapter,"LINF",nothing),"CAME"=>get(first_chapter,"CAME",nothing))
        session_date=let files=get(session,"recorder_files",Any[]); isempty(files) ? nothing : get(first(files),"bext_date",nothing) end
        metrics=Dict{String,Any}("angular_error_definition"=>P["common_metric"],"heldout_reused_training_only"=>held_v2.summary,
            "heldout_d3_baseline"=>held_base.summary,"deployment_in_sample"=>all_v2.summary,"d3_baseline_in_sample"=>all_base.summary,
            "lobo_equal_block_mean_median_deg"=>candidates[model*"/"*method]["equal_block_mean_median_deg"],
            "fold_stability"=>stage_b.evidence["selected_fold_spread"],"transfer"=>transfers,"c_sensitivity"=>c_rows,
            "temporal_consensus_pm3s"=>consensus,"lens_coverage"=>Dict(k=>v for (k,v) in coverage if k!="under_covered_event_ids"),
            "eis"=>evaluation["eis"],"selection_rule"=>rule,"fit_estimator"=>method,"event_gate"=>gate)
        provenance=merge(inputs,Dict{String,Any}("selection_sha256"=>selection_sha,"evaluation_sha256"=>evaluation_sha,
            "software"=>Dict("Julia"=>string(VERSION),"Optim"=>string(pkgversion(Optim))),"git_commit"=>_cf_git_commit(),
            "created_utc"=>string(Dates.now(Dates.UTC))*"Z","session"=>Dict("eis_mode"=>get(session,"eis_mode",nothing),"date"=>session_date)))
        write_calibration_v2(paths["calibration_v2.json"];device=string(device),rotation=rotation,lens=deploy.lens,width=W,height=H,
            sound_speed_m_s=S.c,model_ladder_choice=model,metrics=metrics,provenance=provenance,lens_mode=get(session,"lens_mode",nothing),
            zfov_deg=zfov,camera_identity=identity,valid_from=session_date===nothing ? get(_CF_DEFAULT_VALID_FROM,string(device),nothing) : session_date,
            extra=Dict{String,Any}("eis_correction"=>eis_block,"fit_status"=>something(fit_status_label,"fitted_constrained_session"),
                "eis_mode"=>get(session,"eis_mode",nothing),"deployment_fit"=>_cf_fit_dict(deploy,W,H),"event_gate"=>gate,
                "deployment_fit_scope"=>"selected candidate refit on all eligible events after the frozen selection and the single held-out replay"))
        n=length(o.x);dp=_cf_fit_pixels(deploy,o)
        predictions=DataFrame(event_id=o.event_id,frame_id=o.frame,split=[input.split[r] for r in o.event_row],block=o.block,
            annotation_x=o.x,annotation_y=o.y,estimator=fill(method,n),acoustic_status=o.acoustic_status,
            v2_deploy_x=first.(dp),v2_deploy_y=last.(dp),v2_deploy_angle_deg=all_v2.angles,d3_baseline_angle_deg=all_base.angles,
            consensus_pm3s=cons.status,iori_status=ev.status,eis_convention=fill(eis_name,n))
        temporary=paths["predictions.csv"]*".tmp."*string(getpid());CSV.write(temporary,predictions);mv(temporary,paths["predictions.csv"];force=true)
        report=Dict{String,Any}("schema_version"=>"clicker-constrained-v2-session-report/1.0","device"=>string(device),
            "selected"=>model*"/"*method,"eis_convention"=>eis_name,"metrics"=>metrics,"deployment_fit"=>_cf_fit_dict(deploy,W,H),
            "event_gate"=>gate,"protocol_version"=>P["version"],
            "selection_sha256"=>selection_sha,"evaluation_sha256"=>evaluation_sha,"calibration_v2_sha256"=>sha256_file(paths["calibration_v2.json"]),
            "outputs"=>Dict(k=>abspath(v) for (k,v) in paths))
        write_json(paths["report.json"],report)
        io=IOBuffer()
        println(io,"### Session $(basename(loaded.dir)) device $(device): v2 $(model)/$(method), EIS $(eis_name)");println(io)
        cols=[("v2 training-only",held_v2.summary),("D3 baseline",held_base.summary)]
        for t in transfers; push!(cols,("transfer "*basename(t["profile"]),t["heldout_ref_v2_training_lens"])); end
        print(io,_cf_markdown_table("Held-out replay (reference = v2 training lens)",cols))
        cols=[("v2 deploy",all_v2.summary),("D3 baseline",all_base.summary)]
        for t in transfers; push!(cols,("transfer "*basename(t["profile"]),t["all_eligible_ref_v2_deploy_lens"])); end
        print(io,_cf_markdown_table("All eligible (reference = v2 deployment lens)",cols))
        print(io,_cf_eis_markdown(stage_b.evidence))
        write(paths["comparison.md"],String(take!(io)))
        return report
    catch exception
        log_failure("fit_constrained_v2_session $(dir)",exception,catch_backtrace())
        rethrow()
    end
end

# --------------------------------------------------------------------------------------------
# Entry point

"""
    fit_constrained_v2(output_dir; device, v1_profile, out_dir, preregistration,
        lens_prior=nothing, manifest=default, stage=:all, threads=true) -> Dict

Constrained, identifiable refit of one device's frozen clicker data (plan Step 2).
`output_dir` must be the exact input of `v1_profile` (all data hashes are checked). Loading reuses
`_mr_load` (hence `_pf_load`): same eligible events, frozen train/held-out blocks, purge and
weights; GCC/SRP delays from estimator_review.csv. The protocol is read from `preregistration`
and must equal `constrained_v2_protocol()` (version 1) or `constrained_v2_protocol_v2()` (version 2:
tail-guarded selection and the all-models ±3 s consensus report) or `constrained_v2_protocol_v3()`
(version 2 plus the per-frame GoPro EIS/IORI correction chosen in stage B on training blocks, read
from `orientation_dir`). `lens_prior` is `nothing` (provisional square-pixel
pinhole, ZFOV-rescaled), the path of a checkerboard `intrinsics.json` (T2), or a lens Dict
`{"family","params","source"}` (pinhole also `"camera"`).

Sequence: (1) leave-one-training-block-out selection over M0..M2 × {GCC,SRP} (M3 diagnostic) and
the full-training fit -> `selection.json`; `stage=:selection` stops here. (2) one replay of the
reused held-out block -> `evaluation.json`. (3) deployment refit on all eligible events -> the
schema-2.0 `calibration_v2.json`. (4) v1-vs-v2 common-metric tables, fold spread, c sensitivity
and temporal-consensus variants -> `report.json`, `comparison.md`, `predictions.csv`.
An existing `selection.json` is reused (bindings checked); an existing `evaluation.json` is never
overwritten (use a fresh `out_dir`).
"""
function fit_constrained_v2(output_dir;device,v1_profile,out_dir,preregistration,lens_prior=nothing,
        manifest=_cf_default_manifest(),stage=:all,threads=true,orientation_dir=_cf_default_orientation_dir(),
        fit_status_label=nothing)
    try
        stage in (:selection,:all) || throw(ArgumentError("stage must be :selection or :all"))
        prereg=read_json(preregistration)
        get(prereg,"protocol",nothing) in _cf_known_protocols() || error("preregistration protocol is neither constrained_v2_protocol() nor constrained_v2_protocol_v2()")
        P=prereg["protocol"];S=_cf_settings(P)
        binding=_cf_binding(output_dir,v1_profile)
        string(binding.v1["device"])==string(device) || error("v1 profile belongs to device $(binding.v1["device"])")
        loaded=_mr_load(binding.output_dir,binding);input=loaded.input
        string(input.device)==string(device) || error("input directory holds device $(input.device), not $device")
        W,H=input.width,input.height;events=input.events
        obs=Dict(m=>_cf_observations(loaded.methods[m],events,S.c) for m in ("gcc","srp"))
        training=Dict(m=>_cf_take(obs[m],loaded.train) for m in keys(obs))
        blocks=sort(Int.(binding.plan["train_blocks"]))
        sort(unique(training["gcc"].block))==blocks || error("training blocks differ from the frozen plan")
        identity=_cf_camera_identity(manifest,events)
        zfov=identity["zfov_deg"]
        if lens_prior===nothing
            f0=(W/2)/tand(S.prior_hfov/2)*(zfov===nothing ? 1.0 : S.prior_zfov/zfov)
            base=_cf_pinhole_lens(W,H,f0;source="clicker_fit_only")
            prior_note="PROVISIONAL pinhole placeholder: HFOV 80 deg at ZFOV 122.113, rescaled by ZFOV ratio ($(zfov))"
        elseif lens_prior isa AbstractString
            base=_cf_lens_prior_from_intrinsics(lens_prior;width=W,height=H);prior_note="lens prior: "*base["source"]
            if S.lens_v4!==nothing   # protocol 4: exact ZFOV match, Off mode refused until the image circle exists
                prior_json=read_json(lens_prior);pz=get(prior_json,"zfov_deg",nothing)
                (pz!==nothing && zfov!==nothing && abs(Float64(pz)-Float64(zfov))<=0.01) ||
                    error("lens prior ZFOV $(pz) differs from the session ZFOV $(zfov) (protocol 4 forbids rescaling)")
                string(get(prior_json,"eis_mode",""))=="Off" && !haskey(prior_json,"image_circle") &&
                    error("Off-mode prior without an image circle: protocol 4 refuses Off-mode fits")
            end
        else
            base=Dict{String,Any}(string(k)=>v for (k,v) in lens_prior);prior_note="lens prior: "*string(get(base,"source","?"))
        end
        log_bounds=_cf_focal_bounds(base,W,H,S.hfov_bounds)
        mkpath(out_dir)
        paths=Dict(name=>joinpath(out_dir,name) for name in ("selection.json","evaluation.json","calibration_v2.json","report.json","comparison.md","predictions.csv"))
        isfile(paths["evaluation.json"]) && error("evaluation already replayed in $out_dir; use a fresh out_dir")
        common_inputs=Dict{String,Any}("input_dir"=>binding.output_dir,"input_hashes"=>binding.hashes,"v1_profile"=>binding.v1_profile,
            "v1_source_hash_differences"=>binding.source_differences,"preregistration"=>Dict("path"=>abspath(preregistration),"sha256"=>sha256_file(preregistration)),
            "source_sha256"=>_cf_source_hashes())

        # ---- (1) training-only selection --------------------------------------------------
        if isfile(paths["selection.json"])
            selection=read_json(paths["selection.json"])
            selection["inputs"]["input_hashes"]==binding.hashes && selection["protocol"]==P || error("existing selection.json is bound to other inputs or protocol")
        else
            lobo=_cf_lobo(training,blocks,base,W,H,S,log_bounds;threads=threads)
            (model,method),rule=_cf_select(lobo,S)
            # Stage B (protocol 3): EIS convention for the selected model/estimator, training blocks only.
            eis_evidence=nothing;eis_name=nothing;fit_without_eis=nothing;fit_best_other=nothing;trainobs=training[method]
            if S.eis!==nothing
                ev=_cf_event_iori(events,obs[method].event_row,orientation_dir)
                stage_b=_cf_eis_stage(obs[method],loaded.train,blocks,model,base,W,H,S,log_bounds,ev;threads=threads)
                eis_evidence=stage_b.evidence;eis_name=stage_b.selected.name
                fit_without_eis=_cf_fit_dict(stage_b.fit_none,W,H);fit_best_other=_cf_fit_dict(stage_b.fit_best_other,W,H)
                eis_name=="none" || (trainobs=_cf_take(_cf_obs_with_convention(obs[method],ev,S.eis,eis_name,loaded.train).obs,loaded.train))
            end
            trainfit=_cf_fit_model(trainobs,model,base,W,H,S;log_bounds=log_bounds)
            train_m1=model=="M1" ? trainfit : _cf_fit_model(trainobs,"M1",base,W,H,S;log_bounds=log_bounds)
            train_m3=_cf_fit_model(trainobs,"M3",base,W,H,S;log_bounds=log_bounds,m1=train_m1)
            candidates=Dict{String,Any}()
            for m in ("gcc","srp"),ladder in ("M0","M1","M2","M3")
                entry=lobo[m][ladder]
                candidates[ladder*"/"*m]=Dict{String,Any}("equal_block_mean_median_deg"=>entry.aggregate,
                    "lobo_pooled_median_deg"=>entry.pooled_median,"lobo_pooled_p90_deg"=>entry.pooled_p90,
                    "lobo_pooled_pct_within_5_deg"=>entry.pooled_within5,"lobo_pooled_pct_within_10_deg"=>entry.pooled_within10,
                    "fold_scores_deg"=>entry.scores,"fold_spread"=>_cf_fold_spread([f.fits[ladder].fit for f in entry.folds],W,H),
                    "folds"=>[Dict{String,Any}("validation_block"=>f.block,"n_training"=>f.n_training,"n_validation"=>f.n_validation,
                        "score_deg"=>f.fits[ladder].score,"fit"=>_cf_fit_dict(f.fits[ladder].fit,W,H)) for f in entry.folds])
            end
            selection=Dict{String,Any}("schema_version"=>"clicker-constrained-v2-selection/1.0","created_utc"=>string(Dates.now(Dates.UTC))*"Z",
                "device"=>string(device),"protocol"=>P,"inputs"=>common_inputs,"uses_heldout_labels"=>false,
                "prior_lens"=>base,"prior_note"=>prior_note,"log_focal_bounds"=>collect(log_bounds),"camera"=>identity,
                "train_blocks"=>blocks,"train_event_ids"=>training["gcc"].event_id,"rule"=>rule,
                "selected_model"=>model,"selected_estimator"=>method,"candidates"=>candidates,
                "full_training_fit"=>_cf_fit_dict(trainfit,W,H),"full_training_m3_diagnostic"=>_cf_fit_dict(train_m3,W,H),
                "full_training_angles_summary"=>_cf_summary(_cf_fit_angles(trainfit,trainobs),falses(length(trainobs.x)),fill(NaN,length(trainobs.x))),
                "eis_selection"=>eis_evidence,"eis_selected_convention"=>eis_name,
                "full_training_fit_without_eis"=>fit_without_eis,"full_training_fit_best_selectable_convention"=>fit_best_other,
                "sequence"=>"written before any held-out metric is computed")
            write_json(paths["selection.json"],selection);selection=read_json(paths["selection.json"])
        end
        stage==:selection && return selection
        selection_sha=sha256_file(paths["selection.json"])
        model=selection["selected_model"];method=selection["selected_estimator"]
        trainfit=_cf_fit_from_dict(selection["full_training_fit"])
        train_m3=_cf_fit_from_dict(selection["full_training_m3_diagnostic"])
        v1method=string(binding.v1["method"])
        # Observations for v2 predictions carry the selected per-event EIS correction (protocol 3).
        eis_name=get(selection,"eis_selected_convention",nothing);obs_plain=copy(obs)
        ev=S.eis===nothing ? nothing : _cf_event_iori(events,obs[method].event_row,orientation_dir)
        eis_mats=nothing;eis_candidate=nothing
        if eis_name!==nothing && eis_name!="none"
            conv=_cf_obs_with_convention(obs[method],ev,S.eis,eis_name,loaded.train)
            stored=Float64.(only(r for r in selection["eis_selection"]["candidates"] if r["candidate"]==eis_name)["q_ref_wxyz"])
            norm(stored-conv.mats.q_ref)<1e-12 || error("recomputed EIS reference quaternion differs from selection.json")
            obs[method]=conv.obs;eis_mats=conv.mats;eis_candidate=conv.candidate
            training[method]=_cf_take(obs[method],loaded.train)
        end

        # ---- (2) one replay of the reused held-out block ----------------------------------
        heldout=Dict(m=>_cf_take(obs[m],loaded.heldout) for m in keys(obs))
        v1eval=binding.v1_evaluation["evaluation_calibration"]
        heldout_cmp=_cf_compare(trainfit,heldout[method],v1eval,heldout[v1method],W,H)
        m3_heldout=_cf_common(_cf_fit_pixels(train_m3,heldout[method]),heldout[method].x,heldout[method].y,train_m3.lens,W,H)
        evaluation=Dict{String,Any}("schema_version"=>"clicker-constrained-v2-evaluation/1.0","created_utc"=>string(Dates.now(Dates.UTC))*"Z",
            "device"=>string(device),"selection_sha256"=>selection_sha,"selected"=>model*"/"*method,
            "heldout_blocks"=>sort(unique(heldout[method].block)),"heldout_event_ids"=>heldout[method].event_id,
            "reference_lens"=>"v2 training-only lens","v2_training_only"=>heldout_cmp.summary["v2"],
            "v1_training_only_evaluation_calibration"=>heldout_cmp.summary["v1"],"d3_baseline"=>heldout_cmp.summary["d3_baseline"],
            "paired_common_valid"=>heldout_cmp.summary["paired_common_valid"],"m3_diagnostic_training_only"=>m3_heldout.summary,
            "eis"=>_cf_eis_heldout(selection,obs_plain[method],ev,S,loaded,W,H),
            "interpretation"=>"reused, already-inspected block (also inspected for v1); descriptive follow-up evidence, not untouched confirmation")
        write_json(paths["evaluation.json"],evaluation);evaluation_sha=sha256_file(paths["evaluation.json"])

        # ---- (3) deployment refit on all eligible events ----------------------------------
        deploy=_cf_fit_model(obs[method],model,base,W,H,S;log_bounds=log_bounds)
        deploy_m1=model=="M1" ? deploy : _cf_fit_model(obs[method],"M1",base,W,H,S;log_bounds=log_bounds)
        deploy_m3=_cf_fit_model(obs[method],"M3",base,W,H,S;log_bounds=log_bounds,m1=deploy_m1)
        insample=_cf_compare(deploy,obs[method],binding.v1,obs[v1method],W,H)

        # ---- (4) descriptive reports -------------------------------------------------------
        # Leave-block-out pooled common metric: v1 fold calibrations vs v2 selected fold fits.
        eis_applied=eis_mats!==nothing
        selected_folds=eis_applied ? selection["eis_selection"]["selected_folds"] : selection["candidates"][model*"/"*method]["folds"]
        v1folds=Dict(Int(f["validation_block"])=>f for f in binding.v1_selection["candidates"][v1method]["folds"])
        pooled_v2=Float64[];pooled_v1=Float64[];pooled_b=Float64[];inf_v2=Bool[];inf_v1=Bool[];inf_b=Bool[]
        px_v2=Float64[];px_v1=Float64[];px_b=Float64[];v1fold_rotations=Matrix{Float64}[]
        for f in selected_folds
            block=Int(f["validation_block"]);fit=_cf_fit_from_dict(f["fit"])
            _,validation=_cf_fold_indices(training[method],block)
            v2o=_cf_take(training[method],validation);v1o=_cf_take(training[v1method],validation)
            entry=get(v1folds,block,nothing)
            v1cal=entry!==nothing && get(entry,"status","")=="fitted" ? entry["calibration"] : nothing
            v1cal===nothing || push!(v1fold_rotations,_pf_matrix(v1cal["rotation_array_to_camera"]))
            cmp=v1cal===nothing ? nothing : _cf_compare(fit,v2o,v1cal,v1o,W,H)
            a2=cmp===nothing ? _cf_common(_cf_fit_pixels(fit,v2o),v2o.x,v2o.y,fit.lens,W,H) : cmp.v2
            append!(pooled_v2,a2.angles);append!(inf_v2,a2.inframe);append!(px_v2,a2.pixel_error)
            if cmp!==nothing
                append!(pooled_v1,cmp.v1.angles);append!(inf_v1,cmp.v1.inframe);append!(px_v1,cmp.v1.pixel_error)
                append!(pooled_b,cmp.baseline.angles);append!(inf_b,cmp.baseline.inframe);append!(px_b,cmp.baseline.pixel_error)
            end
        end
        v1pair=0.0
        for a in v1fold_rotations,b in v1fold_rotations
            v1pair=max(v1pair,rad2deg(_cf_rotation_distance(a,b)))
        end
        lobo_summary=Dict{String,Any}("v2"=>_cf_summary(pooled_v2,inf_v2,px_v2),"v1"=>_cf_summary(pooled_v1,inf_v1,px_v1),
            "d3_baseline"=>_cf_summary(pooled_b,inf_b,px_b),"reference_lens"=>"v2 selected fold lens per fold",
            "v1_fold_max_pairwise_rotation_deg"=>v1pair)
        spread=eis_applied ? selection["eis_selection"]["selected_fold_spread"] : selection["candidates"][model*"/"*method]["fold_spread"]

        # c sensitivity: refit the selected candidate at each c (deployment data and leave-block-out).
        c_rows=Any[]
        c_tasks=[(c,block) for c in S.c_sensitivity for block in blocks]
        c_train=Dict(c=>_cf_with_c(training[method],c) for c in S.c_sensitivity)
        c_folds=_cf_map_tasks(t->_cf_fold(c_train[t[1]],t[2],(model,),base,W,H,S,log_bounds),c_tasks;threads=threads)
        for c in S.c_sensitivity
            all_c=_cf_with_c(obs[method],c)
            fit_c=_cf_fit_model(all_c,model,base,W,H,S;log_bounds=log_bounds)
            angles=_cf_fit_angles(fit_c,all_c)
            scores=[c_folds[k].fits[model].score for k in eachindex(c_tasks) if c_tasks[k][1]==c]
            hfov,vfov=_cf_fov_deg(fit_c.lens,W,H)
            push!(c_rows,Dict{String,Any}("sound_speed_m_s"=>c,"n_acoustic_valid"=>count(all_c.acoustic_valid),
                "n_eligible"=>length(all_c.x),"focal_px"=>_cf_lens_focal(fit_c.lens),"hfov_deg"=>hfov,"vfov_deg"=>vfov,
                "shape"=>fit_c.shape,"rotation_change_vs_deployment_deg"=>rad2deg(_cf_rotation_distance(fit_c.R,deploy.R)),
                "in_sample_median_deg"=>_cf_quantile(filter(isfinite,angles),0.5),
                "lobo_equal_block_mean_median_deg"=>mean(scores),"at_focal_bound"=>fit_c.at_lower || fit_c.at_upper))
        end

        # Temporal consensus variants (pre-declared; selection not repeated).
        consensus_reports=Dict{String,Any}();flags=Dict{String,Any}()
        for declaration in S.consensus
            name=declaration["name"]
            cons=_cf_consensus(obs[method],Float64(declaration["window_s"]),Float64(declaration["threshold_deg"]),Int(declaration["min_neighbours"]))
            flags[name]=cons
            keep=findall(.!cons.flag)
            train_keep=intersect(loaded.train,keep);held_keep=intersect(loaded.heldout,keep)
            fit_train=_cf_fit_model(_cf_take(obs[method],train_keep),model,base,W,H,S;log_bounds=log_bounds)
            fit_all=_cf_fit_model(_cf_take(obs[method],keep),model,base,W,H,S;log_bounds=log_bounds)
            held_cmp=_cf_compare(fit_train,_cf_take(obs[method],held_keep),v1eval,_cf_take(obs[v1method],held_keep),W,H)
            all_cmp=_cf_compare(fit_all,_cf_take(obs[method],keep),binding.v1,_cf_take(obs[v1method],keep),W,H)
            flagged_ids=Set(obs[method].event_id[cons.flag])
            unflagged_train=_cf_take(training[method],findall(i->!(training[method].event_id[i] in flagged_ids),eachindex(training[method].x)))
            var_folds=_cf_map_tasks(b->_cf_fold(unflagged_train,b,(model,),base,W,H,S,log_bounds),[b for b in blocks if b in unflagged_train.block];threads=threads)
            consensus_reports[name]=Dict{String,Any}("declaration"=>declaration,"n_flagged"=>count(cons.flag),
                "n_flagged_train"=>count(cons.flag[loaded.train]),"n_flagged_heldout"=>count(cons.flag[loaded.heldout]),
                "status_counts"=>Dict(s=>count(==(s),cons.status) for s in unique(cons.status)),
                "heldout_unflagged"=>held_cmp.summary,"in_sample_unflagged"=>all_cmp.summary,
                "lobo_equal_block_mean_median_deg_unflagged"=>isempty(var_folds) ? nothing : mean([f.fits[model].score for f in var_folds]),
                "training_fit"=>_cf_fit_dict(fit_train,W,H),"deployment_fit"=>_cf_fit_dict(fit_all,W,H))
        end

        # All models and estimators with and without the pm3s flag (protocol version 2, descriptive).
        all_models=haskey(P,"all_models_consensus_report") ? _cf_all_models_report(obs_plain,loaded,blocks,base,W,H,S,log_bounds,
            only(d for d in S.consensus if d["name"]==P["all_models_consensus_report"]["consensus"]);threads=threads) : nothing

        # EIS summary (protocol 3): in-sample with per-frame E and with E_ref only (consumers ignoring EIS).
        eis_report=nothing;eis_block=nothing;profile_rotation=deploy.R
        if S.eis!==nothing
            evidence=selection["eis_selection"]
            eis_report=Dict{String,Any}("selected_convention"=>eis_name,"best_selectable_convention"=>evidence["best_selectable_convention"],
                "n_flagged_too_good"=>evidence["n_flagged_too_good"],"iori_coverage"=>evidence["iori_coverage"],
                "training_lobo_none_deg"=>first(r for r in evidence["candidates"] if r["candidate"]=="none")["lobo_equal_block_mean_median_deg"],
                "training_lobo_selected_deg"=>first(r for r in evidence["candidates"] if r["candidate"]==eis_name)["lobo_equal_block_mean_median_deg"],
                "heldout"=>evaluation["eis"])
            if eis_applied
                o=obs[method];n=length(o.x);reference_only=merge(o,(E=repeat(eis_mats.E_ref,1,1,n),))
                eis_report["in_sample_per_frame_E"]=insample.summary["v2"]
                eis_report["in_sample_E_ref_only"]=_cf_common(_cf_fit_pixels(deploy,reference_only),o.x,o.y,deploy.lens,W,H).summary
                profile_rotation=eis_mats.E_ref*deploy.R
                eis_block=Dict{String,Any}("applied"=>true,"source"=>"GPMF IORI quaternion stream (tools/gpmf_lens_info.py --orientation-dir)",
                    "component_order"=>eis_candidate.order,"exponent_s"=>eis_candidate.s,"axis_map_gopro_to_camera"=>eis_candidate.map,
                    "axis_matrix_T"=>_pf_rows(eis_candidate.T),"model"=>"image-frame ray = E(t)*R_body*u, E(t) = (T*Q(q(t))*T')^s",
                    "rotation_array_to_body"=>_pf_rows(deploy.R),"reference_quaternion_wxyz"=>eis_mats.q_ref,"E_ref"=>_pf_rows(eis_mats.E_ref),
                    "rotation_array_to_camera_meaning"=>"E_ref*R_body: the image frame at the reference IORI, for consumers that do not apply EIS",
                    "time_reference"=>"frame PTS within the chapter; orientation t_s = packet pts + i*dur/n","interpolation"=>"slerp",
                    "missing_iori"=>"use E_ref","selection"=>"protocol 3 stage B, training leave-block-out",
                    "convention_confirmed_by_gopro_documentation"=>false)
            else
                eis_block=Dict{String,Any}("applied"=>false,"evaluated"=>true,"selected"=>"none",
                    "best_selectable_convention"=>evidence["best_selectable_convention"],"selection"=>"protocol 3 stage B, training leave-block-out")
            end
        end

        # Lens-coverage report (protocol 4): events where the checkerboard lens is extrapolated.
        coverage=S.lens_v4===nothing ? nothing : _cf_coverage_report(lens_prior isa AbstractString ? lens_prior : nothing,
            obs[method],_cf_fit_angles(deploy,obs[method]),W,H)
        if coverage!==nothing && haskey(coverage,"under_covered_event_ids")
            heldout_ids=Set(obs[method].event_id[loaded.heldout])
            coverage["n_under_covered_heldout"]=count(in(heldout_ids),coverage["under_covered_event_ids"])
            coverage["angles_basis"]="deployment fit, own lens, in-sample"
        end

        # ---- profile ------------------------------------------------------------------------
        hfov,vfov=_cf_fov_deg(deploy.lens,W,H)
        metrics=Dict{String,Any}("angular_error_definition"=>P["common_metric"],
            "heldout_reused_training_only"=>heldout_cmp.summary["v2"],"lobo_pooled_training_blocks"=>lobo_summary["v2"],
            "lobo_equal_block_mean_median_deg"=>selection["candidates"][model*"/"*method]["equal_block_mean_median_deg"],
            "deployment_in_sample"=>insample.summary["v2"],"fold_stability"=>spread,
            "v1_same_events"=>Dict("heldout_reused"=>heldout_cmp.summary["v1"],"lobo_pooled"=>lobo_summary["v1"],"in_sample"=>insample.summary["v1"]),
            "c_sensitivity"=>c_rows,"selection_rule"=>selection["rule"],"fit_estimator"=>method,
            "temporal_consensus"=>Dict(k=>Dict("n_flagged"=>v["n_flagged"],"heldout_unflagged_v2"=>v["heldout_unflagged"]["v2"]) for (k,v) in consensus_reports),
            "eis"=>eis_report,"lens_coverage"=>coverage===nothing ? nothing : Dict(k=>v for (k,v) in coverage if k!="under_covered_event_ids"))
        provenance=merge(common_inputs,Dict{String,Any}("selection_sha256"=>selection_sha,"evaluation_sha256"=>evaluation_sha,
            "software"=>Dict("Julia"=>string(VERSION),"Optim"=>string(pkgversion(Optim)),"JSON"=>string(pkgversion(JSON))),
            "git_commit"=>_cf_git_commit(),"created_utc"=>string(Dates.now(Dates.UTC))*"Z","fit_estimator"=>method,
            "prior_note"=>prior_note,"camera_manifest"=>identity,
            "status"=>lens_prior===nothing ? "preliminary_pinhole_prior_not_for_deployment" : "fitted"))
        extra_fields=Dict{String,Any}()
        eis_block===nothing || (extra_fields["eis_correction"]=eis_block)
        profile=write_calibration_v2(paths["calibration_v2.json"];device=string(device),rotation=profile_rotation,lens=deploy.lens,
            width=W,height=H,sound_speed_m_s=S.c,model_ladder_choice=model,metrics=metrics,provenance=provenance,
            lens_mode=identity["lens_mode"],zfov_deg=zfov,camera_identity=identity["camera_identity"],
            extra=merge(extra_fields,Dict{String,Any}("fit_status"=>fit_status_label!==nothing ? String(fit_status_label) :
                    lens_prior===nothing ? "preliminary_pinhole_prior" : "fitted_constrained",
                "deployment_fit"=>_cf_fit_dict(deploy,W,H),"m3_diagnostic_deployment"=>_cf_fit_dict(deploy_m3,W,H),
                "eis_mode"=>lens_prior isa AbstractString ? get(read_json(lens_prior),"eis_mode",nothing) : nothing,
                "deployment_fit_scope"=>"selected candidate refit on all eligible events after the frozen selection and the single held-out replay")))

        # ---- predictions --------------------------------------------------------------------
        o=obs[method];v1o=obs[v1method];n=length(o.x)
        eval_pixels=_cf_fit_pixels(trainfit,o);deploy_pixels=_cf_fit_pixels(deploy,o)
        v1_pixels=_cf_v1_pixels(binding.v1,v1o);v1e_pixels=_cf_v1_pixels(v1eval,v1o)
        deploy_common=_cf_common(deploy_pixels,o.x,o.y,deploy.lens,W,H);v1_common=_cf_common(v1_pixels,v1o.x,v1o.y,deploy.lens,W,H)
        eval_common=_cf_common(eval_pixels,o.x,o.y,trainfit.lens,W,H);v1e_common=_cf_common(v1e_pixels,v1o.x,v1o.y,trainfit.lens,W,H)
        split=[input.split[r] for r in o.event_row]
        predictions=DataFrame(event_id=o.event_id,frame_id=o.frame,split=split,block=o.block,recording_time_s=o.t,
            annotation_x=o.x,annotation_y=o.y,estimator=fill(method,n),tdoa1_s=o.tau[:,1],tdoa2_s=o.tau[:,2],
            acoustic_status=o.acoustic_status,
            consensus_pm1s=[flags["pm1s"].status[i] for i in 1:n],consensus_pm1s_deviation_deg=flags["pm1s"].deviation_deg,
            consensus_pm3s=[flags["pm3s"].status[i] for i in 1:n],consensus_pm3s_deviation_deg=flags["pm3s"].deviation_deg,
            v2_training_x=first.(eval_pixels),v2_training_y=last.(eval_pixels),v2_training_angle_deg=eval_common.angles,
            v2_deploy_x=first.(deploy_pixels),v2_deploy_y=last.(deploy_pixels),v2_deploy_angle_deg=deploy_common.angles,
            v1_estimator=fill(v1method,n),v1_x=first.(v1_pixels),v1_y=last.(v1_pixels),v1_angle_deg_ref_v2_deploy=v1_common.angles,
            v1_eval_x=first.(v1e_pixels),v1_eval_y=last.(v1e_pixels),v1_eval_angle_deg_ref_v2_training=v1e_common.angles)
        if ev!==nothing
            deviation=eis_applied ? eis_mats.deviation : _cf_eis_matrices(ev,_cf_eis_candidates(S.eis)[2],loaded.train).deviation
            predictions.iori_status=ev.status;predictions.iori_clip=ev.clip;predictions.iori_time_s=ev.time
            predictions.iori_deviation_deg=deviation;predictions.eis_convention=fill(something(eis_name,"none"),n)
        end
        temporary=paths["predictions.csv"]*".tmp."*string(getpid());CSV.write(temporary,predictions);mv(temporary,paths["predictions.csv"];force=true)

        report=Dict{String,Any}("schema_version"=>"clicker-constrained-v2-report/1.0","device"=>string(device),
            "selected"=>model*"/"*method,"selection_rule"=>selection["rule"],"selection_sha256"=>selection_sha,"evaluation_sha256"=>evaluation_sha,
            "calibration_v2_sha256"=>sha256_file(paths["calibration_v2.json"]),"prior_note"=>prior_note,"camera"=>identity,
            "deployment_fit"=>_cf_fit_dict(deploy,W,H),"deployment_hfov_vfov_deg"=>[hfov,vfov],
            "m3_diagnostic_deployment"=>_cf_fit_dict(deploy_m3,W,H),
            "heldout_reused"=>merge(heldout_cmp.summary,Dict("m3_diagnostic"=>m3_heldout.summary)),
            "lobo_pooled_training_blocks"=>lobo_summary,"in_sample_all_eligible"=>insample.summary,
            "fold_stability_selected"=>spread,"c_sensitivity"=>c_rows,"temporal_consensus"=>consensus_reports,
            "candidate_scores_deg"=>selection["rule"]["scores_equal_block_mean_median_deg"],
            "all_models_with_and_without_pm3s"=>all_models,"protocol_version"=>P["version"],
            "eis"=>eis_report,"eis_stage_b"=>get(selection,"eis_selection",nothing),"eis_correction_block"=>eis_block,
            "lens_coverage"=>coverage,"fit_status_label"=>fit_status_label,
            "outputs"=>Dict(k=>abspath(v) for (k,v) in paths))
        write_json(paths["report.json"],report)
        io=IOBuffer()
        println(io,"### Device $(device): constrained v2 ($(model)/$(method)) vs committed v1 ($(v1method))");println(io)
        println(io,"Prior: ",prior_note,". c = ",S.c," m/s, offsets 0. Deployment HFOV/VFOV ",_cf_fmt(hfov)," / ",_cf_fmt(vfov)," deg, f = ",_cf_fmt(_cf_lens_focal(deploy.lens);digits=1)," px.");println(io)
        print(io,_cf_markdown_table("Reused held-out block (training-only models; reference = v2 training lens)",
            [("v2 "*model*"/"*method,heldout_cmp.summary["v2"]),("v1 eval ("*v1method*")",heldout_cmp.summary["v1"]),("D3 baseline",heldout_cmp.summary["d3_baseline"])]))
        print(io,_cf_markdown_table("Leave-one-training-block-out, pooled (reference = v2 fold lens)",
            [("v2",lobo_summary["v2"]),("v1 folds",lobo_summary["v1"]),("D3 baseline",lobo_summary["d3_baseline"])]))
        print(io,_cf_markdown_table("All eligible, in-sample (deployment fits; reference = v2 deployment lens)",
            [("v2 deploy",insample.summary["v2"]),("v1 committed",insample.summary["v1"]),("D3 baseline",insample.summary["d3_baseline"])]))
        if coverage!==nothing && haskey(coverage,"n_under_covered")
            println(io,"Lens coverage (",coverage["intrinsics"],"): ",coverage["n_under_covered"],"/",coverage["n_events"],
                " events under-covered (",coverage["n_in_failing_region"]," in failing regions, ",coverage["n_in_thin_cell"]," in thin cells; ",
                coverage["n_under_covered_heldout"]," held-out). Median angle covered ",_cf_fmt(coverage["angles_covered"]["median_deg"]),
                " vs under-covered ",_cf_fmt(coverage["angles_under_covered"]["median_deg"])," deg.");println(io)
        end
        all_models===nothing || print(io,_cf_all_models_markdown(all_models))
        if eis_report!==nothing
            print(io,_cf_eis_markdown(selection["eis_selection"]))
            h=eis_report["heldout"]
            columns=[("selected: "*h["selected"]["convention"],h["selected"]),("without EIS",h["without_eis"]),
                ("best selectable: "*h["best_selectable_convention"]["convention"],h["best_selectable_convention"])]
            haskey(eis_report,"in_sample_E_ref_only") && push!(columns,("in-sample E_ref only",eis_report["in_sample_E_ref_only"]))
            print(io,_cf_markdown_table("EIS: reused held-out block (training-only fits, own lens)",columns))
        end
        write(paths["comparison.md"],String(take!(io)))
        return report
    catch exception
        log_failure("fit_constrained_v2 $(output_dir)",exception,catch_backtrace())
        rethrow()
    end
end
