# T17 outlier study (pre-registration v7: calibration_records/preregistration/preregistration_v7.json).
# Gated clicks of the six 2026-11-25 fits: (a) error direction, (b) single-rig features vs outliers, (c) flag rule.
#   julia --project=. --startup-file=no --threads=auto calibration_records/fit_drivers/outlier_study_20261129.jl
# Reads calibration_runs/clicker_20261125/{prepare_v2,constrained_v2_gated_r2} (read-only); writes
# calibration_runs/t17/outlier_study/{events.csv,summary.json}. Figures: plot_outlier_study_20261129.py.
using CSV, DataFrames, JSON, Statistics, LinearAlgebra, DSP
const REPO = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(REPO, "src", "clicker_calibration", "ClickerCalibration.jl")); const C = ClickerCalibration
const PREP = joinpath(REPO, "calibration_runs/clicker_20261125/prepare_v2")
const FITS = joinpath(REPO, "calibration_runs/clicker_20261125/constrained_v2_gated_r2")
const OUT = mkpath(joinpath(REPO, "calibration_runs/t17/outlier_study"))
const FS = 192000.0; const CS = 1530.0; const ECHO_GAP = 24
const G = C.clicker_geometry()
const AM = C.ArrayModel(G; reference_index=3)
const FEATURES = [("closure_abs", :higher), ("estimator_disagreement_deg", :higher), ("minmax_disagreement_deg", :higher),
    ("disk", :higher), ("angle_gain_deg_per_sample", :higher), ("sharpness", :lower), ("echo_ratio", :higher), ("level", :lower)]

"""Array-frame ray from reference-relative delays (samples, d3 = 0) with the planar D3 formula; (u, disk)."""
function d3_ray(d1, d2)
    B = G[1:2, 1:2] .- permutedims(G[3, 1:2])
    uv = -(B \ ([d1, d2] ./ FS)) .* CS
    disk = sum(abs2, uv)
    return disk <= 1 ? ([uv; sqrt(1 - disk)], disk) : (fill(NaN, 3), disk)
end
angle_deg(a, b) = all(isfinite, a) && all(isfinite, b) ? rad2deg(acos(clamp(dot(a, b) / (norm(a) * norm(b)), -1, 1))) : Inf

function unproject_ray(cal, x, y)
    fam = string(cal["lens"]["family"])
    xy = fam == "pinhole" ? C._v2_lens_unproject(Val(:pinhole), cal["camera"], x, y) :
        C._v2_lens_unproject(Val(Symbol(fam)), cal["lens"]["params"], x, y)
    return all(isfinite, xy) ? [xy[1], xy[2], 1.0] : fill(NaN, 3)
end
el(v) = rad2deg(atan(v[2], hypot(v[1], v[3]))); az(v) = rad2deg(atan(v[1], v[3]))

function snippet(path, offset, n, ch)
    open(path) do io
        seek(io, offset); a = Vector{Float64}(undef, n * ch); read!(io, a); reshape(ltoh.(a), n, ch)
    end
end
function snippet_features(S)
    sharp = Inf; echo = 0.0
    for k in 1:size(S, 2)
        env = abs.(hilbert(S[:, k])); m = argmax(env)
        sharp = min(sharp, env[m] / median(env))
        far = [env[i] for i in eachindex(env) if abs(i - m) >= ECHO_GAP]
        echo = max(echo, isempty(far) ? 0.0 : maximum(far) / env[m])
    end
    return sharp, echo
end

rows = DataFrame()
qa = Dict{String,Any}()
for mode in ("Off", "On", "Boost"), dev in ("A", "B")
    fit = joinpath(FITS, mode, dev); prep = joinpath(PREP, mode, dev)
    pred = CSV.read(joinpath(fit, "predictions.csv"), DataFrame)
    cal = C.load_calibration_2(joinpath(fit, "calibration_v2.json"))
    ev = Dict(r.event_id => r for r in eachrow(CSV.read(joinpath(prep, "events.csv"), DataFrame)))
    est = Dict((r.event_id, r.method) => (Float64(r.d1), Float64(r.d2)) for r in eachrow(CSV.read(joinpath(prep, "estimator_review.csv"), DataFrame)))
    snip = joinpath(prep, "event_snippets.f64")
    check = Float64[]
    for r in eachrow(pred)
        (ismissing(r.v2_deploy_angle_deg) || !isfinite(r.v2_deploy_angle_deg)) && continue
        e = ev[r.event_id]
        rp = unproject_ray(cal, Float64(r.v2_deploy_x), Float64(r.v2_deploy_y)); rm_ = unproject_ray(cal, Float64(r.annotation_x), Float64(r.annotation_y))
        dir_ok = all(isfinite, rp) && all(isfinite, rm_)
        dir_ok && push!(check, abs(angle_deg(rp, rm_) - r.v2_deploy_angle_deg))
        d_el = dir_ok ? el(rp) - el(rm_) : NaN; d_az = dir_ok ? az(rp) - az(rm_) : NaN
        up_pixel = r.annotation_y - r.v2_deploy_y > 0
        rays = Dict(m => d3_ray(est[(r.event_id, m)]...) for m in ("gcc", "srp", "minmax2"))
        u_fit, disk = rays[string(r.estimator)]
        gain = all(isfinite, u_fit) ? C.angle_gain_deg_per_sample(AM, u_fit; c=CS, fs=FS) : Inf
        S = snippet(snip, Int(e.snippet_byte_offset), Int(e.snippet_samples), Int(e.snippet_channels))
        sharp, echo = snippet_features(S)
        push!(rows, (mode=mode, rig=dev, event_id=r.event_id, split=r.split, block=r.block, estimator=string(r.estimator),
            v2_deg=Float64(r.v2_deploy_angle_deg), base_deg=Float64(coalesce(r.d3_baseline_angle_deg, NaN)),
            ann_x=Float64(r.annotation_x), ann_y=Float64(r.annotation_y), pred_x=Float64(r.v2_deploy_x), pred_y=Float64(r.v2_deploy_y),
            d_el=d_el, d_az=d_az, up_pixel=up_pixel, direction_from_rays=dir_ok,
            closure_abs=abs(Float64(e.gcc_closure_samples)), estimator_disagreement_deg=angle_deg(rays["gcc"][1], rays["srp"][1]),
            minmax_disagreement_deg=angle_deg(rays["minmax2"][1], u_fit), disk=disk, angle_gain_deg_per_sample=gain,
            sharpness=sharp, echo_ratio=echo, level=log10(Float64(e.peak_envelope))))
    end
    qa["$mode/$dev"] = Dict("n" => count(==(mode), rows.mode[rows.rig .== dev]),
        "angle_recompute_median_abs_diff_deg" => isempty(check) ? nothing : median(check),
        "angle_recompute_max_abs_diff_deg" => isempty(check) ? nothing : maximum(check))
end
rows.outlier = rows.v2_deg .> 15
rows.acoustic_outlier = rows.outlier .& (rows.base_deg .> 15)
CSV.write(joinpath(OUT, "events.csv"), rows)

# ---- statistics ---------------------------------------------------------------------------------------------------
function binom_upper(k, n)   # P(X >= k), X ~ Bin(n, 1/2), exact
    n == 0 && return 1.0
    Float64(sum(binomial(big(n), j) for j in k:n) / big(2)^n)
end
function auc(score, y)   # Mann-Whitney, ties 1/2; score higher = more likely positive
    pos = score[y]; neg = score[.!y]
    (isempty(pos) || isempty(neg)) && return NaN
    s = 0.0
    for p in pos, q in neg; s += p > q ? 1.0 : p == q ? 0.5 : 0.0; end
    return s / (length(pos) * length(neg))
end
oriented(df, f, w) = w === :higher ? Float64.(df[!, f]) : -Float64.(df[!, f])
"""Threshold rule of v7: the smallest t (flag score >= t) with inlier false-reject <= 10%; maximises recall."""
function pick_threshold(score, y; frr_max=0.10)
    inl = score[.!y]
    best = Inf
    for t in sort(unique(score[isfinite.(score) .| (score .== Inf)]))
        mean(inl .>= t) <= frr_max && (best = t; break)
    end
    return best
end
rates(score, y, t) = (recall=mean(score[y] .>= t), frr=mean(score[.!y] .>= t), n_out=count(y), n_in=count(.!y))

summary = Dict{String,Any}("preregistration" => "calibration_records/preregistration/preregistration_v7.json",
    "preregistration_sha256" => C.sha256_file(joinpath(REPO, "calibration_records/preregistration/preregistration_v7.json")),
    "n_events" => nrow(rows), "qa" => qa)
summary["per_fit"] = [Dict("mode" => k.mode, "rig" => k.rig, "n" => nrow(g), "n_outlier" => count(g.outlier),
    "pct_outlier" => 100 * mean(g.outlier), "n_acoustic_outlier" => count(g.acoustic_outlier)) for (k, g) in pairs(groupby(rows, [:mode, :rig]))]
# (a) direction
function direction_stats(df)
    upv = [r.direction_from_rays ? r.d_el > 0 : r.up_pixel for r in eachrow(df)]
    k = count(upv); n = length(upv)
    fr = df[df.direction_from_rays, :]
    return Dict("n" => n, "n_up" => k, "frac_up" => n == 0 ? nothing : k / n, "p_one_sided" => binom_upper(k, n),
        "median_d_el_deg" => isempty(fr.d_el) ? nothing : median(fr.d_el), "median_abs_d_el_deg" => isempty(fr.d_el) ? nothing : median(abs.(fr.d_el)),
        "median_abs_d_az_deg" => isempty(fr.d_az) ? nothing : median(abs.(fr.d_az)), "n_pixel_fallback" => count(.!df.direction_from_rays))
end
out = rows[rows.outlier, :]
mid = rows[(rows.v2_deg .> 2) .& (rows.v2_deg .<= 15), :]
summary["a_direction"] = Dict("outliers" => direction_stats(out), "acoustic_outliers" => direction_stats(rows[rows.acoustic_outlier, :]),
    "control_inliers_2_15deg" => direction_stats(mid),
    "outliers_per_fit" => Dict("$(k.mode)/$(k.rig)" => direction_stats(g) for (k, g) in pairs(groupby(out, [:mode, :rig]))),
    "outliers_by_level_tertile" => let q = quantile(rows.level, [1 / 3, 2 / 3])
        Dict(name => direction_stats(out[f.(out.level), :]) for (name, f) in (("low", x -> x <= q[1]), ("mid", x -> q[1] < x <= q[2]), ("high", x -> x > q[2])))
    end,
    "outliers_by_image_row" => Dict(name => direction_stats(out[f.(out.ann_y), :]) for (name, f) in
        (("top", y -> y < 1520 / 3), ("middle", y -> 1520 / 3 <= y < 2 * 1520 / 3), ("bottom", y -> y >= 2 * 1520 / 3))))
# (b) features
y = rows.outlier
feat = Dict{String,Any}()
for (f, w) in FEATURES
    s = oriented(rows, f, w)
    lomo = Dict{String,Any}()
    for m in ("Off", "On", "Boost")
        tr = rows.mode .!= m; te = .!tr
        t = pick_threshold(s[tr], y[tr])
        r = rates(s[te], y[te], t)
        lomo[m] = Dict("auc" => auc(s[te], y[te]), "threshold_oriented" => t, "test_recall" => r.recall, "test_false_reject" => r.frr,
            "n_out" => r.n_out, "n_in" => r.n_in)
    end
    tall = pick_threshold(s, y)
    ra = rates(s, y, tall)
    clean = rows.v2_deg .<= 5
    feat[f] = Dict("worse" => string(w), "auc_pooled" => auc(s, y), "auc_A" => auc(s[rows.rig .== "A"], y[rows.rig .== "A"]),
        "auc_B" => auc(s[rows.rig .== "B"], y[rows.rig .== "B"]), "auc_acoustic_outlier" => auc(s, rows.acoustic_outlier),
        "lomo" => lomo, "lomo_mean_auc" => mean(lomo[m]["auc"] for m in keys(lomo)),
        "separates" => auc(s, y) >= 0.75 && all(lomo[m]["auc"] >= 0.70 for m in keys(lomo)),
        "threshold_all" => w === :higher ? tall : -tall, "all_recall" => ra.recall, "all_false_reject" => ra.frr,
        "all_false_reject_clean_le5" => mean(s[clean] .>= tall),
        "median_outlier" => median(Float64.(rows[y, f])), "median_inlier" => median(Float64.(rows[.!y, f])))
end
summary["b_features"] = feat
sep = [f for (f, _) in FEATURES if feat[f]["separates"]]
best = isempty(sep) ? nothing : sep[argmax([feat[f]["lomo_mean_auc"] for f in sep])]
bestany = first(FEATURES[argmax([feat[f]["lomo_mean_auc"] for (f, _) in FEATURES])])
summary["c_flag"] = Dict("separating_features" => sep, "recommended" => best, "best_by_lomo_auc" => bestany,
    "best_lomo" => feat[bestany]["lomo"], "best_threshold_all" => feat[bestany]["threshold_all"])
open(io -> JSON.print(io, C.json_safe(summary), 2), joinpath(OUT, "summary.json"), "w")
println(JSON.json(C.json_safe(Dict("qa" => qa, "a" => summary["a_direction"]["outliers"], "a_ctrl" => summary["a_direction"]["control_inliers_2_15deg"],
    "c" => summary["c_flag"])), 1))
for (f, _) in FEATURES
    d = feat[f]
    println(rpad(f, 28), " AUC ", round(d["auc_pooled"]; digits=3), " A ", round(d["auc_A"]; digits=3), " B ", round(d["auc_B"]; digits=3),
        " LOMO ", join(["$m=$(round(d["lomo"][m]["auc"]; digits=2))" for m in ("Off", "On", "Boost")], " "),
        " | thr ", round(d["threshold_all"]; digits=3), " recall ", round(d["all_recall"]; digits=2), " FRR ", round(d["all_false_reject"]; digits=2),
        " | med out ", round(d["median_outlier"]; digits=3), " in ", round(d["median_inlier"]; digits=3))
end
