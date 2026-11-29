# Acceptance criteria (T17, acceptance_v1): every rule, its fallback and its plain-language output, on synthetic fits.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_acceptance.jl
using Test
include(joinpath(@__DIR__, "t17_test_helpers.jl"))

@testset "acceptance_v2" begin
C = ClickerCalibration
crit(a, id) = only(c for c in a["criteria"] if c["id"] == id)
prereg = C.default_acceptance_preregistration_v2()
@test isfile(prereg) && C.read_json(prereg)["id"] == "acceptance_v1"

v2_scratch() do root
    @testset "all criteria pass -> fitted; acceptance.json written" begin
        fit = t17_fit_dir(joinpath(root, "good"); rotation_deg=1.0)
        prev = joinpath(root, "prev.json"); cp(T17_FIXTURE, prev)
        a = C.acceptance_v2(fit; previous_profile=prev)
        @test a["status"] == "fitted" && isempty(a["reasons"]) && isempty(a["actions"])
        @test [c["result"] for c in a["criteria"]] == fill("pass", 5)
        @test [c["id"] for c in a["criteria"]] == ["lens_coverage", "heldout_accuracy", "beats_baseline", "clicker_regions", "rotation_stability"]
        @test isapprox(crit(a, "rotation_stability")["value"]["angle_deg"], 1.0; atol=1e-9)
        f = C.read_json(joinpath(fit, "acceptance.json"))
        @test f["status"] == "fitted" && f["preregistration"]["sha256"] == C.sha256_file(prereg)
        @test f["inputs"]["calibration_v2.json"]["sha256"] == C.sha256_file(joinpath(fit, "calibration_v2.json"))
        @test occursin("fitted", f["summary"])
    end
    @testset "first calibration and declared remount: rotation not applicable" begin
        fit = t17_fit_dir(joinpath(root, "first"); rotation_deg=10.0)
        a = C.acceptance_v2(fit; out_path=nothing)
        @test crit(a, "rotation_stability")["result"] == "not_applicable" && a["status"] == "fitted"
        a = C.acceptance_v2(fit; previous_profile=T17_FIXTURE, remount_declared=true, out_path=nothing)
        @test crit(a, "rotation_stability")["result"] == "not_applicable" && a["status"] == "fitted"
        a = C.acceptance_v2(fit; previous_profile=T17_FIXTURE, out_path=nothing)
        r = crit(a, "rotation_stability")
        @test r["result"] == "fail" && a["status"] == "provisional" && occursin("10.0°", r["reason"]) && occursin("remount", r["action"])
        @test crit(C.acceptance_v2(fit; previous_profile=joinpath(root, "nope.json"), out_path=nothing), "rotation_stability")["result"] == "missing_input"
    end
    @testset "lens: LOW regions and a borrowed lens" begin
        a = C.acceptance_v2(t17_fit_dir(joinpath(root, "low"); lens_low=["bottom_left", "bottom_right"]); out_path=nothing)
        r = crit(a, "lens_coverage")
        @test r["result"] == "fail" && a["status"] == "provisional"
        @test occursin("bottom left", r["reason"]) && occursin("bottom right", r["action"]) && occursin("checkerboard", r["action"])
        a = C.acceptance_v2(t17_fit_dir(joinpath(root, "borrowed"); lens_casn="OTHER"); out_path=nothing)
        r = crit(a, "lens_coverage")
        @test r["result"] == "fail" && occursin("another camera", r["reason"]) && occursin("THIS camera", r["action"])
        # an explicit PC1 verdict overrides the fit report's regions
        good = t17_fit_dir(joinpath(root, "verdict"); lens_low=["top_left"])
        @test crit(C.acceptance_v2(good; lens_coverage_verdict=Dict("verdict" => "PASS"), out_path=nothing), "lens_coverage")["result"] == "pass"
        @test crit(C.acceptance_v2(good; lens_coverage_verdict=Dict("pass" => false, "low_regions" => ["mid_left"]), out_path=nothing),
            "lens_coverage")["result"] == "fail"
    end
    @testset "held-out: primary, fail, spoiled -> leave-block-out with a warning" begin
        a = C.acceptance_v2(t17_fit_dir(joinpath(root, "bad"); heldout=4.0, heldout_base=5.0); out_path=nothing)
        r = crit(a, "heldout_accuracy")
        @test r["result"] == "fail" && r["value"]["statistic"] == "heldout" && occursin("4.0°", r["reason"]) && occursin("clicker", r["action"])
        # one anomaly block (both estimators > 15 deg): fallback to leave-block-out, which passes
        a = C.acceptance_v2(t17_fit_dir(joinpath(root, "anomaly"); heldout=20.0, heldout_base=25.0, anomaly_block=8, lobo=2.5); out_path=nothing)
        r = crit(a, "heldout_accuracy")
        @test r["result"] == "pass" && r["value"]["statistic"] == "leave_block_out" && r["value"]["anomaly_blocks"][1]["block"] == 8
        @test any(occursin("replaced by the leave-block-out", w) for w in a["warnings"])
        b = crit(a, "beats_baseline")   # then compared on all clicks (in-sample), with a warning
        @test b["result"] == "pass" && occursin("all gated", b["source"])
        @test any(occursin("optimistic", w) for w in a["warnings"])
        # ... and fails when leave-block-out is also >= 3 deg
        @test crit(C.acceptance_v2(t17_fit_dir(joinpath(root, "anomaly2"); heldout=20.0, anomaly_block=8, lobo=3.2); out_path=nothing),
            "heldout_accuracy")["result"] == "fail"
        # anomaly present but the held-out passes anyway: primary is kept
        r = crit(C.acceptance_v2(t17_fit_dir(joinpath(root, "anomaly3"); heldout=2.0, anomaly_block=8, lobo=9.0); out_path=nothing), "heldout_accuracy")
        @test r["result"] == "pass" && r["value"]["statistic"] == "heldout"
        # too small a held-out set: fallback
        r = crit(C.acceptance_v2(t17_fit_dir(joinpath(root, "small"); n_heldout=5, lobo=2.0); out_path=nothing), "heldout_accuracy")
        @test r["result"] == "pass" && r["value"]["statistic"] == "leave_block_out" && occursin("too small", only(r["warnings"]))
        r = crit(C.acceptance_v2(t17_fit_dir(joinpath(root, "oneblock"); heldout_blocks=(3,), lobo=2.0); out_path=nothing), "heldout_accuracy")
        @test r["value"]["statistic"] == "leave_block_out"
        # the anomaly rule needs BOTH estimators wrong
        mixed = t17_fit_dir(joinpath(root, "mixed"); heldout=5.0)
        df = C.CSV.read(joinpath(mixed, "predictions.csv"), C.DataFrame); df.d3_baseline_angle_deg .= 2.0; df.v2_deploy_angle_deg .= 40.0
        C.CSV.write(joinpath(mixed, "predictions.csv"), df)
        @test crit(C.acceptance_v2(mixed; out_path=nothing), "heldout_accuracy")["value"]["statistic"] == "heldout"
    end
    @testset "baseline" begin
        a = C.acceptance_v2(t17_fit_dir(joinpath(root, "nobeat"); heldout=2.0, heldout_base=1.9); out_path=nothing)
        r = crit(a, "beats_baseline")
        @test r["result"] == "fail" && occursin("not more accurate", r["reason"]) && a["status"] == "provisional"
        @test crit(C.acceptance_v2(t17_fit_dir(joinpath(root, "tie"); heldout=2.0, heldout_base=2.0); out_path=nothing), "beats_baseline")["result"] == "fail"
    end
    @testset "clicker regions" begin
        counts = Dict(r => (startswith(r, "top") ? 0 : startswith(r, "bottom") ? 9 : 2) for r in T17_REGIONS)
        a = C.acceptance_v2(t17_fit_dir(joinpath(root, "thin"); counts=counts); out_path=nothing)
        r = crit(a, "clicker_regions")
        @test r["result"] == "fail" && r["value"]["covered_regions"] == ["bottom_left", "bottom_centre", "bottom_right"]
        @test occursin("only 3 of the 9", r["reason"]) && occursin("top left", r["action"])
        six = Dict(r => (startswith(r, "top") ? 1 : 3) for r in T17_REGIONS)
        @test crit(C.acceptance_v2(t17_fit_dir(joinpath(root, "six"); counts=six); out_path=nothing), "clicker_regions")["result"] == "pass"
        # T22's per-region counts are used only when its positions are the marked ones; its verdict text is reported
        fit = t17_fit_dir(joinpath(root, "t22"))
        v = Dict("status" => "marginal", "position_source" => "marked",
            "regions" => Dict(r => Dict("all" => 6, "good" => 4, "good_visible" => 4) for r in T17_REGIONS[1:5]))
        r = crit(C.acceptance_v2(fit; clicker_coverage=v, out_path=nothing), "clicker_regions")
        @test r["result"] == "fail" && r["value"]["t22_verdict"] == "marginal" && length(r["value"]["covered_regions"]) == 5
        @test r["value"]["t22_position_source"] == "marked" && isempty(r["warnings"])
        v = Dict("status" => "insufficient", "position_source" => "marked", "events_per_region" => Dict(r => 3 for r in T17_REGIONS[1:6]))
        @test crit(C.acceptance_v2(fit; clicker_coverage=v, out_path=nothing), "clicker_regions")["result"] == "pass"
        # rough (sound-only) positions: the fit's own marked counts are used instead, with a warning
        v = Dict("status" => "insufficient", "position_source" => "rough", "events_per_region" => Dict(r => 0 for r in T17_REGIONS))
        a = C.acceptance_v2(fit; clicker_coverage=v, out_path=nothing); r = crit(a, "clicker_regions")
        @test r["result"] == "pass" && r["value"]["t22_verdict"] == "insufficient" && occursin("report.json", r["source"])
        @test any(occursin("not the marked ones", w) for w in a["warnings"])
    end
    @testset "missing inputs never pass" begin
        a = C.acceptance_v2(t17_fit_dir(joinpath(root, "noeval"); write_evaluation=false); out_path=nothing)
        @test crit(a, "heldout_accuracy")["result"] == "missing_input" && crit(a, "beats_baseline")["result"] == "missing_input"
        @test a["status"] == "provisional" && all(!isempty, a["reasons"]) && occursin("Run the calibration fit again", a["actions"][1])
        a = C.acceptance_v2(t17_fit_dir(joinpath(root, "noreport"); write_report=false); out_path=nothing)
        @test all(crit(a, id)["result"] == "missing_input" for id in ("lens_coverage", "heldout_accuracy", "clicker_regions"))
        d = t17_fit_dir(joinpath(root, "nolens")); rm(joinpath(d, "intrinsics.json"))
        @test crit(C.acceptance_v2(d; out_path=nothing), "lens_coverage")["result"] == "missing_input"
        @test_throws ErrorException C.acceptance_v2(mkpath(joinpath(root, "empty")); out_path=nothing)
    end
    @testset "every failure has a reason and an action" begin
        a = C.acceptance_v2(t17_fit_dir(joinpath(root, "allbad"); heldout=9.0, heldout_base=2.0, lens_low=["centre"], lens_casn="X",
            counts=Dict("centre" => 9), rotation_deg=5.0); previous_profile=T17_FIXTURE, out_path=nothing)
        @test a["status"] == "provisional" && length(a["reasons"]) == 5
        @test all(c -> c["result"] == "pass" || (c["reason"] isa String && c["action"] isa String && length(c["action"]) > 20), a["criteria"])
        @test occursin("PROVISIONAL", a["summary"])
    end
    @testset "generic fit outputs (calibration_v2_1.json, uncalibrated_* names)" begin
        fit = t17_fit_dir(joinpath(root, "generic"); heldout=2.0, heldout_base=2.5)
        mv(joinpath(fit, "calibration_v2.json"), joinpath(fit, "calibration_v2_1.json"))
        ev = C.read_json(joinpath(fit, "evaluation.json")); ev["uncalibrated_baseline"] = pop!(ev, "d3_baseline")
        C.write_json(joinpath(fit, "evaluation.json"), ev)
        df = C.CSV.read(joinpath(fit, "predictions.csv"), C.DataFrame); C.DataFrames.rename!(df, "d3_baseline_angle_deg" => "uncalibrated_angle_deg")
        C.CSV.write(joinpath(fit, "predictions.csv"), df)
        @test C.acceptance_candidate_path_v2(fit) == joinpath(fit, "calibration_v2_1.json")
        a = C.acceptance_v2(fit; out_path=nothing)
        @test a["status"] == "fitted" && crit(a, "beats_baseline")["value"]["baseline_deg"] == 2.5
        @test a["inputs"]["calibration_v2.json"]["path"] == joinpath(fit, "calibration_v2_1.json")
    end
    @testset "plain setting names; near-duplicate actions merged (T18 report)" begin
        @test C.acceptance_setting_phrase_v2(Dict("eis_mode" => "N/A")) == " (camera setting: \"Stabilisation off\")"
        @test C.acceptance_setting_phrase_v2(Dict("eis_mode" => "Off")) == " (camera setting: \"Stabilisation off\")"
        @test C.acceptance_setting_phrase_v2(Dict("eis_mode" => "HS Boost")) == " (camera setting: \"HyperSmooth Boost\")"
        @test C.acceptance_setting_phrase_v2(Dict("eis_mode" => "N/A"), "My label") == " (camera setting: \"My label\")"
        @test C.acceptance_setting_phrase_v2(Dict("eis_mode" => "Weird")) == " (camera setting: \"Weird\")"
        @test C.acceptance_setting_phrase_v2(Dict{String,Any}()) == ""
        @test C.acceptance_merge_actions_v2(["A.", "B.", "A. More.", "B.", "C."]) == ["A. More.", "B.", "C."]
        # held-out and baseline both fail: the clicker advice appears once, with the baseline sentence
        a = C.acceptance_v2(t17_fit_dir(joinpath(root, "dups"); heldout=9.0, heldout_base=2.0, lens_low=["centre"]);
            setting_label="Stabilisation off", out_path=nothing)
        clicker = filter(x -> startswith(x, "Record a new clicker session"), a["actions"])
        @test length(clicker) == 1 && occursin("no better than without calibration", only(clicker))
        @test !any(x -> any(y -> y != x && startswith(y, x), a["actions"]), a["actions"])
        @test occursin("(camera setting: \"Stabilisation off\")", crit(a, "lens_coverage")["action"])
        @test !any(x -> occursin("\"N/A\"", x), a["actions"])
    end
    @testset "rotation angle" begin
        @test isapprox(C.acceptance_rotation_angle_deg(t17_rotz(0.0), t17_rotz(2.5)), 2.5; atol=1e-9)
        @test C.acceptance_rotation_angle_deg(t17_rotz(30.0), t17_rotz(30.0)) < 1e-6
    end
end
end
