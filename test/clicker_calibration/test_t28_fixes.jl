# T28 fixes of reviews/calibrate_rig_review_2026-12-01.md (Julia side): registry transaction (C01), resume validity
# of fit/acceptance/install (I02), default preregistration (I04), acceptance with missing evidence (I16), half-open
# image bounds (M03). Synthetic data and scratch registries only.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_t28_fixes.jl
using Test, Dates
include(joinpath(@__DIR__, "t17_test_helpers.jl"))
isdefined(@__MODULE__, :run_fit_install) || include(joinpath(V2_REPO_ROOT, "tools", "run_clicker_fit_install_v2.jl"))

@testset "t28 fixes" begin
C = ClickerCalibration
CAL = joinpath(V2_REPO_ROOT, "src", "clicker_calibration", "calibrations")
# T30e: the Feb and Nov profiles and their entries come from the committed snapshot (the registry as of 089feaa), not from
# the live registry, which real installs change (e.g. they close the Nov entries).
SNAPSHOT = joinpath(V2_REPO_ROOT, "test", "clicker_calibration", "fixtures", "registry_snapshot")
installed = Dict(e["file"] => e for e in C.load_registry_v2(joinpath(SNAPSHOT, "registry_v2.json")))
FEB, NOV = "clicker_20260209_A_v2.json", "clicker_20261125_A_hs_boost_v2.json"
function scratch_registry(dir)
    mkpath(dir)
    for f in (FEB, NOV); cp(joinpath(SNAPSHOT, f), joinpath(dir, f)); end
    C.write_json(joinpath(dir, "registry_v2.json"), Dict("schema_version" => "clicker-profile-registry/1.0",
        "profiles" => [installed[FEB], installed[NOV]]))
    return dir
end
inst(cand, reg; rig="gopro_d3_A", kw...) = C.install_profile_v2_1(cand; rig_id=rig, setting_id="hs_boost", camera_key=T17_CASN,
    setting_match=Dict("eis_mode" => "HS Boost", "zfov_deg" => 122.113), registry=reg, valid_from="2026-12-10", status="fitted", kw...)
msg(f) = try f(); "" catch e sprint(showerror, e) end

v2_scratch() do root
    cand = joinpath(t17_fit_dir(joinpath(root, "fit")), "calibration_v2.json")

    @testset "C01 registry lock, reservation, atomic replace, interrupted close" begin
        reg = scratch_registry(joinpath(root, "reg_lock"))
        # a held lock: the install waits, then stops with a plain message naming the lock file; nothing is written
        lock = joinpath(reg, C.INSTALL_LOCK_NAME)
        write(lock, "{\"pid\": 1, \"host\": \"elsewhere\"}")
        before = sort(readdir(reg))
        old = C.INSTALL_LOCK_WAIT_S[]; C.INSTALL_LOCK_WAIT_S[] = 0.3
        m = msg(() -> inst(cand, reg))
        C.INSTALL_LOCK_WAIT_S[] = old
        @test occursin("Another install", m) && occursin(lock, m) && occursin("delete", m)
        @test sort(readdir(reg)) == before
        rm(lock)
        # a dry run takes no lock
        write(lock, "x"); @test inst(cand, reg; dry_run=true)["action"] == "dry_run"; rm(lock)
        # the profile name is reserved by an exclusive create: an unlisted file of that name is never replaced
        write(joinpath(reg, "gopro_d3_A__hs_boost__20261210.json"), "not mine")
        @test C._inst_exclusive_create(joinpath(reg, "gopro_d3_A__hs_boost__20261210.json")) == false
        r = inst(cand, reg)
        @test r["action"] == "installed" && basename(r["profile_path"]) == "gopro_d3_A__hs_boost__20261210__r2.json"
        @test read(joinpath(reg, "gopro_d3_A__hs_boost__20261210.json"), String) == "not mine"
        @test !isfile(lock) && !any(f -> occursin(".new.", f) || occursin(".tmp.", f), readdir(reg))
        # the 1.0 open-ended entry was closed after the new 2.1 entry
        v1 = C.read_json(joinpath(reg, "registry_v2.json"))["profiles"]
        @test v1[2]["valid_until"] == "2026-12-09"
        @test isempty(C.registry_overlaps_v2_1(C.registry_entries_v2_1(reg)))
        # an interruption between the two writes (simulated: the 1.0 file back as it was) leaves an overlap, never a gap;
        # installing again finishes the close
        v1[2]["valid_until"] = nothing
        C.write_json(joinpath(reg, "registry_v2.json"), Dict("schema_version" => "clicker-profile-registry/1.0", "profiles" => v1))
        @test !isempty(C.registry_overlaps_v2_1(C.registry_entries_v2_1(reg)))
        r2 = inst(cand, reg)
        @test r2["action"] == "already_installed" && r2["closed_entry"]["valid_until_after"] == "2026-12-09"
        @test occursin("interrupted", r2["message"])
        @test isempty(C.registry_overlaps_v2_1(C.registry_entries_v2_1(reg)))
        @test inst(cand, reg)["closed_entry"] === nothing   # nothing left to finish
    end

    @testset "I04 default fit protocol is the tracked file" begin
        @test DEFAULT_FIT_PREREG == joinpath(V2_REPO_ROOT, "calibration_records", "preregistration", "preregistration_v6.json")
        @test isfile(DEFAULT_FIT_PREREG)
        @test success(Cmd(`git ls-files --error-unmatch $DEFAULT_FIT_PREREG`; dir=V2_REPO_ROOT))
    end

    @testset "I02 resume checks: fit inputs, acceptance inputs, install target" begin
        reg = scratch_registry(joinpath(root, "reg_i02"))
        out = joinpath(root, "job_i02"); t17_fit_dir(joinpath(out, "fit"); rotation_deg=0.5)
        sel(sha) = C.write_json(joinpath(out, "fit", "selection.json"), Dict("inputs" => Dict("preregistration" => Dict("sha256" => sha))))
        write(joinpath(out, "fit", "comparison.md"), "")
        session = mkpath(joinpath(root, "session_i02"))
        cfg = Dict("schema_version" => "calibrate_rig/fit_install_config/1", "rig_id" => "gopro_d3_A", "setting_id" => "hs_boost",
            "campaign" => "t28", "campaign_date" => "2026-12-10", "sessions" => [session], "out_dir" => out, "registry" => reg)
        path = joinpath(root, "config_i02.json"); C.write_json(path, cfg)
        # a finished fit made with another protocol is refused, not reused
        sel("0"^64)
        log = run_fit_install(path)
        @test log["status"] == "failed" && occursin("other inputs", log["message"]) && occursin("preregistration", log["message"])
        # an unreadable protocol stops with a plain message
        C.write_json(path, merge(cfg, Dict("fit_preregistration" => joinpath(root, "missing.json"))))
        @test occursin("cannot be read", run_fit_install(path)["message"])
        sel(C.sha256_file(DEFAULT_FIT_PREREG)); C.write_json(path, cfg)
        log = run_fit_install(path)
        @test log["status"] == "done" && occursin("same inputs", log["stages"]["fit"]["message"])
        @test haskey(C.read_json(joinpath(out, "acceptance.json")), "resume_inputs")
        # changed acceptance inputs (a remount declared) redo the acceptance without "redo"; the new verdict is installed
        C.write_json(path, merge(cfg, Dict("remount_declared" => true)))
        log = run_fit_install(path)
        @test log["status"] == "done" && occursin("inputs changed", log["stages"]["acceptance"]["message"])
        @test !startswith(log["stages"]["install"]["message"], "skipped")
        log = run_fit_install(path)
        @test all(startswith(log["stages"][s]["message"], "skipped") for s in ("fit", "acceptance", "install"))
        # another target registry: installed there (the receipt of the first registry does not count)
        reg_b = scratch_registry(joinpath(root, "reg_i02_b"))
        C.write_json(path, merge(cfg, Dict("remount_declared" => true, "registry" => reg_b)))
        log = run_fit_install(path)
        @test !startswith(log["stages"]["install"]["message"], "skipped")
        @test any(x -> x.origin == :v2_1, C.registry_entries_v2_1(reg_b))
        # a deleted profile is installed again
        i = C.read_json(joinpath(out, "install.json"))
        rm(i["profile_path"])
        log = run_fit_install(path)
        @test log["status"] == "done" && !startswith(log["stages"]["install"]["message"], "skipped")
    end

    @testset "I16 acceptance: missing evidence is missing_input, never a pass" begin
        crit(a, id) = only(c for c in a["criteria"] if c["id"] == id)
        ok = t17_fit_dir(joinpath(root, "acc_ok"))
        a = C.acceptance_v2(ok; out_path=nothing)
        @test crit(a, "heldout_accuracy")["result"] == "pass" && crit(a, "lens_coverage")["result"] == "pass"
        # no predictions.csv: the number of held-out blocks is unknown
        nopred = t17_fit_dir(joinpath(root, "acc_nopred")); rm(joinpath(nopred, "predictions.csv"))
        a = C.acceptance_v2(nopred; out_path=nothing)
        @test crit(a, "heldout_accuracy")["result"] == "missing_input" && occursin("predictions.csv", crit(a, "heldout_accuracy")["detail"])
        @test a["status"] == "provisional"
        # a lens coverage that reports only one (passing) region
        onereg = t17_fit_dir(joinpath(root, "acc_onereg"))
        rep = C.read_json(joinpath(onereg, "report.json"))
        rep["metrics"]["lens_coverage"]["regions"] = Dict("centre" => Dict("ok" => true))
        C.write_json(joinpath(onereg, "report.json"), rep)
        a = C.acceptance_v2(onereg; out_path=nothing)
        @test crit(a, "lens_coverage")["result"] == "missing_input" && occursin("top_left", crit(a, "lens_coverage")["detail"])
        @test a["status"] == "provisional"
    end

    @testset "I07 every chapter in the profile's setting" begin
        rig = Dict("camera" => Dict("settings" => [Dict("id" => "hs_boost", "label" => "HyperSmooth Boost", "match" => Dict("eis_mode" => "HS Boost")),
            Dict("id" => "off", "label" => "Stabilisation off", "match" => Dict("eis_mode" => "N/A"))]))
        ch(name, eis) = Dict("filename" => name, "camera_identity" => Dict("gpmf" => Dict("EISA" => eis, "ZFOV" => 122.1), "container" => Dict()))
        prof = Dict("setting_id" => "hs_boost")
        @test isempty(C.chapter_setting_mismatches_2_1(rig, prof, [ch("GH01.MP4", "HS Boost"), ch("GH02.MP4", "HS Boost")]))
        bad = C.chapter_setting_mismatches_2_1(rig, prof, [ch("GH01.MP4", "HS Boost"), ch("GH02.MP4", "N/A")])
        @test length(bad) == 2 && occursin("GH02.MP4", bad[1]) && occursin("different camera settings", bad[2])
        # without a rig setting rule the chapters must still agree with each other
        @test length(C.chapter_setting_mismatches_2_1(Dict(), prof, [ch("a", "HS Boost"), ch("b", "N/A")])) == 1
    end

    @testset "C01 concurrent installs into one registry keep every entry" begin
        reg = mkpath(joinpath(root, "reg_conc"))
        rigs = ["rig_$(i)" for i in 1:6]
        tasks = [Threads.@spawn inst(cand, reg; rig=rid) for rid in rigs]
        res = fetch.(tasks)
        @test all(r -> r["action"] == "installed", res)
        E = C.registry_entries_v2_1(reg)
        @test sort([x.lifted["rig_id"] for x in E]) == sort(rigs)
        @test length(unique(x.lifted["file"] for x in E)) == length(rigs)
        @test all(x -> C.sha256_file(x.path) == x.lifted["sha256"], E)
        @test !isfile(joinpath(reg, C.INSTALL_LOCK_NAME))
    end
end
end
