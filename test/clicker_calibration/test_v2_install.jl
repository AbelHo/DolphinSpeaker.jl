# Automatic install (T17): registry 2.1 beside the untouched 1.0 registry, the one allowed close of valid_until,
# backups, change log, refusals, idempotence, CLICKER_REGISTRY_V2, and tools/run_clicker_fit_install_v2.jl
# (acceptance + install stages on a synthetic fit). Scratch registries only; the installed registry is only read.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_install.jl
using Test, Dates
include(joinpath(@__DIR__, "t17_test_helpers.jl"))
include(joinpath(V2_REPO_ROOT, "tools", "run_clicker_fit_install_v2.jl"))

@testset "install_v2" begin
C = ClickerCalibration
CAL = joinpath(V2_REPO_ROOT, "src", "clicker_calibration", "calibrations")
# T30e: the Feb and Nov profiles and their entries come from the committed snapshot (the registry as of 089feaa), not from
# the live registry, which real installs change (e.g. they close the Nov entries).
SNAPSHOT = joinpath(V2_REPO_ROOT, "test", "clicker_calibration", "fixtures", "registry_snapshot")
installed = Dict(e["file"] => e for e in C.load_registry_v2(joinpath(SNAPSHOT, "registry_v2.json")))
FEB, NOV = "clicker_20260209_A_v2.json", "clicker_20261125_A_hs_boost_v2.json"
installed_before = C.sha256_file(joinpath(CAL, "registry_v2.json"))

"""A scratch registry dir with the Feb A (closed) and Nov A HS Boost (open-ended) profiles in a 1.0 registry."""
function scratch_registry(dir)
    mkpath(dir)
    for f in (FEB, NOV); cp(joinpath(SNAPSHOT, f), joinpath(dir, f)); end
    C.write_json(joinpath(dir, "registry_v2.json"), Dict("schema_version" => "clicker-profile-registry/1.0",
        "profiles" => [installed[FEB], installed[NOV]]))
    return dir
end
files(dir) = sort(filter(f -> isfile(joinpath(dir, f)), readdir(dir)))
loglines(dir) = isfile(joinpath(dir, "registry_changes.log")) ? readlines(joinpath(dir, "registry_changes.log")) : String[]
install(cand, reg; kw...) = C.install_profile_v2_1(cand; rig_id="gopro_d3_A", setting_id="hs_boost", camera_key=T17_CASN,
    setting_match=Dict("eis_mode" => "HS Boost", "zfov_deg" => 122.113), registry=reg, kw...)
msg(f) = try f(); "" catch e sprint(showerror, e) end

v2_scratch() do root
    reg = scratch_registry(joinpath(root, "reg"))
    cand = joinpath(t17_fit_dir(joinpath(root, "fit")), "calibration_v2.json")
    cand_sha = C.sha256_file(cand)

    @testset "registry location and lifted entries" begin
        loc = C.registry_location_v2_1(reg)
        @test loc.mode == :dir && loc.v1_path == joinpath(reg, "registry_v2.json") && loc.v2_1_path == joinpath(reg, "registry_v2_1.json")
        withenv("CLICKER_REGISTRY_V2" => reg) do
            @test C.registry_location_v2_1().dir == reg
        end
        @test C.registry_location_v2_1(joinpath(reg, "registry_v2.json")).v2_1_path === nothing
        @test C.registry_location_v2_1(joinpath(root, "new_registry.json")).v2_1_path == joinpath(root, "new_registry.json")
        E = C.registry_entries_v2_1(reg)
        @test length(E) == 2 && all(x -> x.origin == :v1, E)
        @test E[2].lifted["rig_id"] == "gopro_d3_A" && E[2].lifted["setting_id"] == "hs_boost" && E[2].lifted["camera_key"] == T17_CASN
        @test isempty(C.registry_overlaps_v2_1(E))
        @test C.setting_id_from_eis_mode("N/A") == "off" && C.setting_id_from_eis_mode("HS EIS") == "hs_eis"
    end

    @testset "previous profile" begin
        p(set, before; rig="gopro_d3_A") = C.previous_profile_v2_1(; rig_id=rig, setting_id=set, camera_key=T17_CASN, before=before, registry=reg)
        @test basename(p("hs_boost", "2026-12-10")) == NOV          # same setting, valid the day before
        @test basename(p("hs_boost", "2026-11-25")) == FEB          # the Feb era ends 11-24
        @test basename(p("off", "2026-12-10")) == NOV               # no Off profile: most recent of the rig
        @test p("hs_boost", "2026-12-10"; rig="gopro_d3_B") === nothing
        @test p("hs_boost", "2025-01-01") === nothing
    end

    @testset "dry run and refusals write nothing" begin
        before = Dict(f => C.sha256_file(joinpath(reg, f)) for f in files(reg))
        r = install(cand, reg; valid_from="2026-12-10", status="fitted", dry_run=true, out_path=joinpath(root, "dry.json"))
        @test r["action"] == "dry_run" && r["closed_entry"]["file"] == NOV && r["closed_entry"]["valid_until_after"] == "2026-12-09"
        @test !isfile(joinpath(root, "dry.json"))
        @test_throws ArgumentError install(cand, reg; valid_from="2026-12-10", status="provisional")            # no reasons
        @test_throws ArgumentError install(cand, reg; valid_from="2026-12-10", status="maybe")
        @test_throws ArgumentError C.install_profile_v2_1(cand; rig_id="gopro_d3_A", setting_id="HS Boost", camera_key=nothing,
            setting_match=Dict(), valid_from="2026-12-10", status="fitted", registry=reg)
        @test occursin("already has a profile valid on or after", msg(() -> install(cand, reg; valid_from="2026-11-20", status="fitted")))
        @test occursin("2.1 registry", msg(() -> install(cand, joinpath(reg, "registry_v2.json"); valid_from="2026-12-10", status="fitted")))
        @test occursin("does not exist", msg(() -> install(joinpath(root, "none.json"), reg; valid_from="2026-12-10", status="fitted")))
        broken = joinpath(root, "broken.json"); p = C.read_json(cand); delete!(p, "rotation_array_to_camera"); C.write_json(broken, p)
        @test_throws ErrorException install(broken, reg; valid_from="2026-12-10", status="fitted")
        @test Dict(f => C.sha256_file(joinpath(reg, f)) for f in files(reg)) == before
    end

    @testset "install: new file + 2.1 entry, previous 1.0 entry closed, backup, log" begin
        v1_before = read(joinpath(reg, "registry_v2.json"))
        acc = joinpath(root, "acceptance.json"); C.write_json(acc, Dict("status" => "fitted"))
        r = install(cand, reg; valid_from=Date(2026, 12, 10), status="fitted", note="test", acceptance_path=acc,
            out_path=joinpath(root, "install.json"))
        @test r["action"] == "installed" && basename(r["profile_path"]) == "gopro_d3_A__hs_boost__20261210.json"
        @test C.read_json(joinpath(root, "install.json"))["entry"]["sha256"] == r["entry"]["sha256"]
        prof = r["profile_path"]
        @test isfile(prof) && C.sha256_file(cand) == cand_sha                       # the run output is never edited
        p = C.read_json(prof); c = C.read_json(cand)
        @test p["valid_from"] == "2026-12-10" && p["valid_until"] === nothing && p["install"]["status"] == "fitted"
        @test p["install"]["source"]["sha256"] == cand_sha && p["install"]["acceptance"]["sha256"] == C.sha256_file(acc)
        @test all(p[k] == c[k] for k in keys(c) if !(k in ("valid_from", "valid_until")))
        C.load_calibration_2(prof)
        v21 = C.read_json(joinpath(reg, "registry_v2_1.json"))
        @test v21["schema_version"] == "clicker-profile-registry/2.1" && length(v21["profiles"]) == 1
        e = only(v21["profiles"])
        @test all(haskey(e, k) for k in C.CLICKER_REGISTRY_V2_1_KEYS)
        @test e["sha256"] == C.sha256_file(prof) && e["status"] == "fitted" && e["reasons"] == [] && e["source_sha256"] == cand_sha
        # the only change to the 1.0 registry: Nov's valid_until
        old = C.JSON.parse(String(copy(v1_before))); new = C.read_json(joinpath(reg, "registry_v2.json"))
        @test new["profiles"][2]["valid_until"] == "2026-12-09"
        new["profiles"][2]["valid_until"] = nothing
        @test new == old
        backups = readdir(joinpath(reg, "registry_backups"); join=true)
        @test length(backups) == 1
        @test read(only(backups)) == v1_before
        L = C.JSON.parse.(loglines(reg))
        # T28/C01: the 1.0 entry is closed AFTER the new 2.1 entry (an interruption leaves an overlap, never a gap)
        @test [l["action"] for l in L] == ["install", "close_valid_until"] && L[2]["valid_until"] == "2026-12-09" && L[1]["file"] == basename(prof)
        @test isempty(C.registry_overlaps_v2_1(C.registry_entries_v2_1(reg)))
        # the 1.0 selection still works for the closed window, and the new profile is reachable by 2.1 selection
        @test basename(C.select_profile_v2("A"; eis_mode="HS Boost", zfov_deg=122.113, recording_date="2026-12-01",
            registry_path=joinpath(reg, "registry_v2.json")).path) == NOV
        if isdefined(C, :select_profile_v2_1)
            withenv("CLICKER_REGISTRY_V2" => reg) do
                s = C.select_profile_v2_1(; rig_id="gopro_d3_A", camera_identity=Dict("CASN" => T17_CASN), setting_id="hs_boost",
                    recording_date="2027-01-01")
                @test basename(s.path) == basename(prof)
            end
        end
    end

    @testset "idempotent; never replaces" begin
        snap = Dict(f => C.sha256_file(joinpath(reg, f)) for f in files(reg)); nlog = length(loglines(reg))
        r = install(cand, reg; valid_from="2026-12-10", status="fitted", acceptance_path=joinpath(root, "acceptance.json"))
        @test r["action"] == "already_installed" && occursin("already installed", r["message"])
        # the same candidate with another verdict is a new install: refused here (no campaign to supersede)
        @test occursin("never replaced", msg(() -> install(cand, reg; valid_from="2026-12-10", status="fitted")))
        other = joinpath(root, "other.json"); t17_rotated(cand, 0.5, other)
        @test occursin("never replaced", msg(() -> install(other, reg; valid_from="2026-12-10", status="fitted")))
        @test Dict(f => C.sha256_file(joinpath(reg, f)) for f in files(reg)) == snap && length(loglines(reg)) == nlog
    end

    @testset "a later provisional install closes the 2.1 entry; orphan names get __r2" begin
        other = joinpath(root, "later.json"); t17_rotated(cand, 0.7, other)
        r = install(other, reg; valid_from="2027-01-05", status="provisional", reasons=["The lens was measured on another camera."])
        @test r["action"] == "installed" && r["closed_entry"]["registry"] == joinpath(reg, "registry_v2_1.json")
        v21 = C.read_json(joinpath(reg, "registry_v2_1.json"))["profiles"]
        @test v21[1]["valid_until"] == "2027-01-04" && v21[2]["status"] == "provisional" && v21[2]["reasons"] == ["The lens was measured on another camera."]
        @test C.read_json(r["profile_path"])["install"]["reasons"] == ["The lens was measured on another camera."]
        @test occursin("PROVISIONAL", r["message"])
        orphan = joinpath(reg, "gopro_d3_A__hs_eis__20270201.json"); write(orphan, "{}"); osha = C.sha256_file(orphan)
        r = C.install_profile_v2_1(other; rig_id="gopro_d3_A", setting_id="hs_eis", camera_key=T17_CASN,
            setting_match=Dict("eis_mode" => "HS EIS"), valid_from="2027-02-01", status="fitted", registry=reg)
        @test basename(r["profile_path"]) == "gopro_d3_A__hs_eis__20270201__r2.json" && C.sha256_file(orphan) == osha
        @test r["closed_entry"] === nothing
        @test isempty(C.registry_overlaps_v2_1(C.registry_entries_v2_1(reg)))
        @test length(readdir(joinpath(reg, "registry_backups"))) == 3   # 1.0 once, 2.1 twice (T28/C01: close + new entry = one replace)
    end

    @testset "a name retired to archive/ is never reused" begin
        mkpath(joinpath(reg, "archive"))
        retired = joinpath(reg, "archive", "gopro_d3_A__off__20270301.json"); write(retired, "{}"); rsha = C.sha256_file(retired)
        r = C.install_profile_v2_1(cand; rig_id="gopro_d3_A", setting_id="off", camera_key=T17_CASN,
            setting_match=Dict("eis_mode" => "N/A"), valid_from="2027-03-01", status="fitted", registry=reg, dry_run=true)
        @test basename(r["profile_path"]) == "gopro_d3_A__off__20270301__r2.json" && C.sha256_file(retired) == rsha
    end

    @testset "same campaign again: supersede its own entry only" begin
        reg3 = scratch_registry(joinpath(root, "reg3"))
        c(n) = t17_rotated(cand, n, joinpath(root, "camp_$n.json"))
        r1 = install(cand, reg3; valid_from="2026-12-10", status="fitted", campaign="camp1")
        @test r1["action"] == "installed" && r1["entry"]["campaign"] == "camp1" && r1["closed_entry"]["file"] == NOV
        v1_after_first = read(joinpath(reg3, "registry_v2.json"))
        r2 = install(c(0.4), reg3; valid_from="2026-12-10", status="provisional", reasons=["A remount was declared."], campaign="camp1")
        @test r2["action"] == "installed" && basename(r2["profile_path"]) == "gopro_d3_A__hs_boost__20261210__r2.json"
        @test r2["superseded_entries"] == [basename(r1["profile_path"])] && r2["closed_entry"] === nothing
        @test occursin("no longer used", r2["message"])
        @test read(joinpath(reg3, "registry_v2.json")) == v1_after_first            # 1.0 entries are never superseded or re-closed
        v21 = C.read_json(joinpath(reg3, "registry_v2_1.json"))["profiles"]
        @test v21[1]["status"] == "superseded" && v21[1]["superseded_by"] == basename(r2["profile_path"]) && haskey(v21[1], "superseded_utc")
        @test C.sha256_file(r1["profile_path"]) == v21[1]["sha256"]                  # the superseded file is untouched
        @test C.read_json(r2["profile_path"])["install"]["supersedes"] == [basename(r1["profile_path"])]
        @test any(l -> C.JSON.parse(l)["action"] == "supersede", loglines(reg3))
        E = C.registry_entries_v2_1(reg3)
        @test isempty(C.registry_overlaps_v2_1(E)) && count(C.registry_entry_active_v2_1, E) == 3
        @test basename(C.previous_profile_v2_1(; rig_id="gopro_d3_A", setting_id="hs_boost", camera_key=T17_CASN, before="2027-01-10",
            registry=reg3)) == basename(r2["profile_path"])
        if isdefined(C, :select_profile_v2_1)
            s = C.select_profile_v2_1(; rig_id="gopro_d3_A", camera_identity=Dict("CASN" => T17_CASN), setting_id="hs_boost",
                recording_date="2027-01-01", registry_location=reg3)
            @test s.path == r2["profile_path"]
        end
        # another campaign, or no campaign, is refused; nothing is written
        snap = Dict(f => C.sha256_file(joinpath(reg3, f)) for f in files(reg3))
        m = msg(() -> install(c(0.6), reg3; valid_from="2026-12-10", status="fitted", campaign="camp2"))
        @test occursin("only a profile of the same campaign", m)
        @test occursin("names no campaign", msg(() -> install(c(0.6), reg3; valid_from="2026-12-10", status="fitted")))
        @test Dict(f => C.sha256_file(joinpath(reg3, f)) for f in files(reg3)) == snap
        # the same active candidate again is still a no-op; a superseded one comes back as a new revision
        @test install(c(0.4), reg3; valid_from="2026-12-10", status="provisional", reasons=["A remount was declared."], campaign="camp1")["action"] == "already_installed"
        r3 = install(cand, reg3; valid_from="2026-12-10", status="fitted", campaign="camp1")
        @test basename(r3["profile_path"]) == "gopro_d3_A__hs_boost__20261210__r3.json" && r3["superseded_entries"] == [basename(r2["profile_path"])]
        v21 = C.read_json(joinpath(reg3, "registry_v2_1.json"))["profiles"]
        @test [e["status"] for e in v21] == ["superseded", "superseded", "fitted"] && v21[1]["superseded_by"] == basename(r2["profile_path"])
        # a 1.0 entry with the same start date is never superseded, whatever the campaign
        reg4 = scratch_registry(joinpath(root, "reg4"))
        @test occursin("already has a profile valid on or after", msg(() -> install(cand, reg4; valid_from="2026-11-25", status="fitted", campaign="x")))
    end

    @testset "tools/run_clicker_fit_install_v2.jl: acceptance + install stages" begin
        reg2 = scratch_registry(joinpath(root, "reg2"))
        out = joinpath(root, "job"); t17_fit_dir(joinpath(out, "fit"); rotation_deg=0.5)
        for f in ("selection.json", "comparison.md"); write(joinpath(out, "fit", f), "{}"); end   # a finished fit is skipped
        session = mkpath(joinpath(root, "session"))
        cfg = Dict("schema_version" => "calibrate_rig/fit_install_config/1", "rig_id" => "gopro_d3_A", "setting_id" => "hs_boost",
            "campaign" => "test", "campaign_date" => "2026-12-10", "sessions" => [session], "lens_prior" => nothing,
            "out_dir" => out, "registry" => reg2)
        path = joinpath(root, "config.json"); C.write_json(path, cfg)
        log = run_fit_install(path)
        @test log["status"] == "done" && log["acceptance_status"] == "fitted"
        @test startswith(log["stages"]["fit"]["message"], "skipped")
        a = C.read_json(joinpath(out, "acceptance.json")); i = C.read_json(joinpath(out, "install.json"))
        @test a["rig_id"] == "gopro_d3_A" && basename(a["inputs"]["previous_profile"]["path"]) == NOV
        @test i["action"] == "installed" && i["status"] == "fitted" && i["closed_entry"]["file"] == NOV
        @test isfile(joinpath(out, "fit_install_log.json"))
        log = run_fit_install(path)                                    # rerun: nothing redone
        @test log["status"] == "done" && all(startswith(log["stages"][s]["message"], "skipped") for s in ("fit", "acceptance", "install"))
        # acceptance redone (a remount declared): the new verdict is installed and supersedes this campaign's entry
        first_file = basename(i["profile_path"])
        C.write_json(path, merge(cfg, Dict("redo" => ["acceptance"], "remount_declared" => true)))
        log = run_fit_install(path)
        @test log["status"] == "done" && occursin("acceptance redone", log["stages"]["acceptance"]["message"])
        @test occursin("replaces $first_file", log["stages"]["install"]["message"])
        a = C.read_json(joinpath(out, "acceptance.json")); i = C.read_json(joinpath(out, "install.json"))
        @test a["remount_declared"] && isfile(a["previous_acceptance"])
        @test basename(i["profile_path"]) == "gopro_d3_A__hs_boost__20261210__r2.json" && i["superseded_entries"] == [first_file]
        @test i["closed_entry"] === nothing                              # the 1.0 entry was closed once, by the first install
        @test length(filter(f -> startswith(f, "install.") && f != "install.json", readdir(out))) == 1   # the earlier record is kept
        v21 = C.read_json(joinpath(reg2, "registry_v2_1.json"))["profiles"]
        @test [e["status"] for e in v21] == ["superseded", "fitted"] && v21[1]["superseded_by"] == basename(i["profile_path"])
        @test isfile(joinpath(reg2, first_file)) && C.sha256_file(joinpath(reg2, first_file)) == v21[1]["sha256"]
        @test_throws PlainError fit_install_config(merge(cfg, Dict("redo" => ["fit"])), root)
        # install:false -> fit + acceptance only; plain errors are reported, not thrown
        cfg2 = merge(cfg, Dict("install" => false, "out_dir" => joinpath(root, "job2"), "sessions" => [session, session]))
        C.write_json(path, cfg2)
        log = run_fit_install(path)
        @test log["status"] == "failed" && occursin("listed twice", log["message"])     # T30c: several sessions are allowed, not twice the same
        cfg3 = merge(cfg, Dict("install" => false, "out_dir" => joinpath(root, "job3")))
        C.write_json(path, cfg3)
        log = run_fit_install(path)
        @test log["status"] == "failed" && occursin("No lens measurement", log["message"]) && log["stages"]["install"]["status"] == "not_requested"
    end
end
@test C.sha256_file(joinpath(CAL, "registry_v2.json")) == installed_before   # the installed registry was only read
end
