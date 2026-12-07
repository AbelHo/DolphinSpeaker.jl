# The INSTALLED registries (registry_v2.json 1.0 + registry_v2_1.json 2.1), tolerant of added profiles (T17):
# every listed entry's file exists, matches its sha256 and loads; no two ACTIVE entries of the same rig + setting +
# camera overlap in time; superseded entries point to a listed entry; and selection on a date inside each active window
# returns exactly that entry (superseded entries are never selected). No fixed profile count.
# The same checks also run on a scratch copy holding a superseded entry. Ignores CLICKER_REGISTRY_V2.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_registry_installed.jl
using Test, Dates
include(joinpath(@__DIR__, "t17_test_helpers.jl"))

"""Every registry rule on the registry directory `dir`."""
function check_registry_dir(dir)
    C = ClickerCalibration
    E = withenv(() -> C.registry_entries_v2_1(dir), "CLICKER_REGISTRY_V2" => nothing)
    @test !isempty(E)
    @test length(unique(x.path for x in E)) == length(E)          # one entry per file
    listed = Set(basename(x.path) for x in E)
    for f in readdir(dir)
        # every profile file next to the registries is listed (v1 profiles clicker_<date>_<dev>.json are the legacy ones)
        endswith(f, ".json") && !startswith(f, "registry") && (endswith(f, "_v2.json") || occursin("__", f)) && @test f in listed
    end
    for x in E
        @testset "$(basename(x.path))" begin
            @test isfile(x.path)
            @test C.sha256_file(x.path) == x.lifted["sha256"]
            p = C.read_json(x.path)
            if string(p["schema_version"]) == "clicker-physical-calibration/2.1"
                isdefined(C, :load_calibration_2_1) && C.load_calibration_2_1(x.path)
            else
                C.load_calibration_2(x.path)
            end
            @test x.lifted["status"] in ("fitted", "provisional", "superseded")
            # a superseded entry (its campaign was installed again) points to a listed entry of the same rig and setting
            if x.lifted["status"] == "superseded"
                @test x.origin == :v2_1 && any(y -> y.lifted["file"] == x.lifted["superseded_by"] && y.lifted["rig_id"] == x.lifted["rig_id"] &&
                    y.lifted["setting_id"] == x.lifted["setting_id"], E)
            end
            x.origin == :v2_1 && x.lifted["status"] == "provisional" && @test !isempty(x.lifted["reasons"])
            x.origin == :v2_1 && @test p["valid_from"] == x.lifted["valid_from"] && p["valid_until"] === nothing   # the file keeps its install-time window
        end
    end
    @test isempty(C.registry_overlaps_v2_1(E))
    @testset "selection is unique inside every window; superseded entries are never selected" begin
        for x in E
            e = x.lifted
            day = something(C._v2_registry_edge(e["valid_from"]), C._v2_registry_edge(e["valid_until"]), Some(Date(2026, 1, 1)))
            if x.origin == :v1
                s = C.select_profile_v2(x.entry["device"]; eis_mode=x.entry["eis_mode"], zfov_deg=x.entry["zfov_deg"],
                    casn=x.entry["CASN"], recording_date=day, registry_path=joinpath(dir, "registry_v2.json"))
                # a later 2.1 install closes the 1.0 window, so the 1.0 selection still finds this entry inside it
                @test s.path == x.path
            end
            if isdefined(C, :select_profile_v2_1)
                s = C.select_profile_v2_1(; rig_id=e["rig_id"], camera_identity=Dict("CASN" => e["camera_key"]), setting_id=e["setting_id"],
                    recording_date=day, registry_location=dir)
                @test (s.path == x.path) == C.registry_entry_active_v2_1(x)
            end
        end
    end
    return E
end

@testset "registries (any number of profiles)" begin
C = ClickerCalibration
CAL = joinpath(V2_REPO_ROOT, "src", "clicker_calibration", "calibrations")
@testset "installed" begin
    check_registry_dir(CAL)
end
@testset "scratch copy with a superseded entry" begin
    v2_scratch() do root
        dir = mkpath(joinpath(root, "reg"))
        for f in readdir(CAL)
            (f == "registry_v2.json" || f == "registry_v2_1.json" || (endswith(f, ".json") && (endswith(f, "_v2.json") || occursin("__", f)))) &&
                cp(joinpath(CAL, f), joinpath(dir, f))
        end
        # retired (superseded) profiles live in archive/; their entries name archive/<file>
        isdir(joinpath(CAL, "archive")) && cp(joinpath(CAL, "archive"), joinpath(dir, "archive"))
        # the installed registry may already hold superseded entries (real re-installs): count relative to it
        inactive0 = count(x -> !C.registry_entry_active_v2_1(x), check_registry_dir(dir))
        cand = joinpath(t17_fit_dir(joinpath(root, "fit")), "calibration_v2.json")
        kw = (rig_id="gopro_d3_A", setting_id="hs_boost", camera_key=T17_CASN, setting_match=Dict("eis_mode" => "HS Boost", "zfov_deg" => 122.113),
            valid_from="2030-01-10", campaign="check", registry=dir)
        C.install_profile_v2_1(cand; status="fitted", kw...)
        C.install_profile_v2_1(t17_rotated(cand, 0.3, joinpath(root, "second.json")); status="provisional", reasons=["re-run"], kw...)
        E = check_registry_dir(dir)
        @test count(x -> !C.registry_entry_active_v2_1(x), E) == inactive0 + 1
    end
end
end
