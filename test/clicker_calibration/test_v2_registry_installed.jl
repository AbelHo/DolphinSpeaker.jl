# The INSTALLED registries (registry_v2.json 1.0 + registry_v2_1.json 2.1), tolerant of added profiles (T17):
# every listed entry's file exists, matches its sha256 and loads; no two entries of the same rig + setting + camera
# overlap in time; and selection on a date inside each window returns exactly that entry. No fixed profile count.
# Reads the installed registry only (ignores CLICKER_REGISTRY_V2).
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_registry_installed.jl
using Test, Dates
include(joinpath(@__DIR__, "t17_test_helpers.jl"))

@testset "installed registries (any number of profiles)" begin
C = ClickerCalibration
CAL = joinpath(V2_REPO_ROOT, "src", "clicker_calibration", "calibrations")
E = withenv(() -> C.registry_entries_v2_1(CAL), "CLICKER_REGISTRY_V2" => nothing)
@test !isempty(E)
@test length(unique(x.path for x in E)) == length(E)          # one entry per file
listed = Set(basename(x.path) for x in E)
for f in readdir(CAL)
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
        @test x.lifted["status"] in ("fitted", "provisional")
        x.origin == :v2_1 && x.lifted["status"] == "provisional" && @test !isempty(x.lifted["reasons"])
        x.origin == :v2_1 && @test p["valid_from"] == x.lifted["valid_from"] && p["valid_until"] === nothing   # the file keeps its install-time window
    end
end
@test isempty(C.registry_overlaps_v2_1(E))

@testset "selection is unique inside every window" begin
    for x in E
        e = x.lifted
        day = something(C._v2_registry_edge(e["valid_from"]), C._v2_registry_edge(e["valid_until"]), Some(Date(2026, 1, 1)))
        if x.origin == :v1
            s = C.select_profile_v2(x.entry["device"]; eis_mode=x.entry["eis_mode"], zfov_deg=x.entry["zfov_deg"],
                casn=x.entry["CASN"], recording_date=day, registry_path=joinpath(CAL, "registry_v2.json"))
            # a later 2.1 install closes the 1.0 window, so the 1.0 selection still finds this entry inside it
            @test s.path == x.path
        end
        if isdefined(C, :select_profile_v2_1)
            s = C.select_profile_v2_1(; rig_id=e["rig_id"], camera_identity=Dict("CASN" => e["camera_key"]), setting_id=e["setting_id"],
                recording_date=day, registry_location=CAL)
            @test s.path == x.path
        end
    end
end
end
