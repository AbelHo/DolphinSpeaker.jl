# Tests of the recording search (src/recording_folders.jl) and the runner's arguments and plan (src/runners.jl), on
# empty files in the folder layouts of the calf data. No packages, a few seconds:
#   julia --startup-file=no test/test_recording_folders.jl
using Test
include(joinpath(@__DIR__, "..", "src", "runners.jl"))

function make_files(root, paths...)
    for path in paths
        mkpath(dirname(joinpath(root, path)))
        touch(joinpath(root, path))
    end
    return realpath(root)
end

found(root) = Dict(relpath(r.folder, root) => r.device for r in find_recordings(root).recordings)

const OLD = ["20261221_16.05.52_log.mkv", "20261221_16.05.52_log._1.mat", "20261221_16.05.52_log._2.mat"]
const GOPRO = ["GH012176.MP4", "GH022176.MP4", "261223_001_0001.WAV"]

@testset "recording folders and runner" begin
    @testset "old device: every folder name in use" begin
        for name in ("Old_device", "Old device", "Old _device", "Old_Device", "Old_acoustics", "Old_device ",
                "Old_recorder", "Acoustic", "Acoustics ", "Acousrics", "Session", "Raw")
            root = make_files(mktempdir(), joinpath.("Acoustics", name, OLD)...)
            @test found(root) == Dict(joinpath("Acoustics", name) => :Old)
        end
        @test found(make_files(mktempdir(), joinpath.("Acoustics", OLD)...)) == Dict("Acoustics" => :Old)
        root = make_files(mktempdir(), OLD...)
        @test only(find_recordings(root).recordings) == Recording(root, :Old)
    end

    @testset "GoPro rigs" begin
        root = make_files(mktempdir(), joinpath.("s1/New_device/A", GOPRO)..., joinpath.("s2/New_device_B", GOPRO)...,
            joinpath.("s3/New_device", GOPRO)..., "s4/New_device/GoPro/01.mp4", "s4/New_device/Recorder/251126_001_0001.WAV",
            "s5/Acoustics/GoPro/01.mp4", "s5/Acoustics/Recording/251126_001_0001.WAV", "s5/Acoustics/Drone/DJI_0027.MP4")
        @test found(root) == Dict("s1/New_device/A" => :A, "s2/New_device_B" => :B, "s3/New_device" => :New,
            "s4/New_device" => :New, "s5/Acoustics" => :New)
        @test basename.(recording_files(joinpath(root, "s4/New_device"))) == ["01.mp4", "251126_001_0001.WAV"]
        @test basename.(recording_files(joinpath(root, "s5/Acoustics"))) == ["01.mp4", "251126_001_0001.WAV"]   # no drone video
    end

    @testset "skip list" begin
        taps = ["UW_taptest", "UW taptest", "UWtaptest", "UW_Taptest", "UW_tapest", "UW_test", "Tap_test", "Annotation",
            "UW tap test", "Tap-test", "Tap_test_0011", "UW_clicktest", "Tap_wire_Test", "Acoustics calibration", "Overlaid"]
        root = make_files(mktempdir(), joinpath.("Old_device", OLD)..., "Old_device/20261221_overlaid.mkv",
            (joinpath("Old_device", t, f) for t in taps for f in OLD)..., "Old_device/.DS_Store", "Old_device/._x.mkv")
        r = find_recordings(root)
        @test found(root) == Dict("Old_device" => :Old)
        @test Set(basename.(first.(r.left_out))) == Set([taps; "20261221_overlaid.mkv"])
        @test sort(basename.(recording_files(joinpath(root, "Old_device")))) == sort(OLD)

        own = joinpath(root, "own.txt"); write(own, "# mine\n\nannotation*\n")
        @test length(find_recordings(root; skip=load_skip_list(own)).recordings) == length(taps)   # the tap tests too
        @test is_skipped("a.b", load_skip_list(own)) == false
        write(own, "a.b\n"); @test is_skipped("A_.B", load_skip_list(own)) && !is_skipped("axb", load_skip_list(own))
        @test_throws ArgumentError load_skip_list(joinpath(root, "missing.txt"))
        # the names above the input are not checked: a tap test runs when it is the input
        @test only(find_recordings(joinpath(root, "Old_device", "Tap_test")).recordings).device == :Old
    end

    @testset "copies and other cameras next to the .mkv videos" begin
        root = make_files(mktempdir(), joinpath.("Acoustics", [OLD; "20261221_16.05.52_log.mp4"; "GoPro.mp4";
            "20261221_16.05.52_log_overlaid_t9_d200.mkv_normalized-audio.mp4"])...)
        @test found(root) == Dict("Acoustics" => :Old)
        @test sort(basename.(recording_files(joinpath(root, "Acoustics")))) == sort(OLD)
    end

    @testset "incomplete folders are reported" begin
        root = make_files(mktempdir(), "s/Old_device/" .* OLD[2:3]..., "s/Drone/DJI_0027.MP4")
        r = find_recordings(root)
        @test isempty(r.recordings) && r.left_out == [joinpath(root, "s/Old_device") => "recorder files but no video"]
    end

    @testset "results folders" begin
        a, b = "Coop/TT-shape/7males/04. 23_12_2026/Acoustics", "Coop/Two-ways/Single/An,Gr/1. 21_08_2026/Acoustics"
        root = make_files(mktempdir(), joinpath.(a, "New_device/A", GOPRO)..., joinpath.(a, "Old_device", OLD)...,
            joinpath.(b, "Old device", OLD)...)
        base(input; kw...) = (p = plan_runs(input, "/out"; kw...); relpath.(p[2], "/out"))
        @test base(joinpath(root, a)) == [".", "."]                                   # one session: as before
        @test base(joinpath(root, "Coop/TT-shape")) == [".", "."]
        flat = "TT-shape-7males-04. 23_12_2026-Acoustics"
        @test base(joinpath(root, "Coop")) == [flat, flat, "Two-ways-Single-An,Gr-1. 21_08_2026-Acoustics"]
        @test base(root; mirror=true) == [joinpath(a, "New_device"), a, b]
        @test base(root; devices=[:Old]) == ["Coop-" * flat, "Coop-Two-ways-Single-An,Gr-1. 21_08_2026-Acoustics"]
        @test base(joinpath(root, a, "Old_device")) == ["."]
        @test base(joinpath(root, a, "New_device") * "/") == ["."]
    end

    @testset "refusals" begin
        root = make_files(mktempdir(), joinpath.("s", "Old_device", OLD)...)
        @test_throws "inside the input" plan_runs(root, joinpath(root, "results"))
        @test_throws "inside the input" plan_runs(root * "/", root)
        link = joinpath(mktempdir(), "link"); symlink(root, link)
        @test_throws "inside the input" plan_runs(root, joinpath(link, "new", "results"))
        @test plan_runs(root, root * "_results")[2] == [root * "_results"]             # a sibling with the same start
        @test_throws "does not exist" plan_runs(joinpath(root, "nothing"), "/out")
        clash = make_files(mktempdir(), joinpath.("s/A", GOPRO)..., joinpath.("s/New_device/A", GOPRO)...)
        @test_throws "Two recordings" plan_runs(clash, "/out")
        @test length(plan_runs(clash, "/out"; mirror=true)[1]) == 2
    end

    @testset "arguments" begin
        folders, options = parse_runner_args(["in", "--only", "a,Old", "out", "--render", "--methods=Impulse1_minmax"])
        @test folders == ["in", "out"] && options == Dict("only" => "a,Old", "render" => true, "methods" => "Impulse1_minmax")
        @test parse_devices("a, old") == [:A, :Old]
        for bad in (["in"], ["in", "out", "--what"], ["in", "out", "--only"], ["in", "out", "--render=yes"])
            @test_throws ArgumentError parse_runner_args(bad)
        end
        @test_throws ArgumentError parse_devices("C"); @test_throws ArgumentError parse_devices(",")
        root = make_files(mktempdir(), joinpath.("s", "Old_device", OLD)...); out = joinpath(mktempdir(), "out")
        quiet(args) = redirect_stdio(() -> main(args); stdout=devnull, stderr=devnull)
        @test quiet([root, out, "--dry-run"]) == 0 && !ispath(out)                    # a dry run writes nothing
        @test quiet([root, out, "--dry-run", "--only=A"]) == 2 && quiet(["--help"]) == 0 && quiet([root]) == 2
    end
end
