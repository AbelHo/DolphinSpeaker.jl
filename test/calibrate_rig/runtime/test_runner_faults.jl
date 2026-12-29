# test-minutes: 2
# test-memory: 4
# What the runner does when a part of a recording fails (src/run_multitdoa_2.jl, src/problem_log.jl): the part is skipped
# and written to error.md, the rest is made. Parts of the runner are replaced by functions that fail.
#   julia --project=. --startup-file=no --threads=auto test/calibrate_rig/runtime/test_runner_faults.jl
using Test
const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SCRATCH = mktempdir()
cd(joinpath(REPO, "src"))
include(joinpath(REPO, "src", "run_example.jl"))
cd(REPO)
include(joinpath(REPO, "src", "run_multitdoa_2.jl"))
_ensure_clicker_module()
const CC = ClickerCalibration
include(joinpath(@__DIR__, "synthetic_session.jl"))

@testset "what fails is skipped and logged, the rest is made (2026-12-29)" begin
    folder = make_folder(joinpath(SCRATCH, "rec_faults"), P3); whole = joinpath(folder, "rec_0001.wav")      # in two files
    parts = [joinpath(folder, "part_000$k.wav") for k in 1:2]
    ff_run("-i", whole, "-t", "18", "-c", "copy", parts[1]); ff_run("-ss", "18", "-i", whole, "-c", "copy", parts[2]); rm(whole)
    rig3 = joinpath(SCRATCH, "rig3.json"); CC.write_json(rig3, rig_of("synthetic_tri", P3))
    registry = joinpath(SCRATCH, "registry3"); install_profile(registry, CC.validate_rig(rig_of("synthetic_tri", P3)))
    go(res; kw...) = (rm(res; recursive=true, force=true); set_rig_calibration!(rig3; registry_location=registry);
        run_contiguous_folders_multitdoa_2(folder; res_dir=res, methods=["Impulse1_minmax"], chunk_s=nothing, kw...))
    log_of(res, file) = (p = joinpath(res, file); isfile(p) ? read(p, String) : "")
    function replace_with(name, f)
        old = getfield(Main, name)
        foreach(Base.delete_method, [collect(methods(old)); collect(methods(Core.kwcall, Tuple{Any,typeof(old),Vararg}))])
        Core.eval(Main, :($name(args...; kwargs...) = $f(args...; kwargs...)))
    end

    res = joinpath(SCRATCH, "faults_none")
    @test go(res).calibration_used["status"] == "completed" && !isfile(joinpath(res, "error.md"))
    routine = filter(startswith("### "), split(log_of(res, "warning.md"), '\n'))
    @test all(l -> occursin(r"profile|calibration|lens", l), routine)                 # only about the made-up calibration

    calls = Ref(0)                                                                    # the second sound file fails, and two extra steps
    replace_with(:_mt2_trains, (_, clicks) -> (calls[] += 1) == 2 ? error("odd sound") : (zeros(Int, length(clicks)), zeros(Int, length(clicks))))
    replace_with(:_mt2_render_2, (args...; kwargs...) -> error("no video today"))
    replace_with(:clicktrains_for_results_2, (args...; kwargs...) -> error("no trains today"))
    res = joinpath(SCRATCH, "faults_all")
    out = Base.invokelatest(go, res; render=true, click_trains=true); used = out.calibration_used; text = log_of(res, "error.md")
    @test used["status"] == "completed_with_errors" && used["render_error"] == "no video today" && used["click_trains_error"] == "no trains today"
    @test used["file_errors"] == Dict("part_0002.wav" => "odd sound") && CC.nrow(read_csv(joinpath(out.res_dir2, "Impulse1_minmax_status.csv"))) > 50
    @test [m[1] for m in eachmatch(r"### \d\. Skipped: ([^\n]*)", text)] == ["this sound file", "the click trains", "the rendered video"]
    @test all(part -> occursin(part, text), ("odd sound", "part_0002.wav`", "no trains today", "no video today")) && filter(startswith("### "), split(log_of(res, "warning.md"), '\n')) == routine

    replace_with(:_mt2_trains, (args...) -> throw(InterruptException()))              # Ctrl-C ends it
    res = joinpath(SCRATCH, "faults_stop")
    err = try Base.invokelatest(go, res) catch err; err end
    @test root_error(err) isa InterruptException && !isfile(joinpath(res, "error.md"))
    clear_rig_calibration!()
end
