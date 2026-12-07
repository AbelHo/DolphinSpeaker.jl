# The v2 calibration test suite: synthetic data and committed fixtures only, plus the v1 preset test (v1 unchanged).
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/runtests_v2.jl [name ...]
# Optional names (e.g. `fit session`) run only the files whose name contains one of them.
# Needs ffmpeg/ffprobe and the repo .venv (prepare v2). Scratch and the test error log go to
# calibration_runs/test_v2_scratch/ (git-ignored). Data-dependent checks: data/runtests_v2_data.jl.
using Test
include(joinpath(@__DIR__,"v2_common.jl"))
include(joinpath(V2_REPO_ROOT,"src","clicker_calibration","ClickerCalibration.jl"))

# (file, share): share=true reuses the module loaded above, to compile it once. The other files load their own
# copy (test_prepare_v2) or go through the legacy include chain, which loads the module itself (runner).
const V2_TEST_FILES=[
    ("test_v2_lens.jl",true),
    ("test_v2_calibration.jl",true),
    ("test_v2_selection.jl",true),
    ("test_v2_fit.jl",true),
    ("test_v2_eis.jl",true),
    ("test_v2_session.jl",true),
    ("test_v2_folder_sync.jl",true),
    ("test_v2_detection_pixels.jl",false),
    ("test_v2_runner.jl",false),
    ("test_image_circle.jl",true),
    ("test_sound_speed.jl",false),
    ("test_profile_registry.jl",true),
    ("test_prepare_v2.jl",false),
    ("test_presets.jl",true),        # v1 presets: unchanged behaviour
    ("test_v2_acceptance.jl",true),
    ("test_v2_install.jl",true),
    ("test_v2_pixel_status.jl",true),
    ("test_v2_registry_installed.jl",true),
    ("test_v2_1_array.jl",true),     # T20 generic array model
    ("test_v2_1_profile.jl",true),   # T20 schema 2.1 + registry 2.1
    ("test_v2_1_fit.jl",true),       # T20 generic fit entry (synthetic tetra/penta/D3)
    ("test_t28_fixes.jl",true),      # T28 review fixes: registry transaction, resume checks, acceptance evidence
    ("test_t29_generic.jl",true),    # T29 generic rigs: generic protocol/fit/gate, identity, sound speed, sync tone, per-recording sync
    ("test_t29_v4.jl",true),         # T29 v4: matched-filter sync bursts, picture lag, generic-4 protocol and lag estimate
    ("test_t30_cross_prior.jl",true), # T30b: cross-check window for camera clock offsets > 2 s
    ("test_t30_merge.jl",true),      # T30c: merged multi-session fit, runner with several sessions
    ("test_t30_focal_bounds.jl",true), # T30e: M1 focal bounds when the image circle clips the frame edge
]

"""Include `path` in a fresh module, so that globals and constants of the test files cannot collide."""
function v2_include_isolated(path,share)
    name=Symbol("V2Test_",replace(basename(path),".jl"=>""))
    m=Core.eval(Main,:(module $name end))
    share && Core.eval(m,:(const ClickerCalibration=$ClickerCalibration))
    Base.include(m,path)
end

selected=isempty(ARGS) ? V2_TEST_FILES : filter(f->any(a->occursin(a,f[1]),ARGS),V2_TEST_FILES)
isempty(selected) && error("no test file matches $(ARGS)")
durations=Pair{String,Float64}[]
started=time()
try
    @testset verbose=true "clicker calibration v2" begin
        for (file,share) in selected
            t=time()
            @testset "$file" begin
                v2_include_isolated(joinpath(@__DIR__,file),share)
            end
            push!(durations,file=>time()-t)
        end
    end
finally
    println("\nSeconds per file:")
    foreach(d->println("  ",rpad(d.first,32),round(d.second;digits=1)),durations)
    println("Total: ",round(time()-started;digits=1)," s (",length(durations),"/",length(selected)," files ran)")
end
