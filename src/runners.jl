#!/usr/bin/env julia
# Runs run_contiguous_folders_multitdoa_2 on every recording of a session, or of a folder with many sessions.
#
#   julia --project=. --threads=auto src/runners.jl <input folder> <output folder> [options]      (--help lists them)
#
# or in a REPL:
#
#   include("src/runners.jl")
#   load_pipeline()
#   run_recordings(plan_runs(input, output)...; render=true)
#
# The input folder is only read. Everything is written below the output folder, the error log and temporary files too.

isdefined(@__MODULE__, :find_recordings) || include(joinpath(@__DIR__, "recording_folders.jl"))

const RUNNER_USAGE = """
Usage: julia --project=. --threads=auto src/runners.jl <input folder> <output folder> [options]

  <input folder>    A session folder, or any folder above it. The recordings of the GoPro rigs (New_device, A, B)
                    and of the old device are found by their files, whatever the folders are called.
  <output folder>   Where the results go; not inside the input folder.
                      one session:       <output>/<device folder>
                      several sessions:  <output>/<session path joined with "-">/<device folder>

Options:
  --dry-run             Show what would run and what is left out, then stop.
  --only=A,B,New,Old    Only these devices. New: a GoPro folder not named A or B (its rig is read from the camera).
  --mirror              Repeat the folders of the input below the output folder.
  --skip-list=FILE      Names of folders and files to leave out (default: config/skip_recordings.txt).
  --methods=M1,M2       Only these methods, e.g. Impulse1_minmax,Impulse6_srpPhat (default: all).
  --force-calibration   Use the nearest calibration for recordings that no calibration is valid for, e.g. the old device
                        before 2023-10-06. The directions can then be wrong; the results record that it was forced.
  --render              Also make the video with the detections drawn on it.
  --sync-refit          Fit the video/sound sync again instead of reusing the one in the results folder.
  --click-features      Also write the click feature table.
  --click-trains        Also write the click trains (includes --click-features).
  -h, --help            Show this help.

Exit status: 0 = every recording was processed, 1 = at least one failed (the others still run), 2 = wrong arguments or
nothing to run.
"""

const RUNNER_FLAGS = ("dry-run", "mirror", "force-calibration", "render", "sync-refit", "click-features", "click-trains")
const RUNNER_VALUES = ("only", "skip-list", "methods")
const RUNNER_DEVICES = (:A, :B, :New, :Old)

"""The folder arguments and a Dict of the options (`true` for a flag, the text for an option with a value)."""
function parse_runner_args(args)
    folders = String[]; options = Dict{String,Any}()
    rest = collect(String, args)
    while !isempty(rest)
        arg = popfirst!(rest)
        if !startswith(arg, "--")
            push!(folders, arg)
            continue
        end
        name, value... = split(chopprefix(arg, "--"), '='; limit=2)
        if name in RUNNER_FLAGS && isempty(value)
            options[name] = true
        elseif name in RUNNER_VALUES
            isempty(value) && isempty(rest) && throw(ArgumentError("--$name needs a value"))
            options[name] = String(isempty(value) ? popfirst!(rest) : only(value))
        else
            throw(ArgumentError("Unknown option: $arg"))
        end
    end
    length(folders) == 2 || throw(ArgumentError("Give two folders, <input folder> and <output folder> (got $(length(folders)))"))
    return folders, options
end

comma_list(text) = filter(!isempty, strip.(split(text, ',')))

"""The devices named in `--only`."""
function parse_devices(text)
    devices = [findfirst(d -> lowercase(string(d)) == lowercase(name), RUNNER_DEVICES) for name in comma_list(text)]
    (isempty(devices) || any(isnothing, devices)) &&
        throw(ArgumentError("--only takes devices from $(join(RUNNER_DEVICES, ", ")), not \"$text\""))
    return [RUNNER_DEVICES[i] for i in devices]
end

"""
    plan_runs(input, output; devices=RUNNER_DEVICES, mirror=false) -> (recordings, results, left_out)

The recordings below `input` and the results base folder of each. Nothing is written. Stops when `output` lies inside
`input` or two recordings would write to the same results folder.
"""
function plan_runs(input, output; devices=RUNNER_DEVICES, mirror=false)
    isdir(input) || throw(ArgumentError("The input folder does not exist: $input"))
    isfile(output) && throw(ArgumentError("The output is a file, not a folder: $output"))
    input, output = plain_path(input), plain_path(output)
    startswith(joinpath(output, ""), joinpath(input, "")) &&
        throw(ArgumentError("The output folder must not be inside the input folder: $output"))
    found = find_recordings(input)
    results = results_folders(found.recordings, input, output; mirror)
    targets = [joinpath(folder, basename(r.folder)) for (r, folder) in zip(found.recordings, results)]
    chosen = findall(r -> r.device in devices, found.recordings)
    for i in chosen, j in chosen
        i < j && targets[i] == targets[j] && throw(ArgumentError("Two recordings would write to $(targets[i]): " *
            "$(found.recordings[i].folder) and $(found.recordings[j].folder). Use --mirror."))
    end
    return found.recordings[chosen], results[chosen], found.left_out
end

"""An absolute path without links or a final `/`; the part that does not exist yet is kept as it is."""
function plain_path(path)
    path = rstrip(abspath(path), '/')
    isempty(path) && return "/"
    ispath(path) && return realpath(path)
    return joinpath(plain_path(dirname(path)), basename(path))
end

function print_plan(io, recordings, results, left_out)
    for (r, folder) in zip(recordings, results)
        println(io, rpad(r.device, 4), r.folder, "\n      -> ", joinpath(folder, basename(r.folder)))
    end
    isempty(left_out) || println(io, "\nLeft out:")
    for (path, reason) in left_out
        println(io, "    ", path, " (", reason, ")")
    end
end

"""Load the analysis code (about a minute the first time)."""
function load_pipeline()
    isdefined(@__MODULE__, :run_contiguous_folders_multitdoa_2) && return nothing
    include(joinpath(@__DIR__, "run_example.jl"))
    include(joinpath(@__DIR__, "run_multitdoa_2.jl"))
    Base.invokelatest(() -> _ensure_clicker_module())
    return nothing
end

"""The rig of a recording. A GoPro folder not named A or B is recognised by its camera's serial number."""
function rig_of(recording)
    recording.device === :Old && return joinpath(@__DIR__, "..", "rigs", "calf_hk_old.json")
    recording.device === :New || return recording.device
    rig, camera = _rs21_rig_of(recording.folder, ())
    @info "Camera $camera belongs to rig $(rig["rig_id"])"
    return rig
end

"""
    run_recordings(recordings, results, left_out=[]; force_calibration=false, kwargs...) -> Vector{Pair{String,String}}

Runs the recordings one after the other, each with its rig and the calibration that fits it (`force_calibration`: the
nearest one when none is valid); `kwargs` go to `run_contiguous_folders_multitdoa_2`. One that fails does not stop the
others. Returns the failed ones, `folder => error`. `left_out` is only there to take the result of `plan_runs` as it is.
"""
function run_recordings(recordings, results, left_out=Pair{String,String}[]; force_calibration=false, kwargs...)
    failed = Pair{String,String}[]
    for (k, (recording, res_dir)) in enumerate(zip(recordings, results))
        @info "Recording $k of $(length(recordings)), device $(recording.device): $(recording.folder)"
        try
            mkpath(res_dir)
            set_rig_calibration!(rig_of(recording); force=force_calibration)
            result = cd(res_dir) do                 # savejld writes its file in the working folder first
                run_contiguous_folders_multitdoa_2(recording.folder; res_dir, kwargs...)
            end
            print_result(result)
        catch err
            err isa InterruptException && rethrow()
            @error "Failed: $(recording.folder)" exception=(err, catch_backtrace())
            push!(failed, recording.folder => first(split(sprint(showerror, err), '\n')))
        finally
            clear_rig_calibration!()
        end
    end
    return failed
end

"""The calibration a finished recording used, and the files that were left out."""
function print_result(result)
    used = result.calibration_used
    println("\n", used["status"], ": ", result.res_dir2, "\n  calibration ", basename(used["calibration_path"]),
        " (setting ", used["setting_id"], ", ", used["fit_status"], ", valid from ", used["valid_from"], " to ",
        something(used["valid_until"], "now"), ")")
    for (name, reason) in get(used, "file_errors", Dict())
        println("  not analysed: ", name, ": ", reason)
    end
end

function main(args)
    any(in(("-h", "--help")), args) && (print(RUNNER_USAGE); return 0)
    local recordings, results, left_out, options
    try
        (input, output), options = parse_runner_args(args)
        haskey(options, "skip-list") && (SKIP_LIST[] = abspath(options["skip-list"]))
        devices = haskey(options, "only") ? parse_devices(options["only"]) : RUNNER_DEVICES
        recordings, results, left_out = plan_runs(input, output; devices, mirror=haskey(options, "mirror"))
        isempty(recordings) && throw(ArgumentError("No recording was found in $input"))
        get!(ENV, "CLICKER_ERROR_LOG", joinpath(plain_path(output), "error.log"))      # read when the code is loaded
    catch err
        err isa ArgumentError || rethrow()
        println(stderr, "Error: ", err.msg, "\n(--help shows the options)")
        return 2
    end
    print_plan(stdout, recordings, results, left_out)
    haskey(options, "dry-run") && return 0

    load_pipeline()
    methods = haskey(options, "methods") ? (; methods=String.(comma_list(options["methods"]))) : (;)
    failed = Base.invokelatest(run_recordings, recordings, results; methods...,
        force_calibration=haskey(options, "force-calibration"), render=haskey(options, "render"), sync_refit=haskey(options, "sync-refit"), click_features=haskey(options, "click-features"),
        click_trains=haskey(options, "click-trains"))
    println("\n", length(recordings) - length(failed), " of ", length(recordings), " recordings processed")
    for (folder, reason) in failed
        println("  failed: ", folder, ": ", reason)
    end
    return isempty(failed) ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
