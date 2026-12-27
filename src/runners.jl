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

import JSON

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
  --skip-done           Skip the recordings whose results folder already holds a finished run with what is asked for now
                        (the methods, and --render, --click-features, --click-trains), e.g. to resume a stopped batch.
                        The calibration, sync and code used for it are not compared.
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

const RUNNER_FLAGS = ("dry-run", "mirror", "skip-done", "force-calibration", "render", "sync-refit", "click-features",
    "click-trains")
const RUNNER_VALUES = ("only", "skip-list", "methods")
const RUNNER_DEVICES = (:A, :B, :New, :Old)
# all methods (MULTITDOA_VARIANTS in run_multitdoa.jl), repeated here so that --skip-done needs no analysis code
const RUNNER_METHODS = ["Impulse1_minmax", "Impulse2_xcorrMaxEnergy", "Impulse3_envelopeFiltered", "Impulse4_xcorrMaxPeak",
    "Impulse5_gccPhatGuided", "Impulse6_srpPhat", "Impulse5g_gccPhatGuided-gated", "Impulse6g_srpPhat-gated"]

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

# the last folders of a path, from the session's group down: the same on computers that mount the data elsewhere
path_end(path) = last(split(path, ['/', '\\']; keepempty=false), 5)

"""
    why_not_done(folder, results_dir; methods=RUNNER_METHODS, render=false, click_features=false, click_trains=false)

`nothing` when `results_dir` holds a finished run of the recording `folder` with all that is asked for, else the reason
to run it, going by the calibration_used.json there.
"""
function why_not_done(folder, results_dir; methods=RUNNER_METHODS, render=false, click_features=false, click_trains=false)
    path = joinpath(results_dir, "calibration_used.json")
    isfile(path) || return "no results yet"
    used = try
        JSON.parsefile(path)
    catch err
        err isa InterruptException && rethrow()
        nothing
    end
    used isa AbstractDict || return "its calibration_used.json cannot be read"
    of = get(used, "folder", nothing)
    of isa AbstractString && path_end(of) == path_end(folder) ||
        return "the results there are of another recording and will be overwritten: $(something(of, "not named"))"
    status = get(used, "status", "none")
    status in ("completed", "completed_with_errors") || return "the last run did not finish (status: $status)"
    lacking = setdiff(methods, get(used, "methods", String[]))
    render && !haskey(used, "render") && push!(lacking, "the rendered video")          # written when the render worked
    clicks = haskey(used, "click_trains_error") ? Dict() : get(used, "click_trains", Dict())
    click_features && !haskey(clicks, "features_csv") && push!(lacking, "the click features")
    click_trains && !haskey(clicks, "trains") && push!(lacking, "the click trains")
    return isempty(lacking) ? nothing : "the finished run lacks " * join(lacking, ", ")
end

"""`notes` (with --skip-done): for each recording `why_not_done`'s answer."""
function print_plan(io, recordings, results, left_out, notes=nothing)
    for (k, (r, folder)) in enumerate(zip(recordings, results))
        println(io, rpad(r.device, 4), r.folder, "\n      -> ", joinpath(folder, basename(r.folder)))
        notes === nothing || println(io, "      ", notes[k] === nothing ? "skipped: already finished" : "runs: " * notes[k])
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

"""Warn about each device folder that has videos but no sound, and note it in the error log. The other recordings run."""
function warn_no_sound(left_out, log)
    for (folder, reason) in left_out
        reason == NO_RECORDER_FILES || continue
        @warn "Not analysed, $reason: $folder"
        mkpath(dirname(log))
        open(io -> println(io, "[", Libc.strftime("%Y-%m-%dT%H:%M:%S", time()), "] WARNING not analysed, ", reason, ": ", folder), log, "a")
    end
end

function main(args)
    any(in(("-h", "--help")), args) && (print(RUNNER_USAGE); return 0)
    local recordings, results, left_out, options, output
    try
        (input, output), options = parse_runner_args(args)
        haskey(options, "skip-list") && (SKIP_LIST[] = abspath(options["skip-list"]))
        devices = haskey(options, "only") ? parse_devices(options["only"]) : RUNNER_DEVICES
        recordings, results, left_out = plan_runs(input, output; devices, mirror=haskey(options, "mirror"))
        isempty(recordings) && !any(==(NO_RECORDER_FILES) ∘ last, left_out) && throw(ArgumentError("No recording was found in $input"))
        get!(ENV, "CLICKER_ERROR_LOG", joinpath(plain_path(output), "error.log"))      # read when the code is loaded
    catch err
        err isa ArgumentError || rethrow()
        println(stderr, "Error: ", err.msg, "\n(--help shows the options)")
        return 2
    end
    methods = haskey(options, "methods") ? (; methods=String.(comma_list(options["methods"]))) : (;)
    wanted = (; methods..., render=haskey(options, "render"), click_features=haskey(options, "click-features"),
        click_trains=haskey(options, "click-trains"))
    notes = haskey(options, "skip-done") ?
        [why_not_done(r.folder, joinpath(folder, basename(r.folder)); wanted...) for (r, folder) in zip(recordings, results)] :
        nothing
    print_plan(stdout, recordings, results, left_out, notes)
    flush(stdout)                       # in a log file the plan stands before the run's messages
    todo = notes === nothing ? eachindex(recordings) : findall(!isnothing, notes)
    skipped = length(recordings) - length(todo)
    skipped_text = notes === nothing ? "" : ", $skipped skipped (already finished)"
    if haskey(options, "dry-run")
        notes === nothing || println("\n", length(todo), " of ", length(recordings), " recordings would run", skipped_text)
        return 0
    end

    warn_no_sound(left_out, joinpath(plain_path(output), "error.log"))
    failed = Pair{String,String}[]
    if !isempty(todo)
        load_pipeline()
        failed = Base.invokelatest(run_recordings, recordings[todo], results[todo]; wanted...,
            force_calibration=haskey(options, "force-calibration"), sync_refit=haskey(options, "sync-refit"))
    end
    println("\n", length(todo) - length(failed), " of ", length(todo), " recordings processed", skipped_text)
    for (folder, reason) in failed
        println("  failed: ", folder, ": ", reason)
    end
    return isempty(failed) ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
