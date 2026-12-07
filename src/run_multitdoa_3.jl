# Example: process whole recording folders with the calibrated multi-TDOA runner for rigs A, B and the old device.
#
# Each rig is set ONCE with set_rig_calibration!(rig). Every folder processed afterwards gets the installed
# calibration for ITS camera setting and recording date (written to <results>/<folder>/calibration_used.json), so
# there is no need to set it again per folder. Profiles and how they are chosen: src/clicker_calibration/calibrations/README.md
#
# From the repository root:
#   julia --project=. --threads=auto src/run_multitdoa_3.jl                 # all three devices of DATA below
#   julia --project=. --threads=auto src/run_multitdoa_3.jl A Old            # only some of them
#   julia --project=. --threads=auto src/run_multitdoa_3.jl A <data folder> <results folder>
# Or interactively from src/:  include("run_multitdoa_3.jl")  (nothing runs on include), then e.g.
#   process_device(:A, ["/path/A/session1", "/path/A/session2"]; res_dir="/path/results")

const RUN_AS_SCRIPT_3 = abspath(PROGRAM_FILE) == @__FILE__   # decided before the cd below (PROGRAM_FILE may be relative)
cd(@__DIR__)                                   # the scripts include each other relative to src/
include(joinpath(@__DIR__, "run_example.jl"))
include(joinpath(@__DIR__, "run_multitdoa_2.jl"))

const REPO_3 = dirname(@__DIR__)
const OLD_DEVICE_RIG_3 = joinpath(REPO_3, "rigs", "calf_hk_old.json")   # the old device has no camera serial: name its rig file

# One session, three devices (one folder each). Change these two for other data.
const DATA_3 = "/media/spin/anas2/data/calf/upload/TT-shape/TDA_06022026"
const RES_3 = "/media/spin/anas2/data/calf/upload/results/TT-shape/TDA_06022026_multitdoa_3"   # never inside DATA_3

"""The rig to set for a device name: :A / :B (GoPro + D3, recognised by camera serial) or the old device's rig file."""
rig_of_device_3(device) = Symbol(device) in (:A, :B) ? Symbol(device) : OLD_DEVICE_RIG_3

"""
    process_device(device, folders; res_dir, methods=MULTITDOA_VARIANTS, kwargs...)

Set the rig of `device` (:A, :B or :Old) once, then run `run_contiguous_folders_multitdoa_2` on every folder; each
folder gets its own installed calibration. A folder that fails is reported and the others still run.
Returns a vector of (folder, ok, message).
"""
function process_device(device, folders; res_dir, methods=MULTITDOA_VARIANTS, kwargs...)
    out = Any[]
    set_rig_calibration!(rig_of_device_3(device))            # the rig only; no folder needed
    # Alternative: pin one setting instead of choosing per folder, e.g. set_rig_calibration!(:A; setting="hs_boost")
    try
        for folder in folders
            t0 = time()
            try
                r = run_contiguous_folders_multitdoa_2(folder; res_dir=res_dir, methods=methods, kwargs...)
                used = _clicker_call(:read_json, joinpath(r.res_dir2, "calibration_used.json"))
                msg = "$(basename(used["calibration_path"])) ($(used["status"]), $(round((time() - t0) / 60; digits=1)) min) -> $(r.res_dir2)"
                @info "$device $(basename(folder)): $msg"
                push!(out, (folder, true, msg))
            catch err
                msg = first(sprint(showerror, err), 600)
                @error "$device $(basename(folder)) failed: $msg"
                push!(out, (folder, false, msg))
            end
        end
    finally
        clear_rig_calibration!()
    end
    return out
end

function main_3(args)
    devices = [a for a in args if a in ("A", "B", "Old")]
    paths = [a for a in args if !(a in ("A", "B", "Old"))]
    data = length(paths) >= 1 ? paths[1] : DATA_3
    res = length(paths) >= 2 ? paths[2] : RES_3
    isempty(devices) && (devices = ["A", "B", "Old"])
    mkpath(res)
    summary = Any[]
    for d in devices
        folder = joinpath(data, d)
        isdir(folder) || (@warn "no folder $folder, skipped"; continue)
        append!(summary, [(d, r...) for r in process_device(Symbol(d), [folder]; res_dir=res)])
    end
    println("\n==== summary ($(length(summary)) folder(s)) ====")
    for (d, folder, ok, msg) in summary
        println(rpad(d, 4), ok ? "OK    " : "FAILED", " ", basename(folder), ": ", msg)
    end
    return all(s -> s[3], summary)
end

if RUN_AS_SCRIPT_3
    exit(main_3(ARGS) ? 0 : 1)
end
