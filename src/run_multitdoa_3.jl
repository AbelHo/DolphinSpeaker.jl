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
#   julia --project=. --threads=auto src/run_multitdoa_3.jl A --folder <recording folder> <results folder> --click-trains
# Options (2026-12-11, all off by default; any keyword of run_contiguous_folders_multitdoa_2 works from Julia too):
#   --folder PATH            one recording folder of that device (instead of <data folder>/<device>)
#   --click-features         also write combined_impulse__audacity__features.csv (the click feature table)
#   --click-trains           also run the click-train association (implies --click-features): clicktrains/ with
#                            Audacity and Raven labels of every click and every train (src/clicktrain_runner.jl)
#   --clicktrain-preset P    auto (default: d3_dolphin_pool for the D3 array of A and B, else generic),
#                            d3_dolphin_pool, generic or odontocete_open_water
#   --close-copies X         both (default), echo or train: how the click trains treat a second regular sequence
#                            0.3-1.5 ms behind a train
#   --whole-files            process each recorder file whole (chunk_s=nothing) instead of in blocks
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

"""Split the command line into devices, paths and the runner keywords of the --options (see the header)."""
function parse_args_3(args)
    kw = Dict{Symbol,Any}(); devices = String[]; paths = String[]; folder = nothing
    i = 1
    takes(f) = (i < length(args) || error("$f needs a value"); i += 1; args[i])
    while i <= length(args)
        a = args[i]
        if a == "--folder"; folder = takes(a)
        elseif a == "--click-features"; kw[:click_features] = true
        elseif a == "--click-trains"; kw[:click_trains] = true
        elseif a == "--clicktrain-preset"; v = takes(a); kw[:clicktrain_preset] = v == "auto" ? :auto : v
        elseif a == "--close-copies"; kw[:clicktrain_params] = (decisions=(close_copies=takes(a),),)
        elseif a == "--whole-files"; kw[:chunk_s] = nothing
        elseif startswith(a, "--"); error("unknown option $a (see the header of run_multitdoa_3.jl)")
        elseif a in ("A", "B", "Old"); push!(devices, a)
        else push!(paths, a)
        end
        i += 1
    end
    return devices, paths, folder, (; kw...)
end

function main_3(args)
    devices, paths, folder1, kw = parse_args_3(args)
    if folder1 !== nothing
        length(devices) == 1 || error("--folder needs exactly one device (A, B or Old)")
        res = length(paths) >= 1 ? paths[1] : RES_3
    else
        data = length(paths) >= 1 ? paths[1] : DATA_3
        res = length(paths) >= 2 ? paths[2] : RES_3
    end
    isempty(devices) && (devices = ["A", "B", "Old"])
    mkpath(res)
    summary = Any[]
    for d in devices
        folder = folder1 !== nothing ? folder1 : joinpath(data, d)
        isdir(folder) || (@warn "no folder $folder, skipped"; continue)
        append!(summary, [(d, r...) for r in process_device(Symbol(d), [folder]; res_dir=res, kw...)])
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
