# Example: one recording session with three devices, written out as three explicit steps (no loop), to show how
# each rig's calibration profile is selected and the processing is run.
#
#   julia --project=. --threads=auto src/run_multitdoa_3.1.jl          (from the repository root)
#
# For each device: set the rig ONCE with set_rig_calibration!(...), then run as many folders as needed. Every folder
# gets the installed profile that fits ITS camera setting and recording date, printed when the folder starts and saved
# in <results>/<folder>/calibration_used.json. Profiles: src/clicker_calibration/calibrations/README.md
# A loop over devices and folders, with error handling: src/run_multitdoa_3.jl

cd(@__DIR__)                                    # the scripts include each other relative to src/
include(joinpath(@__DIR__, "run_example.jl"))
include(joinpath(@__DIR__, "run_multitdoa_2.jl"))

REPO = dirname(@__DIR__)
DATA = "/media/spin/anas2/data/calf/upload/TT-shape/7males/03. 16_12_2026/Acoustics"                          # A/, B/, Old/
RES  = "/media/spin/anas2/data/calf/upload/results/new_20261223"     # never inside DATA

"""Print which profile a finished folder used (from its calibration_used.json)."""
function report(device, result)
    used = _clicker_call(:read_json, joinpath(result.res_dir2, "calibration_used.json"))
    println("\n>>> $device: profile $(basename(used["calibration_path"])) (setting $(used["setting_id"]), ",
            "$(used["fit_status"]), valid $(used["valid_from"]) to $(something(used["valid_until"], "open"))); ",
            "run $(used["status"]); results in $(result.res_dir2)")
    haskey(used, "file_errors") && println(">>> $device: files with errors: ", join(keys(used["file_errors"]), ", "))
end

# Optional (off by default): click_features=true writes the click feature table, click_trains=true also the click
# trains (Audacity + Raven labels of every click and every train in <results>/<folder>/clicktrains/), e.g.
#   run_contiguous_folders_multitdoa_2(joinpath(DATA, "A"); res_dir=RES, click_trains=true)

# ---- Rig A: GoPro A + D3 array. Recognised by the camera serial; profile by its stabilisation setting and date.
set_rig_calibration!(:A)
result_A = run_contiguous_folders_multitdoa_2(joinpath(DATA, "New_device/A"); res_dir=RES)
report("A", result_A)
clear_rig_calibration!()

# ---- Rig B: GoPro B + D3 array, the same way.
set_rig_calibration!(:B)
result_B = run_contiguous_folders_multitdoa_2(joinpath(DATA, "New_device/B"); res_dir=RES)
report("B", result_B)
clear_rig_calibration!()

# include("audio.jl")
mat2flac_check(joinpath(DATA, "Old_device"); outfilepath=:inplace, remove_original=true)

# ---- Old device: IP camera + NI recorder. Its camera has no serial, so name its rig file. Each recording pair is
# synced on its own (sync bursts on channel 4) and the profile adds the camera's 0.207 s picture lag.
set_rig_calibration!(joinpath(REPO, "rigs", "calf_hk_old.json"))
result_Old = run_contiguous_folders_multitdoa_2(joinpath(DATA, "Old_device"); res_dir=RES)
report("Old", result_Old)
clear_rig_calibration!()

# old structure
data_fol = "/media/spin/anas2/data/calf/coop/20231128"
res_dir = "/media/spin/anas2/data/calf/upload/results/new_20261223/old_type"

set_rig_calibration!(joinpath(REPO, "rigs", "calf_hk_old.json"))
result_Old = run_contiguous_folders_multitdoa_2(data_fol; res_dir=res_dir);
report("Old", result_Old)
clear_rig_calibration!()

# Other ways to choose the profile (instead of the per-folder choice above):
#   set_rig_calibration!(:A; setting="hs_boost")                         # the newest installed A HS Boost profile
#   set_rig_calibration!(:A; calibration_path=joinpath(REPO, "src", "clicker_calibration", "calibrations",
#                                                       "clicker_20260209_A_v2.json"))   # one file
#   set_rig_calibration!(:A; recording=joinpath(DATA, "A"))              # chosen now, for that folder
