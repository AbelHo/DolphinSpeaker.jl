using Dates
include("clicker_calibration/preset_bridge.jl")
# rx = 0.14722/sqrt(3) .* exp.(im.* deg2rad.([-30 90 -150]) ) #aspod 2
# rx = 0.4/sqrt(3) .* exp.(im.* deg2rad.([30 -90 150]) ) # calf_hk
# rx_vect = [real(rx); imag(rx); zeros(1,3)]

device_name = "aspod2"
device_name = "punnet"
device_name = "calf_hk"
# device_name = "calf_hk_clicker"
# device_name = "aspod2"

ref_channel = 3
c = 1540 # m/s speed of sound

#~ impulsive sound detector parameters
dist_impulsive = 800# 15000#pinger
window_impulsive = -50:200; #-5000:10000 #-50:300
impulsive_band_pass = [60, Inf] #fs/2*.98]
impulsive_autothreshold_median_ratio = 4;

#~ impulsive narrowband
impulseNarrowBand_min_freq = 100_000 #80_000 # Hz
flag_returnFFT = false #true # return the FFT of the clip
impulseNarrowBand_clip_len = #40
nb_bandpass = [1000, Inf]

#~ tonal sound detector parameters
window_tonal = 0.01
nfft_inS = 0.01
tonal_band_pass = [5000, 24000] # [5000, 25000] # 
tonal_segment_thresh_continue = 0.00001
tonal_segment_threshold=0.01
tonal_threshold_median = 8

butterworth_size = 4
percent_quiet = 0.01
freq_maxbandwidth = 10000
freq_width_db = 3
winlen=0.01s # tdoa estimation window length

#~ boat detector
threshold_boat = 8e-6
band_pass_boat = [1 500]

#~ bin file parameters
FILE_device_ID = ""
FILE_location_ID = ""
FILE_gain_setting = ""
FILE_device_location = ""

#~ audio
DEFAULT_fname2timestamp_func = nothing

#~ bin file parameters
DEFAULT_bin_channels = 4

#~ video overlay parameters
pt_config = [((1,0,0),63), ((1,1,0),58), ((0,1,0),53), ((1,0,1),48), ((1,1,1),33)]
# dot colours (2026-12-10): the frequency bands (Hz) that give the red, green and blue of each overlay dot. Device
# setters and set_rig_calibration! set them per device; set `global rgb_bands = ...` yourself after the setter to use
# others, or pass rgb_bands= to the runner for one run. rgb_bands_tonal = nothing: whistles use rgb_bands.
rgb_bands = [[1000,30000], [30000,60000], [60000,96000]]
rgb_bands_tonal = nothing
# per-device analysis settings that set_rig_calibration!(rig) applies for its rig (by rig_id). Analysis only, never
# calibration (that stays in the rig and profile files). Moving these to a settings file is planned (KIV,
# config/analysis_settings.template.json).
ANALYSIS_SETTINGS_BY_RIG = Dict(
    "gopro_d3_A"  => (; rgb_bands=[[1000,30000], [30000,60000], [60000,96000]]),
    "gopro_d3_B"  => (; rgb_bands=[[1000,30000], [30000,60000], [60000,96000]]),
    "calf_hk_old" => (; rgb_bands=[[1000,30000], [30000,60000], [60000,160000]]))
DETECTION_TYPES = 1:2
OVERLAY_DEFAULT_ALPHA = 0.5
OVERLAY_RADIUS = 32
# pt_config = [((1,1,0),25), ((1,0,0),30), ((0,1,0),20), ((1,0,1),15), ((1,1,1),10)]

#~ audio merge parameters
MERGE_VID_AU_DYNAMIC_NORM = false

DEFAULT_FLAGABS_findPings = false

vidtypes = [".mkv",".MP4",".avi",".mp4",".mov"]
autypes = [".wav",".ogg",".mat",".flac",".mp3"]

PARAM_TONALSPREAD = false

# calf_timestamp_func(fname) = DateTime(basename(fname)[1:17], DateFormat("yyyymmdd_HH.MM.SS"))

CHANNELS_RELEVANT = 1:3
rx_vect = [0;0;0]
get_relevant_channels(rx_vect) = findall(eachcol(rx_vect) .|> x-> !any(isnan.(x)))

function set_device__hk_clicker()
    global impulsive_band_pass = [1000, Inf] #fs/2*.98]
    global threshold_impulsive = nothing# .003#calf_hk
    global impulsive_autothreshold_median_ratio = 12

    global threshold_tonal = nothing #-110#calf_hk -15#aspod2
    global click_train_minlen = 2#calf 7 #5 20
    global click_train_check_interval = 8#calf 1 #.01
    global window_impulsive = -300:700 #-50:100
    global dist_impulsive = 15000# 15000#pinger

    global rx = 0.4/sqrt(3) .* exp.(im.* deg2rad.([150 -90 30]) ) # calf_hk
    global imsize=(2160, 3840)
    global fov_angle=[54,34,0]
    global CHANNELS_RELEVANT = findall(eachcol(rx_vect) .|> x-> !any(isnan.(x)))
end

function set_device__calf_hk()
    global ref_channel = 3

    global impulsive_band_pass = [5000, 180_000] #fs/2*.98]
    global threshold_impulsive = nothing #.1# .003#calf_hk
    global impulsive_autothreshold_median_ratio = 9;#4 use for for full detection but less accurate localization;
    global dist_impulsive = 200
    # global # dist_impulsive = 400#800# 15000#pinger

    global click_train_minlen = 5#calf 7 #5 20  #[n+1]clicks within (click_train_check_interval)seconds
    global click_train_check_interval = 0.1#calf 1 #.01  #seconds has at least (click_train_minlen) clicks

    global window_impulsive = -130:130 #-299:700; #-50:200; #-5000:10000 #-50:300

    global threshold_tonal = nothing #-110#calf_hk -15#aspod2
    global tonal_band_pass = [2500, 24000]

    global rx = 0.4/sqrt(3) .* exp.(im.* deg2rad.([150 -90 30]) ) # calf_hk
    global rx_vect = [real(rx); imag(rx); zeros(1,3)]
    global imsize=(2160, 3840)
    global fov_angle=[54,34,0]

    global threshold_boat = Inf #1e3
    global band_pass_boat = [1 500]
    # global default_getTDOA_func = get_tdoa_raw_MaxEnergyRefChannel

    # global DEFAULT_fname2timestamp_func = calf_timestamp_func

    # bin file parameters
    global FILE_device_ID = "ophk_acoustic_D1.2.0"
    global FILE_location_ID = "MMBRC_pool2"
    global FILE_gain_setting = "0011"

    #~ overlay parameters
    global DETECTION_TYPES = 1:1
    global OVERLAY_DEFAULT_ALPHA = 0.3
    global rgb_bands = [[1000,30000], [30000,60000], [60000,160000]]   # 500 kHz recorder: blue up to 160 kHz
    global CHANNELS_RELEVANT = findall(eachcol(rx_vect) .|> x-> !any(isnan.(x)))
end


function set_device__ophk_acoustic_D3_clicker()
    global impulsive_band_pass = [1000, Inf] #fs/2*.98]
    global threshold_impulsive = nothing# .003#calf_hk
    global impulsive_autothreshold_median_ratio = 12

    global threshold_tonal = nothing #-110#calf_hk -15#aspod2
    global click_train_minlen = 2#calf 7 #5 20
    global click_train_check_interval = 8#calf 1 #.01
    global window_impulsive = -300:700 #-50:100
    global dist_impulsive = 15000# 15000#pinger

    global rx = 0.18 /sqrt(3) .* exp.(im.* deg2rad.([-30 90 210]) )
    global rx_vect = [NaN .* zeros(3,2) [real(rx); imag(rx); zeros(1,3)]]
    global imsize=(1520,2740)
    # global fov_angle=[71.54,54.46,0]
    
    global DEFAULT_fname2timestamp_func = fname2dt_zoomf6
    # join(opt[1].data .|> Char) # ZOOM F6 .WAV file metadata info

    # fov = get_cam_fov_fromMeasuredDistancesofFOVd(112,80,missing,77.73)
    # global fov_angle = [fov.horizontal_angle, fov.vertical_angle, fov.diagonal_angle]
    global fov_angle = [71.54116671149038, 54.46086642417594, missing]
    global fov_angle = [80.0, 54.46086642417594, missing]
    global CHANNELS_RELEVANT = findall(eachcol(rx_vect) .|> x-> !any(isnan.(x)))
    global OVERLAY_DEFAULT_ALPHA = 0.4
    global OVERLAY_RADIUS = 20
end

function set_device__ophk_acoustic_D3()
    set_device__ophk_acoustic_D3_clicker()
    global FILE_device_ID = "ophk_acoustic_D3.0.0"
    global ref_channel = 3

    global impulsive_band_pass = [5000, Inf] #fs/2*.98]
    global threshold_impulsive = nothing #.1# .003#calf_hk
    global impulsive_autothreshold_median_ratio = 9;#4 use for for full detection but less accurate localization;
    global dist_impulsive = 77 #200/5e5*192000
    # global # dist_impulsive = 400#800# 15000#pinger

    global click_train_minlen = 5#calf 7 #5 20  #[n+1]clicks within (click_train_check_interval)seconds
    global click_train_check_interval = 0.1#calf 1 #.01  #seconds has at least (click_train_minlen) clicks

    global window_impulsive = -50:50#(130/5e5*192000) -130:130  #-299:700; #-50:200; #-5000:10000 #-50:300

    global threshold_tonal = nothing #-110#calf_hk -15#aspod2
    global tonal_band_pass = [2500, 24000]
    global freq_maxbandwidth = 3000
    global freq_width_db = 6
    # global freq_maxbandwidth = 3000; global freq_width_db = 3 #burst pulse detector
    global PARAM_TONALSPREAD = true

    global threshold_boat = Inf #1e3
    global band_pass_boat = [1 500]

    global OVERLAY_DEFAULT_ALPHA = 0.2
    global OVERLAY_RADIUS = 20
    global rgb_bands=[[1000,30000], [30000,60000], [60000,96000]]
end

#~ calibrated rig setters (like set_device__ophk_acoustic_D3, plus an installed calibration); logic and docs in
#  clicker_calibration/rig_setter_2_1.jl. Stays on until clear_rig_calibration!() or another set_device__ call.
include("clicker_calibration/rig_setter_2_1.jl")
"""
    set_rig_calibration!(rig; calibration_path=:auto, recording=nothing, setting=nothing, c_m_s=nothing,
                         force=false, detection=:dolphin, registry_location=nothing)

Choose the rig (:A, :B, "gopro_d3_A", a rig.json path such as rigs/calf_hk_old.json, or a Dict) and its calibration.
- `set_rig_calibration!(:A)`: the rig only. Every later `run_contiguous_folders_multitdoa_2(folder; ...)` picks the
  installed calibration for THAT folder (camera setting + recording date) and writes it to calibration_used.json; no
  need to set it again per folder.
- `set_rig_calibration!(:A; setting="off")`: pin the newest installed calibration of that setting (`setting_id` works
  too); each folder is still checked, with a warning when another calibration would be the installed choice.
- `set_rig_calibration!(:A; recording=folder)`: choose now for that folder (as before).
- `calibration_path=<file>`: pin that file.
`force=true` uses a calibration although it was refused (recorded as a warning), never with another video size, sample
rate, channel count or camera. Active until `clear_rig_calibration!()` or another `set_rig_calibration!` call.
"""
function set_rig_calibration!(rig; kwargs...)
    out = _set_rig_calibration!(rig; kwargs...)
    apply_analysis_settings!(_rig_id_now())        # e.g. the dot colour bands of this rig
    return out
end

"""The rig id of the rig set by set_rig_calibration! (set once or chosen for a folder), or `nothing`."""
function _rig_id_now()
    p = isdefined(@__MODULE__, :RIG_CALIBRATION_PENDING) ? RIG_CALIBRATION_PENDING : nothing
    p === nothing || return string(p.rig["rig_id"])
    st = isdefined(@__MODULE__, :RIG_CALIBRATION_STATE) ? RIG_CALIBRATION_STATE : nothing
    return st === nothing ? nothing : string(something(get(st.info, "rig_id", nothing), ""))
end

"""Set the analysis globals for `rig_id`: its ANALYSIS_SETTINGS_BY_RIG entry on top of the defaults (a rig that is
not listed gets the defaults: colour bands 1-30/30-60/60-96 kHz, whistles = clicks)."""
function apply_analysis_settings!(rig_id)
    rig_id === nothing && return nothing
    s = merge((; rgb_bands=rgb_bands_fallback(), rgb_bands_tonal=nothing), get(ANALYSIS_SETTINGS_BY_RIG, rig_id, (;)))
    for (k, v) in pairs(s)
        setglobal!(@__MODULE__, k, v)
    end
    @info "Analysis settings for $rig_id: " * join(["$k = $v" for (k, v) in pairs(s)], "; ")
    return s
end

"""`set_rig_calibration!` with the rig recognised from the camera of the recording in `folder` (extra rig files: `rigs=[...]`)."""
function set_rig_calibration_auto!(folder; kwargs...)
    out = _set_rig_calibration_auto!(folder; kwargs...)
    apply_analysis_settings!(_rig_id_now())
    return out
end

"""Switch the rig calibration off and restore the settings it changed."""
clear_rig_calibration!() = _clear_rig_calibration!()

"""The active rig calibration set by `set_rig_calibration!`, or `nothing` (also when only the rig is set: then each
folder's calibration is active only while that folder runs)."""
current_rig_calibration() = _current_rig_calibration()

function set_device__aspod2()
    global band_pass = [5000, 24000]; winlen=0.01s;
    global threshold_impulsive = .005*32767#aspod2 .003#calf_hk #0.01 # 0.1#pinger/clickler #0.2
    global threshold_tonal = -20#aspod2 -110#calf_hk 
    global rx = 0.14722/sqrt(3) .* exp.(im.* deg2rad.([-30 90 -150]) ) #aspod 2
    global imsize=(2160, 3840)
    global fov_angle=[62.61721188568244,35.793211268714096,71.6855447884958]
    global CHANNELS_RELEVANT = findall(eachcol(rx_vect) .|> x-> !any(isnan.(x)))
end

function set_device__rwsnus()
    global DEFAULT_fname2timestamp_func = fname2dt_dashdot

    # bin file parameters
    global FILE_device_ID = "rwsnus_array_1.0.0"
    global FILE_location_ID = "rws"
    global FILE_gain_setting = "0000"

    global rx_vect = randn(3,16)
    global CHANNELS_RELEVANT = findall(eachcol(rx_vect) .|> x-> !any(isnan.(x)))
end

function set_device__LS1()
    global impulsive_band_pass = [5000, Inf] #fs/2*.98]
    global ref_channel = 1
    global tonal_band_pass = [900 Inf]
    global freq_width_db = 3 #3
    global freq_maxbandwidth = 1910
    global nfft_inS = 0.02

    global DEFAULT_fname2timestamp_func = fname2dt_ls1

    global rx_vect = [0;0;0]

    # bin file parameters
    # global FILE_device_ID = "rwsnus_array_1.0.0"
    # global FILE_location_ID = "rws"
    # global FILE_gain_setting = "0000"
    global CHANNELS_RELEVANT = findall(eachcol(rx_vect) .|> x-> !any(isnan.(x)))
end

function set_device__calf_hk2_smallarray()
    global MERGE_VID_AU_DYNAMIC_NORM = true
    global impulsive_autothreshold_median_ratio = 4
    global DETECTION_TYPES = 1:2
    global PARAM_TONALSPREAD = true

    global rx = 0.07/sqrt(3) .* exp.(im.* deg2rad.([150 -90 30]) )
    global rx_vect = [real(rx); imag(rx); zeros(1,3)]
    global CHANNELS_RELEVANT = findall(eachcol(rx_vect) .|> x-> !any(isnan.(x)))
end

function set_device_default()
    global DEFAULT_fname2timestamp_func = fname2dt_date_time
    global tonal_band_pass = [500 47000]
    global impulsive_band_pass = [500 47000]
    global click_train_minlen = 3
    global click_train_check_interval = .2
    global ref_channel = 1

    global rx_vect = [0;0;0]; #[-1 1; 0 0; 0 0]
    # res6 = detect_impulseNtonal(aufname, res_dir; threshold_tonal=18)
    # res3 = detect_impulseNtonal(aufname, res_dir; threshold_tonal=22, freq_maxbandwidth=3000, freq_width_db=10)
    # res5 = detect_impulseNtonal(aufname, res_dir; threshold_tonal=4, freq_maxbandwidth=3000, freq_width_db=10);
   global CHANNELS_RELEVANT = findall(eachcol(rx_vect) .|> x-> !any(isnan.(x)))
end

function set_device__soundtrap()
    global DEFAULT_fname2timestamp_func = fname2dt_soundtrap
    global threshold_tonal = nothing
    global tonal_band_pass = [2500, 40_000]
    # global tonal_band_pass = [80_000 Inf] #for porpoise click train #[500 47000]
    # global nfft_inS = 0.01
    global freq_maxbandwidth = 3_000
    global freq_width_db = 6
    global tonal_threshold_median = 1#8
    
    global impulsive_band_pass = [80_000, Inf]
    global click_train_minlen = 3
    global click_train_check_interval = .1
    global ref_channel = 1

    # global impulsive_autothreshold_median_ratio = 20
    # global threshold_impulsive = 47 # nothing

    global impulsive_autothreshold_median_ratio = 9#1#4
    global threshold_impulsive = nothing
    
    global threshold_boat = 1e3
    global band_pass_boat = [1 500]

    global rx_vect = [0;0;0]; #[-1 1; 0 0; 0 0]

    # global DEFAULT_fname2timestamp_func = aufname -> fname2dt_date_time(aufname; skip_front=3) 
    global CHANNELS_RELEVANT = findall(eachcol(rx_vect) .|> x-> !any(isnan.(x)))
end

function set_device__hydromoth()
    global DEFAULT_fname2timestamp_func = fname2dt_date_time
    global threshold_tonal = nothing
    global tonal_band_pass = [2500, 40_000]
    # global tonal_band_pass = [80_000 Inf] #for porpoise click train #[500 47000]
    # global nfft_inS = 0.01
    # global freq_maxbandwidth = 100_000
    # global freq_width_db = 340
    
    global impulsive_band_pass = [10_000 Inf] #[80_000 Inf]
    global click_train_minlen = 3
    global click_train_check_interval = .1
    global ref_channel = 1

    global impulsive_autothreshold_median_ratio = 20
    global threshold_impulsive = 47 # nothing

    global impulsive_autothreshold_median_ratio = 1#4
    global threshold_impulsive = nothing
    
    global threshold_boat = 1e4
    global band_pass_boat = [1 500]

    global rx_vect = [0;0;0]; #[-1 1; 0 0; 0 0]

    # global DEFAULT_fname2timestamp_func = aufname -> fname2dt_date_time(aufname; skip_front=3) 
    global CHANNELS_RELEVANT = findall(eachcol(rx_vect) .|> x-> !any(isnan.(x)))
end

"""
    set_device__hydromoth_dugong(; call_type=:chirp_trill, sensitivity=:balanced)

Tune the existing HydroMoth tonal *candidate* detector for dugong chirps,
trills, or both. This preset does not classify detected events by type.

Based on 957 chirp and 311 trill Raven selection boxes (three 2026 sessions):
chirps have median duration 0.118 s / peak 3.94 kHz; trills have
median duration 0.638 s / peak 3.38 kHz. Drawn box frequency ranges
are context-dependent and are not instantaneous acoustic bandwidths.

`call_type` may be `:chirp_trill` (default), `:chirp`, or `:trill`.
`sensitivity` may be `:balanced` (default) or `:high_recall`.

The balanced mode uses an automatically estimated threshold 7 dB above
the median frame score and a 6 dB per-frame spectral-width veto.
High-recall mode uses +4 dB and disables the width veto (more false
positives are expected). Frequency bounds prioritize the annotated
fundamental regions, not high-frequency harmonics or whistles.

This is an annotation-derived starting configuration, not WAV-validated
precision/recall. Test on held-out recordings and adjust thresholds.
Call after module load and before `detect_tonal` / `detect_impulseNtonal`.
"""
function set_device__hydromoth_dugong(;
    call_type::Symbol=:chirp_trill,
    sensitivity::Symbol=:balanced)

    call_type in (:chirp_trill, :chirp, :trill) ||
        throw(ArgumentError("call_type must be :chirp_trill, :chirp or :trill; got $call_type"))
    sensitivity in (:balanced, :high_recall) ||
        throw(ArgumentError("sensitivity must be :balanced or :high_recall; got $sensitivity"))

    # Retain HydroMoth channel, timestamp, impulsive and boat settings.
    set_device__hydromoth()

    global threshold_tonal = nothing
    global percent_quiet = 0.05            # stable noise baseline from quiet frames
    global freq_width_db = 6               # bandwidth of bins within 6 dB of the peak
    global tonal_threshold_median = sensitivity === :balanced ? 7 : 4

    if call_type === :trill
        # Trill drawn bounds p05/p95: about 1.32-6.09 kHz.
        global tonal_band_pass = [1_200, 6_500]
        global nfft_inS = 0.020            # ~50 Hz bins; ~32 frames/median trill
        global freq_maxbandwidth = sensitivity === :balanced ? 2_000 : Inf
    elseif call_type === :chirp
        # Chirp drawn bounds p05/p95: about 1.27-9.40 kHz.
        global tonal_band_pass = [1_200, 10_500]
        global nfft_inS = 0.010            # ~100 Hz bins; ~12 frames/median chirp
        global freq_maxbandwidth = sensitivity === :balanced ? 2_500 : Inf
    else
        # One-pass compromise: preserve short chirps and lower trill tones.
        global tonal_band_pass = [1_200, 10_500]
        global nfft_inS = 0.010
        global freq_maxbandwidth = sensitivity === :balanced ? 3_000 : Inf
    end
    global window_tonal = nfft_inS          # current detector uses nfft_inS, not window
    return nothing
end

#~ default
    impulsive_band_pass = [1000, Inf] #fs/2*.98]
    threshold_impulsive = nothing #.1# .003#calf_hk
    impulsive_autothreshold_median_ratio = 4;#10;
    # dist_impulsive = 400#800# 15000#pinger

    click_train_minlen = 5#calf 7 #5 20  #[n+1]clicks within (click_train_check_interval)seconds
    click_train_check_interval = 0.1#calf 1 #.01  #seconds has at least (click_train_minlen) clicks

    window_impulsive = -300:700; #-50:200; #-5000:10000 #-50:300

    threshold_tonal = nothing #-110#calf_hk -15#aspod2
    tonal_band_pass = [2500, 24000]

    rx = 0.4/sqrt(3) .* exp.(im.* deg2rad.([150 -90 30]) ) # calf_hk
    imsize=(2160, 3840)
    fov_angle=[54,34,0]

    threshold_boat = Inf #1e3
    band_pass_boat = [1 500]



if device_name=="aspod2"
    band_pass = [5000, 24000]; winlen=0.01s;
    threshold_impulsive = .005*32767#aspod2 .003#calf_hk #0.01 # 0.1#pinger/clickler #0.2
    threshold_tonal = -20#aspod2 -110#calf_hk 
    rx = 0.14722/sqrt(3) .* exp.(im.* deg2rad.([-30 90 -150]) ) #aspod 2
    imsize=(2160, 3840)
    fov_angle=[62.61721188568244,35.793211268714096,71.6855447884958]
elseif device_name=="calf_hk"
    set_device__calf_hk()
    # impulsive_band_pass = [1000, Inf] #fs/2*.98]
    # threshold_impulsive = nothing #.1# .003#calf_hk
    # impulsive_autothreshold_median_ratio = 4;#10;
    # # dist_impulsive = 400#800# 15000#pinger

    # click_train_minlen = 5#calf 7 #5 20  #[n+1]clicks within (click_train_check_interval)seconds
    # click_train_check_interval = 0.1#calf 1 #.01  #seconds has at least (click_train_minlen) clicks

    # window_impulsive = -300:700; #-50:200; #-5000:10000 #-50:300

    # threshold_tonal = nothing #-110#calf_hk -15#aspod2
    # tonal_band_pass = [2500, 24000]

    # rx = 0.4/sqrt(3) .* exp.(im.* deg2rad.([150 -90 30]) ) # calf_hk
    # imsize=(2160, 3840)
    # fov_angle=[54,34,0]

    # threshold_boat = Inf #1e3
    # band_pass_boat = [1 500]

elseif device_name=="punnet"
    # threshold_impulsive = .005*32767#aspod2 .003#calf_hk #0.01 # 0.1#pinger/clickler #0.2
    threshold_tonal = -20#aspod2 -110#calf_hk 
    threshold_impulsive = 0.01 #0.21 #0.215
    click_train_minlen = 7 #[n+1]clicks within (click_train_check_interval)seconds
    click_train_check_interval = 1 #seconds has at least (click_train_minlen) clicks
    # click_train_check_interval = .2;click_train_minlen = 4;threshold_impulsive = nothing
    rx = 0.5/sqrt(3) .* exp.(im.* deg2rad.([90 -30 210]) ) #0.5/sqrt(3) .* exp.(im.* deg2rad.([-30 90 -150]) )
elseif device_name=="calf_hk_clicker"
    set_device__hk_clicker()
    # impulsive_band_pass = [1000, Inf] #fs/2*.98]
    # threshold_impulsive = .1# .003#calf_hk
    # threshold_tonal = nothing #-110#calf_hk -15#aspod2
    # click_train_minlen = 2#calf 7 #5 20
    # click_train_check_interval = 5#calf 1 #.01
    # window_impulsive = -300:700 #-50:100
    # dist_impulsive = 15000# 15000#pinger

    # rx = 0.4/sqrt(3) .* exp.(im.* deg2rad.([150 -90 30]) ) # calf_hk
    # imsize=(2160, 3840)
    # fov_angle=[54,34,0]
end

rx_vect = [real(rx); imag(rx); zeros(1,3)]
# CHANNELS_RELEVANT = findall(eachcol(rx_vect) .|> x-> !any(isnan.(x))) #get_relevant_channels(rx_vect)

# plot hydrophone array sensor positions
# p = scatter(; xlabel="real(rx)", ylabel="imag(rx)", legend=:right)
# for (i, ch) in enumerate(CHANNELS_RELEVANT)
#     scatter!(p, [rx_vect[1, ch]], [rx_vect[2, ch]], label = string(i))
# end
# display(p)

# check array geometry distances
# distance between center and each hydrophone
function norm2d(rx_vect)
    res = norm.(eachcol(rx_vect))
    @debug "distance sensor to center:\n $res m"
    res
end


# distance between each hydrophone
function distance_pairwise(rx_vect)
    channels_relevant = get_relevant_channels(rx_vect)
    D = [norm(rx_vect[:, i] - rx_vect[:, j]) for i in channels_relevant, j in channels_relevant]
    @debug "distance between each hydrophone:"
    @debug ("$(join(D|>eachrow, "\n")) m")
    return D
end


# @info "distance between each hydrophone:"; print("$(join([norm(rx_vect[:,i] - rx_vect[:,j]) for i in CHANNELS_RELEVANT, j in CHANNELS_RELEVANT]|>eachrow, "\n")) m")


# folname = "/Users/abel/Documents/data/aspod/field/bahamas_2022"
# res_dir = "/Users/abel/Documents/data_res/aspod/real/bahamas_2022_10_test"

# if !Sys.islinux()
#     folname = "/Volumes/My Passport/Bahamas_2022" #"/Users/abel/Documents/data/aspod/field/bahamas_2022" #"/Volumes/dd/Bahamas_2022"
#     res_dir = "/Volumes/My Passport/res/bahamas_2022_4_test" #"/Users/abel/Documents/data_res/aspod/real/bahamas_2022_redo" #"/Volumes/dd/result/bahamas_2022" #"/Users/abel/Documents/data_res/aspod/real/bahamas_2022"
# else
#     res_dir = "/run/user/1000/gvfs/smb-share:server=10.246.128.21,share=others/sg_res/Aspod/bahamas_2022" #/run/user/1000/gvfs/smb-share:server=10.246.128.21,share=others/sg_res/Aspod/temp7" #"/Users/abel/Documents/data_res/aspod/real/bahamas_2022"
#     folname = "/run/user/1000/gvfs/smb-share:server=10.246.128.21,share=data/Aspod/Aspod4/Bahamas_2022" #"/media/sousa/Space/data/aspod2/Bahamas_2022" #"/media/sousa/My Passport/Bahamas_2022"
# end

set_device__calf_hk()