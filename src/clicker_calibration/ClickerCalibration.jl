"""Reproducible D3 clicker calibration; inclusion never starts a workflow."""
module ClickerCalibration
using CSV, DataFrames, JSON, SHA, Dates, Statistics, LinearAlgebra, Random
using Optim, DSP, FFTW, WAV, Peaks
include("support.jl")
include("prepare.jl")
include("sync_eligibility.jl")
include("physical_fit.jl")
include("srp_review.jl")
include("method_refinement.jl")
include("workflow.jl")
include("event_projection.jl")
include("full_workflow.jl")
export run_clicker_calibration, prepare_device, fit_device, project_tdoas, project_angles
export load_calibration, request_annotations, render_review, run_estimator_review
export refine_calibration, estimate_method_tdoas
export review_sync_eligibility, render_diagnostics
export prepare_fit_annotation_input
export predeclare_observation_policy
export project_calibration_events
export run_full_clicker_calibration
include("calibration_v2.jl")
export CalibrationV2, load_calibration_2, validate_calibration_2, CLICKER_SITE_SOUND_SPEED_M_S
include("folder_sync.jl")
export fit_folder_sync_affine, video_time_from_recorder
include("constrained_fit.jl")
export fit_constrained_v2, fit_constrained_v2_session, preregister_constrained_v2, preregister_constrained_v2_amendment, constrained_v2_protocol, constrained_v2_protocol_v2, constrained_v2_protocol_v3, constrained_v2_protocol_v4, constrained_v2_protocol_v5, constrained_v2_protocol_v6, write_calibration_v2, calibration_v2_profile
include("sound_speed.jl")
export sound_speed_water, sound_speed_mackenzie, sound_speed_fresh
include("prepare_v2.jl")
export prepare_session_v2, prepare_sessions_v2, p2_cross_device_match, p2_write_estimator_review
include("image_circle.jl")
include("profile_registry.jl")
end
