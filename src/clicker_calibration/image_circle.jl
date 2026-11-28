# Image circle of the underwater housing port (stabilisation Off mode): optional profile key "image_circle"
# {"cx","cy","r","margin_px", ...} in output pixels, written into intrinsics.json by tools/image_circle.py.
# Contract: docs/clicker_calibration_v2_contract.md, section "image_circle".
# Included inside ClickerCalibration (after support/physical_fit). Definitions only; loading does no I/O.

const CLICKER_V2_OUTSIDE_IMAGE_CIRCLE = "outside_image_circle"

"""
    _v2_inside_image_circle(circle::AbstractDict, x_px::Real, y_px::Real) -> Bool

True iff `x_px` and `y_px` are finite and `hypot(x_px - cx, y_px - cy) <= r - margin_px`
(zero-origin output pixels). Shared by the runtime projection and the fitter.
"""
_v2_inside_image_circle(circle::AbstractDict, x_px::Real, y_px::Real)::Bool =
    isfinite(x_px) && isfinite(y_px) &&
    hypot(x_px - Float64(circle["cx"]), y_px - Float64(circle["cy"])) <= Float64(circle["r"]) - Float64(circle["margin_px"])

"""
    _v2_apply_image_circle(calibration, record) -> record

Apply the optional `calibration["image_circle"]` to a projection record
`(x, y, valid, status, direction_array, direction_camera, in_frame)`. A valid record whose pixel lies
outside `r - margin_px` becomes invalid (status `"outside_image_circle"`, `x = y = NaN`, `in_frame = false`);
the ray directions are kept and nothing is clamped. Without the key (or with `null`), and for records that
are already invalid, `record` is returned unchanged. Applying it twice is harmless.
"""
function _v2_apply_image_circle(calibration, record)
    circle = get(calibration, "image_circle", nothing)
    (circle === nothing || !record.valid || _v2_inside_image_circle(circle, record.x, record.y)) && return record
    return _pf_invalid(CLICKER_V2_OUTSIDE_IMAGE_CIRCLE;
        direction_array=record.direction_array, direction_camera=record.direction_camera)
end

"""
    _v2_check_image_circle(calibration)

Validate the optional `image_circle` key of a v2 profile: an object with finite numbers `cx`, `cy`,
`r > 0`, `0 <= margin_px < r`; `n_frames`, `fit_rms_px` and `fraction_of_frame_inside` finite when present.
Absent or `null` is accepted. Throws `ErrorException` otherwise.
"""
function _v2_check_image_circle(calibration)
    circle = get(calibration, "image_circle", nothing)
    circle === nothing && return nothing
    circle isa AbstractDict || _v2_fail("image_circle must be an object or null")
    for key in ("cx", "cy", "r", "margin_px")
        _v2_require(_v2_isnum(_v2_key(circle, key, "image_circle.")), "image_circle.$key must be finite")
    end
    _v2_require(circle["r"] > 0, "image_circle.r must be positive")
    _v2_require(0 <= circle["margin_px"] < circle["r"], "image_circle.margin_px must be in [0, r)")
    for key in ("n_frames", "fit_rms_px", "fraction_of_frame_inside")
        haskey(circle, key) && _v2_require(_v2_isnum(circle[key]), "image_circle.$key must be finite")
    end
    return nothing
end
