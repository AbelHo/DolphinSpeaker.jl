# Schema clicker-physical-calibration/2.1 (T20): generic array + camera identity. Loader/validator (2.0 accepted and
# lifted in memory), the brown_conrady lens family, and generic N-channel projection (any lens family) for single
# clicks and for N_clicks × N delay matrices. Contract: docs/calibrate_rig_contract.md (§2, §5).
# Included inside ClickerCalibration after calibration_v2.jl, image_circle.jl, constrained_fit.jl and array_model.jl.
# New code only: the 2.0 functions are untouched; a lifted 2.0 profile projects exactly as the 2.0 code does.

const CLICKER_V2_1_SCHEMA = "clicker-physical-calibration/2.1"
const CLICKER_V2_1_FAMILIES = ("pinhole", "brown_conrady", "fisheye", "superview", "superview2d")
const D3_ARRAY_ID = "d3_triangle_0p18"
const D3_SENSOR_IDS = ["h3", "h4", "h5"]

# ---- brown_conrady (OpenCV 5-coefficient, converted to +y up) ---------------------------------------------------

function _bc_distort(p, x, y)   # OpenCV frame (y down)
    k1 = Float64(get(p, "k1", 0.0)); k2 = Float64(get(p, "k2", 0.0)); k3 = Float64(get(p, "k3", 0.0))
    p1 = Float64(get(p, "p1", 0.0)); p2 = Float64(get(p, "p2", 0.0))
    r2 = x * x + y * y
    radial = 1 + k1 * r2 + k2 * r2^2 + k3 * r2^3
    return (x * radial + 2p1 * x * y + p2 * (r2 + 2x * x), y * radial + p1 * (r2 + 2y * y) + 2p2 * x * y, radial,
        1 + 3k1 * r2 + 5k2 * r2^2 + 7k3 * r2^3)
end

function _v2_lens_project(::Val{:brown_conrady}, p, xn, yn)
    x = Float64(xn); y = -Float64(yn)
    xd, yd, radial, slope = _bc_distort(p, x, y)
    radial > 0 && slope > 0 || return nothing
    u = Float64(p["cx"]) + Float64(p["fx"]) * xd
    v = Float64(p["cy"]) + Float64(p["fy"]) * yd
    return isfinite(u) && isfinite(v) ? (u, v) : nothing
end

function _v2_lens_unproject(::Val{:brown_conrady}, p, x_px, y_px)
    xd = (Float64(x_px) - Float64(p["cx"])) / Float64(p["fx"])
    yd = (Float64(y_px) - Float64(p["cy"])) / Float64(p["fy"])
    x, y = xd, yd
    for _ in 1:100   # Newton with a numeric Jacobian, from the distorted point
        fx_, fy_, _, _ = _bc_distort(p, x, y)
        rx = fx_ - xd; ry = fy_ - yd
        abs(rx) < 1e-14 && abs(ry) < 1e-14 && break
        h = 1e-7
        ax, ay, _, _ = _bc_distort(p, x + h, y); bx, by, _, _ = _bc_distort(p, x, y + h)
        j11 = (ax - fx_) / h; j21 = (ay - fy_) / h; j12 = (bx - fx_) / h; j22 = (by - fy_) / h
        d = j11 * j22 - j12 * j21
        (isfinite(d) && abs(d) > 1e-12) || return (NaN, NaN)
        x -= (j22 * rx - j12 * ry) / d; y -= (-j21 * rx + j11 * ry) / d
        (isfinite(x) && isfinite(y)) || return (NaN, NaN)
    end
    fx_, fy_, radial, slope = _bc_distort(p, x, y)
    (radial > 0 && slope > 0 && hypot(fx_ - xd, fy_ - yd) < 1e-10) || return (NaN, NaN)
    return (x, -y)
end

function _v21_check_brown_conrady(params)
    _v2_check_pinholelike(params, "lens.params")
    for key in ("k1", "k2", "k3", "p1", "p2")
        _v2_require(_v2_isnum(_v2_key(params, key, "lens.params.")), "lens.params.$key must be finite")
    end
end

# ---- lifting and validation ---------------------------------------------------------------------------------

_v21_setting_from_eis(eis) = eis === nothing ? nothing : eis == "HS Boost" ? "hs_boost" : eis == "HS EIS" ? "hs_eis" :
    eis in ("Off", "N/A") ? "off" : lowercase(replace(string(eis), r"[^A-Za-z0-9]+" => "_"))

"""The array block of the D3 (lifted 2.0 profiles and the A/B presets)."""
_v21_d3_array_block() = Dict{String,Any}("array_id" => D3_ARRAY_ID, "sensor_ids" => copy(D3_SENSOR_IDS), "recorder_channels" => [3, 4, 5],
    "reference_sensor" => "h5", "reference_index" => 3, "planar" => true, "normal_array" => [0.0, 0.0, 1.0], "aperture_m" => 0.18)

"""
    lift_calibration_2_0(profile) -> Dict{String,Any}

In-memory 2.1 view of a validated 2.0 profile (§2.3). The file is never rewritten; the original schema is kept in
`source_schema_version`.
"""
function lift_calibration_2_0(profile::AbstractDict)
    p = deepcopy(Dict{String,Any}(string(k) => v for (k, v) in profile))
    get(p, "schema_version", nothing) == CLICKER_V2_SCHEMA || throw(ArgumentError("lift_calibration_2_0 needs a $(CLICKER_V2_SCHEMA) profile"))
    device = string(p["device"])
    p["source_schema_version"] = p["schema_version"]; p["schema_version"] = CLICKER_V2_1_SCHEMA
    p["rig_id"] = "gopro_d3_" * device
    rig = try validate_rig(read_json(rig_preset_path(device))) catch; nothing end
    rig === nothing || (rig["lifted_from_2_0"] = true)
    p["rig"] = rig
    p["array"] = _v21_d3_array_block()
    old = get(p, "camera_identity", Dict{String,Any}())
    p["camera_identity"] = Dict{String,Any}("source" => "gpmf", "name" => "GoPro " * device,
        "gpmf" => Dict{String,Any}("CASN" => get(old, "CASN", nothing), "CAME" => get(old, "CAME", nothing), "LINF" => get(old, "LINF", nothing),
            "EISA" => get(p, "eis_mode", nothing), "ZFOV" => get(p, "zfov_deg", nothing), "VFOV" => get(p, "lens_mode", nothing)),
        "container" => nothing)
    p["setting_id"] = _v21_setting_from_eis(get(p, "eis_mode", nothing))
    return p
end

"""Camera key used by registry selection: GPMF CASN, else container serial, else make|model|name."""
function camera_key_2_1(identity)
    identity isa AbstractDict || return nothing
    haskey(identity, "CASN") && !haskey(identity, "gpmf") && return _v21_str(identity["CASN"])     # 2.0 layout
    g = get(identity, "gpmf", nothing)
    g isa AbstractDict && _v21_str(get(g, "CASN", nothing)) !== nothing && return _v21_str(g["CASN"])
    k = get(identity, "container", nothing)
    k isa AbstractDict && _v21_str(get(k, "serial", nothing)) !== nothing && return _v21_str(k["serial"])
    parts = [k isa AbstractDict ? _v21_str(get(k, "make", nothing)) : nothing, k isa AbstractDict ? _v21_str(get(k, "model", nothing)) : nothing,
        _v21_str(get(identity, "name", nothing))]
    all(isnothing, parts) && return nothing
    return join(something.(parts, ""), "|")
end
_v21_str(x) = x === nothing ? nothing : (s = strip(string(x)); isempty(s) ? nothing : String(s))

"""
    validate_calibration_2_1(raw) -> CalibrationV2

Validate a 2.1 profile (§2), or a 2.0 profile (by `validate_calibration_2`, then lifted with
[`lift_calibration_2_0`](@ref)). The result wraps the 2.1 dictionary in `CalibrationV2`, so `_pf_project_direction`
(any lens family, image circle) works on it; use [`project_tdoas_2_1`](@ref) for delays.
"""
function validate_calibration_2_1(raw)
    raw isa AbstractDict || _v2_fail("top level must be an object")
    schema = get(raw, "schema_version", nothing)
    schema == CLICKER_V2_SCHEMA && return CalibrationV2(lift_calibration_2_0(validate_calibration_2(raw).data))
    cal = _cf_json_normal(raw)
    _v2_require(schema == CLICKER_V2_1_SCHEMA, "unsupported schema (need $CLICKER_V2_SCHEMA or $CLICKER_V2_1_SCHEMA)")
    rid = _v2_key(cal, "rig_id", "")
    _v2_require(rid isa AbstractString && occursin(r"^[A-Za-z0-9_.-]+$", rid), "rig_id must be a non-empty id")
    rig = _v2_key(cal, "rig", "")
    _v2_require(rig === nothing || (rig isa AbstractDict && get(rig, "rig_id", rid) == rid), "rig must be the rig file of rig_id")
    sid = _v2_key(cal, "setting_id", "")
    _v2_require(sid isa AbstractString && !isempty(sid), "setting_id must be a non-empty string")
    geometry = try _pf_matrix(_v2_key(cal, "geometry_m", "")) catch; _v2_fail("geometry_m must be an N×3 matrix") end
    N = size(geometry, 1)
    _v2_require(size(geometry, 2) == 3 && N >= 3 && all(isfinite, geometry), "geometry_m must be N×3 finite (N ≥ 3)")
    block = _v2_key(cal, "array", "")
    _v2_require(block isa AbstractDict, "array must be an object")
    for key in ("array_id", "sensor_ids", "recorder_channels", "reference_sensor", "reference_index", "planar")
        _v2_key(block, key, "array.")
    end
    _v2_require(length(block["sensor_ids"]) == N && length(block["recorder_channels"]) == N, "array.sensor_ids/recorder_channels must have one entry per geometry row")
    ri = block["reference_index"]
    _v2_require(ri isa Integer && 1 <= ri <= N && string(block["sensor_ids"][ri]) == string(block["reference_sensor"]), "array.reference_index must point to reference_sensor")
    am = try array_from_profile(cal) catch e; _v2_fail("array geometry refused: " * sprint(showerror, e)) end
    _v2_require((am.kind === :planar) == (block["planar"] === true), "array.planar disagrees with geometry_m")
    _v2_require(_v2_key(cal, "physical_channels", "") == block["recorder_channels"], "physical_channels must equal array.recorder_channels")
    _v2_require(_v2_key(cal, "reference_channel", "") == ri, "reference_channel must equal array.reference_index")
    _v2_require(_v2_key(cal, "reference_physical_channel", "") == block["recorder_channels"][ri], "reference_physical_channel must be the reference sensor's channel")
    offsets = _v2_key(cal, "relative_delay_offsets_s", "")
    _v2_require(offsets isa AbstractVector && length(offsets) == N && all(_v2_isnum, offsets) && all(==(0), offsets),
        "relative_delay_offsets_s must be N exact zeros")
    _v2_require(_v2_key(cal, "method", "") == "agnostic", "method must be \"agnostic\"")
    spec = _v2_key(cal, "estimator_spec", "")
    _v2_require(spec isa AbstractDict && _v2_isnum(get(spec, "sample_rate_hz", nothing)) && spec["sample_rate_hz"] > 0, "estimator_spec.sample_rate_hz must be > 0")
    speed = _v2_key(cal, "sound_speed_m_s", "")
    _v2_require(_v2_isnum(speed) && (1400 <= speed <= 1600 || 300 <= speed <= 360), "sound_speed_m_s outside 1400..1600 (water) or 300..360 (air)")
    rotation = try _pf_matrix(_v2_key(cal, "rotation_array_to_camera", "")) catch; _v2_fail("rotation_array_to_camera must be 3×3") end
    _v2_require(size(rotation) == (3, 3) && all(isfinite, rotation) && norm(rotation' * rotation - I) < 1e-9 && abs(det(rotation) - 1) < 1e-9,
        "rotation must be proper SO(3)")
    euler = _v2_key(cal, "rotation_euler_xyz_rad", "")
    _v2_require(euler isa AbstractVector && length(euler) == 3 && all(_v2_isnum, euler) && norm(_pf_rotation(Float64.(euler)) - rotation) < 1e-6,
        "rotation_euler_xyz_rad must agree with rotation_array_to_camera (Rz·Ry·Rx)")
    for key in ("width", "height")
        value = _v2_key(cal, key, "")
        _v2_require(value isa Integer && !(value isa Bool) && value > 0, "$key must be a positive integer")
    end
    camera = _v2_key(cal, "camera", "")
    camera isa AbstractDict || _v2_fail("camera must be an object")
    for key in ("fx", "fy", "cx", "cy", "k1", "k2")
        _v2_require(_v2_isnum(_v2_key(camera, key, "camera.")), "camera.$key must be finite")
    end
    lens = _v2_key(cal, "lens", "")
    _v2_require(lens isa AbstractDict && get(lens, "family", nothing) in CLICKER_V2_1_FAMILIES, "lens.family must be one of $(join(CLICKER_V2_1_FAMILIES, ", "))")
    if lens["family"] == "brown_conrady"
        _v21_check_brown_conrady(_v2_key(lens, "params", "lens."))
        _v2_require(get(lens, "source", nothing) isa AbstractString, "lens.source must be a string")
    else
        _v2_check_lens(lens)
    end
    identity = _v2_key(cal, "camera_identity", "")
    _v2_require(identity isa AbstractDict && get(identity, "source", nothing) in ("gpmf", "container", "user") &&
        get(identity, "name", nothing) isa AbstractString, "camera_identity must be {source: gpmf|container|user, name, gpmf, container}")
    for key in ("lens_mode", "eis_mode", "camera_chain")
        v = get(cal, key, nothing); _v2_require(v === nothing || v isa AbstractString, "$key must be a string or null")
    end
    z = get(cal, "zfov_deg", nothing); _v2_require(z === nothing || (_v2_isnum(z) && z > 0), "zfov_deg must be a positive number or null")
    d = get(cal, "device", nothing); _v2_require(d === nothing || d isa AbstractString, "device must be a string or null")
    from = _v2_date(_v2_key(cal, "valid_from", ""), "valid_from")
    until = _v2_date(_v2_key(cal, "valid_until", ""), "valid_until")
    (from === nothing || until === nothing || from <= until) || _v2_fail("valid_from is after valid_until")
    _v2_require(_v2_key(cal, "model_ladder_choice", "") in ("M0", "M1", "M2", "M3"), "model_ladder_choice must be M0..M3")
    _v2_require(_v2_key(cal, "metrics", "") isa AbstractDict, "metrics must be an object")
    _v2_require(_v2_key(cal, "provenance", "") isa AbstractDict, "provenance must be an object")
    _v2_check_image_circle(cal)
    tm = get(cal, "timing", nothing)            # T29 v4: the picture lag the runtime applies (optional)
    _v2_require(tm === nothing || (tm isa AbstractDict && _v2_isnum(get(tm, "video_lag_s", nothing)) && abs(tm["video_lag_s"]) <= 5),
        "timing must be an object with video_lag_s (seconds, |x| <= 5)")
    return CalibrationV2(cal)
end

"""    load_calibration_2_1(path) -> CalibrationV2 (a 2.1 view; 2.0 files are lifted in memory)."""
load_calibration_2_1(path::AbstractString) = validate_calibration_2_1(read_json(path))

# ---- projection ------------------------------------------------------------------------------------------------

"""
    ProfileProjector

Everything projection needs from one profile, precomputed once (array model, R, lens, frame, image circle, c).
Build with [`profile_projector`](@ref); pass it instead of the profile for repeated runtime calls.
"""
struct ProfileProjector
    array::ArrayModel
    R::Matrix{Float64}
    family::Symbol
    params::Any
    width::Int
    height::Int
    circle::Any
    c::Float64
end

"""    profile_projector(profile; c_m_s=nothing) -> ProfileProjector (`c_m_s` overrides the profile's sound speed)."""
function profile_projector(profile::AbstractDict; c_m_s=nothing)
    p = profile isa CalibrationV2 ? profile : (get(profile, "schema_version", nothing) == CLICKER_V2_SCHEMA ? lift_calibration_2_0(profile) : profile)
    family = Symbol(string(get(get(p, "lens", Dict()), "family", "pinhole")))
    params = family === :pinhole ? p["camera"] : p["lens"]["params"]
    c = c_m_s === nothing ? Float64(p["sound_speed_m_s"]) : Float64(c_m_s)
    isfinite(c) && c > 0 || throw(ArgumentError("sound speed must be positive finite m/s"))
    return ProfileProjector(array_from_profile(p), Matrix{Float64}(_pf_matrix(p["rotation_array_to_camera"])), family, params,
        Int(p["width"]), Int(p["height"]), get(p, "image_circle", nothing), c)
end

# One ray through the lens: (x, y, valid, status, X, Y, Z, in_frame). Same rules as _pf_project_direction(::CalibrationV2).
@inline function _p21_ray(fam::Val, pr::ProfileProjector, u1, u2, u3)
    R = pr.R
    X = R[1, 1] * u1 + R[1, 2] * u2 + R[1, 3] * u3
    Y = R[2, 1] * u1 + R[2, 2] * u2 + R[2, 3] * u3
    Z = R[3, 1] * u1 + R[3, 2] * u2 + R[3, 3] * u3
    Z > 1e-9 || return (NaN, NaN, false, "behind_camera", X, Y, Z, false)
    xy = _v2_lens_project(fam, pr.params, X / Z, Y / Z)
    xy === nothing && return (NaN, NaN, false, "invalid_distortion", X, Y, Z, false)
    x = Float64(xy[1]); y = Float64(xy[2])
    isfinite(x) && isfinite(y) || return (NaN, NaN, false, "nonfinite_projection", X, Y, Z, false)
    pr.circle === nothing || _v2_inside_image_circle(pr.circle, x, y) || return (NaN, NaN, false, CLICKER_V2_OUTSIDE_IMAGE_CIRCLE, X, Y, Z, false)
    inside = 0 <= x < pr.width && 0 <= y < pr.height
    return (x, y, true, inside ? "ok" : "outside_image", X, Y, Z, inside)
end

function _p21_project_dirs!(fam::Val, pr, U, ok, status, x, y, valid, inframe, Dc)
    for i in axes(U, 2)
        ok[i] || continue
        r = _p21_ray(fam, pr, U[1, i], U[2, i], U[3, i])
        x[i] = r[1]; y[i] = r[2]; valid[i] = r[3]; status[i] = r[4]; Dc[1, i] = r[5]; Dc[2, i] = r[6]; Dc[3, i] = r[7]; inframe[i] = r[8]
    end
end

function _p21_columns(pr::ProfileProjector, U, ok, status)
    n = size(U, 2)
    x = fill(NaN, n); y = fill(NaN, n); valid = falses(n); inframe = falses(n); Dc = fill(NaN, 3, n); st = copy(status)
    _p21_project_dirs!(Val(pr.family), pr, U, ok, st, x, y, valid, inframe, Dc)
    Da = copy(U)
    return (x=x, y=y, valid=valid, status=st, in_frame=inframe, direction_array=Da, direction_camera=Dc)
end

"""
    project_tdoas_2_1(profile_or_projector, delays::AbstractMatrix; fs=nothing, units="samples", c_m_s=nothing) -> NamedTuple of columns
    project_tdoas_2_1(profile_or_projector, delays::AbstractVector; ...) -> record like project_tdoas

Generic N-channel projection (§5): one row per click with N entries (reference = 0) or N-1 (non-reference
sensors). Matrix input returns columns `(x, y, valid, status, in_frame, direction_array::3×n, direction_camera::3×n)`;
statuses are the §5.4 reasons. Any lens family, the image circle, never clamped. For a lifted 2.0 profile the
pixels equal `project_tdoas(load_calibration_2(path), ...)`.
"""
function project_tdoas_2_1(pr::ProfileProjector, delays::AbstractMatrix; fs=nothing, units="samples", c_m_s=nothing)
    c = c_m_s === nothing ? pr.c : Float64(c_m_s)
    d = delays_to_direction(pr.array, delays; c=c, fs=fs, units=units)
    return merge(_p21_columns(pr, d.U, d.valid, d.status), (residual_s=d.residual_s, norm=d.norm))
end
project_tdoas_2_1(profile::AbstractDict, delays::AbstractMatrix; c_m_s=nothing, kwargs...) =
    project_tdoas_2_1(profile_projector(profile; c_m_s=c_m_s), delays; kwargs...)

function project_tdoas_2_1(p, delays::AbstractVector; kwargs...)
    r = project_tdoas_2_1(p, reshape(collect(delays), 1, :); kwargs...)
    return (x=r.x[1], y=r.y[1], valid=r.valid[1], status=r.status[1], direction_array=r.direction_array[:, 1],
        direction_camera=r.direction_camera[:, 1], in_frame=r.in_frame[1])
end

"""
    project_angles_2_1(profile_or_projector, angles::AbstractMatrix; units="radians") -> NamedTuple of columns
    project_angles_2_1(profile_or_projector, angles::AbstractVector; units="radians") -> record

Julia azimuth/elevation in the array frame (`u = [sin az cos el, sin el, cos az cos el]`), one row per click.
Planar arrays refuse the back side of the array (`back_array_branch`, u·normal < 0; the D3 rule u_z ≥ 0);
non-planar arrays accept the full sphere.
"""
function project_angles_2_1(pr::ProfileProjector, angles::AbstractMatrix; units="radians")
    size(angles, 2) == 2 || throw(ArgumentError("angles must be N×2"))
    units in ("radians", "degrees") || throw(ArgumentError("units must be radians or degrees"))
    n = size(angles, 1); U = fill(NaN, 3, n); ok = falses(n); status = fill("", n)
    k = units == "degrees" ? pi / 180 : 1.0
    for i in 1:n
        a1, a2 = angles[i, 1], angles[i, 2]
        (isfinite(a1) && isfinite(a2)) || (status[i] = "nonfinite_angle"; continue)
        az = Float64(a1) * k; el = Float64(a2) * k
        abs(el) <= pi / 2 || (status[i] = "invalid_elevation"; continue)
        u = (sin(az) * cos(el), sin(el), cos(az) * cos(el))
        if pr.array.kind === :planar
            s = pr.array.axis_aligned ? u[3] : u[1] * pr.array.normal[1] + u[2] * pr.array.normal[2] + u[3] * pr.array.normal[3]
            s >= 0 || (status[i] = "back_array_branch"; U[:, i] .= u; continue)
        end
        U[1, i] = u[1]; U[2, i] = u[2]; U[3, i] = u[3]; ok[i] = true
    end
    r = _p21_columns(pr, U, ok, status)
    return r
end
project_angles_2_1(profile::AbstractDict, angles::AbstractMatrix; units="radians") = project_angles_2_1(profile_projector(profile), angles; units=units)
function project_angles_2_1(p, angles::AbstractVector; units="radians")
    r = project_angles_2_1(p, reshape(collect(angles), 1, :); units=units)
    return (x=r.x[1], y=r.y[1], valid=r.valid[1], status=r.status[1], direction_array=r.direction_array[:, 1],
        direction_camera=r.direction_camera[:, 1], in_frame=r.in_frame[1])
end

# ---- writing 2.1 profiles --------------------------------------------------------------------------------------

"""
    calibration_v2_1_profile(; rig, setting_id, rotation, lens, width, height, sound_speed_m_s, model_ladder_choice,
        metrics, provenance, camera_identity, sample_rate_hz, valid_from=nothing, valid_until=nothing,
        lens_mode=nothing, zfov_deg=nothing, eis_mode=nothing, extra=Dict()) -> Dict

Build and validate a schema-2.1 profile (§2). `rig` is a validated rig Dict (its sha256 in `rig["rig_sha256"]`
when loaded from a file). For the GoPro+D3 presets `device` ("A"/"B") and `camera_chain` are filled as in 2.0.
"""
function calibration_v2_1_profile(; rig, setting_id, rotation, lens, width, height, sound_speed_m_s, model_ladder_choice, metrics,
        provenance, camera_identity, sample_rate_hz, valid_from=nothing, valid_until=nothing, lens_mode=nothing, zfov_deg=nothing,
        eis_mode=nothing, extra=Dict{String,Any}())
    rig = validate_rig(rig) |> r -> (haskey(rig, "rig_sha256") && (r["rig_sha256"] = rig["rig_sha256"]); r)
    any(s -> s["id"] == setting_id, rig["camera"]["settings"]) || throw(ArgumentError("setting $(setting_id) is not one of the rig's camera settings"))
    am = rig_array(rig)
    R = Matrix{Float64}(_pf_matrix(rotation)); euler = _cf_euler_xyz(R)
    norm(_pf_rotation(euler) - R) < 1e-9 || error("rotation is not representable in the Rz*Ry*Rx convention (gimbal lock)")
    family = string(lens["family"])
    params = family == "pinhole" ? Dict{String,Any}() : lens["params"]
    m = match(r"^gopro_d3_([AB])$", rig["rig_id"]); device = m === nothing ? nothing : String(m.captures[1])
    block = Dict{String,Any}("array_id" => rig["array"]["array_id"], "sensor_ids" => am.ids, "recorder_channels" => am.channels,
        "reference_sensor" => am.ids[am.reference], "reference_index" => am.reference, "planar" => am.kind === :planar,
        "normal_array" => am.kind === :planar ? am.normal : nothing, "aperture_m" => am.aperture_m)
    hfov, vfov = _cf_fov_deg(lens, width, height)
    profile = Dict{String,Any}("schema_version" => CLICKER_V2_1_SCHEMA, "rig_id" => rig["rig_id"], "rig" => rig, "setting_id" => string(setting_id),
        "array" => block, "device" => device, "method" => "agnostic",
        "estimator_spec" => Dict{String,Any}("method" => "agnostic", "sample_rate_hz" => Float64(sample_rate_hz)),
        "physical_channels" => am.channels, "reference_channel" => am.reference, "reference_physical_channel" => am.channels[am.reference],
        "geometry_m" => _pf_rows(am.positions), "relative_delay_offsets_s" => zeros(length(am.ids)),
        "sound_speed_m_s" => Float64(sound_speed_m_s), "sound_speed_role" => "runtime_environment",
        "rotation_array_to_camera" => _pf_rows(R), "rotation_euler_xyz_rad" => euler, "width" => Int(width), "height" => Int(height),
        "camera" => _cf_pinhole_view(lens, width, height),
        "lens" => Dict{String,Any}("family" => family, "params" => params, "source" => string(get(lens, "source", "clicker_fit_only"))),
        "lens_mode" => lens_mode, "zfov_deg" => zfov_deg, "eis_mode" => eis_mode, "camera_identity" => camera_identity,
        "camera_chain" => device === nothing ? nothing : get(_CF_DEFAULT_CHAIN, device, nothing),
        "valid_from" => valid_from, "valid_until" => valid_until, "model_ladder_choice" => string(model_ladder_choice),
        "fov_degrees" => [hfov, vfov], "metrics" => metrics, "provenance" => provenance)
    if haskey(lens, "image_circle")
        profile["image_circle"] = lens["image_circle"]
        provenance isa AbstractDict && (provenance["image_circle_source"] = string(get(lens, "source", "lens prior")))
    end
    merge!(profile, extra)
    validate_calibration_2_1(_cf_json_normal(profile))
    return profile
end

"""    write_calibration_v2_1(path; kwargs...) -> Dict: `calibration_v2_1_profile(; kwargs...)`, validated, written as JSON."""
function write_calibration_v2_1(path::AbstractString; kwargs...)
    profile = calibration_v2_1_profile(; kwargs...)
    write_json(path, profile)
    return profile
end
