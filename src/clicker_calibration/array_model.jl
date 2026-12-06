# Generic acoustic array model (T20): rig file `calibrate_rig/rig/1`, N-channel far-field delays -> direction,
# validity status and a single-rig per-click quality record. Contract: docs/calibrate_rig_contract.md (§1, §5).
# Included inside ClickerCalibration after physical_fit.jl. Definitions only; loading does no I/O.
#
# Delay convention (as project_tdoas): dt_i = t_i - t_ref, (p_i - p_ref)·u = -c·dt_i, u = unit direction from the
# array to the source, array frame x right, y up, z forward.

const RIG_SCHEMA_V1 = "calibrate_rig/rig/1"
const RIG_FRAME = "x_right_y_up_z_forward"
const ARRAY_SVD_TOL = 1e-3                 # σ2/σ1 (collinear) and σ3/σ1 (planar) thresholds
const ARRAY_HINT_TOL = 1e-3                # |n·front_hint| below this: the front side is undefined
const ARRAY_MIN_SPACING_M = 0.01
const ARRAY_DEFAULT_TIMING_SIGMA_S = 1 / 192000
const ARRAY_MIN_DIRECTION_NORM = 1e-6       # non-planar |v| below this: no direction (T29/M02)

_am_refuse(msg) = throw(ArgumentError(msg))

"""
    ArrayModel

Precomputed far-field model of one acoustic array (N ≥ 3 sensors): geometry, reference, planar/non-planar
classification, the in-plane (planar) or 3-D (non-planar) least-squares solver and the tolerances.
Build it with [`ArrayModel(positions; ...)`](@ref), [`rig_array`](@ref) or [`array_from_profile`](@ref).
"""
struct ArrayModel
    ids::Vector{String}
    channels::Vector{Int}
    positions::Matrix{Float64}         # N×3, array frame, metres
    reference::Int                     # 1-based sensor index
    others::Vector{Int}                # non-reference sensors, in sensor order
    kind::Symbol                       # :planar or :nonplanar
    normal::Vector{Float64}            # planar: unit normal towards the front hint; non-planar: NaN
    e1::Vector{Float64}; e2::Vector{Float64}   # planar in-plane basis
    axis_aligned::Bool                 # planar with n = +z, e1 = x, e2 = y exactly (the D3 bit-identical path)
    baselines::Matrix{Float64}         # (N-1)×3, p_i - p_ref
    plane_baselines::Matrix{Float64}   # planar: (N-1)×2 in-plane coordinates
    solver::Any                        # the square in-plane matrix (planar N = 3) or a QR factorization
    pinv::Matrix{Float64}              # planar 2×(N-1), non-planar 3×(N-1) pseudo-inverse of the baseline matrix
    aperture_m::Float64
    position_uncertainty_m::Float64
    singular_values::Vector{Float64}
end

Base.show(io::IO, a::ArrayModel) = print(io, "ArrayModel(N=", length(a.ids), ", ", a.kind, ", ref=", a.ids[a.reference],
    ", aperture=", round(a.aperture_m; digits=4), " m)")

"""
    ArrayModel(positions; reference_index=size(positions,1), ids=nothing, channels=nothing,
               front_hint=[0,0,1], position_uncertainty_m=0.001) -> ArrayModel

`positions` is N×3 (rows = sensors, metres, array frame). Refuses (ArgumentError, plain language): fewer than
3 sensors, sensors at the same place (< 1 cm), collinear sensors, and planar arrays whose plane contains
`front_hint` (§5.1).
"""
function ArrayModel(positions::AbstractMatrix; reference_index::Integer=size(positions, 1), ids=nothing, channels=nothing,
        front_hint=[0.0, 0.0, 1.0], position_uncertainty_m::Real=0.001)
    P = Matrix{Float64}(positions)
    N = size(P, 1)
    size(P, 2) == 3 || _am_refuse("Each sensor position needs three numbers (x, y, z in metres).")
    N >= 3 || _am_refuse("The array has only $N sensor(s). At least 3 are needed to find a direction. Add the missing sensors in the rig settings.")
    all(isfinite, P) || _am_refuse("A sensor position is missing or not a number. Check the sensor positions in the rig settings.")
    ids = ids === nothing ? ["s$(i)" for i in 1:N] : String[string(x) for x in ids]
    channels = channels === nothing ? collect(1:N) : Int[Int(x) for x in channels]
    length(ids) == N && length(channels) == N || _am_refuse("Every sensor needs one id and one recorder channel.")
    allunique(ids) || _am_refuse("Two sensors have the same id. Give every sensor its own name.")
    allunique(channels) || _am_refuse("Two sensors use the same recorder channel. Check the channel of each sensor.")
    1 <= reference_index <= N || _am_refuse("The reference sensor is not one of the array's sensors.")
    for i in 1:N, j in i+1:N
        norm(P[i, :] .- P[j, :]) < ARRAY_MIN_SPACING_M &&
            _am_refuse("Sensors $(ids[i]) and $(ids[j]) are at the same place. Check their positions.")
    end
    position_uncertainty_m >= 0 && isfinite(position_uncertainty_m) || _am_refuse("position_uncertainty_m must be a non-negative number.")
    centred = P .- sum(P; dims=1) ./ N
    F = svd(centred)
    σ = vcat(F.S, zeros(3 - length(F.S)))
    σ[2] / σ[1] < ARRAY_SVD_TOL && _am_refuse("All sensors lie on one line, so a direction cannot be found (it is only known up to a cone). " *
        "Check the sensor positions, or use an array whose sensors are not in a line.")
    others = [i for i in 1:N if i != reference_index]
    B = P[others, :] .- permutedims(P[reference_index, :])
    aperture = maximum(norm(P[i, :] .- P[j, :]) for i in 1:N for j in i+1:N)
    if σ[3] / σ[1] < ARRAY_SVD_TOL
        hint = Float64.(collect(front_hint))
        length(hint) == 3 && all(isfinite, hint) && norm(hint) > 0 || _am_refuse("front_hint must be three numbers (a direction).")
        hint ./= norm(hint)
        flat = maximum(abs.(P[:, 3] .- P[reference_index, 3])) < 1e-12
        if flat && abs(hint[3]) >= ARRAY_HINT_TOL
            # plane z = const: keep the exact axes, so the D3 path reproduces project_tdoas bit for bit
            n = [0.0, 0.0, sign(hint[3])]
            e1 = [1.0, 0.0, 0.0]; e2 = [0.0, sign(hint[3]), 0.0]
        else
            n = Vector{Float64}(F.Vt[3, :]); n ./= norm(n)
            e1 = Vector{Float64}(F.Vt[1, :]); e1 ./= norm(e1)
            abs(dot(n, hint)) < ARRAY_HINT_TOL && _am_refuse("The sensors lie in a plane that contains the forward direction, so the program " *
                "cannot tell which side the sounds come from. In the rig settings, set 'front_hint' to a direction pointing to the side where the sounds are.")
            dot(n, hint) < 0 && (n = -n)
            e2 = cross(n, e1)       # right-handed (e1, e2, n)
        end
        axis_aligned = flat && n == [0.0, 0.0, 1.0] && e1 == [1.0, 0.0, 0.0] && e2 == [0.0, 1.0, 0.0]
        B2 = axis_aligned ? B[:, 1:2] : hcat(B * e1, B * e2)
        # square: what the plain `B2 \ dt` of project_tdoas does (triangular solve, else LU), factorized once
        solver = size(B2, 1) == 2 ? (istril(B2) || istriu(B2) ? B2 : lu(B2)) : qr(B2)
        return ArrayModel(ids, channels, P, Int(reference_index), others, :planar, n, e1, e2, axis_aligned, B, B2, solver,
            pinv(B2), aperture, Float64(position_uncertainty_m), σ)
    end
    nan3 = fill(NaN, 3)
    return ArrayModel(ids, channels, P, Int(reference_index), others, :nonplanar, nan3, nan3, nan3, false, B, zeros(0, 2), qr(B),
        pinv(B), aperture, Float64(position_uncertainty_m), σ)
end

"""The D3 test: the array model is the fixed planar 0.18 m triangle of `clicker_geometry()` with reference = sensor 3."""
is_d3_array(a::ArrayModel) = size(a.positions) == (3, 3) && a.reference == 3 && a.axis_aligned &&
    maximum(abs.(a.positions .- clicker_geometry())) < 1e-12

# ---------------------------------------------------------------------------------------------------------------
# rig.json

_rig_get(d, k, what) = (d isa AbstractDict && haskey(d, k)) ? d[k] : _am_refuse("The rig file lacks $(what)$(k).")
_rig_num(x) = x isa Real && !(x isa Bool) && isfinite(x)

"""
    validate_rig(rig::AbstractDict) -> Dict{String,Any}

Check a `calibrate_rig/rig/1` rig (docs/calibrate_rig_contract.md §1) and return a normalised copy (string keys).
Refusals are `ArgumentError`s with a plain-language message saying what to fix.
"""
function validate_rig(rig::AbstractDict)
    r = _cf_json_normal(rig)
    get(r, "schema_version", nothing) == RIG_SCHEMA_V1 || _am_refuse("This is not a rig file (schema_version must be \"$RIG_SCHEMA_V1\").")
    id = _rig_get(r, "rig_id", "")
    id isa AbstractString && occursin(r"^[A-Za-z0-9_.-]+$", id) || _am_refuse("rig_id may only contain letters, digits, '_', '.' and '-'.")
    frames = get(r, "frames", Dict("array" => RIG_FRAME, "camera" => RIG_FRAME))
    frames isa AbstractDict && get(frames, "array", RIG_FRAME) == RIG_FRAME && get(frames, "camera", RIG_FRAME) == RIG_FRAME ||
        _am_refuse("This rig file uses an unsupported axis convention (frames must be \"$RIG_FRAME\").")
    camera = _rig_get(r, "camera", "")
    _rig_get(camera, "name", "camera.") isa AbstractString || _am_refuse("camera.name must be text.")
    get(camera, "match", Dict()) isa AbstractDict || _am_refuse("camera.match must be an object.")
    settings = _rig_get(camera, "settings", "camera.")
    settings isa AbstractVector && !isempty(settings) || _am_refuse("The rig needs at least one camera setting (camera.settings).")
    sids = [string(_rig_get(s, "id", "camera.settings[].")) for s in settings]
    all(s -> occursin(r"^[a-z0-9_]+$", s), sids) || _am_refuse("Camera setting ids may only contain lower-case letters, digits and '_'.")
    allunique(sids) || _am_refuse("Two camera settings have the same id.")
    # T29 v4: how much later the picture shows what the camera's own sound hears (picture time minus camera-audio time)
    lag = get(camera, "video_lag_s", nothing)
    lag === nothing || (_rig_num(lag) && abs(lag) <= 5) || _am_refuse("camera.video_lag_s must be a number of seconds between -5 and 5.")
    lsd = get(camera, "video_lag_sd_s", nothing)
    lsd === nothing || (_rig_num(lsd) && 0 <= lsd <= 5) || _am_refuse("camera.video_lag_sd_s must be a number of seconds between 0 and 5.")
    lsd === nothing || lag !== nothing || _am_refuse("camera.video_lag_sd_s needs camera.video_lag_s.")
    get(camera, "video_lag_source", "") isa AbstractString || _am_refuse("camera.video_lag_source must be text.")
    array = _rig_get(r, "array", "")
    haskey(array, "recorders") && _am_refuse("Not supported yet: the channels must be sample-synchronous. Record all sensors on one recorder.")
    sensors = _rig_get(array, "sensors", "array.")
    sensors isa AbstractVector || _am_refuse("array.sensors must be a list.")
    length(sensors) >= 3 || _am_refuse("The array has only $(length(sensors)) sensor(s). At least 3 are needed to find a direction. Add the missing sensors in the rig settings.")
    for s in sensors
        p = _rig_get(s, "position_m", "array.sensors[].")
        p isa AbstractVector && length(p) == 3 && all(_rig_num, p) || _am_refuse("Sensor $(get(s, "id", "?")) needs a position of three numbers in metres.")
        ch = _rig_get(s, "recorder_channel", "array.sensors[].")
        ch isa Integer && ch >= 1 || _am_refuse("Sensor $(get(s, "id", "?")) needs a recorder channel number (1, 2, ...).")
    end
    recorder = _rig_get(array, "recorder", "array.")
    recorder isa AbstractDict || _am_refuse("Not supported yet: the channels must be sample-synchronous. Record all sensors on one recorder.")
    nch = get(recorder, "n_channels", nothing)
    nch === nothing || (nch isa Integer && all(s -> s["recorder_channel"] <= nch, sensors)) ||
        _am_refuse("A sensor uses a channel number larger than the recorder's $(nch) channels.")
    ids = [string(s["id"]) for s in sensors]
    ref = string(_rig_get(array, "reference", "array."))
    ref in ids || _am_refuse("The reference sensor \"$ref\" is not one of the array's sensors.")
    rig_array(r)                                   # geometry refusals (collinear, coincident, front side)
    medium = get(r, "medium", "water")
    medium in ("water", "air") || _am_refuse("medium must be \"water\" or \"air\".")
    c = get(r, "sound_speed_m_s", nothing)
    lo, hi = medium == "water" ? (1400, 1600) : (300, 360)
    c === nothing || (_rig_num(c) && lo <= c <= hi) || _am_refuse("The sound speed must be between $lo and $hi m/s in $medium.")
    sync = _rig_get(r, "sync", "")
    method = _rig_get(sync, "method", "sync.")
    method in ("camera_audio", "marked_event", "offset", "sync_tone") || _am_refuse("sync.method must be camera_audio, marked_event, offset or sync_tone.")
    method == "offset" && !_rig_num(get(sync, "offset_s", nothing)) && _am_refuse("sync method 'offset' needs offset_s (seconds).")
    # T29: sync tone (a tone into the camera's sound and one recorder channel) and per-recording sync (each video file with
    # its own recorder file)
    if method == "sync_tone"
        tch = get(sync, "recorder_channel", nothing)
        tch isa Integer && tch >= 1 || _am_refuse("The sync tone needs the recorder channel that carries it (sync.recorder_channel, 1, 2, ...).")
        nch === nothing || tch <= nch || _am_refuse("The sync tone channel $tch is larger than the recorder's $(nch) channels.")
        any(s -> s["recorder_channel"] == tch, sensors) && _am_refuse("The sync tone channel $tch is also a hydrophone's channel. Give the tone its own channel.")
        band = get(sync, "band_hz", nothing)
        band === nothing || (band isa AbstractVector && length(band) == 2 && all(_rig_num, band) && 0 < band[1] < band[2]) ||
            _am_refuse("sync.band_hz must be two frequencies [low, high] in Hz.")
        eband = get(sync, "end_band_hz", nothing)       # T29 phase 2: a second (end) tone, e.g. the old device's 2 kHz
        eband === nothing || (eband isa AbstractVector && length(eband) == 2 && all(_rig_num, eband) && 0 < eband[1] < eband[2]) ||
            _am_refuse("sync.end_band_hz must be two frequencies [low, high] in Hz.")
        get(sync, "timing", "matched_filter") in ("matched_filter", "onset") || _am_refuse("sync.timing must be matched_filter or onset.")
    end
    get(sync, "mode", "continuous") in ("continuous", "per_recording") || _am_refuse("sync.mode must be continuous or per_recording.")
    source = get(r, "source", Dict())
    source isa AbstractDict && get(source, "kind", "clicker") in ("clicker", "pinger", "tap", "other") ||
        _am_refuse("source.kind must be clicker, pinger, tap or other.")
    return r
end

"""    load_rig(path) -> Dict{String,Any}: read and validate a rig.json; adds `rig_sha256`."""
function load_rig(path::AbstractString)
    rig = validate_rig(read_json(path))
    rig["rig_sha256"] = sha256_file(path)
    return rig
end

"""    rig_preset_path(name) -> path of a bundled preset (`"A"`, `"B"`, `"gopro_d3_A"`, `"gopro_d3_B"`)."""
function rig_preset_path(name)
    n = string(name); n in ("A", "B") && (n = "gopro_d3_" * n)
    path = joinpath(@__DIR__, "rigs", n * ".json")
    isfile(path) || throw(ArgumentError("no bundled rig preset $(name)"))
    return path
end

"""    rig_array(rig) -> ArrayModel from a (validated or raw) rig Dict."""
function rig_array(rig::AbstractDict)
    array = rig["array"]; sensors = array["sensors"]
    ids = [string(s["id"]) for s in sensors]
    P = reduce(vcat, [permutedims(Float64.(s["position_m"])) for s in sensors])
    ref = findfirst(==(string(array["reference"])), ids)
    ref === nothing && _am_refuse("The reference sensor \"$(array["reference"])\" is not one of the array's sensors.")
    return ArrayModel(P; reference_index=ref, ids=ids, channels=[Int(s["recorder_channel"]) for s in sensors],
        front_hint=Float64.(get(array, "front_hint", [0.0, 0.0, 1.0])),
        position_uncertainty_m=Float64(get(array, "position_uncertainty_m", 0.001)))
end

"""
    array_from_profile(profile) -> ArrayModel

From a 2.1 profile (`array` block + `geometry_m`) or a 2.0 profile (the D3: channels 3,4,5, reference index 3).
"""
function array_from_profile(profile::AbstractDict)
    P = _pf_matrix(profile["geometry_m"])
    block = get(profile, "array", nothing)
    if block isa AbstractDict
        rig = get(profile, "rig", nothing)
        hint = rig isa AbstractDict ? get(get(rig, "array", Dict()), "front_hint", [0.0, 0.0, 1.0]) : [0.0, 0.0, 1.0]
        unc = rig isa AbstractDict ? get(get(rig, "array", Dict()), "position_uncertainty_m", 0.001) : 0.001
        return ArrayModel(P; reference_index=Int(block["reference_index"]), ids=block["sensor_ids"], channels=block["recorder_channels"],
            front_hint=Float64.(hint), position_uncertainty_m=Float64(unc))
    end
    return ArrayModel(P; reference_index=Int(get(profile, "reference_channel", 3)), ids=["h3", "h4", "h5"],
        channels=Int.(get(profile, "physical_channels", [3, 4, 5])))
end

# ---------------------------------------------------------------------------------------------------------------
# delays -> direction

"""Tolerance on | |v| - 1 | for non-planar arrays (§5.2)."""
_am_norm_tol(a::ArrayModel, c, timing_sigma_s) = 3 * (timing_sigma_s * c + a.position_uncertainty_m) / a.aperture_m

# Reference-relative delays of the non-reference sensors, in seconds, into `buf`. Returns a status ("" = ok).
function _am_delays!(buf, a::ArrayModel, d, scale)
    N = length(a.ids); n = length(d)
    if n == N
        for j in 1:N
            isfinite(d[j]) || return "nonfinite_tdoa"
        end
        abs(Float64(d[a.reference]) * scale) > 1e-12 && return "invalid_reference"
        for (k, i) in enumerate(a.others); buf[k] = Float64(d[i]) * scale; end
    elseif n == N - 1
        for j in 1:n
            isfinite(d[j]) || return "nonfinite_tdoa"
            buf[j] = Float64(d[j]) * scale
        end
    else
        throw(ArgumentError("delays must have $N (all sensors, reference = 0) or $(N-1) (non-reference sensors) entries; got $n"))
    end
    return ""
end

function _am_scale(units, fs)
    units in ("samples", "seconds") || throw(ArgumentError("units must be samples or seconds"))
    units == "seconds" && return 1.0
    fs isa Real && isfinite(fs) && fs > 0 || throw(ArgumentError("positive finite fs in Hz required for sample delays"))
    return 1.0 / Float64(fs)
end

# Core solve on non-reference delays `dt` (seconds, already offset-corrected). Returns (u1,u2,u3,status,norm).
# `F \ dt` == ldiv!(F, copy(dt)): same LAPACK solve, without allocating (`sbuf` holds the copy).
_am_ldiv(F::LU, dt, sbuf) = (copyto!(sbuf, dt); ldiv!(F, sbuf))
_am_ldiv(F, dt, sbuf) = F \ dt

_am_solve(a::ArrayModel, dt, c, tol, sbuf=similar(dt)) = _am_solve(a.solver, a, dt, c, tol, sbuf)   # function barrier on the solver type

function _am_solve(solver, a::ArrayModel, dt, c, tol, sbuf)
    if a.kind === :planar
        s = _am_ldiv(solver, dt, sbuf)
        w1 = -s[1] * c; w2 = -s[2] * c             # = -(B \ dt) .* c of project_tdoas, element by element
        disk = w1 * w1 + w2 * w2                   # = sum(abs2, uv) for two entries
        disk <= 1.0 || return (NaN, NaN, NaN, "impossible_tdoa", sqrt(disk))
        h = sqrt(1.0 - disk)
        a.axis_aligned && return (w1, w2, h, "ok", sqrt(disk))
        e1 = a.e1; e2 = a.e2; n = a.normal
        return (w1 * e1[1] + w2 * e2[1] + h * n[1], w1 * e1[2] + w2 * e2[2] + h * n[2], w1 * e1[3] + w2 * e2[3] + h * n[3], "ok", sqrt(disk))
    end
    s = solver \ dt
    v1 = -s[1] * c; v2 = -s[2] * c; v3 = -s[3] * c
    nv = sqrt(v1 * v1 + v2 * v2 + v3 * v3)
    # T29/M02: a zero (or numerically zero) vector has no direction; refuse it BEFORE the norm tolerance, which can
    # reach 1 for a compact array (then |0 - 1| <= tol would pass and v/|v| be NaN)
    (isfinite(nv) && nv > ARRAY_MIN_DIRECTION_NORM) || return (NaN, NaN, NaN, "impossible_tdoa", nv)
    abs(nv - 1) <= tol || return (NaN, NaN, NaN, "impossible_tdoa", nv)
    return (v1 / nv, v2 / nv, v3 / nv, "ok", nv)
end

function _am_residual(a::ArrayModel, u1, u2, u3, dt, c)
    m = length(dt); m == 0 && return NaN
    s = 0.0
    for k in 1:m
        r = (a.baselines[k, 1] * u1 + a.baselines[k, 2] * u2 + a.baselines[k, 3] * u3) / c + dt[k]
        s += r * r
    end
    return sqrt(s / m)
end

"""
    delays_to_direction(a::ArrayModel, delays::AbstractVector; c, fs=nothing, units="samples", offsets_s=nothing,
                        timing_sigma_s=nothing) -> NamedTuple
    delays_to_direction(a, delays::AbstractMatrix; ...) -> NamedTuple of columns

Far-field direction (array frame, unit vector towards the source) from reference-relative delays: either N
entries (all sensors in sensor order, reference = 0) or N-1 (non-reference sensors in order). Planar arrays:
in-plane least squares + front hemisphere (towards the normal), `impossible_tdoa` outside the unit disk, never
clamped. Non-planar arrays: full-sphere least squares, `impossible_tdoa` when | |v| - 1 | exceeds the
tolerance of §5.2 (`timing_sigma_s` defaults to one sample, or 1/192 kHz for second-valued delays).
`offsets_s` (optional) are subtracted from the first `length(offsets_s)` non-reference delays (the M3
diagnostic). Vector input returns `(u, valid, status, residual_s, norm)`; matrix input (one row per click) returns
`(U::3×n, valid, status, residual_s, norm)`.
"""
function delays_to_direction(a::ArrayModel, delays::AbstractVector; c, fs=nothing, units="samples", offsets_s=nothing, timing_sigma_s=nothing)
    r = delays_to_direction(a, reshape(collect(delays), 1, :); c=c, fs=fs, units=units, offsets_s=offsets_s, timing_sigma_s=timing_sigma_s)
    return (u=r.U[:, 1], valid=r.valid[1], status=r.status[1], residual_s=r.residual_s[1], norm=r.norm[1])
end

function delays_to_direction(a::ArrayModel, delays::AbstractMatrix; c, fs=nothing, units="samples", offsets_s=nothing, timing_sigma_s=nothing)
    c isa Real && isfinite(c) && c > 0 || throw(ArgumentError("sound speed must be positive finite m/s"))
    scale = _am_scale(units, fs)
    sigma = timing_sigma_s !== nothing ? Float64(timing_sigma_s) : (units == "samples" ? scale : ARRAY_DEFAULT_TIMING_SIGMA_S)
    tol = _am_norm_tol(a, c, sigma)
    n = size(delays, 1); m = length(a.others)
    U = fill(NaN, 3, n); valid = falses(n); status = fill("", n); residual = fill(NaN, n); nrm = fill(NaN, n)
    offsets = offsets_s === nothing ? Float64[] : Float64.(collect(offsets_s))
    _am_direction_loop!(a.solver, a, delays, scale, Float64(c), tol, offsets, U, valid, status, residual, nrm)
    return (U=U, valid=valid, status=status, residual_s=residual, norm=nrm)
end

# The per-click loop behind a function barrier on the solver type (no per-click allocation).
function _am_direction_loop!(solver, a, delays, scale, c, tol, offsets, U, valid, status, residual, nrm)
    m = length(a.others); buf = zeros(m); sbuf = zeros(m)
    for i in axes(delays, 1)
        st = _am_delays!(buf, a, view(delays, i, :), scale)
        isempty(st) || (status[i] = st; continue)
        for k in eachindex(offsets); buf[k] = buf[k] - offsets[k]; end
        u1, u2, u3, st, nv = _am_solve(solver, a, buf, c, tol, sbuf)
        status[i] = st; nrm[i] = nv
        st == "ok" || continue
        U[1, i] = u1; U[2, i] = u2; U[3, i] = u3; valid[i] = true
        residual[i] = _am_residual(a, u1, u2, u3, buf, c)
    end
end

"""
    angle_gain_deg_per_sample(a, u; c, fs) -> Float64

Worst-case angular change (degrees) of the direction for a 1-sample delay error (spectral norm of du/d(dt)·1/fs).
"""
function angle_gain_deg_per_sample(a::ArrayModel, u::AbstractVector; c, fs)
    all(isfinite, u) || return NaN
    if a.kind === :planar
        w = [dot(u, a.e1), dot(u, a.e2)]; h = dot(u, a.normal)
        h > 1e-12 || return Inf
        Jw = -Float64(c) .* a.pinv                                        # dw/d(dt), 2×(N-1)
        Ju = hcat(a.e1, a.e2) * Jw .- a.normal * (permutedims(w) * Jw) ./ h # du/d(dt), 3×(N-1)
    else
        Jv = -Float64(c) .* a.pinv; nv = 1.0                             # at |v| = 1
        Ju = (I - u * permutedims(u)) * Jv ./ nv
    end
    return rad2deg(opnorm(Ju) / Float64(fs))
end

"""
    click_quality(a::ArrayModel, delays::AbstractMatrix; c, fs, units="samples", closure_samples=nothing) -> NamedTuple
    click_quality(a, delays::AbstractVector; ...) -> NamedTuple (scalars)

Single-rig per-click quality (§5.3), usable with ONE rig: `residual_s` (RMS delay misfit; identically 0 without
redundancy), `closure_samples` (passed through, e.g. GCC triplet closure from prepare), `disk_or_norm` (planar:
in-plane radius, 1 = grazing; non-planar: |v|, 1 = ideal), `angle_gain_deg_per_sample`, `n_redundant`
(= N-1 - unknowns: N-3 planar, N-4 non-planar) and `status` (§5.4 reasons).
"""
function click_quality(a::ArrayModel, delays::AbstractMatrix; c, fs, units="samples", closure_samples=nothing)
    r = delays_to_direction(a, delays; c=c, fs=fs, units=units)
    n = size(delays, 1)
    gain = [r.valid[i] ? angle_gain_deg_per_sample(a, view(r.U, :, i); c=c, fs=fs) : NaN for i in 1:n]
    closure = closure_samples === nothing ? fill(NaN, n) : Float64.(collect(closure_samples))
    length(closure) == n || throw(DimensionMismatch("one closure value per click required"))
    redundant = length(a.others) - (a.kind === :planar ? 2 : 3)
    return (residual_s=r.residual_s, closure_samples=closure, disk_or_norm=r.norm, angle_gain_deg_per_sample=gain,
        n_redundant=redundant, status=r.status, U=r.U, valid=r.valid)
end

function click_quality(a::ArrayModel, delays::AbstractVector; c, fs, units="samples", closure_samples=nothing)
    q = click_quality(a, reshape(collect(delays), 1, :); c=c, fs=fs, units=units,
        closure_samples=closure_samples === nothing ? nothing : [closure_samples])
    return (residual_s=q.residual_s[1], closure_samples=q.closure_samples[1], disk_or_norm=q.disk_or_norm[1],
        angle_gain_deg_per_sample=q.angle_gain_deg_per_sample[1], n_redundant=q.n_redundant, status=q.status[1], u=q.U[:, 1], valid=q.valid[1])
end
