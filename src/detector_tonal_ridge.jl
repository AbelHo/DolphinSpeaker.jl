module TonalRidge

using FFTW
using LinearAlgebra: mul!
using JSON

const CHUNK_SECONDS = 32
const MAX_PROPOSAL_SECONDS = 4.6
const DEFAULT_PROFILE = joinpath(@__DIR__, "tonal_ridge_profile.json")
const Proposal = NTuple{19,Float32}

struct Scale
    window_ms::Float64
    hop_ms::Float64
    low_hz::Float64
    high_hz::Float64
    seed_db::Float64
    side_db::Float64
    max_slope::Float64
    gap_ms::Float64
end

struct Node
    feature::Int
    threshold::Float64
    left::Int
    right::Int
    value::Float64
end

struct Model
    scales::Vector{Scale}
    trees::Vector{Vector{Node}}
    intercept::Float64
    threshold::Float64
    nms_iou::Float64
    name::String
end

function load_model(path=DEFAULT_PROFILE)
    profile = JSON.parsefile(path)
    profile["mode"] == "histogram" || throw(ArgumentError("Unsupported ridge profile score"))
    scales = [Scale(s["window_ms"], s["hop_ms"], s["low_hz"], s["high_hz"],
                    s["seed_db"], s["side_db"], s["max_slope"], s["gap_ms"]) for s in profile["scales"]]
    # The research export stores zero-based feature and child indices.
    trees = [[Node(Int(n[1]) + 1, n[2], Int(n[3]) + 1, Int(n[4]) + 1, n[5])
              for n in tree] for tree in profile["trees"]]
    isempty(scales) && throw(ArgumentError("A ridge profile needs at least one scale"))
    all(s -> 0 < s.hop_ms <= s.window_ms && 0 <= s.low_hz < s.high_hz && s.gap_ms > 0, scales) ||
        throw(ArgumentError("Invalid ridge STFT scale configuration"))
    isempty(trees) && throw(ArgumentError("A ridge profile needs fitted trees"))
    for tree in trees
        isempty(tree) && throw(ArgumentError("Empty ridge decision tree"))
        for (i,node) in enumerate(tree)
            node.feature == 0 && isfinite(node.value) && continue
            1 <= node.feature <= 56 && i < node.left <= length(tree) && i < node.right <= length(tree) &&
                isfinite(node.threshold) || throw(ArgumentError("Invalid ridge decision tree node"))
        end
    end
    isfinite(profile["intercept"]) && isfinite(profile["threshold"]) && 0 < profile["nms_iou"] < 1 ||
        throw(ArgumentError("Invalid ridge operating point"))
    return Model(scales, trees, profile["intercept"], profile["threshold"],
                 profile["nms_iou"], profile["profile_name"])
end

function score(model, values)
    total = model.intercept
    @inbounds for tree in model.trees
        i = 1
        node = first(tree)
        while node.feature > 0
            i = values[node.feature] <= node.threshold ? node.left : node.right
            node = tree[i]
        end
        total += node.value
    end
    return total
end

# Spectrogram columns are consecutive centered frames. Keep each FFT work
# buffer independent of the length of the recording and reuse its plan.
function spectra(samples, nfft, hop, first_bin, last_bin; phase_needed=false)
    frames = fld(length(samples), hop) + 1
    bins = last_bin - first_bin + 1
    power = Matrix{Float32}(undef, bins, frames)
    phase = phase_needed ? similar(power) : Matrix{Float32}(undef, 0, 0)
    crest = phase_needed ? zeros(Float32, frames) : Float32[]
    cosine_step = 2π / nfft
    win = Float32[0.5 - 0.5 * cos(k * cosine_step) for k in 0:nfft-1]
    buf = zeros(Float32, nfft)
    signal = Vector{ComplexF32}(undef, fld(nfft, 2) + 1)
    plan = plan_rfft(buf; flags=FFTW.ESTIMATE)
    half = fld(nfft, 2)
    @inbounds for frame in 1:frames
        first_sample = (frame - 1) * hop - half
        peak = 0f0
        square = 0f0
        for i in 1:nfft
            pos = first_sample + i
            sample = 1 <= pos <= length(samples) ? Float32(samples[pos]) : 0f0
            buf[i] = sample * win[i]
            if phase_needed
                peak = max(peak, abs(sample))
                square += sample * sample
            end
        end
        mul!(signal, plan, buf)
        for k in 1:bins
            z = signal[first_bin + k]
            power[k, frame] = 20f0 * log10(max(abs(z), 1f-11))
            phase_needed && (phase[k, frame] = angle(z))
        end
        phase_needed && (crest[frame] = peak / max(1f-8, sqrt(square / nfft)))
    end
    return power, phase, crest
end

"""Nearby order-statistic noise floor, evaluated at fixed intervals."""
function background(levels, step, decimation, quantile)
    bins, frames = size(levels)
    knots = 0:step:frames-1
    reference = Matrix{Float32}(undef, bins, length(knots))
    sample = Float32[]
    @inbounds for (j, center) in enumerate(knots)
        times = max(0, center - step):decimation:min(frames - 1, center + step - 1)
        resize!(sample, length(times))
        index = floor(Int, quantile * (length(times) - 1)) + 1
        for k in 1:bins
            for (l, t) in enumerate(times)
                sample[l] = levels[k, t + 1]
            end
            reference[k, j] = partialsort!(sample, index)
        end
    end
    bg = similar(levels)
    @inbounds for t in 0:frames-1
        knot = fld(t, step) + 1
        after = min(knot + 1, size(reference, 2))
        x = Float32(mod(t, step) / step)
        for k in 1:bins
            bg[k, t + 1] = (1f0 - x) * reference[k, knot] + x * reference[k, after]
        end
    end
    return bg
end

@inline function sideband(level, k, t)
    @inbounds begin
        left = (level[k-2, t] + level[k-3, t] + level[k-4, t]) / 3.0
        right = (level[k+2, t] + level[k+3, t] + level[k+4, t]) / 3.0
        return level[k, t] - max(left, right)
    end
end

mutable struct ActiveRidge
    first::Int
    last::Int
    low::Float64
    high::Float64
    sum_bin::Float64
    support::Int
    sum_excess::Float64
    peak::Float64
    sum_side::Float64
    initial_bin::Float64
    last_bin::Float64
    sum_turn::Float64
    sum_broad::Float64
    sum_speed::Float64
    first_peak::Int
    last_peak::Int
    slope::Float64
    previous_peak::Float64
    sum_turn_squared::Float64
    gentle::Int
    sum_tip::Float64
end

ActiveRidge() = ActiveRidge(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)

function reset!(a::ActiveRidge, t, k)
    a.first = a.last = a.first_peak = a.last_peak = t
    a.low = a.high = a.initial_bin = a.last_bin = k
    a.sum_bin = a.support = a.sum_excess = a.peak = a.sum_side = a.sum_turn = 0
    a.sum_broad = a.sum_speed = a.slope = a.previous_peak = a.sum_turn_squared = a.gentle = a.sum_tip = 0
    return nothing
end

@inline function ridge_strength(r)
    duration = r[2] - r[1]
    return r[6] + 0.5f0*r[8] + 3f0*min(0.3f0, duration) +
           0.002f0*min(1000f0, r[4]-r[3]) - 1.3f0*r[12]
end

@inline function shortlisted(r)
    return ridge_strength(r) >= 11.6 || (
        r[2] - r[1] >= 0.082 && r[6] >= 5.0 && r[8] >= 5.2 && r[10] >= 0.78
    )
end

function ridge_rows!(rows, samples, fs, scale, scale_id, channel, origin, core_left, core_right, file_end)
    nfft = max(32, 2round(Int, fs * scale.window_ms / 2000))
    hop_samples = max(1, round(Int, fs * scale.hop_ms / 1000))
    length(samples) < max(3, hop_samples) && return
    first_bin = max(0, floor(Int, scale.low_hz * nfft / fs) - 5)
    last_bin = min(fld(nfft, 2), floor(Int, scale.high_hz * nfft / fs) + 5)
    lo = max(4, ceil(Int, scale.low_hz * nfft / fs) - first_bin) + 1
    hi = min(last_bin - first_bin - 4, floor(Int, scale.high_hz * nfft / fs) - first_bin) + 1
    lo > hi && return
    power, _, _ = spectra(samples, nfft, hop_samples, first_bin, last_bin)
    noise = background(power, max(1, round(Int, 2fs / hop_samples)), 6, 0.64)
    bins, frames = size(power)
    dt = hop_samples / fs
    width = fs / nfft
    min_frames = max(3, ceil(Int, .034 / dt))
    max_gap = max(1, round(Int, scale.gap_ms / 1000 / dt))
    max_jump = scale.max_slope * dt / width
    tracks = [ActiveRidge() for _ in 1:min(128, bins)]
    peaks = Vector{NTuple{5,Float64}}(undef, bins)
    assigned = falses(length(tracks))
    @inbounds for t in 0:frames+max_gap
        fill!(assigned, false)
        for a in tracks
            a.support == 0 && continue
            t - a.last <= max_gap && continue
            support = a.support
            span = a.last - a.first + 1
            if support >= min_frames && span*dt <= 4.5 && support/span >= 0.55
                start = origin/fs + a.first*dt
                stop = origin/fs + a.last*dt
                midpoint = (start + stop)*fs*0.5
                if (core_left == 0 || midpoint >= core_left) &&
                   (core_right == file_end || midpoint < core_right)
                    row = Proposal((max(0, start-dt), min(file_end/fs, stop+dt), a.low*width,
                         a.high*width, a.sum_bin/support*width, a.sum_excess/support, a.peak,
                         a.sum_side/support, abs(a.last_bin-a.initial_bin)*width, support/span,
                         a.sum_turn/support, a.sum_broad/support, scale_id, channel-1,
                         a.sum_speed/support*width/dt, (a.last_peak-a.first_peak)*dt,
                         a.sum_turn_squared/support, a.gentle/support, a.sum_tip/support))
                    shortlisted(row) && push!(rows, row)
                end
            end
            a.support = 0
        end
        t >= frames && continue
        frame = t+1
        broad = 0.0
        for k in lo:3:hi
            broad += clamp(power[k, frame] - noise[k, frame], -4.0, 15.0)
        end
        broad /= length(lo:3:hi)
        count = 0
        for k in lo:hi
            p = power[k, frame]
            (p < power[k-1, frame] || p <= power[k+1, frame]) && continue
            excess = p - noise[k, frame] - 0.7max(0.0, broad-1)
            excess < scale.seed_db && continue
            side = sideband(power, k, frame)
            side < scale.side_db && continue
            denominator = power[k-1, frame] - 2.0p + power[k+1, frame]
            center = denominator < -0.001 ? k - 1 + 0.5*(power[k-1, frame]-power[k+1, frame])/denominator : k-1
            count += 1
            peaks[count] = (center+first_bin, excess, side,
                            min(excess,24)+0.30min(side,25), p-max(power[k-1,frame],power[k+1,frame]))
        end
        for _ in 1:count
            best_peak = 1
            best_quality = -1.0
            for i in 1:count
                if peaks[i][4] > best_quality
                    best_peak = i
                    best_quality = peaks[i][4]
                end
            end
            k, excess, side, _, tip = peaks[best_peak]
            peaks[best_peak] = (k, excess, side, -2, tip)
            best_track = 0
            empty = 0
            best_cost = Inf
            for j in eachindex(tracks)
                a = tracks[j]
                if a.support == 0
                    empty == 0 && (empty = j)
                    continue
                end
                assigned[j] && continue
                elapsed = t-a.last
                jump = k-a.last_bin
                abs(jump) > 1+max_jump*elapsed && continue
                cost = abs(jump-a.slope*elapsed)+0.36abs(jump)+0.42(elapsed-1)-0.19min(a.support,10)
                if cost < best_cost
                    best_track = j
                    best_cost = cost
                end
            end
            if best_track == 0
                empty == 0 && continue
                a = tracks[empty]
                reset!(a, t, k)
                assigned[empty] = true
            else
                a = tracks[best_track]
                slope = (k-a.last_bin)/(t-a.last)
                turn = slope-a.slope
                a.sum_turn += abs(turn)
                a.sum_speed += abs(slope)
                a.sum_turn_squared += turn^2
                a.gentle += abs(slope) <= 0.65max_jump
                a.slope += 0.52turn
                assigned[best_track] = true
            end
            a.last = t
            a.low = min(a.low, k)
            a.high = max(a.high, k)
            a.sum_bin += k
            a.support += 1
            a.sum_excess += min(24.0, excess)
            a.peak = max(a.peak, excess)
            a.sum_side += min(25.0, side)
            a.last_bin = k
            a.sum_broad += max(0.0, broad)
            if excess >= a.peak-3
                a.last_peak = t
                if a.previous_peak < a.peak-3
                    a.first_peak = t
                end
            end
            a.previous_peak = max(a.previous_peak, excess)
            a.sum_tip += tip
        end
    end
    return nothing
end

include("detector_tonal_ridge_path.jl")
include("detector_tonal_ridge_scan.jl")

end # module
