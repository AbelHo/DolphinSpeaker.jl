# Per-detection click feature table: audio file + Audacity label file -> one CSV row per label.
#
# usage (Julia started in the repo root, e.g. `julia --project=.`):
#   include("src/click_features.jl")        # also loads src/audio.jl (readAudio) when it is not loaded yet
#   set_device__ophk_acoustic_D3()          # optional preset: hydrophones 3:5, ref_channel 3, 5 kHz high-pass
#   df = extract_click_features(aufname, labelfname)
#
# or with explicit settings (no device preset needed):
#   df = extract_click_features(aufname, labelfname; channels=3:5, ref_channel=3, band_pass=[5000, Inf])
#
# The CSV is written next to the label file as `<label file without extension>__features.csv` unless
# `out_csv` is given (`out_csv=nothing` skips writing). See the extract_click_features docstring for the columns.

@isdefined(readAudio) || include(joinpath(@__DIR__, "audio.jl"))
using CSV, DataFrames, DSP, FFTW, Statistics, Printf, LinearAlgebra

"""
    read_audacity_labels(labelfname) -> DataFrame(t_start, t_end, label)

Reads an Audacity label file (`start<TAB>end<TAB>label`). Spectral-selection lines (starting with `\\`) and
blank lines are skipped; a missing end time is set to the start time.
"""
function read_audacity_labels(labelfname)
    t0 = Float64[]; t1 = Float64[]; lab = String[]
    for line in eachline(labelfname)
        s = strip(line)
        (isempty(s) || startswith(s, '\\')) && continue
        f = split(line, '\t')
        push!(t0, parse(Float64, strip(f[1])))
        push!(t1, length(f) >= 2 && !isempty(strip(f[2])) ? parse(Float64, strip(f[2])) : t0[end])
        push!(lab, length(f) >= 3 ? join(f[3:end], '\t') : "")
    end
    return DataFrame(t_start=t0, t_end=t1, label=lab)
end

"""
    read_audio_for_features(aufname) -> (data, fs, scale)

Reads the whole file with `readAudio`. When WAV.jl cannot parse a `.wav` file (e.g. an RF64 file larger than
4 GB, such as the `combined__*.WAV` files), it retries through ffmpeg with `readAudio(...; filetype=".flac")`.
`scale` converts the native integer samples to full scale (±1).
"""
function read_audio_for_features(aufname)
    no_timestamp = Returns(nothing)
    data, fs, nbits = try
        d, f, nb, _, _ = readAudio(aufname; fname2timestamp_func=no_timestamp)
        (d, f, nb)
    catch err
        lowercase(splitext(aufname)[2]) == ".wav" || rethrow()
        @warn "readAudio could not read $aufname with WAV.jl ($(sprint(showerror, err))); retrying through ffmpeg"
        d, f, nb, _, _ = readAudio(aufname; fname2timestamp_func=no_timestamp, filetype=".flac")
        (d, f, nb)
    end
    T = eltype(data)
    scale = T <: Integer ? (isnothing(nbits) ? 1 / float(typemax(T)) : 1 / 2.0^(Int(nbits) - 1)) : 1.0
    return data, fs, scale
end

_cf_default_channels(nch) = (@isdefined(CHANNELS_RELEVANT) && !isempty(CHANNELS_RELEVANT) &&
                             maximum(CHANNELS_RELEVANT) <= nch) ? collect(CHANNELS_RELEVANT) : collect(1:nch)
_cf_default_ref(channels) = (@isdefined(ref_channel) && ref_channel in channels) ? ref_channel : first(channels)
_cf_default_band_pass() = @isdefined(impulsive_band_pass) ? impulsive_band_pass : [5000, Inf]

function _cf_filter(band_pass, fs, order)
    lo, hi = band_pass[1], min(band_pass[2], fs / 2)
    has_lo, has_hi = lo > 0, hi < fs / 2
    resp = has_lo && has_hi ? Bandpass(lo / fs * 2, hi / fs * 2) : has_lo ? Highpass(lo / fs * 2) :
           has_hi ? Lowpass(hi / fs * 2) : nothing
    return isnothing(resp) ? nothing : convert(SecondOrderSections, digitalfilter(resp, Butterworth(order)))
end

# samples i1:i2 of `channels`, scaled to full scale, zero outside the file
function _cf_segment(data, i1, i2, channels, scale)
    N = size(data, 1)
    seg = zeros(i2 - i1 + 1, length(channels))
    j1, j2 = max(i1, 1), min(i2, N)
    for (k, c) in enumerate(channels), i in j1:j2
        @inbounds seg[i-i1+1, k] = data[i, c] * scale
    end
    return seg
end

# contiguous run around index `ip` where v >= thr, as (first, last)
function _cf_run(v, ip, thr)
    a = ip; while a > firstindex(v) && v[a-1] >= thr; a -= 1; end
    b = ip; while b < lastindex(v) && v[b+1] >= thr; b += 1; end
    return a, b
end

_cf_db(x, k) = x > 0 ? k * log10(x) : -Inf

_cf_khz(f) = (r = round(f / 1000; digits=1); isinteger(r) ? string(Int(r)) : string(r))

"""
    extract_click_features(aufname, labelfname; out_csv=<label>__features.csv, kwargs...) -> DataFrame
    extract_click_features(data, fs, labels::DataFrame; scale=1.0, kwargs...) -> DataFrame

One row per label of an Audacity label file (`labels` as returned by `read_audacity_labels`), in file order.
The path method reads the audio with `readAudio` (ffmpeg retry for RF64 WAV, see `read_audio_for_features`) and
writes the CSV unless `out_csv=nothing`.

Each detection is re-centred on the Hilbert-envelope peak of the high-passed `ref_channel` within ±`search_s` of
the label start (where `detect_impulse` puts its labels), and the click window is `pre_s` before to `post_s`
after that peak.

Keywords (defaults follow the device preset globals when they are defined):
- `channels`: channels to measure (default `CHANNELS_RELEVANT` when it fits the file, else all channels).
- `ref_channel`: channel used for the main features (default global `ref_channel` when in `channels`).
- `band_pass`: [low, high] Hz for the time-domain features and TDOA (default global `impulsive_band_pass`).
- `pre_s`, `post_s` (0.25 ms each), `search_s` (0.1 ms), `pad_s` (2 ms of filter padding each side).
- `band_edges_hz`: band-power edges (default 0, 5, 10, 20, ..., 80 kHz, fs/2).
- `max_tdoa_s` (0.15 ms): cross-correlation lag range for the per-channel TDOA columns.
- `noise_block_s` (1 s): block length of the robust noise estimate behind `snr_db`.
- `bout_gap_s` (1 s): a gap longer than this between consecutive detections starts a new `bout_id`.
- `nfft`: FFT length (default 2 × nextpow(2, window length)); `butterworth_order` (4).

Columns (levels are re full scale, i.e. a ±1 full-scale sine has pp = 2):
- `idx` (row in the label file), `t_start`, `t_end`, `label`: copied from the label file.
- `peak_time_s`, `dt_peak_us`: re-centred peak time and its shift from `t_start`.
- `bout_id`, `ici_prev_ms`, `ici_next_ms`: time-sorted neighbour intervals (NaN at the ends).
- `pp`, `pp_db`, `peak_db`, `energy_db`, `rms_db`: high-passed ref channel, click window.
- `noise_rms_db`, `snr_db`: robust (MAD) noise rms of the high-passed ref channel in the detection's
  `noise_block_s` block, and 20·log10(peak / noise rms).
- `dur_10db_us`: duration of the Hilbert envelope above −10 dB of its peak.
- `peak_freq_khz`, `centroid_khz`, `bw_3db_khz`, `bw_10db_khz`, `bw_rms_khz`: Hann-windowed spectrum of the
  ref channel inside `band_pass`.
- `bp_<lo>_<hi>k_db`: energy in each band of `band_edges_hz` (unfiltered ref channel, Hann window,
  normalised so that the bands add up to the window energy).
- `pp_db_ch<c>`: peak-to-peak level of each channel in `channels` (high-passed, same window).
- `tdoa_ch<c>_smp`, `xcorr_ch<c>`: lag (samples, parabolic interpolation, positive = later than `ref_channel`)
  and normalised correlation of each other channel against `ref_channel`.
"""
function extract_click_features(aufname::AbstractString, labelfname::AbstractString;
        out_csv=splitext(labelfname)[1] * "__features.csv", kwargs...)
    labels = read_audacity_labels(labelfname)
    @info "read $(nrow(labels)) labels from $labelfname; reading audio $aufname"
    data, fs, scale = read_audio_for_features(aufname)
    @info "audio: $(size(data, 1)) samples × $(size(data, 2)) channels at $fs Hz"
    df = extract_click_features(data, fs, labels; scale=scale, kwargs...)
    if !isnothing(out_csv)
        CSV.write(out_csv, df)
        @info "wrote $(nrow(df)) rows × $(ncol(df)) columns to $out_csv"
    end
    return df
end

function extract_click_features(data::AbstractMatrix, fs::Real, labels::DataFrame; scale=1.0,
        channels=_cf_default_channels(size(data, 2)), ref_channel=_cf_default_ref(channels),
        band_pass=_cf_default_band_pass(), pre_s=0.25e-3, post_s=0.25e-3, search_s=0.1e-3, pad_s=2e-3,
        band_edges_hz=[0, 5e3, 10e3, 20e3, 30e3, 40e3, 50e3, 60e3, 70e3, 80e3, fs / 2],
        max_tdoa_s=0.15e-3, noise_block_s=1.0, bout_gap_s=1.0, nfft=nothing, butterworth_order=4,
        progress_every=10_000)
    channels = collect(channels)
    ref_channel in channels || throw(ArgumentError("ref_channel $ref_channel is not in channels $channels"))
    maximum(channels) <= size(data, 2) || throw(ArgumentError("channels $channels exceed the file's $(size(data, 2))"))
    r = findfirst(==(ref_channel), channels)
    others = [k for k in eachindex(channels) if k != r]
    @info "click features: channels $channels, ref_channel $ref_channel, band_pass $band_pass Hz, window " *
          "-$(pre_s*1e3)/+$(post_s*1e3) ms"

    N = size(data, 1)
    npre, npost = round(Int, pre_s * fs), round(Int, post_s * fs)
    nsearch, npad, maxlag = round(Int, search_s * fs), round(Int, pad_s * fs), ceil(Int, max_tdoa_s * fs)
    nwin = npre + npost + 1
    nfft = something(nfft, 2 * nextpow(2, nwin))
    sos = _cf_filter(band_pass, fs, butterworth_order)
    hpf(x) = isnothing(sos) ? x : filtfilt(sos, x)

    win = DSP.Windows.hanning(nwin)
    wnorm = mean(abs2, win)
    freqs = (0:nfft÷2) .* (fs / nfft)
    binw = [k == 1 || (iseven(nfft) && k == nfft ÷ 2 + 1) ? 1.0 : 2.0 for k in eachindex(freqs)]
    edges = collect(Float64, band_edges_hz)
    band_bins = [findall(f -> edges[b] <= f < edges[b+1] || (b == length(edges) - 1 && f == edges[end]), freqs)
                 for b in 1:length(edges)-1]
    band_names = ["bp_$(_cf_khz(edges[b]))_$(_cf_khz(edges[b+1]))k_db" for b in 1:length(edges)-1]
    sbins = findall(f -> band_pass[1] <= f <= min(band_pass[2], fs / 2), freqs)
    buf = zeros(nfft)
    plan = plan_rfft(buf)

    # robust noise rms of the high-passed ref channel per block, computed only for blocks holding a detection
    blocklen = max(round(Int, noise_block_s * fs), nwin)
    noise_cache = Dict{Int,Float64}()
    function block_noise(b)
        get!(noise_cache, b) do
            i1 = b * blocklen + 1
            x = vec(hpf(_cf_segment(data, i1 - npad, i1 + blocklen - 1 + npad, [ref_channel], scale)))[npad+1:end-npad]
            x = x[1:max(1, min(length(x), N - i1 + 1))]
            1.4826 * median(abs.(x .- median(x)))
        end
    end

    n = nrow(labels)
    t = labels.t_start
    order = sortperm(t)
    ici_prev = fill(NaN, n); ici_next = fill(NaN, n); bout = zeros(Int, n)
    b = 1
    for (j, i) in enumerate(order)
        if j > 1
            ici_prev[i] = (t[i] - t[order[j-1]]) * 1e3
            ici_prev[i] > bout_gap_s * 1e3 && (b += 1)
        end
        j < n && (ici_next[i] = (t[order[j+1]] - t[i]) * 1e3)
        bout[i] = b
    end

    scalar_names = [:peak_time_s, :dt_peak_us, :pp, :pp_db, :peak_db, :energy_db, :rms_db, :noise_rms_db, :snr_db,
                    :dur_10db_us, :peak_freq_khz, :centroid_khz, :bw_3db_khz, :bw_10db_khz, :bw_rms_khz]
    S = fill(NaN, n, length(scalar_names))
    BP = fill(NaN, n, length(band_names))
    PPC = fill(NaN, n, length(channels))
    TD = fill(NaN, n, length(others)); XC = fill(NaN, n, length(others))

    half = nsearch + max(npre, npost) + maxlag + npad
    for i in 1:n
        il = round(Int, t[i] * fs) + 1                       # 1-based sample of the label start
        i1 = il - half
        seg = _cf_segment(data, i1, il + half, channels, scale)
        seg .-= mean(seg; dims=1)
        hp = hpf(seg)
        ic = il - i1 + 1
        sr = ic-nsearch:ic+nsearch
        envs = abs.(hilbert(hp[:, r]))
        ip = sr[argmax(@view envs[sr])]                      # envelope peak, as detect_impulse places its labels
        w = ip-npre:ip+npost
        x = hp[w, r]
        pk = maximum(abs, x); pp = maximum(x) - minimum(x); en = sum(abs2, x)
        nrms = block_noise(fld(il - 1, blocklen))
        env = envs[w]
        ia, ib = _cf_run(env, argmax(env), maximum(env) / sqrt(10))

        buf .= 0
        xr = seg[w, r]
        buf[1:nwin] .= (xr .- mean(xr)) .* win
        P = binw .* abs2.(plan * buf) ./ (nfft * wnorm)       # bands add up to the window energy
        for (k, bb) in enumerate(band_bins)
            BP[i, k] = _cf_db(sum(P[bb]; init=0.0), 10)
        end
        Ps = P[sbins]; fsb = freqs[sbins]
        kp = argmax(Ps)
        a3, b3 = _cf_run(Ps, kp, Ps[kp] / 2); a10, b10 = _cf_run(Ps, kp, Ps[kp] / 10)
        cen = sum(fsb .* Ps) / sum(Ps)
        S[i, :] .= (t[i] + (ip - ic) / fs, (ip - ic) / fs * 1e6, pp, _cf_db(pp, 20), _cf_db(pk, 20), _cf_db(en, 10),
                    _cf_db(sqrt(en / nwin), 20), _cf_db(nrms, 20), _cf_db(pk / nrms, 20), (ib - ia + 1) / fs * 1e6,
                    fsb[kp] / 1e3, cen / 1e3, (fsb[b3] - fsb[a3]) / 1e3, (fsb[b10] - fsb[a10]) / 1e3,
                    sqrt(sum((fsb .- cen) .^ 2 .* Ps) / sum(Ps)) / 1e3)

        for k in eachindex(channels)
            xc = @view hp[w, k]
            PPC[i, k] = _cf_db(maximum(xc) - minimum(xc), 20)
        end
        nx = sqrt(en)
        for (m, k) in enumerate(others)
            cc = map(-maxlag:maxlag) do l
                y = @view hp[w.+l, k]
                d = nx * norm(y)
                d > 0 ? dot(x, y) / d : 0.0
            end
            j = argmax(cc)
            off = 1 < j < length(cc) ? (den = cc[j-1] - 2cc[j] + cc[j+1]; den < 0 ? 0.5 * (cc[j-1] - cc[j+1]) / den : 0.0) : 0.0
            TD[i, m] = j - maxlag - 1 + off
            XC[i, m] = cc[j]
        end
        progress_every > 0 && i % progress_every == 0 && @info "click features: $i / $n"
    end

    df = DataFrame(idx=1:n, t_start=labels.t_start, t_end=labels.t_end, label=labels.label)
    df.peak_time_s = S[:, 1]; df.dt_peak_us = S[:, 2]
    df.bout_id = bout; df.ici_prev_ms = ici_prev; df.ici_next_ms = ici_next
    for (k, nm) in enumerate(scalar_names[3:end])
        df[!, nm] = S[:, k+2]
    end
    for (k, nm) in enumerate(band_names)
        df[!, nm] = BP[:, k]
    end
    for (k, c) in enumerate(channels)
        df[!, "pp_db_ch$c"] = PPC[:, k]
    end
    for (m, k) in enumerate(others)
        df[!, "tdoa_ch$(channels[k])_smp"] = TD[:, m]
        df[!, "xcorr_ch$(channels[k])"] = XC[:, m]
    end
    for nm in names(df)
        nm in ("t_start", "t_end", "peak_time_s") && continue
        eltype(df[!, nm]) <: AbstractFloat && (df[!, nm] = round.(df[!, nm]; digits=nm == "pp" ? 7 : 3))
    end
    df.peak_time_s = round.(df.peak_time_s; digits=7)
    return df
end
