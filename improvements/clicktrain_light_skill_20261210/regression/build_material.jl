# Realism material for the synthetic click-train scenarios, built once from a real recording and its click feature
# table: real click templates, the noise spectrum, and the feature-table statistics that gate the scenarios.
#
# usage (repo root):
#   julia --project=. -t auto improvements/clicktrain_light_skill_20261210/regression/build_material.jl \
#       WAV FEATURES_CSV OUTDIR [LIGHT_RELABELED] [--channels 3,4,5] [--ref 5] [--offset-s 0] [--n-templates 100]
#
# WAV             the recording (multi-channel, integer PCM)
# FEATURES_CSV    its click feature table (extract_click_features). Rows of this WAV: column `file` equal to the WAV's
#                 name when present, else peak times in [offset, offset + WAV duration) (a table of concatenated files
#                 that starts with this one: offset 0)
# OUTDIR          writes templates.csv, noise_spectrum.csv, d3_stats.json
# LIGHT_RELABELED optional impulses_relabeled__audacity.txt of a reviewed run on the same table (same row order):
#                 gives the `false noise` share, and templates are then taken from train-labelled detections only
# --channels, --ref  the sensor channels of the WAV and the reference channel (the feature table's)
# No path is written to the outputs.
using WAV, CSV, DataFrames, Statistics, Random, JSON, Printf, DSP, FFTW
src = joinpath(@__DIR__, "..", "..", "..", "src")
@isdefined(default_c) || (default_c = 1540.0)
include(joinpath(src, "detector_impulsive.jl"))   # filter_simple (dsp.jl) and its defaults (config.jl)
include(joinpath(@__DIR__, "regression_common.jl"))

function parse_args(args)
    pos, opt, _, _ = parse_cli(args; opts=Dict("channels" => "3,4,5", "ref" => "5", "offset-s" => "0", "n-templates" => "100"))
    3 <= length(pos) <= 4 || error("usage: build_material.jl WAV FEATURES_CSV OUTDIR [LIGHT_RELABELED] [--channels 3,4,5] [--ref 5] [--offset-s 0] [--n-templates 100]")
    return pos, opt
end

const BAND_PASS = [5000, Inf]   # as read_filtered_block (impulsive_band_pass of the D3 preset)
const TPL_PRE, TPL_POST = 40, 60   # template: 101 samples, peak at index 41

function main(args)
    pos, opt = parse_args(args)
    wavf, featf, outdir = pos[1:3]; lightf = length(pos) == 4 ? pos[4] : nothing
    channels = parse.(Int, split(opt["channels"], ",")); ref = parse(Int, opt["ref"]); r = findfirst(==(ref), channels)
    isnothing(r) && error("--ref $ref is not among --channels $channels")
    offset = parse(Float64, opt["offset-s"]); ntpl = parse(Int, opt["n-templates"])
    mkpath(outdir)
    nsamp, nch = wavread(wavf; format="size")
    _, fs, nbits, _ = wavread(wavf; subrange=1:2, format="native")
    fs = Float64(fs); scale = 1 / 2.0^(Int(nbits) - 1)
    maximum(channels) <= nch || error("--channels $channels exceed the WAV's $nch channels")
    dur = nsamp / fs
    @info @sprintf("WAV: %d samples (%.1f s) x %d channels, %d bits at %.0f Hz", nsamp, dur, nch, nbits, fs)

    feat = CSV.read(featf, DataFrame)
    rows = "file" in names(feat) ? findall(==(basename(wavf)), string.(feat.file)) :
           findall(t -> offset <= t < offset + dur, feat.peak_time_s)
    isempty(rows) && error("no row of the feature table belongs to this WAV")
    f1 = feat[rows, :]
    f1.t_local = f1.peak_time_s .- ("file" in names(feat) ? 0.0 : offset)
    @info "feature table: $(nrow(f1)) of $(nrow(feat)) rows belong to this WAV"
    light = nothing
    if !isnothing(lightf)
        lab = CSV.read(lightf, DataFrame; header=false, delim='\t', types=String, quoted=false)
        nrow(lab) == nrow(feat) || error("LIGHT_RELABELED has $(nrow(lab)) lines, the feature table $(nrow(feat)) rows")
        light = String.(lab[rows, 3])
    end

    # statistics of the real table
    st = feature_stats(f1, dur)
    st["false_noise_share"] = isnothing(light) ? nothing : round(mean(startswith.(light, "false noise")); digits=4)
    st["train_share"] = isnothing(light) ? nothing : round(mean(startswith.(light, "train_")); digits=4)

    # templates: clean, isolated, reliable on every channel
    xc = xcorr_columns(f1)
    t = f1.t_local; o = sortperm(t); ts = t[o]
    gap = fill(Inf, length(t))
    for (k, i) in enumerate(o)
        k > 1 && (gap[i] = min(gap[i], ts[k] - ts[k-1])); k < length(o) && (gap[i] = min(gap[i], ts[k+1] - ts[k]))
    end
    good = (gap .>= 5e-3) .& vec(all(Matrix(coalesce.(f1[:, xc], NaN)) .>= 0.8; dims=2)) .& (f1.snr_db .>= 20) .&
           (f1.dur_10db_us .<= 150) .& (f1.t_local .> 0.01) .& (f1.t_local .< dur - 0.01)
    isnothing(light) || (good .&= startswith.(light, "train_"))
    cand = findall(good)
    @info "template candidates: $(length(cand)) (isolated by 5 ms, xcorr >= 0.8 on $(xc), snr >= 20 dB, dur_10db <= 150 us$(isnothing(light) ? "" : ", in a reviewed train"))"
    length(cand) >= ntpl || @warn "only $(length(cand)) candidates for $ntpl templates"
    pick = sort(cand[randperm(Xoshiro(11), length(cand))[1:min(ntpl, length(cand))]])
    T = zeros(TPL_PRE + TPL_POST + 1, length(pick)); lv = zeros(length(pick)); centroid = zeros(length(pick))
    for (k, i) in enumerate(pick)
        p = round(Int, f1.t_local[i] * fs) + 1
        x, _, _, _ = wavread(wavf; subrange=(p-400):(p+400), format="native")
        y = filter_simple(Float64.(x[:, channels]) .* scale, BAND_PASS; fs=fs)[:, r]
        pk = 401 - 20 + argmax(abs.(y[381:421])) - 1
        seg = y[pk-TPL_PRE:pk+TPL_POST]
        lv[k] = maximum(abs, seg); T[:, k] = seg ./ lv[k]
        P = abs2.(rfft(seg)); fr = rfftfreq(length(seg), fs); centroid[k] = sum(fr .* P) / sum(P)
    end
    tdf = DataFrame(T, [@sprintf("t%03d", k) for k in 1:length(pick)])
    CSV.write(joinpath(outdir, "templates.csv"), DataFrame(map(c -> round.(c; sigdigits=6), eachcol(tdf)), names(tdf)))
    st["template_peak_level_q"] = round.(quantile(lv, [0.25, 0.5, 0.75]); sigdigits=5)
    st["template_peak_level_median"] = round(median(lv); sigdigits=5)
    st["template_centroid_khz_q"] = round.(quantile(centroid, [0.25, 0.5, 0.75]) ./ 1e3; digits=2)

    # noise spectrum of quiet stretches (no detection within 20 ms), raw channels, full scale
    nfft = 1024; blk = 8 * nfft; win = DSP.Windows.hanning(nfft); U = sum(abs2, win)
    allt = sort(t); rng = Xoshiro(12)
    lo, hi = round(Int, allt[1] * fs) + 1, round(Int, allt[end] * fs) + 1 - blk   # inside the detections' span only
    S = zeros(nfft ÷ 2 + 1, length(channels)); nseg = 0; nblk = 0; tries = 0
    while nblk < 200 && tries < 100_000
        tries += 1
        a = rand(rng, lo:hi); ta, tb = (a - 1) / fs - 0.02, (a - 1 + blk) / fs + 0.02
        j = searchsortedfirst(allt, ta); (j <= length(allt) && allt[j] <= tb) && continue
        x, _, _, _ = wavread(wavf; subrange=a:a+blk-1, format="native")
        x = Float64.(x[:, channels]) .* scale; x .-= mean(x; dims=1)
        for s in 1:nfft÷2:blk-nfft+1, k in eachindex(channels)
            X = rfft(x[s:s+nfft-1, k] .* win)
            S[:, k] .+= abs2.(X)
            k == 1 && (nseg += 1)
        end
        nblk += 1
    end
    nblk >= 50 || error("only $nblk quiet stretches found")
    S ./= nseg * fs * U; S[2:end-1, :] .*= 2          # one-sided PSD (full scale^2 / Hz): sum(S) * fs / nfft = variance
    ndf = DataFrame(freq_hz=collect(rfftfreq(nfft, fs)))
    for (k, c) in enumerate(channels); ndf[!, "psd_ch$c"] = round.(S[:, k]; sigdigits=5); end
    CSV.write(joinpath(outdir, "noise_spectrum.csv"), ndf)
    hp = rfftfreq(nfft, fs) .>= BAND_PASS[1]
    st["noise_rms_fullscale"] = Dict("ch$c" => round(sqrt(sum(S[:, k]) * fs / nfft); sigdigits=5) for (k, c) in enumerate(channels))
    st["noise_rms_above_5khz_fullscale"] = Dict("ch$c" => round(sqrt(sum(S[hp, k]) * fs / nfft); sigdigits=5) for (k, c) in enumerate(channels))

    st["material"] = Dict("fs_hz" => fs, "nbits" => Int(nbits), "channels" => channels, "ref_channel" => ref,
        "template_band_pass_hz" => [BAND_PASS[1], "Inf"], "n_templates" => length(pick), "template_peak_index" => TPL_PRE + 1,
        "template_selection" => "isolated by 5 ms, xcorr >= 0.8 on every TDOA channel, snr_db >= 20, dur_10db_us <= 150" *
                                (isnothing(light) ? "" : ", train-labelled in LIGHT_RELABELED") * "; random with seed 11",
        "noise" => "$nblk quiet stretches of $blk samples (no detection within 20 ms, between the first and last detection), Hann nfft $nfft, 50 % overlap",
        "follower_definition" => "an earlier detection within $(FOLLOWER_WINDOW_S * 1e3) ms at least $(FOLLOWER_LOUDER_DB) dB louder (pp_db)",
        "rows_of_wav" => "file" in names(feat) ? "column file" : "peak_time_s in [offset, offset + duration), offset $offset s",
        "git_commit" => git_commit(@__DIR__))
    open(joinpath(outdir, "d3_stats.json"), "w") do io; JSON.print(io, st, 1); end
    @info "wrote templates.csv ($(length(pick)) templates), noise_spectrum.csv, d3_stats.json to $outdir"
    @info @sprintf("detections/s %.1f, pp_db median %.1f, reliable share %.3f, follower share %.3f, false-noise share %s, template peak median %.3g",
        st["det_per_s"], st["pp_db_q"][2], st["xcorr_reliable_share"], st["follower_share"], string(st["false_noise_share"]), st["template_peak_level_median"])
end

main(ARGS)
