# Synthetic click-train scenarios with ground truth, for the regression of the click-train skill.
#
# usage (repo root):
#   julia --project=. -t auto improvements/clicktrain_light_skill_20261210/regression/make_scenarios.jl \
#       MATERIAL OUTDIR TMPDIR [--only NAME ...] [--long] [--a0-db X] [--noise-db X] [--hyd-scatter X]
#
# MATERIAL  folder with templates.csv, noise_spectrum.csv, d3_stats.json (build_material.jl; regression/material)
# OUTDIR    one folder per scenario: features.csv.gz, detections__audacity.txt, truth.csv.gz, params.toml
#           (+ params_d3.toml for the D3 layout), scenario.json; the cached set lives in regression/scenarios
# TMPDIR    the simulated WAV files (large; never in the repository)
# --only    generate only these scenarios; --long the >= 60 s calibration scenarios instead of the cached set
# --a0-db, --noise-db, --hyd-scatter  tuning only (click and noise level shifts in dB, hydrophone scattering); the
#           defaults are the calibrated values recorded in scenario.json
#
# Per scenario: simulate (src/pool_sim.jl: scripted sources, realism of round 4, noise synthesised from the material,
# impulsive clutter), write the WAV, detect (detect_impulse with explicit settings), extract the click features
# (extract_click_features), match every detection to the truth, check the gates. The run fails at the end when a gate
# fails (everything is written first, for inspection).
using Random, Statistics, LinearAlgebra, DataFrames, CSV, JSON, Printf, DSP, FFTW, WAV
src = joinpath(@__DIR__, "..", "..", "..", "src")
@isdefined(default_c) || (default_c = 1540.0)
include(joinpath(src, "detector_impulsive.jl"))   # detect_impulse, audacity_label, filter_simple
include(joinpath(src, "click_features.jl"))       # extract_click_features, read_audacity_labels, read_audio_for_features
include(joinpath(src, "pool_sim.jl"))             # simulate_scenario, scripted_source, write_sim_wav
include(joinpath(@__DIR__, "regression_common.jl"))

const C_SOUND = 1540.0
const BAND_PASS = [5000, Inf]
# Calibrated on d3like_n3_d3 against the real table (d3_stats.json), 2026-12-11: the four gated statistics pass with
# margin. The pipeline is nearly level-invariant (the auto threshold follows the noise and the reverberation), so the
# click-to-noise ratio sets which echoes are detected and the absolute level sets pp_db. The material's quiet-stretch
# noise is kept as measured (NOISE_DB = 0): the real feature table's in-block noise is about 7 dB higher (activity
# background), and matching it at the real pp_db leaves no echo detectable. hyd_scatter 0.7 (round 4) gives
# ch3 xcorr about 0.40 and a reliable share of 0.02 (real 0.23); 0.5 gives 0.18.
const A0_DB = -11.0               # click level shift (dB) re A0 = template peak median x 4 m
const NOISE_DB = 0.0              # calibrated noise level shift (dB) re the material's quiet-stretch spectrum
const TRUTH_TOL_S = 0.1e-3        # detection-to-arrival matching tolerance
const TMPL_SEED = 1001            # the same 10 templates in every scenario
const N_TMPL = 10
const HYD_SCATTER = 0.5
# round-4 realism; the off-axis low-pass cutoffs are capped at 0.45 fs (96 kHz scenarios)
realism(hs, fs) = (; hyd_scatter=hs, reverb_level=0.1, offaxis_lowpass=true, lowpass_cutoffs=Tuple(min.((60e3, 40e3, 25e3), 0.45fs)))

# ---------------------------------------------------------------- arrays (array frame: x right, y up, z forward, m)
const D3_RX = [0.09 0.0 -0.09; -0.0519615 0.103923 -0.0519615; 0.0 0.0 0.0]   # 0.18 m equilateral, channels 3, 4, 5
function tetra_rx(edge)
    v = [1 1 1; 1 -1 -1; -1 1 -1; -1 -1 1]' .* (edge / (2sqrt(2)))
    return Float64.(v)
end
function ring_rx()
    ang = [0, 55, 125, 180, 235, 300]
    ring = hcat([[0.25cosd(a), 0.25sind(a), 0.0] for a in ang]...)
    return [ring [0.05, 0.08, 0.20] [-0.06, -0.10, -0.18]]
end
const ARRAYS = Dict(
    "n3_d3" => (; rx=D3_RX, d3=true),
    "n2_pair" => (; rx=[-0.15 0.15; 0.0 0.0; 0.0 0.0], d3=false),
    "n4_tetra" => (; rx=tetra_rx(0.25), d3=false),
    "n8_ring" => (; rx=ring_rx(), d3=false),
)
channels_of(arr) = arr.d3 ? [3, 4, 5] : collect(1:size(arr.rx, 2))
ref_of(arr) = last(channels_of(arr))           # the simulator's reference sensor is the last one
aperture(rx) = maximum(norm(rx[:, i] - rx[:, j]) for i in axes(rx, 2) for j in axes(rx, 2))

# ---------------------------------------------------------------- source scripts (positions relative to the array)
# animal: (; name, waypoints = [(t, [dx, dy, dz])] in the pool frame relative to array_pos, trains)
"""The two-animal script, tiled every 24 s up to `dur`: A regular echolocation trains (ICI 15-40 ms, drifting,
3-6 m, slow motion, one train beamed along its motion), B shorter trains and one burst (ICI 2.5 ms); A and B overlap."""
function two_animal(dur)
    A_wp = [(0.0, [3.5, -1.0, 0.5]), (8.0, [4.5, -0.6, 0.3]), (16.0, [4.0, 0.4, 0.6]), (24.0, [3.5, -1.0, 0.5])]
    B_wp = [(0.0, [3.0, 2.0, -0.3]), (12.0, [4.0, 1.4, 0.2]), (24.0, [3.0, 2.0, -0.3])]
    A_tr = [(; t0=0.5, ici=0.025, n=120, ici_drift=0.002, tmpl=1, level=1.0),
        (; t0=4.6, ici=0.035, n=100, ici_drift=-0.003, tmpl=2, level=0.9, heading=:motion),
        (; t0=8.8, ici=0.018, n=200, ici_drift=0.001, tmpl=3, level=1.0),
        (; t0=14.0, ici=0.030, n=140, ici_drift=-0.001, tmpl=4, level=0.7),
        (; t0=19.2, ici=0.022, n=150, ici_drift=0.0015, tmpl=5, level=1.0)]
    B_tr = [(; t0=1.5, ici=0.012, n=60, tmpl=6, level=0.8),
        (; t0=6.0, ici=0.020, n=50, ici_drift=-0.005, tmpl=7, level=0.8),
        (; t0=10.0, ici=0.0025, n=150, ici_drift=-0.001, tmpl=8, level=0.6, burst=true),
        (; t0=15.0, ici=0.015, n=80, tmpl=9, level=0.8),
        (; t0=20.5, ici=0.010, n=100, ici_drift=0.003, tmpl=10, level=0.8)]
    return [tile((; name="A", waypoints=A_wp, trains=A_tr), 24.0, dur), tile((; name="B", waypoints=B_wp, trains=B_tr), 24.0, dur)]
end

# repeats an animal's script with period P until `dur` (trains that would end after dur are dropped)
function tile(an, P, dur)
    wp = Tuple{Float64,Vector{Float64}}[]; tr = NamedTuple[]
    for k in 0:ceil(Int, dur / P)-1
        for (t, p) in an.waypoints
            t + k * P <= dur + P || continue
            (isempty(wp) || t + k * P > wp[end][1]) && push!(wp, (t + k * P, p))
        end
        for x in an.trains
            t_end = x.t0 + k * P + x.ici * sum((1 + get(x, :ici_drift, 0.0))^j for j in 0:x.n-2)
            t_end < dur - 0.05 && push!(tr, merge(x, (; t0=x.t0 + k * P)))
        end
    end
    return (; name=an.name, waypoints=wp, trains=tr)
end

close_copies_script() = [   # array depth 1.5 m, source depth 1.0 m, range 2.8-3.3 m: surface copy 0.5-0.65 ms
   (; name="A", waypoints=[(0.0, [2.8, 0.3, -0.5]), (10.0, [3.3, -0.2, -0.5]), (20.0, [2.9, -0.3, -0.5])],
    trains=[(; t0=0.4, ici=0.030, n=120, ici_drift=0.001, tmpl=1, level=4.0, heading=[-1.0, 0.0, -0.27]),
        (; t0=5.0, ici=0.022, n=160, ici_drift=-0.001, tmpl=2, level=4.0, heading=[-1.0, 0.0, -0.27]),
        (; t0=10.0, ici=0.038, n=100, ici_drift=0.0, tmpl=3, level=4.0, heading=[-1.0, 0.0, -0.25]),
        (; t0=15.0, ici=0.026, n=170, ici_drift=0.0005, tmpl=4, level=4.0, heading=[-1.0, 0.0, -0.3])])]
# (beamed about 15 degrees up, so the direct path and the surface image are both about 25 degrees off axis, -13 dB:
#  level 4 puts both above the detection threshold)

masked_burst_script() = [
    (; name="loud", waypoints=[(0.0, [3.0, -0.5, 0.2]), (20.0, [3.4, -0.2, 0.3])],
        trains=[(; t0=0.5, ici=0.030, n=620, tmpl=1, level=8.0)]),
    (; name="weak", waypoints=[(0.0, [5.0, 1.5, -0.2]), (20.0, [5.2, 1.8, -0.1])],
        trains=[(; t0=5.0, ici=0.002, n=250, ici_drift=-0.0005, tmpl=8, level=1.5, burst=true),
            (; t0=12.0, ici=0.0021, n=250, ici_drift=0.0005, tmpl=8, level=1.5, burst=true)])]
# (loud: 3 m, level 8; weak: 5 m, level 1.5, about 19 dB down at the array but above the detection threshold)

interleaved_script() = [
    (; name="A", waypoints=[(0.0, [4.0, -1.0, 0.3]), (20.0, [4.3, -0.8, 0.4])],
        trains=[(; t0=0.5, ici=0.025, n=300, ici_drift=0.0003, tmpl=1), (; t0=10.2, ici=0.026, n=340, ici_drift=-0.0002, tmpl=2)]),
    (; name="B", waypoints=[(0.0, [4.2, 0.8, -0.2]), (20.0, [4.0, 1.0, -0.1])],
        trains=[(; t0=0.9, ici=0.027, n=280, ici_drift=-0.0003, tmpl=6), (; t0=10.4, ici=0.025, n=350, ici_drift=0.0002, tmpl=7)])]

build_sources(script, ap) = [scripted_source(; waypoints=[(t, ap .+ p) for (t, p) in an.waypoints], trains=an.trains, array_pos=ap) for an in script]

# ---------------------------------------------------------------- scenarios
const STD_POOL = Pool(L=20.0, W=10.0, D=4.0, refl_wall=0.6, refl_bottom=0.6)
const STD_AP = [1.5, 5.0, 1.5]
const OPEN = Pool(L=40.0, W=40.0, D=15.0, refl_wall=0.0, refl_bottom=0.2)
const OPEN_AP = [10.0, 20.0, 1.5]
# The simulation seed belongs to the array: simulate_scenario draws the hydrophone scattering responses first, so every
# scenario of one array has the same responses (one device). The noise has a seed per scenario.
const ARRAY_SEED = Dict("n3_d3" => 101, "n2_pair" => 102, "n4_tetra" => 103, "n8_ring" => 104)
sc(name, noise_seed, array; fs=192000, dur=24.0, pool=STD_POOL, ap=STD_AP, script=two_animal, clutter_rate=1.5,
   clutter_incoherent=0.3, gates=Symbol[], min_detections=200) =
    (; name, seed=ARRAY_SEED[array], noise_seed, array, fs, dur, pool, ap, script, clutter_rate, clutter_incoherent, gates, min_detections)

const CACHED = [
    sc("d3like_n3_d3", 1, "n3_d3"; gates=[:d3stats]),
    sc("d3like_n2_pair", 2, "n2_pair"),
    sc("d3like_n4_tetra", 3, "n4_tetra"),
    sc("d3like_n8_ring", 4, "n8_ring"),
    sc("close_copies", 5, "n3_d3"; dur=20.0, script=_ -> close_copies_script(), gates=[:copies]),
    sc("masked_burst", 6, "n4_tetra"; dur=20.0, script=_ -> masked_burst_script(), gates=[:masked]),
    sc("interleaved", 7, "n3_d3"; dur=20.0, script=_ -> interleaved_script(), gates=[:interleaved]),
    sc("open_water", 8, "n4_tetra"; pool=OPEN, ap=OPEN_AP),
    sc("clutter_only", 9, "n4_tetra"; dur=20.0, script=_ -> [], clutter_rate=12.0, clutter_incoherent=0.3, min_detections=50),
    sc("rate96k", 10, "n4_tetra"; fs=96000),
]
const LONG = [
    sc("d3like_n3_d3_long", 21, "n3_d3"; dur=72.0, gates=[:d3stats]),
    sc("d3like_n4_tetra_long", 22, "n4_tetra"; dur=72.0),
    sc("open_water_long", 23, "n4_tetra"; dur=72.0, pool=OPEN, ap=OPEN_AP),
]

# ---------------------------------------------------------------- material
function load_material(dir)
    T = Matrix(CSV.read(joinpath(dir, "templates.csv"), DataFrame))
    nz = CSV.read(joinpath(dir, "noise_spectrum.csv"), DataFrame)
    st = JSON.parsefile(joinpath(dir, "d3_stats.json"))
    psd = vec(mean(Matrix(nz[:, [c for c in names(nz) if startswith(c, "psd_")]]); dims=2))   # mean of the channels
    return (; templates=[collect(c) for c in eachcol(T)], f=Float64.(nz.freq_hz), psd, stats=st,
        fs=Float64(st["material"]["fs_hz"]), peak_med=Float64(st["template_peak_level_median"]))
end

# templates at rate fs (resampled from the material's rate; peak kept at index 41, peak 1)
function scenario_templates(mat, fs)
    sel = mat.templates[sort(randperm(Xoshiro(TMPL_SEED), length(mat.templates))[1:N_TMPL])]
    fs == mat.fs && return sel
    out = Vector{Float64}[]
    for x in sel
        y = DSP.resample(x, fs / mat.fs)
        ip = argmax(abs.(y)); z = zeros(101)
        for i in eachindex(y)
            j = i - ip + 41; 1 <= j <= 101 && (z[j] = y[i])
        end
        push!(out, z ./ maximum(abs, z))
    end
    return out
end

# independent Gaussian noise per sensor with the material's (one-sided, full scale^2/Hz) power spectrum
function synth_noise(rng, n, N, mat, fs)
    m = nextprod([2, 3, 5], n); fr = rfftfreq(m, fs)
    S = [f <= mat.f[end] ? linear_interp(mat.f, mat.psd, f) : mat.psd[end] for f in fr]
    g = sqrt.(S .* fs ./ 2)
    out = zeros(n, N)
    for k in 1:N
        out[:, k] = irfft(rfft(randn(rng, m)) .* g, m)[1:n]
    end
    return out
end
function linear_interp(x, y, xi)
    j = clamp(searchsortedlast(x, xi), 1, length(x) - 1)
    a = (xi - x[j]) / (x[j+1] - x[j])
    return (1 - a) * y[j] + a * y[j+1]
end

# ---------------------------------------------------------------- truth
"""
    response_shift(taps, templates, fs) -> samples

Where the detector sees a click on a sensor with scattering response δ + Σ a δ(t - d): the Hilbert-envelope peak of the
high-passed templates convolved with the response, relative to the direct peak (median over the templates). This is
the dominant tap of the response as the envelope sees it (taps at one delay add up; close taps merge).
"""
function response_shift(taps, templates, fs)
    isempty(taps) && return 0
    h = zeros(maximum(first, taps) + 1); h[1] = 1.0
    for (d, a) in taps; h[d+1] += a; end
    sh = Int[]
    for tm in templates
        x = filter_simple([zeros(200); tm; zeros(200 + length(h))], BAND_PASS; fs=fs)
        y = DSP.conv(x, h)[1:length(x)]
        e0 = abs.(hilbert(x)); e = abs.(hilbert(y))
        push!(sh, argmax(e) - argmax(e0))
    end
    return round(Int, median(sh))
end

"""
Matches every detection (feature peak time) to the arrivals (peak on the reference sensor, shifted by
`response_shift` of that sensor) and to the clutter events within TRUTH_TOL_S; the strongest |amp| wins. Per
emitted click its earliest matched detection is `first`, the others `later`.
"""
function match_truth(feat, sim, fs, refk, templates)
    shift = response_shift(sim.responses[refk], templates, fs)
    ar = sim.arrivals
    cand_t = [(ar.sample .+ shift .- 1) ./ fs; (sim.clutter.sample .- 1) ./ fs]
    cand_amp = abs.([ar.amp; sim.clutter.amp])
    na = nrow(ar)
    o = sortperm(cand_t); ct = cand_t[o]
    train_of = Dict((r.src, r.click) => r.train for r in eachrow(sim.clicks))
    n = nrow(feat)
    kind = fill("unmatched", n); srcv = zeros(Int, n); trainv = zeros(Int, n); clickv = zeros(Int, n)
    orderv = zeros(Int, n); amp = fill(NaN, n); lag = zeros(n)
    for i in 1:n
        t = feat.peak_time_s[i]
        a, b = searchsortedfirst(ct, t - TRUTH_TOL_S), searchsortedlast(ct, t + TRUTH_TOL_S)
        a > b && continue
        k = o[a-1+argmax(cand_amp[o[a:b]])]
        amp[i] = cand_amp[k]
        if k > na
            kind[i] = "clutter"
        else
            r = ar[k, :]
            kind[i] = "arrival"; srcv[i] = r.src; clickv[i] = r.click; trainv[i] = train_of[(r.src, r.click)]; orderv[i] = r.order
        end
    end
    firsts = Dict{Tuple{Int,Int},Int}()
    for i in sortperm(feat.peak_time_s)
        kind[i] == "arrival" || continue
        key = (srcv[i], clickv[i])
        if haskey(firsts, key)
            kind[i] = "later"; lag[i] = (feat.peak_time_s[i] - feat.peak_time_s[firsts[key]]) * 1e3
        else
            firsts[key] = i; kind[i] = "first"
        end
    end
    return DataFrame(idx=1:n, t=feat.peak_time_s, kind=kind, src=srcv, train=trainv, click=clickv, order=orderv,
        lag_ms=round.(lag; digits=4), amp=round.(amp; sigdigits=5))
end

# ---------------------------------------------------------------- outputs
function write_params(dir, s, arr, fs, max_tdoa_s; d3preset=false)
    io = IOBuffer()
    if d3preset
        println(io, "# Scenario $(s.name), scored with the D3 preset (old = new check): the array values come from the preset.")
        println(io, "preset = \"d3_dolphin_pool\"\n")
    else
        println(io, "# Scenario $(s.name) (synthetic, regression/make_scenarios.jl)")
        println(io, "preset = \"generic\"\n")
    end
    println(io, "[inputs]\nfeatures_csv = \"features.csv.gz\"\nlabels_txt = \"detections__audacity.txt\"\nout_dir = \"$(d3preset ? "out_d3" : "out")\"")
    println(io, "min_detections = $(s.min_detections)\n")
    if !d3preset
        ch = channels_of(arr)
        println(io, "[array]\nsample_rate_hz = $(Float64(fs))\nsound_speed_m_s = $C_SOUND\nref_channel = $(ref_of(arr))\n")
        for (k, c) in enumerate(ch)
            p = round.(arr.rx[:, k]; digits=7)
            println(io, "[[array.sensors]]\nchannel = $c\nposition_m = [$(join(p, ", "))]")
        end
        println(io, "\n[features]\nmax_tdoa_ms = $(round(max_tdoa_s * 1e3; digits=4))")
    end
    write(joinpath(dir, d3preset ? "params_d3.toml" : "params.toml"), String(take!(io)))
end

function gzip_csv(path, df)
    CSV.write(path, df)
    run(`gzip -n -9 -f $path`)
end

# ---------------------------------------------------------------- one scenario
function run_scenario(s, mat, outdir, tmpdir; a0_db=A0_DB, noise_db=NOISE_DB, hyd_scatter=HYD_SCATTER)
    t_start = time()
    arr = ARRAYS[s.array]; fs = s.fs; N = size(arr.rx, 2)
    tpl = scenario_templates(mat, fs)
    script = s.script(s.dur)
    sources = build_sources(script, s.ap)
    A0 = mat.peak_med * 4.0 * 10^(a0_db / 20)
    n = round(Int, s.dur * fs) + 2000
    noise = synth_noise(Xoshiro(10_000 + s.noise_seed), n, N, mat, fs) .* 10^(noise_db / 20)
    REALISM = realism(hyd_scatter, fs)
    clutter_amp = (0.15, 1.5) .* mat.peak_med
    sim = simulate_scenario(Xoshiro(s.seed), tpl, noise; fs=fs, dur=s.dur, sources=sources, pool=s.pool, array_pos=s.ap,
        A0=A0, rx=arr.rx, d3_layout=arr.d3, c=C_SOUND, REALISM..., clutter_rate=s.clutter_rate, clutter_amp=clutter_amp,
        clutter_incoherent=s.clutter_incoherent)
    noise = nothing
    t_sim = time() - t_start

    wav = joinpath(tmpdir, s.name * ".wav")
    write_sim_wav(wav, sim.data, fs)
    data, fs_r, scale = read_audio_for_features(wav)
    fs_r == fs || error("WAV read back at $fs_r Hz, expected $fs")
    ch = channels_of(arr); refc = ref_of(arr)
    dist = round(Int, 77 * fs / 192000)          # 77 samples at 192 kHz (0.4 ms)
    res = detect_impulse((s.name, Float64.(data) .* scale, fs), nothing; band_pass=BAND_PASS, ref_channel=refc, dist=dist,
        window=-50:50, threshold=nothing, impulsive_autothreshold_median_ratio=9, return_datafilt=false)
    dir = joinpath(outdir, s.name); mkpath(dir)
    lab = joinpath(dir, "detections__audacity.txt")
    audacity_label(res.pind_good ./ fs, lab)
    labels = read_audacity_labels(lab)
    max_tdoa_s = max(0.15e-3, 1.15 * aperture(arr.rx) / C_SOUND)
    edges = [filter(<(fs / 2), [0, 5e3, 10e3, 20e3, 30e3, 40e3, 50e3, 60e3, 70e3, 80e3]); fs / 2]
    feat = extract_click_features(data, fs, labels; scale=scale, channels=ch, ref_channel=refc, band_pass=BAND_PASS,
        band_edges_hz=edges, max_tdoa_s=max_tdoa_s, progress_every=typemax(Int))
    truth = match_truth(feat, sim, fs, N, tpl)

    # ---- gates
    cnt = Dict(k => count(==(k), truth.kind) for k in ("first", "later", "clutter", "unmatched"))
    nd = nrow(truth)
    gates = Dict{String,Any}()
    match_rate = nd == 0 ? NaN : 1 - cnt["unmatched"] / nd
    gates["match_rate"] = Dict("value" => round(match_rate; digits=4), "min" => 0.95, "pass" => match_rate >= 0.95)
    if :copies in s.gates
        lags = Float64[]
        for g in groupby(truth[truth.kind .== "later", :], [:src, :click])
            push!(lags, minimum(g.lag_ms))
        end
        share = isempty(lags) ? 0.0 : mean(0.5 .<= lags .<= 0.8)
        gates["copy_lag"] = Dict("copy_clicks" => length(lags), "share_0p5_0p8ms" => round(share; digits=4),
            "lag_ms_q" => q3(lags), "min" => 0.8, "pass" => share >= 0.8 && length(lags) >= 50)
    end
    if :masked in s.gates
        c = sim.clicks
        wins = [(minimum(g.t), maximum(g.t)) for g in groupby(c[c.src .== 2, :], :train)]
        inwin(t) = any(a <= t <= b for (a, b) in wins)
        loud = c[(c.src .== 1) .& inwin.(c.t), :direct_amp]; weak = c[c.src .== 2, :direct_amp]
        db = 20log10(median(abs.(loud)) / median(abs.(weak)))
        wd = count((truth.kind .== "first") .& (truth.src .== 2)) / max(count(c.src .== 2), 1)   # the burst must stay detectable
        gates["masked_level"] = Dict("loud_minus_weak_db" => round(db; digits=2), "min" => 15.0, "weak_detected_share" => round(wd; digits=3),
            "weak_detected_min" => 0.5, "pass" => db >= 15 && wd >= 0.5)
    end
    if :interleaved in s.gates
        a = sim.arrivals[sim.arrivals.order .== 0, :]
        tau(r) = (τ = -(arr.rx' * [r.ux, r.uy, r.uz]) ./ C_SOUND .* fs; τ .- τ[end])
        med = [vec(median(reduce(hcat, [tau(r) for r in eachrow(a[a.src .== k, :])]); dims=2)) for k in 1:2]
        sep = maximum(abs.(med[1] .- med[2]))
        gates["interleaved_tdoa"] = Dict("max_channel_separation_samples" => round(sep; digits=2),
            "median_tdoa_src1" => round.(med[1]; digits=2), "median_tdoa_src2" => round.(med[2]; digits=2), "min" => 3.0, "pass" => sep >= 3)
    end
    st = feature_stats(feat, s.dur)
    if :d3stats in s.gates
        r = mat.stats
        cmp = Dict(
            "det_per_s" => (st["det_per_s"], r["det_per_s"], st["det_per_s"] / r["det_per_s"], "ratio in [0.5, 2]", 0.5 <= st["det_per_s"] / r["det_per_s"] <= 2),
            "pp_db_median" => (st["pp_db_q"][2], r["pp_db_q"][2], st["pp_db_q"][2] - r["pp_db_q"][2], "|diff| <= 6 dB", abs(st["pp_db_q"][2] - r["pp_db_q"][2]) <= 6),
            "xcorr_reliable_share" => (st["xcorr_reliable_share"], r["xcorr_reliable_share"], st["xcorr_reliable_share"] - r["xcorr_reliable_share"], "|diff| <= 0.2", abs(st["xcorr_reliable_share"] - r["xcorr_reliable_share"]) <= 0.2),
            "follower_share" => (st["follower_share"], r["follower_share"], st["follower_share"] - r["follower_share"], "|diff| <= 0.15", abs(st["follower_share"] - r["follower_share"]) <= 0.15))
        gates["d3_stats"] = Dict("pass" => all(v[5] for v in values(cmp)),
            "table" => Dict(k => Dict("synthetic" => v[1], "real" => v[2], "difference" => round(v[3]; digits=4), "tolerance" => v[4], "pass" => v[5]) for (k, v) in cmp),
            "info" => Dict("snr_db_q" => (st["snr_db_q"], r["snr_db_q"]), "xcorr_q" => (st["xcorr_q"], r["xcorr_q"]),
                "pp_db_q" => (st["pp_db_q"], r["pp_db_q"]), "noise_rms_db_median" => (st["noise_rms_db_median"], r["noise_rms_db_median"]),
                "ici_hist_fraction" => (st["ici_hist_fraction"], r["ici_hist_fraction"])))
    end

    # ---- outputs
    gzip_csv(joinpath(dir, "features.csv"), feat)
    gzip_csv(joinpath(dir, "truth.csv"), truth)
    write_params(dir, s, arr, fs, max_tdoa_s)
    arr.d3 && write_params(dir, s, arr, fs, max_tdoa_s; d3preset=true)
    c = sim.clicks
    trains = [Dict("src" => g.src[1], "animal" => script[g.src[1]].name, "train" => g.train[1], "n_clicks" => nrow(g),
        "t0" => round(minimum(g.t); digits=4), "t_end" => round(maximum(g.t); digits=4),
        "ici_ms_median" => nrow(g) > 1 ? round(median(diff(g.t)) * 1e3; digits=3) : NaN,
        "level" => g.level[1], "burst" => g.burst[1], "direct_amp_db_median" => round(20log10(median(abs.(g.direct_amp))); digits=2),
        "beam_angle_median_deg" => round(median(g.beam_angle); digits=1),
        "n_first" => count((truth.kind .== "first") .& (truth.src .== g.src[1]) .& (truth.train .== g.train[1])),
        "n_later" => count((truth.kind .== "later") .& (truth.src .== g.src[1]) .& (truth.train .== g.train[1])))
        for g in groupby(c, [:src, :train])]
    meta = Dict{String,Any}(
        "name" => s.name, "seed" => s.seed, "noise_seed" => 10_000 + s.noise_seed, "sample_rate_hz" => fs, "duration_s" => s.dur,
        "array" => Dict("name" => s.array, "positions_m" => [arr.rx[:, k] for k in 1:N], "channels" => ch, "ref_channel" => refc,
            "d3_layout" => arr.d3, "aperture_m" => round(aperture(arr.rx); digits=4)),
        "pool" => Dict("L" => s.pool.L, "W" => s.pool.W, "D" => s.pool.D, "refl_surface" => s.pool.refl_surface,
            "refl_bottom" => s.pool.refl_bottom, "refl_wall" => s.pool.refl_wall), "array_pos" => s.ap,
        "simulation" => Dict("A0" => A0, "a0_db" => a0_db, "noise_db" => noise_db, "realism" => Dict(string(k) => v for (k, v) in pairs(REALISM)),
            "clutter_rate_per_s" => s.clutter_rate, "clutter_amp" => collect(clutter_amp), "clutter_incoherent" => s.clutter_incoherent,
            "noise" => "independent per sensor, mean material spectrum", "sound_speed_m_s" => C_SOUND,
            "templates" => "material templates.csv, $N_TMPL picked with seed $TMPL_SEED" * (fs == mat.fs ? "" : ", resampled to $fs Hz")),
        "detection" => Dict("band_pass_hz" => [BAND_PASS[1], "Inf"], "ref_channel" => refc, "dist_samples" => dist,
            "threshold" => res.threshold, "ratio" => 9),
        "features" => Dict("max_tdoa_s" => max_tdoa_s, "band_edges_hz" => edges, "channels" => ch, "ref_channel" => refc),
        "sources" => [Dict("name" => an.name, "waypoints_rel" => [(t, p) for (t, p) in an.waypoints],
            "trains" => [Dict(string(k) => (v isa Symbol ? string(v) : v) for (k, v) in pairs(x)) for x in an.trains]) for an in script],
        "trains" => trains,
        "counts" => Dict("clicks" => nrow(c), "arrivals" => nrow(sim.arrivals), "clutter_events" => nrow(sim.clutter),
            "clutter_coherent" => count(sim.clutter.coherent), "detections" => nd, "kinds" => cnt,
            "clicks_detected" => cnt["first"]),
        "stats" => st, "gates" => gates, "pass" => all(g["pass"] for g in values(gates)),
        "julia_version" => string(VERSION), "git_commit" => git_commit(@__DIR__),
        "seconds" => Dict("simulate" => round(t_sim; digits=1), "total" => round(time() - t_start; digits=1)))
    open(joinpath(dir, "scenario.json"), "w") do io; JSON.print(io, meta, 1); end
    return meta
end

function main(args)
    pos, opt, flags, multi = parse_cli(args; opts=Dict("a0-db" => string(A0_DB), "noise-db" => string(NOISE_DB), "hyd-scatter" => string(HYD_SCATTER)), flags=Set(["long"]), multi=Set(["only"]))
    length(pos) == 3 || error("usage: make_scenarios.jl MATERIAL OUTDIR TMPDIR [--only NAME ...] [--long] [--a0-db X]")
    matdir, outdir, tmpdir = pos
    mat = load_material(matdir)
    list = "long" in flags ? LONG : CACHED
    if !isempty(multi["only"])
        known = Dict(s.name => s for s in [CACHED; LONG])
        bad = setdiff(multi["only"], keys(known)); isempty(bad) || error("unknown scenario(s) $bad; known: $(sort(collect(keys(known))))")
        list = [known[nm] for nm in multi["only"]]
    end
    mkpath(outdir); mkpath(tmpdir)
    t0 = time(); metas = []
    for s in list
        @info "scenario $(s.name) ($(s.array), $(s.fs) Hz, $(s.dur) s)"
        m = run_scenario(s, mat, outdir, tmpdir; a0_db=parse(Float64, opt["a0-db"]), noise_db=parse(Float64, opt["noise-db"]),
            hyd_scatter=parse(Float64, opt["hyd-scatter"]))
        k = m["counts"]["kinds"]
        @info @sprintf("%-22s %5d detections: first %d, later %d, clutter %d, unmatched %d; match %.3f; %s (%.0f s)", s.name,
            m["counts"]["detections"], k["first"], k["later"], k["clutter"], k["unmatched"], m["gates"]["match_rate"]["value"],
            m["pass"] ? "gates pass" : "GATE FAILED: " * join([g for (g, v) in m["gates"] if !v["pass"]], ", "), m["seconds"]["total"])
        push!(metas, m)
    end
    total = time() - t0
    sz = sum(filesize(joinpath(r, f)) for (r, _, fs) in walkdir(outdir) for f in fs; init=0)
    summary = Dict("scenarios" => [Dict("name" => m["name"], "pass" => m["pass"], "counts" => m["counts"], "gates" => m["gates"]) for m in metas],
        "seconds" => round(total; digits=1), "outdir_bytes" => sz, "julia_version" => string(VERSION), "git_commit" => git_commit(@__DIR__))
    open(joinpath(outdir, "summary.json"), "w") do io; JSON.print(io, summary, 1); end
    @info @sprintf("%d scenarios in %.1f min; OUTDIR %.2f MB", length(metas), total / 60, sz / 2^20)
    failed = [m["name"] for m in metas if !m["pass"]]
    cached_run = !("long" in flags) && isempty(multi["only"])
    cached_run && sz > 10 * 2^20 && push!(failed, "cache size $(round(sz / 2^20; digits=2)) MB > 10 MB")
    cached_run && total > 30 * 60 && push!(failed, "generation $(round(total / 60; digits=1)) min > 30 min")
    isempty(failed) || error("gates failed: $(join(failed, "; "))")
end

(abspath(PROGRAM_FILE) == @__FILE__) && main(ARGS)   # (included: functions only)
