# Image-source simulation of dolphin clicks in a rectangular pool as recorded by the D3 array, to benchmark the
# multi-arrival methods (src/multiarrival.jl) against ground truth. Not used by the pipeline.
# plan: reviews/plans/multiarrival-round3-pool-simulation_2026-10-23.md
# pool frame: x along the length, y across, z depth (0 at the surface, positive down)
# array frame as in cost_tdoa2ang / tdoa2uv: x right, y up, z forward; the array is level and faces +x of the pool
using LinearAlgebra, Random, Statistics, DataFrames, FFTW, DSP, WAV

Base.@kwdef struct Pool
    L::Float64 = 20.0             # length (x, m)
    W::Float64 = 10.0             # width (y, m)
    D::Float64 = 4.0              # water depth (z, m)
    refl_surface::Float64 = -0.95 # pressure-release surface: polarity inverted
    refl_bottom::Float64 = 0.6
    refl_wall::Float64 = 0.5
end

_pool_planes(p::Pool) = [(3, 0.0, p.refl_surface), (3, p.D, p.refl_bottom), (1, 0.0, p.refl_wall), (1, p.L, p.refl_wall),
    (2, 0.0, p.refl_wall), (2, p.W, p.refl_wall)]

"""
    pool_images(src, heading, pool; order=3)

Image sources of a source at `src` with beam axis `heading` (pool frame), up to `order` reflections: a Vector of
(; pos, heading, refl, order). Position and heading are mirrored together; `refl` is the product of the reflection
coefficients. An image reached by reflections in a different order is kept once.
"""
function pool_images(src, heading, pool::Pool; order=3)
    planes = _pool_planes(pool)
    first_img = (; pos=Float64.(collect(src)), heading=Float64.(collect(heading)), refl=1.0, order=0, last=0)
    imgs = [first_img]; front = [first_img]
    seen = Set([round.(first_img.pos; digits=6)])
    for o in 1:order
        nxt = typeof(first_img)[]
        for im in front, (k, (ax, v, r)) in enumerate(planes)
            k == im.last && continue
            p = copy(im.pos); p[ax] = 2v - p[ax]
            key = round.(p; digits=6)
            key in seen && continue
            push!(seen, key)
            h = copy(im.heading); h[ax] = -h[ax]
            push!(nxt, (; pos=p, heading=h, refl=im.refl * r, order=o, last=k))
        end
        append!(imgs, nxt); front = nxt
    end
    return [(; pos=im.pos, heading=im.heading, refl=im.refl, order=im.order) for im in imgs]
end

# click beam: Gaussian main lobe (θ0 = 20°: -3 dB at about 12° off axis) above a floor (-30 dB)
beam_gain(θdeg; θ0=20.0, floor=0.03) = max(exp(-(θdeg / θ0)^2), floor)

# unit vector from the array towards point p, in the array frame (x right = -y pool, y up = -z pool, z forward = +x pool)
function array_dir(p, array_pos)
    d = p .- array_pos; d = d ./ norm(d)
    return (-d[2], -d[3], d[1])
end

# az, el (deg) as the planar array perceives a direction (front hemisphere, as tdoa2dir_ls)
perceived_azel(dir) = (el = asind(clamp(dir[2], -1, 1)); (cosd(el) > 1e-12 ? asind(clamp(dir[1] / cosd(el), -1, 1)) : 0.0, el))

"""
    click_arrivals(src, heading, array_pos, pool; order=3, c=default_c, θ0=20.0, floor=0.03, rel_min=0.01)

Arrivals of one click at the array centre: a Vector of (; delay (s), gain, dir (array frame), order, θ), with
gain = reflection product x beam gain toward the array / path length and θ the angle (deg) between the (mirrored)
beam axis and the ray to the array. Arrivals weaker than `rel_min` x the strongest are dropped.
"""
function click_arrivals(src, heading, array_pos, pool::Pool; order=3, c=default_c, θ0=20.0, floor=0.03, rel_min=0.01)
    out = NamedTuple{(:delay, :gain, :dir, :order, :θ),Tuple{Float64,Float64,NTuple{3,Float64},Int,Float64}}[]
    for im in pool_images(src, heading, pool; order=order)
        d = array_pos .- im.pos; r = norm(d)
        θ = acosd(clamp(dot(im.heading, d) / (r * norm(im.heading)), -1, 1))
        push!(out, (; delay=r / c, gain=im.refl * beam_gain(θ; θ0=θ0, floor=floor) / r, dir=array_dir(im.pos, array_pos), order=im.order, θ))
    end
    gmax = maximum(a -> abs(a.gain), out)
    return filter(a -> abs(a.gain) >= rel_min * gmax, out)
end

# position folded into [lo, hi] (bouncing off the ends) and the sign of the folded velocity
function _fold(x, lo, hi)
    span = hi - lo
    y = mod(x - lo, 2span)
    return y <= span ? (lo + y, 1.0) : (hi - (y - span), -1.0)
end

"""
    random_source(rng, pool, array_pos, dur; speed=(0.5, 2.0), margin=0.5, p_burst=0.5, p_face=0.3, level_db=4.0, ntemplates=1)

A source moving at constant speed (bouncing off the pool walls, surface and bottom) and its click schedule:
trains of burst pulses (ICI 1.8-2.5 ms, 0.1-0.6 s) or echolocation clicks (ICI 8-40 ms, drifting, 0.3-1.5 s) separated
by 0.05-0.5 s. Per train: a level (±`level_db` dB), a template index and a beam direction, either along the
movement turned by random yaw (σ 30°) and pitch (σ 10°) offsets or, with probability `p_face`, towards the array.
Returns (; pos(t), heading(t, click), clicks) where `clicks` holds (; t, level, tmpl, yaw, pitch, face, burst, train),
`train` = 1, 2, ... the index of the click's train.
"""
function random_source(rng, pool::Pool, array_pos, dur; speed=(0.5, 2.0), margin=0.5, p_burst=0.5, p_face=0.3, level_db=4.0, ntemplates=1)
    U(a, b) = a + (b - a) * rand(rng)
    lo = [margin, margin, margin]; hi = [pool.L - margin, pool.W - margin, pool.D - margin]
    p0 = [U(min(array_pos[1] + 1.5, hi[1]), min(array_pos[1] + 12, hi[1])), U(lo[2], hi[2]), U(lo[3], hi[3])]
    φ = U(0, 360); s = U(speed...)
    v = [s * cosd(φ), s * sind(φ), 0.2s * randn(rng)]
    pos(t) = [first(_fold(p0[a] + v[a] * t, lo[a], hi[a])) for a in 1:3]
    vel(t) = [v[a] * last(_fold(p0[a] + v[a] * t, lo[a], hi[a])) for a in 1:3]
    clicks = NamedTuple{(:t, :level, :tmpl, :yaw, :pitch, :face, :burst, :train),Tuple{Float64,Float64,Int,Float64,Float64,Bool,Bool,Int}}[]
    t = U(0, 0.3); train = 0
    while t < dur
        train += 1
        burst = rand(rng) < p_burst
        t_end = min(t + (burst ? U(0.1, 0.6) : U(0.3, 1.5)), dur)
        ici = burst ? U(1.8e-3, 2.5e-3) : U(8e-3, 40e-3)
        level = 10^(level_db * randn(rng) / 20); tmpl = rand(rng, 1:ntemplates)
        yaw, pitch = 30randn(rng), 10randn(rng); face = rand(rng) < p_face
        while t < t_end
            push!(clicks, (; t, level, tmpl, yaw, pitch, face, burst, train))
            ici = burst ? clamp(ici * (1 + 0.03randn(rng)), 1.5e-3, 3e-3) : clamp(ici * (1 + 0.02randn(rng)), 5e-3, 60e-3)
            t += ici
        end
        t += U(0.05, 0.5)
    end
    function heading(t, cl)
        base = cl.face ? array_pos .- pos(t) : vel(t)
        φh = atand(base[2], base[1]); ψh = asind(clamp(-base[3] / norm(base), -1, 1))   # horizontal angle, elevation (up)
        φh += cl.face ? 5randn(rng) : cl.yaw; ψh += cl.face ? 5randn(rng) : cl.pitch
        return [cosd(ψh) * cosd(φh), cosd(ψh) * sind(φh), -sind(ψh)]
    end
    return (; pos, heading, clicks)
end

"""
    scripted_source(; waypoints, trains, array_pos)

A deterministic source (no random numbers) for `simulate_scenario(...; sources=[...])`, with the shape `random_source`
returns: (; pos(t), heading(t, click), clicks).
- `waypoints`: a vector of `(t, [x, y, z])` (s, pool frame, m) with increasing times; the position is interpolated
  linearly between them and constant before the first and after the last.
- `trains`: a vector of NamedTuples `(; t0, ici, n, level=1.0, tmpl=1, heading=:face, ici_drift=0.0, burst=false)`:
  `n` clicks from `t0` (s), the k-th interval (k = 0, 1, ...) is `ici x (1 + ici_drift)^k` s. `heading` is the beam
  axis: `:face` towards `array_pos`, `:motion` along the velocity at the click time (towards the array when not
  moving), or a fixed 3-vector in the pool frame.
`clicks` holds (; t, level, tmpl, burst, train), sorted by time, `train` = the index into `trains`.
"""
function scripted_source(; waypoints, trains, array_pos)
    isempty(waypoints) && error("scripted_source: `waypoints` is empty")
    wt = Float64[]; wp = Vector{Float64}[]
    for (i, w) in enumerate(waypoints)
        (length(w) == 2 && length(w[2]) == 3) || error("scripted_source: waypoint $i must be (t, [x, y, z]), got $w")
        all(isfinite, w[2]) && isfinite(w[1]) || error("scripted_source: waypoint $i is not finite: $w")
        push!(wt, Float64(w[1])); push!(wp, Float64.(collect(w[2])))
    end
    all(diff(wt) .> 0) || error("scripted_source: waypoint times must be strictly increasing, got $wt")
    seg(t) = clamp(searchsortedlast(wt, t), 1, max(length(wt) - 1, 1))   # segment index (k, k + 1)
    function pos(t)
        (length(wt) == 1 || t <= wt[1]) && return copy(wp[1])
        t >= wt[end] && return copy(wp[end])
        k = seg(t); a = (t - wt[k]) / (wt[k+1] - wt[k])
        return (1 - a) .* wp[k] .+ a .* wp[k+1]
    end
    function vel(t)
        (length(wt) == 1 || t < wt[1] || t >= wt[end]) && return zeros(3)
        k = seg(t)
        return (wp[k+1] .- wp[k]) ./ (wt[k+1] - wt[k])
    end
    T = NamedTuple{(:t0, :ici, :n, :level, :tmpl, :heading, :ici_drift, :burst)}
    specs = map(enumerate(trains)) do (j, tr)
        tr isa NamedTuple || error("scripted_source: train $j must be a NamedTuple, got $(typeof(tr))")
        bad = setdiff(keys(tr), fieldnames(T))
        isempty(bad) || error("scripted_source: train $j has unknown fields $bad (allowed: $(fieldnames(T)))")
        for k in (:t0, :ici, :n)
            haskey(tr, k) || error("scripted_source: train $j lacks `$k`")
        end
        s = (; t0=Float64(tr.t0), ici=Float64(tr.ici), n=tr.n, level=Float64(get(tr, :level, 1.0)), tmpl=get(tr, :tmpl, 1),
            heading=get(tr, :heading, :face), ici_drift=Float64(get(tr, :ici_drift, 0.0)), burst=Bool(get(tr, :burst, false)))
        s.t0 >= 0 || error("scripted_source: train $j: t0 = $(s.t0) < 0")
        s.ici > 0 || error("scripted_source: train $j: ici = $(s.ici) must be > 0 (seconds)")
        (s.n isa Integer && s.n >= 1) || error("scripted_source: train $j: n = $(s.n) must be an integer >= 1")
        s.level > 0 || error("scripted_source: train $j: level = $(s.level) must be > 0")
        (s.tmpl isa Integer && s.tmpl >= 1) || error("scripted_source: train $j: tmpl = $(s.tmpl) must be an integer >= 1")
        s.ici_drift > -1 || error("scripted_source: train $j: ici_drift = $(s.ici_drift) must be > -1")
        h = s.heading
        if h isa Symbol
            h in (:face, :motion) || error("scripted_source: train $j: heading = :$h (use :face, :motion or a 3-vector)")
        else
            (length(h) == 3 && all(isfinite, h) && norm(h) > 0) || error("scripted_source: train $j: heading must be :face, :motion or a nonzero 3-vector, got $h")
            s = merge(s, (; heading=Float64.(collect(h)) ./ norm(h)))
        end
        s
    end
    clicks = NamedTuple{(:t, :level, :tmpl, :burst, :train),Tuple{Float64,Float64,Int,Bool,Int}}[]
    for (j, s) in enumerate(specs)
        t = s.t0
        for k in 0:s.n-1
            push!(clicks, (; t, level=s.level, tmpl=Int(s.tmpl), burst=s.burst, train=j))
            t += s.ici * (1 + s.ici_drift)^k
        end
    end
    sort!(clicks; by=c -> c.t)   # stable: clicks at equal times keep their train order
    toward_array(t) = array_pos .- pos(t)
    function heading(t, cl)
        h = specs[cl.train].heading
        h isa AbstractVector && return copy(h)
        b = h === :motion ? vel(t) : toward_array(t)
        norm(b) < 1e-9 && (b = toward_array(t))
        return b ./ norm(b)
    end
    return (; pos, heading, clicks)
end

# fractional delay (samples) of a short zero-padded segment via the FFT
function _sim_frac_delay(x, d)
    n = length(x); N = nextprod([2, 3, 5], 2n)
    X = rfft([x; zeros(N - n)])
    return irfft(X .* cis.(-2π .* (0:length(X)-1) ./ N .* d), N)[1:n]
end

# zero-phase low-pass of a short template (padded so the filter's edges stay outside)
function _sim_lowpass(x, fc, fs)
    pad = 64
    y = filtfilt(digitalfilter(Lowpass(fc / (fs / 2)), Butterworth(4)), [zeros(pad); x; zeros(pad)])
    return y[pad+1:pad+length(x)]
end

"""
    simulate_scenario(rng, templates, noise; fs=192000, dur=4.0, nsrc=2, pool=Pool(), array_pos=[1.5, 5.0, 1.5], A0=1.0,
        rx, d3_layout=size(rx, 2) == 3, c=default_c, order=3, θ0=20.0, beam_floor=0.03, rel_min=0.01, ref=size(rx, 2),
        source_kwargs=(;), sources=nothing,
        hyd_scatter=0.0, scatter_taps=3, scatter_delay=(4, 30), reverb_level=0.0, reverb_t60=0.15, reverb_n=60,
        reverb_tmax=0.06, offaxis_lowpass=false, lowpass_angles=(15.0, 40.0, 90.0), lowpass_cutoffs=(60e3, 40e3, 25e3),
        clutter_rate=0.0, clutter_amp=(1e-3, 1e-1), clutter_len=(6, 40), clutter_incoherent=0.0, clutter_jitter=4.0)

Simulates `nsrc` moving clicking sources (random_source) in `pool`, recorded by the array of N >= 2 sensors at
`array_pos` (geometry `rx`, 3 x N: sensor positions in m in the array frame, x right, y up, z forward, e.g. rx_vect's
hydrophone columns). Every click is the template `templates[tmpl]` (peak at index 41) times A0 x level x gain of each
arrival (click_arrivals), placed on each sensor at its plane-wave delay `-(rx' * u) / c * fs` samples (u = the
arrival's direction): the wavefront is taken as plane across the array, so the array aperture must be small against
the source range (no near-field curvature). `noise` (a matrix with >= dur x fs + 2000 rows and N columns, e.g. a real
quiet recording) is added from a random offset.

Units: `data` is in the units of `noise` and of A0 x template. For WAV output (write_sim_wav) both should be full
scale, so that |data| < 1 (a click's peak is A0 x level x gain, gain about 1 / range in m).

Returns (; data, arrivals, clicks, responses, clutter):
- `data`: with `d3_layout` (the default for N = 3; an error for other N) 5 columns, 1-2 zero and 3-5 the sensors, as
  the D3 WAV files; otherwise N columns, one per sensor in `rx` column order.
- `arrivals`: one row per arrival (src, click, order, sample = peak position on the reference sensor `ref`
  (1-based), amp, az, el as a planar array perceives them, behind, ux, uy, uz = the arrival's unit direction in the
  array frame, from which the true TDOAs of any geometry follow).
- `clicks`: one row per click (src, click, t, x, y, z, beam angle to the array, level, burst, the direct arrival's
  az/el/amp, train = the train index within its source).
- `responses[m]`: the scattering taps (delay in samples, amplitude) of sensor m (empty without `hyd_scatter`): its
  response is δ(t) + Σ amplitude x δ(t - delay).
- `clutter`: one row per impulsive clutter event (sample = peak position on `ref` (1-based), amp, ux, uy, uz (NaN when
  incoherent), coherent); 0 rows when `clutter_rate = 0`.

`sources`: a vector of sources with the shape random_source returns (; pos(t), heading(t, click), clicks), whose
clicks carry at least (t, level, tmpl, burst, train), e.g. from scripted_source. Given, it replaces the `nsrc`
random_source calls and `nsrc` / `source_kwargs` are ignored; click times must lie in [0, dur), click positions in the
pool and template indices in `templates`. `random_source(rng, ...)` called on the same `rng` just before gives the
same output as `nsrc = 1` (without `hyd_scatter`, whose taps are drawn first).

Realism options (all off by default; off, they draw no random numbers, so the output is unchanged):
- `hyd_scatter`: per sensor, a fixed random impulse response 1 + `scatter_taps` taps (delays `scatter_delay`
  samples, amplitudes N(0, hyd_scatter)) convolved with every arrival: mount/housing scattering that makes the
  waveforms differ between sensors.
- `reverb_level`: a diffuse tail per click: `reverb_n` plane-wave arrivals from random directions, delays up to
  `reverb_tmax` s after the direct arrival with density growing as t², amplitudes N(0, 1) x reverb_level x the click's
  strongest specular arrival x exp(-6.9 t / reverb_t60). They enter `arrivals` with order -1.
- `offaxis_lowpass`: arrivals leaving the beam at more than `lowpass_angles` degrees are low-passed at
  `lowpass_cutoffs` (diffuse arrivals at the lowest cutoff): off-axis clicks are duller.
- `clutter_rate`: impulsive transients (events per second, a Poisson process over [0, dur)), drawn after all sources
  and before the noise offset. Each event: peak amplitude log-uniform in `clutter_amp` (data units), a decaying
  white-noise burst `randn x exp(-i / (len / 4))`, i = 0 .. len - 1, len uniform in `clutter_len` samples, normalised
  to a peak of 1. Coherent events are plane waves from a uniformly random direction (fractional delays as the
  clicks); a fraction `clutter_incoherent` gets an independent waveform per sensor, each shifted by a random
  U(0, `clutter_jitter`) samples, i.e. no consistent TDOA (mechanical or electrical transients).
"""
function simulate_scenario(rng, templates, noise; fs=192000, dur=4.0, nsrc=2, pool=Pool(), array_pos=[1.5, 5.0, 1.5], A0=1.0,
    rx, d3_layout=size(rx, 2) == 3, c=default_c, order=3, θ0=20.0, beam_floor=0.03, rel_min=0.01, ref=size(rx, 2), source_kwargs=(;),
    sources=nothing,
    hyd_scatter=0.0, scatter_taps=3, scatter_delay=(4, 30), reverb_level=0.0, reverb_t60=0.15, reverb_n=60, reverb_tmax=0.06,
    offaxis_lowpass=false, lowpass_angles=(15.0, 40.0, 90.0), lowpass_cutoffs=(60e3, 40e3, 25e3),
    clutter_rate=0.0, clutter_amp=(1e-3, 1e-1), clutter_len=(6, 40), clutter_incoherent=0.0, clutter_jitter=4.0)

    size(rx, 1) == 3 || error("simulate_scenario: `rx` must be 3 x N (sensor positions in the array frame), got $(size(rx))")
    nrx = size(rx, 2)
    nrx >= 2 || error("simulate_scenario: need at least 2 sensors, `rx` has $nrx")
    size(noise, 2) == nrx || error("simulate_scenario: `noise` has $(size(noise, 2)) columns, need one per sensor ($nrx)")
    (d3_layout && nrx != 3) && error("simulate_scenario: d3_layout = true needs 3 sensors, `rx` has $nrx")
    1 <= ref <= nrx || error("simulate_scenario: ref = $ref is not a sensor index (1..$nrx)")
    n = round(Int, dur * fs) + 2000
    size(noise, 1) >= n || error("simulate_scenario: `noise` has $(size(noise, 1)) rows, need >= dur x fs + 2000 = $n")
    if clutter_rate > 0
        (0 < clutter_amp[1] <= clutter_amp[2]) || error("simulate_scenario: clutter_amp = $clutter_amp must be (lo, hi), 0 < lo <= hi")
        (1 <= clutter_len[1] <= clutter_len[2]) || error("simulate_scenario: clutter_len = $clutter_len must be (lo, hi) samples, 1 <= lo <= hi")
        0 <= clutter_incoherent <= 1 || error("simulate_scenario: clutter_incoherent = $clutter_incoherent must be in [0, 1]")
        clutter_jitter >= 0 || error("simulate_scenario: clutter_jitter = $clutter_jitter must be >= 0")
    end
    if sources !== nothing
        for (s, src) in enumerate(sources), (ci, cl) in enumerate(src.clicks)
            0 <= cl.t < dur || error("simulate_scenario: source $s click $ci at t = $(cl.t) s is outside [0, dur = $dur)")
            1 <= cl.tmpl <= length(templates) || error("simulate_scenario: source $s click $ci uses template $(cl.tmpl), have $(length(templates))")
            p = src.pos(cl.t)
            (0 <= p[1] <= pool.L && 0 <= p[2] <= pool.W && 0 <= p[3] <= pool.D) ||
                error("simulate_scenario: source $s click $ci at $(p) is outside the pool (L $(pool.L), W $(pool.W), D $(pool.D))")
        end
    end
    pad = 8; pk0 = 41
    # waveform versions: [template][low-pass level][hydrophone][fraction]
    versions(tm) = offaxis_lowpass ? [[tm]; [_sim_lowpass(tm, fc, fs) for fc in lowpass_cutoffs]] : [tm]
    nh = hyd_scatter > 0 ? nrx : 1
    taps = [hyd_scatter > 0 ? [(rand(rng, scatter_delay[1]:scatter_delay[2]), hyd_scatter * randn(rng)) for _ in 1:scatter_taps] : Tuple{Int,Float64}[] for _ in 1:nh]
    function scatter(x, h)
        isempty(h) && return x
        y = [x; zeros(scatter_delay[2])]
        for (d, a) in h; y[d+1:d+length(x)] .+= a .* x; end
        return y
    end
    banks = [[[[_sim_frac_delay([zeros(pad); scatter(v, taps[m]); zeros(pad)], f / 32) for f in 0:31] for m in 1:nh] for v in versions(tm)] for tm in templates]
    nver = offaxis_lowpass ? length(lowpass_cutoffs) + 1 : 1
    level_of(θ) = offaxis_lowpass ? 1 + count(θ .>= lowpass_angles) : 1
    function place!(hyd, tmpl, ver, x0, τ, amp)
        for ch in 1:nrx
            x = x0 + τ[ch] + 1          # template peak position (1-based); x0 = arrival time x fs
            ip = floor(Int, x); f = round(Int, (x - ip) * 32)
            f == 32 && (ip += 1; f = 0)
            seg = banks[tmpl][ver][nh > 1 ? ch : 1][f+1]
            i0 = ip - pk0 - pad + 1
            (i0 < 1 || i0 + length(seg) - 1 > size(hyd, 1)) && continue
            @views hyd[i0:i0+length(seg)-1, ch] .+= amp .* seg
        end
    end
    hyd = zeros(n, nrx)
    arrivals = DataFrame(src=Int[], click=Int[], order=Int[], sample=Float64[], amp=Float64[], az=Float64[], el=Float64[], behind=Bool[],
        ux=Float64[], uy=Float64[], uz=Float64[])
    clicks = DataFrame(src=Int[], click=Int[], t=Float64[], x=Float64[], y=Float64[], z=Float64[], beam_angle=Float64[], level=Float64[],
        burst=Bool[], direct_az=Float64[], direct_el=Float64[], direct_amp=Float64[], train=Int[])
    for s in 1:(sources === nothing ? nsrc : length(sources))
        src = sources === nothing ? random_source(rng, pool, array_pos, dur; ntemplates=length(templates), source_kwargs...) : sources[s]
        for (ci, cl) in enumerate(src.clicks)
            p = src.pos(cl.t); h = src.heading(cl.t, cl)
            arr = click_arrivals(p, h, array_pos, pool; order=order, c=c, θ0=θ0, floor=beam_floor, rel_min=rel_min)
            dd = array_pos .- p
            for a in arr
                τ = -(rx' * collect(a.dir)) ./ c .* fs               # per-hydrophone delay (samples), as get_tdoa_srp
                amp = A0 * cl.level * a.gain
                place!(hyd, cl.tmpl, level_of(a.θ), (cl.t + a.delay) * fs, τ, amp)
                az, el = perceived_azel(a.dir)
                push!(arrivals, (s, ci, a.order, (cl.t + a.delay) * fs + τ[ref] + 1, amp, az, el, a.dir[3] < 0, a.dir...))
            end
            if reverb_level > 0
                d0 = arr[findfirst(a -> a.order == 0, arr)]
                aref = A0 * cl.level * maximum(a -> abs(a.gain), arr)
                for _ in 1:reverb_n
                    tr = reverb_tmax * rand(rng)^(1 / 3)
                    u = normalize(randn(rng, 3)); dir = (u[1], u[2], u[3])
                    τ = -(rx' * u) ./ c .* fs
                    amp = reverb_level * aref * randn(rng) * exp(-6.9 * tr / reverb_t60)
                    place!(hyd, cl.tmpl, nver, (cl.t + d0.delay + tr) * fs, τ, amp)
                    az, el = perceived_azel(dir)
                    push!(arrivals, (s, ci, -1, (cl.t + d0.delay + tr) * fs + τ[ref] + 1, amp, az, el, dir[3] < 0, dir...))
                end
            end
            d0 = arr[findfirst(a -> a.order == 0, arr)]
            az0, el0 = perceived_azel(d0.dir)
            push!(clicks, (s, ci, cl.t, p..., acosd(clamp(dot(h, dd) / norm(dd), -1, 1)), cl.level, cl.burst, az0, el0, A0 * cl.level * d0.gain, cl.train))
        end
    end
    clutter = DataFrame(sample=Float64[], amp=Float64[], ux=Float64[], uy=Float64[], uz=Float64[], coherent=Bool[])
    if clutter_rate > 0
        cpad = 8
        function put!(w, ch, x, amp)    # adds amp x w (peak 1) with its peak at the 1-based fractional sample x of sensor ch
            ip = floor(Int, x); f = x - ip
            ipk = argmax(abs.(w))
            seg = _sim_frac_delay([zeros(cpad); w; zeros(cpad)], f)
            i0 = ip - ipk - cpad + 1
            j1 = max(1, 2 - i0); j2 = min(length(seg), n - i0 + 1)   # crop at the data edges
            j1 <= j2 && (@views hyd[i0+j1-1:i0+j2-1, ch] .+= amp .* seg[j1:j2])
        end
        burst(len) = (w = randn(rng, len) .* exp.(-(0:len-1) ./ (len / 4)); w ./ maximum(abs, w))
        t = 0.0
        while true
            t += -log(1 - rand(rng)) / clutter_rate
            t >= dur && break
            amp = exp(log(clutter_amp[1]) + (log(clutter_amp[2]) - log(clutter_amp[1])) * rand(rng))
            len = rand(rng, clutter_len[1]:clutter_len[2])
            coherent = rand(rng) >= clutter_incoherent
            if coherent
                u = normalize(randn(rng, 3)); w = burst(len)
                τ = -(rx' * u) ./ c .* fs
                for ch in 1:nrx; put!(w, ch, t * fs + τ[ch] + 1, amp); end
                push!(clutter, (t * fs + τ[ref] + 1, amp, u..., true))
            else
                τ = zeros(nrx)
                for ch in 1:nrx
                    w = burst(len); τ[ch] = clutter_jitter * rand(rng)
                    put!(w, ch, t * fs + τ[ch] + 1, amp)
                end
                push!(clutter, (t * fs + τ[ref] + 1, amp, NaN, NaN, NaN, false))
            end
        end
    end
    off = rand(rng, 0:size(noise, 1)-n)
    hyd .+= @view noise[off+1:off+n, :]
    responses = nh > 1 ? taps : [Tuple{Int,Float64}[] for _ in 1:nrx]
    return (; data=d3_layout ? [zeros(n, 2) hyd] : hyd, arrivals, clicks, responses, clutter)
end

"""
    write_sim_wav(path, data, fs; nbits=24, clip=false)

Writes a simulated `data` matrix (one column per channel, full-scale units) to an integer-PCM WAV file with WAV.jl. Errors if any
|x| >= 1 (reporting the peak), unless `clip = true`, which clamps to [-1, 1].
"""
function write_sim_wav(path, data, fs; nbits=24, clip=false)
    pk = maximum(abs, data)
    if pk >= 1
        clip || error("write_sim_wav: peak |x| = $pk >= 1: scale `data` (A0 and noise) to full scale or pass clip=true")
        data = clamp.(data, -1.0, 1.0)
    end
    wavwrite(data, path; Fs=fs, nbits=nbits, compression=WAV.WAVE_FORMAT_PCM)   # integer PCM (float data would default to IEEE float)
    return path
end

"""
    random_pool_setup(rng; L=(15, 30), W=(8, 15), D=(3, 7), refl_wall=(0.5, 0.8), refl_bottom=(0.5, 0.8)) -> (pool, array_pos)

A random rectangular pool (concrete walls and bottom: water-concrete reflection about 0.7) and an array position near
the x = 0 wall, facing into the pool (the real array is portable, so geometry varies between recordings).
"""
function random_pool_setup(rng; L=(15.0, 30.0), W=(8.0, 15.0), D=(3.0, 7.0), refl_wall=(0.5, 0.8), refl_bottom=(0.5, 0.8))
    U(a, b) = a + (b - a) * rand(rng)
    pool = Pool(L=U(L...), W=U(W...), D=U(D...), refl_wall=U(refl_wall...), refl_bottom=U(refl_bottom...))
    array_pos = [U(0.5, 3.0), U(0.3, 0.7) * pool.W, U(0.5, min(3.0, pool.D - 0.5))]
    return pool, array_pos
end
