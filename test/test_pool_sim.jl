# Unit tests for src/pool_sim.jl (image-source pool simulation; no recordings needed).
# run: julia --project=. -t auto test/test_pool_sim.jl
# details: improvements/tdoa_localization_2026-10-22/reports/round3_pool_simulation.md
using Test, DSP, FFTW, Random, Statistics, LinearAlgebra, DataFrames, WAV
@isdefined(fname2dt_zoomf6) || (fname2dt_zoomf6(_) = nothing)   # only referenced by set_device; not needed here
include(joinpath(@__DIR__, "..", "src", "localization.jl"))
set_device__ophk_acoustic_D3()
include(joinpath(@__DIR__, "..", "src", "pool_sim.jl"))

const RX = rx_vect[:, get_relevant_channels(rx_vect)]
const FS = 192_000

@testset "pool_sim" begin
    @testset "image counts" begin
        pool = Pool(L=20, W=10, D=4)
        @test length(pool_images([5, 5, 2], [1, 0, 0], pool; order=0)) == 1
        @test length(pool_images([5, 5, 2], [1, 0, 0], pool; order=1)) == 7
        @test length(pool_images([5, 5, 2], [1, 0, 0], pool; order=2)) == 25   # 1 + 6 + 18 distinct images
        imgs = pool_images([5, 5, 2], [1, 0, 0], pool; order=2)
        @test length(unique(round.(im.pos; digits=6) for im in imgs)) == length(imgs)
    end

    @testset "surface echo: closed form" begin
        pool = Pool(L=40, W=40, D=50, refl_bottom=0, refl_wall=0)   # only the surface reflects
        za, zs, R = 1.5, 2.5, 8.0
        array_pos = [2.0, 20.0, za]; src = [2.0 + R, 20.0, zs]
        arr = click_arrivals(src, [-1.0, 0, 0], array_pos, pool; order=1, rel_min=0)
        direct = only(filter(a -> a.order == 0, arr)); surf = only(filter(a -> a.order == 1 && a.gain != 0, arr))
        rd, rs = hypot(R, zs - za), hypot(R, zs + za)
        @test direct.delay ≈ rd / default_c
        @test surf.delay ≈ rs / default_c
        @test perceived_azel(direct.dir)[2] ≈ asind((za - zs) / rd)     # source deeper than the array: below
        @test perceived_azel(surf.dir)[2] ≈ asind((za + zs) / rs)       # image above the surface
        @test abs(perceived_azel(direct.dir)[1]) < 1e-9 && abs(perceived_azel(surf.dir)[1]) < 1e-9   # straight ahead
        @test surf.gain < 0                                              # polarity inverted
        @test direct.gain ≈ beam_gain(acosd(R / rd)) / rd   # beam along -x; the ray to the array is tilted by the depth difference
    end

    @testset "fold" begin
        for x in -30:0.37:30
            p, s = _fold(x, 1.0, 4.0)
            @test 1.0 <= p <= 4.0
            @test s in (-1.0, 1.0)
        end
        @test _fold(5.0, 1.0, 4.0) == (3.0, -1.0)
    end

    @testset "simulated clicks localize to the truth" begin
        tmpl = [exp(-((i - 41) / 1.5)^2) * cos(2π * 60e3 * (i - 41) / FS) for i in 1:101]
        tmpl ./= maximum(abs, tmpl)
        pool = Pool(L=20, W=10, D=5, refl_surface=0, refl_bottom=0, refl_wall=0)
        rng = Xoshiro(3)
        sim = simulate_scenario(rng, [tmpl], zeros(200_000, 3); dur=0.8, nsrc=1, pool=pool, array_pos=[1.5, 5.0, 2.0],
            A0=1000.0, rx=RX, order=0)
        @test size(sim.data, 2) == 5 && all(sim.data[:, 1:2] .== 0)
        @test nrow(sim.arrivals) == nrow(sim.clicks) > 5
        @test all(1 .<= sim.arrivals.sample .<= size(sim.data, 1))
        for i in 1:min(nrow(sim.arrivals), 20)
            a = sim.arrivals[i, :]
            p = round(Int, a.sample)
            _, q = get_tdoa_srp(sim.data[:, 3:5], [p]; window=-50:50, fs=FS, rx_vect=RX, return_quality=true)
            u, v = q.uv[1, :]
            el = asind(v); az = asind(u / cosd(el))
            @test hypot(az - a.az, el - a.el) < 0.5
            @test abs(argmax(abs.(sim.data[p-20:p+20, 5])) - 21) <= 1   # peak on the reference hydrophone at the truth sample
        end
        @test sim.clicks.direct_az ≈ sim.arrivals.az
    end

    # ---- round 4: realism options ----
    tm = [exp(-((i - 41) / 2.0)^2) * cos(2π * 50e3 * (i - 41) / FS) for i in 1:101]
    tm2 = [exp(-((i - 41) / 3.0)^2) * cos(2π * 35e3 * (i - 41) / FS) for i in 1:101]
    @testset "defaults reproduce round 3" begin
        noise = 0.01 .* randn(Xoshiro(5), 400_000, 3)
        rng = Xoshiro(42); pool, ap = random_pool_setup(rng)
        sim = simulate_scenario(rng, [tm, tm2], noise; dur=1.5, nsrc=2, pool=pool, array_pos=ap, A0=100.0, rx=RX)
        # fingerprint of the round-3 simulator (commit b752612 + random reflections of 3ecf536) for this seed
        @test size(sim.data, 1) == 290000 && nrow(sim.arrivals) == 20362
        @test sum(abs, sim.data) ≈ 1.4406981242e+05 rtol = 1e-9
        @test sum(sim.arrivals.sample) ≈ 3.4249072927e+09 rtol = 1e-9
    end

    @testset "realism options on reproduce round 4 (N = 3)" begin
        noise = 0.01 .* randn(Xoshiro(5), 400_000, 3)
        rng = Xoshiro(42); pool, ap = random_pool_setup(rng)
        sim = simulate_scenario(rng, [tm, tm2], noise; dur=1.0, nsrc=2, pool=pool, array_pos=ap, A0=100.0, rx=RX,
            hyd_scatter=0.7, reverb_level=0.1, offaxis_lowpass=true)
        # fingerprint of the simulator before the generic-array extensions (commit 3072dca) for this seed
        @test size(sim.data) == (194000, 5) && nrow(sim.arrivals) == 22128
        @test sum(abs, sim.data) ≈ 2.3668302502e+04 rtol = 1e-9
        @test sum(sim.arrivals.sample) ≈ 1.6871978052e+09 rtol = 1e-9
        @test sum(abs, sim.arrivals.amp) ≈ 2.6794269490e+03 rtol = 1e-9
        @test rand(rng) ≈ 0.79291160817755402 rtol = 1e-12   # same number of random draws
    end

    @testset "realism options" begin
        dry = Pool(L=20, W=10, D=5, refl_surface=0, refl_bottom=0, refl_wall=0)
        ncc(sim) = begin   # correlation between hydrophones 1 and 3 of the first click, aligned by the true fractional delays
            a = sim.arrivals[1, :]; p = round(Int, a.sample)
            u, v = sind(a.az) * cosd(a.el), sind(a.el)
            τ = -(RX' * [u, v, sqrt(max(1 - u^2 - v^2, 0.0))]) ./ default_c .* FS
            x = _sim_frac_delay(sim.data[p-60:p+80, 3], -(τ[1] - τ[3])); y = sim.data[p-60:p+80, 5]
            abs(sum(x .* y)) / sqrt(sum(abs2, x) * sum(abs2, y))
        end
        s0 = simulate_scenario(Xoshiro(7), [tm], zeros(300_000, 3); dur=0.5, nsrc=1, pool=dry, array_pos=[1.5, 5.0, 2.0], A0=1000.0, rx=RX, order=0)
        s1 = simulate_scenario(Xoshiro(7), [tm], zeros(300_000, 3); dur=0.5, nsrc=1, pool=dry, array_pos=[1.5, 5.0, 2.0], A0=1000.0, rx=RX, order=0,
            hyd_scatter=0.6)
        @test ncc(s0) > 0.97
        @test ncc(s1) < ncc(s0) - 0.05                              # hydrophone-specific scattering decorrelates the channels
        s2 = simulate_scenario(Xoshiro(7), [tm], zeros(300_000, 3); dur=0.5, nsrc=1, pool=dry, array_pos=[1.5, 5.0, 2.0], A0=1000.0, rx=RX, order=0,
            reverb_level=0.1, reverb_n=40, reverb_tmax=0.03)
        diffuse = s2.arrivals[s2.arrivals.order .== -1, :]; direct = s2.arrivals[s2.arrivals.order .== 0, :]
        @test nrow(diffuse) == 40 * nrow(direct)
        for c in 1:nrow(direct)   # diffuse arrivals of each click come after its direct arrival, within reverb_tmax (+ array delays)
            d = diffuse[diffuse.click .== direct.click[c], :]
            @test all(direct.sample[c] - 25 .<= d.sample .<= direct.sample[c] + 0.03FS + 25)
        end
        # with all options on, clicks still localize to their truth (low-pass is zero-phase; scattering is mild)
        s3 = simulate_scenario(Xoshiro(9), [tm], zeros(300_000, 3); dur=0.5, nsrc=1, pool=dry, array_pos=[1.5, 5.0, 2.0], A0=1000.0, rx=RX, order=0,
            offaxis_lowpass=true, hyd_scatter=0.1)
        @test nrow(s3.arrivals) > 5
        for i in 1:min(nrow(s3.arrivals), 10)
            a = s3.arrivals[i, :]; p = round(Int, a.sample)
            _, qq = get_tdoa_srp(s3.data[:, 3:5], [p]; window=-50:50, fs=FS, rx_vect=RX, return_quality=true)
            u, v = qq.uv[1, :]; el = asind(v); az = asind(u / cosd(el))
            @test hypot(az - a.az, el - a.el) < 1.0
            @test maximum(abs, s3.data[p-20:p+20, 5]) > 0.2 * 1000 * maximum(abs, tm) / 30   # a real click, not garbage
        end
        x = randn(Xoshiro(1), 400)
        lp = _sim_lowpass(x, 25e3, FS)
        P(v) = abs2.(rfft(v)); f = rfftfreq(400, FS)
        @test sum(P(lp)[f .> 50e3]) < 0.01 * sum(P(x)[f .> 50e3])  # off-axis low-pass removes the high band
    end

    # ---- generic arrays: any N, scripted sources, clutter, WAV output ----
    # delay (samples) of y relative to x: band-limited cross-correlation, interpolated by zero-padding the spectrum
    function xdelay(x, y; up=64)
        L = length(x); X = fft(x); Y = fft(y)
        C = Y .* conj.(X); h = L ÷ 2
        Cp = zeros(ComplexF64, up * L); Cp[1:h] .= C[1:h]; Cp[end-(L-h)+1:end] .= C[h+1:end]
        r = real(ifft(Cp)); k = argmax(r) - 1
        return (k > up * L ÷ 2 ? k - up * L : k) / up
    end
    function ncc(x, y; up=16)   # peak normalised cross-correlation, band-limited interpolation between lags
        L = length(x); C = fft(y) .* conj.(fft(x)); h = L ÷ 2
        Cp = zeros(ComplexF64, up * L); Cp[1:h] .= C[1:h]; Cp[end-(L-h)+1:end] .= C[h+1:end]
        return up * maximum(abs, real(ifft(Cp))) / sqrt(sum(abs2, x) * sum(abs2, y))
    end
    geom_tdoa(rx, u) = (τ = -(rx' * u) ./ default_c .* FS; τ)
    layout(N, seed) = (r = 0.15 .* (2 .* rand(Xoshiro(seed), 3, N) .- 1); r .- mean(r; dims=2))
    dry = Pool(L=20, W=10, D=5, refl_surface=0, refl_bottom=0, refl_wall=0)

    @testset "any N: TDOAs match the geometry (N = $N)" for N in (2, 4, 8)
        rx = layout(N, 10 + N)
        if N == 2   # an irregular pair with a 0.3 m baseline off all axes
            rx = [0.12 -0.08; 0.15 -0.05; -0.1 0.07]
        end
        bl = [norm(rx[:, i] - rx[:, j]) for i in 1:N for j in i+1:N]
        @test 0.05 < minimum(bl) && maximum(bl) < 0.6
        sim = simulate_scenario(Xoshiro(20 + N), [tm], zeros(250_000, N); dur=1.2, nsrc=1, pool=dry, array_pos=[1.5, 5.0, 2.0],
            A0=1000.0, rx=rx, order=0, d3_layout=false, source_kwargs=(; p_burst=0.0))
        @test size(sim.data, 2) == N && length(sim.responses) == N
        @test nrow(sim.arrivals) == nrow(sim.clicks) >= 10
        @test all(norm.(eachrow(Matrix(sim.arrivals[:, [:ux, :uy, :uz]]))) .≈ 1)
        @test all(sim.clicks.train .>= 1)
        ref = N
        for i in 1:min(nrow(sim.arrivals), 15)
            a = sim.arrivals[i, :]; p = round(Int, a.sample)
            τ = geom_tdoa(rx, [a.ux, a.uy, a.uz])
            w = p-200:p+200
            for k in 1:N
                @test abs(xdelay(sim.data[w, ref], sim.data[w, k]) - (τ[k] - τ[ref])) < 0.2
            end
            @test abs(argmax(abs.(sim.data[p-20:p+20, ref])) - 21) <= 1
        end
    end

    @testset "layout and input checks" begin
        @test_throws ErrorException simulate_scenario(Xoshiro(1), [tm], zeros(250_000, 4); dur=0.2, nsrc=1, rx=layout(4, 1), d3_layout=true)
        @test_throws ErrorException simulate_scenario(Xoshiro(1), [tm], zeros(250_000, 3); dur=0.2, nsrc=1, rx=layout(4, 1))
        @test_throws ErrorException simulate_scenario(Xoshiro(1), [tm], zeros(250_000, 1); dur=0.2, nsrc=1, rx=zeros(3, 1))
        s = simulate_scenario(Xoshiro(1), [tm], zeros(250_000, 3); dur=0.3, nsrc=1, rx=RX, d3_layout=false)
        s5 = simulate_scenario(Xoshiro(1), [tm], zeros(250_000, 3); dur=0.3, nsrc=1, rx=RX)
        @test size(s.data, 2) == 3 && s5.data[:, 3:5] == s.data
        @test nrow(s5.clutter) == 0 && names(s5.clutter) == ["sample", "amp", "ux", "uy", "uz", "coherent"]
    end

    @testset "sources = [random_source] reproduces nsrc = 1" begin
        for (seed, realism) in ((3, (;)), (4, (; reverb_level=0.1, reverb_n=20, offaxis_lowpass=true)))
            noise = 0.01 .* randn(Xoshiro(5), 300_000, 3)
            rng = Xoshiro(seed); pool, ap = random_pool_setup(rng)
            ref_sim = simulate_scenario(rng, [tm, tm2], noise; dur=0.8, nsrc=1, pool=pool, array_pos=ap, A0=100.0, rx=RX, realism...)
            ref_next = rand(rng)
            rng = Xoshiro(seed); pool, ap = random_pool_setup(rng)
            src = random_source(rng, pool, ap, 0.8; ntemplates=2)
            sim = simulate_scenario(rng, [tm, tm2], noise; dur=0.8, nsrc=5, sources=[src], pool=pool, array_pos=ap, A0=100.0, rx=RX, realism...)
            @test sim.data == ref_sim.data && sim.arrivals == ref_sim.arrivals && sim.clicks == ref_sim.clicks
            @test rand(rng) == ref_next
        end
    end

    @testset "scripted_source" begin
        ap = [1.5, 5.0, 2.0]
        src = scripted_source(; array_pos=ap, waypoints=[(0.0, [6.0, 4.0, 2.5]), (1.0, [8.0, 6.0, 2.5])],
            trains=[(; t0=0.05, ici=0.01, n=20), (; t0=0.5, ici=0.002, n=30, burst=true, tmpl=2, heading=:motion, level=0.5),
                (; t0=0.2, ici=0.02, n=5, ici_drift=0.1, heading=[0.0, 1.0, 0.0])])
        @test length(src.clicks) == 55 && issorted([c.t for c in src.clicks])
        t1 = [c.t for c in src.clicks if c.train == 1]; t3 = [c.t for c in src.clicks if c.train == 3]
        @test t1 ≈ 0.05 .+ 0.01 .* (0:19)
        @test t3 ≈ 0.2 .+ [0; cumsum(0.02 .* 1.1 .^ (0:3))]
        @test src.pos(-1.0) == [6.0, 4.0, 2.5] && src.pos(2.0) == [8.0, 6.0, 2.5] && src.pos(0.5) ≈ [7.0, 5.0, 2.5]
        cl2 = first(c for c in src.clicks if c.train == 2)
        @test cl2.burst && cl2.tmpl == 2 && cl2.level == 0.5
        @test src.heading(0.5, cl2) ≈ normalize([2.0, 2.0, 0.0])
        @test src.heading(0.3, first(c for c in src.clicks if c.train == 3)) ≈ [0.0, 1.0, 0.0]
        sim = simulate_scenario(Xoshiro(1), [tm, tm2], zeros(250_000, 3); dur=1.0, sources=[src], pool=dry, array_pos=ap, A0=1000.0, rx=RX, order=0)
        @test sim.clicks.t ≈ [c.t for c in src.clicks] && sim.clicks.train == [c.train for c in src.clicks]
        @test all(sim.clicks.beam_angle[sim.clicks.train .== 1] .< 1e-3)       # :face beams straight at the array (acosd rounding near 1)
        @test all(sim.clicks.beam_angle[sim.clicks.train .== 3] .> 30)
        # deterministic: the same output with another rng seed apart from the noise offset (noise is zero here)
        sim2 = simulate_scenario(Xoshiro(99), [tm, tm2], zeros(250_000, 3); dur=1.0, sources=[src], pool=dry, array_pos=ap, A0=1000.0, rx=RX, order=0)
        @test sim2.data == sim.data
        @test_throws ErrorException scripted_source(; array_pos=ap, waypoints=[(1.0, [1, 2, 3]), (0.5, [1, 2, 3])], trains=[])
        @test_throws ErrorException scripted_source(; array_pos=ap, waypoints=[(0.0, [1, 2, 3])], trains=[(; t0=0, ici=-1, n=3)])
        @test_throws ErrorException scripted_source(; array_pos=ap, waypoints=[(0.0, [1, 2, 3])], trains=[(; t0=0, ici=0.01, n=3, heading=:up)])
        @test_throws ErrorException scripted_source(; array_pos=ap, waypoints=[(0.0, [1, 2, 3])], trains=[(; t0=0, ici=0.01, n=3, foo=1)])
        late = scripted_source(; array_pos=ap, waypoints=[(0.0, [6.0, 4.0, 2.5])], trains=[(; t0=0.9, ici=0.1, n=3)])
        @test_throws ErrorException simulate_scenario(Xoshiro(1), [tm], zeros(250_000, 3); dur=1.0, sources=[late], pool=dry, array_pos=ap, rx=RX)
        outside = scripted_source(; array_pos=ap, waypoints=[(0.0, [6.0, 4.0, 7.0])], trains=[(; t0=0.1, ici=0.1, n=3)])
        @test_throws ErrorException simulate_scenario(Xoshiro(1), [tm], zeros(250_000, 3); dur=1.0, sources=[outside], pool=dry, array_pos=ap, rx=RX)
    end

    @testset "clutter" begin
        noise = 0.01 .* randn(Xoshiro(5), 300_000, 3)
        base(rng; kw...) = simulate_scenario(rng, [tm], noise; dur=0.8, nsrc=1, pool=dry, array_pos=[1.5, 5.0, 2.0], A0=100.0, rx=RX, kw...)
        r1 = Xoshiro(8); s1 = base(r1)
        r2 = Xoshiro(8); s2 = base(r2; clutter_rate=0.0, clutter_incoherent=0.5, clutter_amp=(0.1, 0.5))
        @test s1.data == s2.data && s1.arrivals == s2.arrivals && rand(r1) == rand(r2)
        # clutter only, 8 sensors, no noise: coherent events localize, incoherent ones do not
        N = 8; rx = layout(N, 31); dur = 3.0; rate = 15.0
        sim = simulate_scenario(Xoshiro(11), [tm], zeros(round(Int, dur * FS) + 2000, N); dur=dur, nsrc=0, pool=dry, rx=rx,
            d3_layout=false, clutter_rate=rate, clutter_amp=(0.01, 0.5), clutter_incoherent=0.4)
        cl = sim.clutter
        @test abs(nrow(cl) - rate * dur) < 4sqrt(rate * dur)
        @test 0.15 < mean(.!cl.coherent) < 0.65
        @test all(0.01 .<= cl.amp .<= 0.5) && nrow(sim.arrivals) == 0
        @test all(isnan, cl.ux[.!cl.coherent]) && all(norm.(eachrow(Matrix(cl[cl.coherent, [:ux, :uy, :uz]]))) .≈ 1)
        smp = sort(cl.sample)
        isolated(x) = count(abs.(smp .- x) .< 600) == 1
        resid_inc = Float64[]; ncc_inc = Float64[]; ncoh = 0
        for e in eachrow(cl)
            isolated(e.sample) || continue
            p = round(Int, e.sample); (p > 300 && p < size(sim.data, 1) - 300) || continue
            w = p-200:p+200; x = sim.data[w, N]
            d = [xdelay(x, sim.data[w, k]) for k in 1:N]
            if e.coherent
                ncoh += 1
                τ = geom_tdoa(rx, [e.ux, e.uy, e.uz])
                @test maximum(abs.(d .- (τ .- τ[N]))) < 0.2
                @test maximum(abs, x[199:203]) > 0.6 * maximum(abs, x)       # the burst's peak is at `sample`
                @test 0.6 * e.amp < maximum(abs, x) < 1.4 * e.amp
                @test minimum(ncc(x, sim.data[w, k]) for k in 1:N-1) > 0.95
            else
                # best plane wave through the measured delays (least squares in the slowness vector)
                A = -(rx .- rx[:, N])' ./ default_c .* FS
                sl = A \ d
                push!(resid_inc, sqrt(mean(abs2, A * sl .- d)))
                push!(ncc_inc, median(ncc(x, sim.data[w, k]) for k in 1:N-1))
            end
        end
        @test ncoh >= 10 && length(resid_inc) >= 5
        @test median(resid_inc) > 0.5      # no plane wave explains the delays
        @test median(ncc_inc) < 0.8        # the sensors see unrelated waveforms (coherent events: > 0.95)
    end

    @testset "write_sim_wav" begin
        x = 0.9 .* (2 .* rand(Xoshiro(2), 1000, 4) .- 1)
        f = tempname() * ".wav"
        write_sim_wav(f, x, FS)
        y, fs2 = wavread(f)
        @test fs2 == FS && size(y) == size(x)
        @test maximum(abs, y .- x) <= 1.0 / (2^23 - 1)
        x[10, 2] = 1.3
        @test_throws ErrorException write_sim_wav(f, x, FS)
        write_sim_wav(f, x, FS; clip=true)
        @test maximum(wavread(f)[1]) ≈ 1.0
        rm(f)
    end
end
