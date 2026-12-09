# 2026-12-10: overlay colour bands (plan reviews/plans/rgb-bands-analysis-setting-2026-12-10.md).
#   julia --project=. --startup-file=no --threads=auto test/calibrate_rig/runtime/test_rgb_bands.jl
using Test, Random, Statistics, FFTW
const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SCRATCH = joinpath(REPO, "calibration_runs", "test_rgb_bands")
rm(SCRATCH; recursive=true, force=true); mkpath(SCRATCH)
get!(ENV, "CLICKER_ERROR_LOG", joinpath(SCRATCH, "test_error.log"))
cd(joinpath(REPO, "src"))
include(joinpath(REPO, "src", "run_example.jl"))
cd(REPO)

"""sig2rgb as it was before 2026-12-10 (verbatim body), to show the edit changes nothing that worked."""
function sig2rgb_before(sig; fs=1.0, rgb_bands=[[1000, 70_000], [70_000, 120_000], [120_000, 170_000]], kwargs...)
    fft_val, freqss = compute_rfft(sig, fs; kwargs...)
    rgb = zeros(Float32, 4, size(fft_val,2))
    for (i, band) in enumerate(rgb_bands)
        mask = (freqss .>= band[1]) .& (freqss .< band[2])
        rgb[i, :] = mean(fft_val[mask,:], dims=1)
    end
    sum_rgb = sum(rgb; dims=1)
    rgb[4,:] = sum_rgb./maximum(sum_rgb)
    rgb[1:3, :] .= @view(rgb[1:3, :]) ./ maximum(@view(rgb[1:3, :]); dims=1)
    rgb
end

"""A click-like clip: 100 samples x channels, a decaying burst at f0 plus a little noise."""
clip(fs, f0; n=100, ch=3, rng=MersenneTwister(1)) =
    [exp(-((k - 50) / 8)^2) * sin(2pi * f0 * k / fs) * (1 + 0.2c) + 1e-3 * randn(rng) for k in 1:n, c in 1:ch]

@testset "overlay colour bands (2026-12-10)" begin
    @testset "commit 1: sig2rgb is unchanged where it worked, never NaN where it did not" begin
        # ordinary clips and bands inside the recording: exactly the old output
        for (fs, bands) in ((192000, [[1000, 30000], [30000, 60000], [60000, 96000]]),
                            (500000, [[1000, 30000], [30000, 60000], [60000, 96000]]),
                            (500000, [[1000, 30000], [30000, 60000], [60000, 160000]]),
                            (192000, [[1000, 30_000], [30_000, 60_000], [60_000, 170_000]]))       # runs past Nyquist: as before
            for f0 in (12000, 45000, 80000)
                x = clip(fs, f0)
                @test first(sig2rgb(x; fs, rgb_bands=bands)) == sig2rgb_before(x; fs, rgb_bands=bands)
            end
        end
        @test first(sig2rgb(clip(192000, 20000)[:, 1]; fs=192000, rgb_bands=rgb_bands_fallback())) ==
              sig2rgb_before(clip(192000, 20000)[:, 1]; fs=192000, rgb_bands=rgb_bands_fallback())   # one channel

        x = clip(192000, 20000); fs = 192000
        nonan(r) = !any(isnan, r) && all(isfinite, r)
        # a band entirely above Nyquist: that colour 0, no NaN (before: NaN everywhere)
        r = first(sig2rgb(x; fs, rgb_bands=[[1000, 30000], [30000, 60000], [100000, 160000]]))
        @test nonan(r) && all(r[3, :] .== 0) && any(isnan, sig2rgb_before(x; fs, rgb_bands=[[1000, 30000], [30000, 60000], [100000, 160000]]))
        # low >= high, negative, NaN: that colour 0
        for bad in ([5000, 5000], [9000, 2000], [-10, 3000], [NaN, 3000])
            r = first(sig2rgb(x; fs, rgb_bands=[bad, [30000, 60000], [60000, 96000]]))
            @test nonan(r) && all(r[1, :] .== 0)
        end
        # narrower than one bin (1.92 kHz bins for 100 samples at 192 kHz): the nearest bin, not NaN
        r = first(sig2rgb(x; fs, rgb_bands=[[20100, 20200], [30000, 60000], [60000, 96000]]))
        @test nonan(r) && any(r[1, :] .> 0)
        # not three numeric bands: the default bands
        for bad in ([[1000, 30000], [30000, 60000]], [[1000, 30000], [30000, 60000], ["a", "b"]], "red", nothing)
            @test first(sig2rgb(x; fs, rgb_bands=bad)) == first(sig2rgb(x; fs, rgb_bands=rgb_bands_fallback()))
        end
        # a channel of NaN counts as 0; a silent channel is grey with alpha 0; all silent: grey, alpha 0
        y = copy(x); y[:, 2] .= NaN
        r = first(sig2rgb(y; fs, rgb_bands=rgb_bands_fallback()))
        @test nonan(r) && r[4, 2] == 0 && all(r[1:3, 2] .== 0.5f0)
        y = copy(x); y[:, 3] .= 0
        r = first(sig2rgb(y; fs, rgb_bands=rgb_bands_fallback()))
        @test nonan(r) && r[4, 3] == 0 && all(r[1:3, 3] .== 0.5f0) && r[4, 1] > 0
        r = first(sig2rgb(zeros(100, 3); fs, rgb_bands=rgb_bands_fallback()))
        @test nonan(r) && all(r[4, :] .== 0) && all(r[1:3, :] .== 0.5f0)
    end

    @testset "commit 1: check_rgb_bands says what is cut or ignored" begin
        u, m = check_rgb_bands([[1000, 30000], [30000, 60000], [60000, 96000]], 192000; clip_len=100)
        @test u == [[1000.0, 30000.0], [30000.0, 60000.0], [60000.0, 96000.0]] && isempty(m)     # A/B: nothing to say
        u, m = check_rgb_bands([[1000, 30000], [30000, 60000], [60000, 160000]], 500000; clip_len=100)
        @test isempty(m)                                                                       # Old: nothing to say
        u, m = check_rgb_bands([[1000, 30000], [30000, 60000], [60000, 160000]], 192000)
        @test u[3] == [60000.0, 160000.0] && length(m) == 1 && occursin("runs past", m[1]) && occursin("96.0 kHz", m[1])
        u, m = check_rgb_bands([[1000, 30000], [30000, 60000], [100000, 160000]], 192000)
        @test u[3] === nothing && occursin("lies above", only(m)) && occursin("blue stays 0", only(m))
        u, m = check_rgb_bands([[9000, 2000], [30000, 60000], [60000, 96000]], 192000; kind="whistles")
        @test u[1] === nothing && occursin("whistles red band", only(m))
        u, m = check_rgb_bands([[20100, 20200], [30000, 60000], [60000, 96000]], 192000; clip_len=100)
        @test u[1] == [20100.0, 20200.0] && occursin("narrower than one frequency step", only(m))
        u, m = check_rgb_bands([[1, 2]], 192000)
        @test u == [[1000.0, 30000.0], [30000.0, 60000.0], [60000.0, 96000.0]] && occursin("default bands", only(m))
    end
end
