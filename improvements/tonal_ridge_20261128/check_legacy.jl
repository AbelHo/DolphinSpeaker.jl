# Compare a short, mono 48 kHz FLAC against the repository's original Julia functions.
include(joinpath(@__DIR__, "../../src/detector_tonal.jl"))

function native_results(path)
    metadata = split(strip(read(`ffprobe -v error -select_streams a:0 -show_entries stream=sample_rate,channels -of csv=p=0 $path`, String)), ',')
    metadata == ["48000", "1"] || error("The comparator requires 48 kHz mono input")
    fs = 48000
    audio = read(`ffmpeg -v error -i $path -map 0:a:0 -f f64le -`)
    data = reshape(reinterpret(Float64, audio), :, 1)
    for (profile, delta, bandwidth) in [("balanced", 7, 3000.0), ("high_recall", 4, Inf)]
        res = detect_tonal((path, data, fs); ref_channel=1, thresh_tonal=nothing,
            nfft_inS=0.01, band_pass=[1200, 10500], window=0.01, freq_maxbandwidth=bandwidth,
            freq_width_db=6, percent_quiet=0.05, tonal_threshold_median=delta)
        usable = merge(res, (outfname="parity",))
        original = combine_detections_conv(data, usable)
        println("frames,$profile,$(length(usable.pind_good)),$(usable.threshold)")
        for (a, b) in zip(original.train_start, original.train_end)
            println("legacy,$profile,$a,$b")
        end
        # Restore the complete sample timeline and use thirty actual 10 ms hops.
        m = 30 * 480
        hits = zeros(size(data, 1))
        hits[res.pind_good] .= 1
        prob = conv(hits, gaussian(m, 0.1))
        active = false
        start = 0
        for i in eachindex(hits)
            value = prob[i + m ÷ 2]
            if !active && value > 0.01
                active, start = true, i
            elseif active && value < 0.00001
                println("corrected,$profile,$start,$i")
                active = false
            end
        end
        active && println("corrected,$profile,$start,$(length(hits))")
    end
end

native_results(only(ARGS))
