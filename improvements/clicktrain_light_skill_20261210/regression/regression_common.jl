# Shared by build_material.jl and make_scenarios.jl: the feature-table statistics that gate the realism of the
# synthetic scenarios (computed the same way on the real table and on the synthetic ones), and small helpers.
using DataFrames, Statistics

const FOLLOWER_WINDOW_S = 2e-3     # a follower: a detection within this time after one at least ...
const FOLLOWER_LOUDER_DB = 3.0     # ... this much louder (pp_db); the skill's follower_louder_* defaults
const RELIABLE_XCORR = 0.6         # a TDOA channel is reliable at or above this xcorr (the skill's reliable_xcorr)
const ICI_EDGES_S = 10 .^ range(-4, 0; length=21)   # log bins 0.1 ms - 1 s, 5 per decade

"""
    follower_flags(t, pp_db) -> Vector{Bool}

A detection is a follower when an earlier detection within FOLLOWER_WINDOW_S is at least FOLLOWER_LOUDER_DB louder.
"""
function follower_flags(t, pp_db)
    o = sortperm(t); ts = t[o]; ps = pp_db[o]
    f = falses(length(t))
    for k in eachindex(ts)
        for j in k-1:-1:1      # (a separate loop: `break` in `for k ..., j ...` would leave both)
            ts[k] - ts[j] > FOLLOWER_WINDOW_S && break
            if ps[j] >= ps[k] + FOLLOWER_LOUDER_DB
                f[o[k]] = true; break
            end
        end
    end
    return f
end

xcorr_columns(df) = sort([c for c in names(df) if startswith(c, "xcorr_ch")])

q3(x) = (x = filter(isfinite, x); isempty(x) ? [NaN, NaN, NaN] : round.(quantile(x, [0.25, 0.5, 0.75]); digits=4))

"""
    feature_stats(df, dur_s) -> Dict

Statistics of a click feature table (extract_click_features) over a recording of `dur_s` seconds: detections per
second, pp_db / snr_db quartiles, per-channel xcorr quartiles, the share of detections with xcorr >= 0.6 on every
TDOA channel, the follower share and the histogram (fractions) of the intervals between consecutive detections.
"""
function feature_stats(df, dur_s)
    xc = xcorr_columns(df)
    t = Float64.(df.peak_time_s)
    ici = diff(sort(t))
    h = [count(x -> ICI_EDGES_S[b] <= x < ICI_EDGES_S[b+1], ici) for b in 1:length(ICI_EDGES_S)-1]
    reliable = nrow(df) == 0 ? NaN : mean(all(Matrix(coalesce.(df[:, xc], NaN)) .>= RELIABLE_XCORR; dims=2))
    return Dict{String,Any}(
        "n_detections" => nrow(df), "duration_s" => dur_s, "det_per_s" => round(nrow(df) / dur_s; digits=3),
        "pp_db_q" => q3(df.pp_db), "snr_db_q" => q3(df.snr_db), "noise_rms_db_median" => round(median(filter(isfinite, df.noise_rms_db)); digits=2),
        "xcorr_q" => Dict(c => q3(df[!, c]) for c in xc),
        "xcorr_reliable_share" => round(reliable; digits=4),
        "follower_share" => round(nrow(df) == 0 ? NaN : mean(follower_flags(t, Float64.(df.pp_db))); digits=4),
        "ici_hist_edges_s" => collect(ICI_EDGES_S),
        "ici_hist_fraction" => round.(h ./ max(sum(h), 1); digits=4),
        "ici_below_0p1ms_fraction" => round(count(<(ICI_EDGES_S[1]), ici) / max(length(ici), 1); digits=4),
    )
end

git_commit(dir) = try readchomp(`git -C $dir rev-parse --short HEAD`) catch; "unknown" end

"""
    parse_cli(args; opts=Dict(name => default), flags=Set(names), multi=Set(names)) -> (positional, opts, flags_set, multi_values)

`--name value` for `opts`, `--name` alone for `flags`, `--name v1 v2 ...` (up to the next `--`) for `multi`.
"""
function parse_cli(args; opts=Dict{String,String}(), flags=Set{String}(), multi=Set{String}())
    pos = String[]; o = copy(opts); f = Set{String}(); m = Dict(k => String[] for k in multi)
    i = 1
    while i <= length(args)
        a = args[i]
        if startswith(a, "--")
            k = a[3:end]
            if k in flags
                push!(f, k); i += 1
            elseif k in multi
                i += 1
                while i <= length(args) && !startswith(args[i], "--"); push!(m[k], args[i]); i += 1; end
            elseif haskey(o, k)
                i + 1 <= length(args) || error("option $a needs a value")
                o[k] = args[i+1]; i += 2
            else
                known = join(["--" * x for x in [collect(keys(o)); collect(flags); collect(multi)]], ", ")
                error("unknown option $a (known: $known)")
            end
        else
            push!(pos, a); i += 1
        end
    end
    return pos, o, f, m
end
