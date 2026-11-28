# Local path features used by the fixed April profile. The path follows
# maximum accumulated sideband and noise contrast under a jump penalty.
const PATCH_FEATURES = 22
const PATH_POINTS = 32
const PATH_BINS = 45

struct TracePoint
    time_s::Float64
    frequency_hz::Float64
    supported::Bool
end

struct PathEvidence
    values::NTuple{PATCH_FEATURES,Float32}
    phase_support::Float32
    trace::Union{Nothing,Vector{TracePoint}}
end

empty_path() = PathEvidence(ntuple(_ -> 0f0, PATCH_FEATURES), 0f0, nothing)

function path_spectra(samples, fs)
    nfft = max(32, 2round(Int, fs*0.012/2))
    hop = max(1, round(Int, fs*0.004))
    first_bin = max(1, ceil(Int, 500nfft/fs))
    last_bin = min(fld(nfft, 2), floor(Int, 19000nfft/fs))
    (last_bin - first_bin < 10 || length(samples) < hop) && return nothing
    power, phase, crest = spectra(samples, nfft, hop, first_bin, last_bin; phase_needed=true)
    excess = power .- background(power, max(1, round(Int, 1.5fs/hop)), 5, 0.59)
    bins, frames = size(power)
    upper = min(bins-1, max(0, ceil(Int, 11000nfft/fs)-first_bin)) + 1
    broad = zeros(Float32, frames)
    high = similar(broad)
    @inbounds for t in 1:frames
        sum_all = 0f0
        sum_high = 0f0
        for k in 1:bins
            value = clamp(excess[k,t], -5f0, 24f0)
            sum_all += value
            k >= upper && (sum_high += value)
        end
        broad[t] = sum_all / bins
        high[t] = sum_high / (bins-upper+1)
    end
    return (; power, phase, crest, excess, broad, high, nfft, hop, first_bin,
             width=fs/nfft, frame_step=hop/fs)
end

struct PathWorkspace
    previous::Vector{Float64}
    current::Vector{Float64}
    previous_bin::Matrix{Int}
    path::Vector{Int}
    stats::Vector{Float32}
end

PathWorkspace() = PathWorkspace(zeros(PATH_BINS), zeros(PATH_BINS),
    zeros(Int, PATH_BINS, PATH_POINTS), zeros(Int, PATH_POINTS), zeros(Float32, PATCH_FEATURES))

@inline function refined_bin(db, k, frame)
    @inbounds begin
        denominator = db[k-1,frame] - 2.0db[k,frame] + db[k+1,frame]
        return denominator < -.01 ? clamp(0.5*(db[k-1,frame]-db[k+1,frame])/denominator,-.5,.5) : 0.0
    end
end

function path_features!(workspace, spec, row, origin_s; include_trace=false)
    isnothing(spec) && return empty_path()
    (; power, phase, crest, excess, broad, high, nfft, hop, first_bin, width, frame_step) = spec
    bins, frames = size(power)
    start, stop, low_hz, high_hz, center = row[1:5]
    # Axis arithmetic here uses zero-based frame and frequency coordinates.
    # Access arrays by adding one to the coordinates.
    left_frame = max(0, ceil(Int, (start-origin_s)/frame_step - 1e-5))
    right_frame = min(frames-1, floor(Int, (stop-origin_s)/frame_step + 1e-5))
    count = min(right_frame-left_frame+1, PATH_POINTS)
    count < 3 && return empty_path()
    stride = max(1.0, (right_frame-left_frame)/(count-1))
    center_bin = center/width-first_bin
    low = min(low_hz/width-first_bin,center_bin-4)-4
    upper = max(high_hz/width-first_bin,center_bin+4)+4
    left = max(4, floor(Int,max(center_bin-22,low)))
    right = min(bins-5,ceil(Int,min(center_bin+22,upper)))
    kcount = min(PATH_BINS,right-left+1)
    kcount < 2 && return empty_path()
    reach = min(6,max(2,round(Int,2.7stride)))
    (; previous, current, previous_bin, path, stats) = workspace

    @inbounds for t in 1:count
        frame = left_frame + round(Int,(t-1)*stride) + 1
        for k in 1:kcount
            bin = left+k
            side = sideband(power, bin, frame)
            point = min(15.0, excess[bin,frame]-.72max(0.0,broad[frame]-1.0))
            point += .44clamp(side,-8.0,20.0)
            point -= .045abs(bin-1-center_bin)
            if t == 1
                current[k] = point
                continue
            end
            best = -1e25
            parent = k
            for d in max(1,k-reach):min(kcount,k+reach)
                jump = abs(d-k)/stride
                value = previous[d]-.68jump-.37jump*jump
                if value > best
                    best = value
                    parent = d
                end
            end
            current[k] = best+point
            previous_bin[k,t] = parent
        end
        for k in 1:kcount
            previous[k] = current[k]
        end
    end
    k = argmax(view(previous,1:kcount))
    @inbounds for t in count:-1:1
        path[t] = left+k
        t > 1 && (k = previous_bin[k,t])
    end

    fill!(stats,0)
    run = longest = valid_phase = 0
    last_phase = last_frequency = last_step = 0.0
    last_frame = 0
    diff_sum = sum_square = broad_square = covariance = 0.0
    trace = include_trace ? TracePoint[] : nothing
    @inbounds for t in 1:count
        frame = left_frame+round(Int,(t-1)*stride)+1
        k = path[t]
        value = min(30.0,excess[k,frame])
        side = sideband(power,k,frame)
        local_broad = max(0.0,broad[frame])
        clean = value-.72max(0.0,broad[frame]-1.0) >= 5 && side >= 3.5 && high[frame] <= 8
        stats[1] += value
        stats[2] = max(stats[2],value)
        stats[3] += min(30.0,side)
        stats[4] += side >= 5
        stats[5] += clean
        run = clean ? run+1 : 0
        longest = max(longest,run)
        stats[7] += local_broad
        stats[8] += max(0.0,high[frame])
        stats[9] += max(0.0,power[k,frame]-.5*(power[k-1,frame]+power[k+1,frame]))
        stats[10] += high[frame] >= 8 || broad[frame] >= 8
        frequency = first_bin+k-1+refined_bin(power,k,frame)
        angle_at_frame = phase[k,frame] + π*(first_bin+k-1)
        if t > 1
            elapsed = frame-last_frame
            if elapsed <= 4 && value > 0 && excess[path[t-1],last_frame] > 0
                diff = angle_at_frame-last_phase-2π*hop*elapsed*(frequency+last_frequency)/(2nfft)
                cosine = cos(diff)
                stats[11] += cosine
                stats[12] += cosine >= .55
                valid_phase += 1
            end
            step = (frequency-last_frequency)/elapsed
            if t > 2
                stats[13] += step*last_step < 0 && min(abs(step),abs(last_step)) > .18
            end
            stats[15] += abs(step) > .32
            diff_sum += abs(step)
            last_step = step
        end
        stats[17] += abs(k-1-center_bin)*width
        strongest = value
        for f in 5:bins-4
            strongest = max(strongest,excess[f,frame])
        end
        stats[20] += value >= strongest-3
        stats[22] += crest[frame]
        last_phase, last_frequency, last_frame = angle_at_frame, frequency, frame
        covariance += value*local_broad
        sum_square += value*value
        broad_square += local_broad^2
        include_trace && push!(trace,TracePoint(origin_s+(frame-1)*frame_step,frequency*width,clean))
    end
    stats[6] = longest/count
    stats[11] /= max(1,valid_phase)
    stats[12] /= max(1,valid_phase)
    stats[13] /= max(1,count-2)
    stats[14] = abs(path[count]-path[1])*width
    stats[15] /= max(1,count-1)
    stats[16] = abs(path[count]-path[1])/max(1.0,diff_sum*stride)
    endpoint = harmonics = 0.0
    @inbounds for sign in (-1,1)
        index = sign < 0 ? left_frame+1 : right_frame+1
        k = sign < 0 ? path[1] : path[count]
        harm = 2*(k-1+first_bin)-first_bin+1
        n = 0
        adjacent_sum = harmonic_sum = 0.0
        for elapsed in (4,8,12,16)
            t = index+sign*elapsed
            1 <= t <= frames || continue
            adjacent_sum += clamp(max(excess[k-1,t],excess[k,t],excess[k+1,t]),0.0,20.0)
            if 2 <= harm < bins
                harmonic_sum += clamp(max(excess[harm-1,t],excess[harm,t],excess[harm+1,t]),0.0,20.0)
            end
            n += 1
        end
        endpoint += adjacent_sum/max(n,1)
        harmonics += harmonic_sum/max(n,1)
    end
    stats[18] = stats[1]/count-.5endpoint
    stats[19] = .5harmonics
    var_e = max(1.0,sum_square-stats[1]*stats[1]/count)
    var_b = max(1.0,broad_square-stats[7]*stats[7]/count)
    stats[21] = (covariance-stats[1]*stats[7]/count)/sqrt(var_e*var_b)
    @inbounds for c in (1,3,4,5,7,8,9,10,17,20,22)
        stats[c] /= count
    end
    return PathEvidence(Tuple(stats), Float32(valid_phase/max(1,count-1)), trace)
end

function own_features!(values, row, path)
    duration = max(1f-5,row[2]-row[1])
    excursion = row[4]-row[3]
    values[1] = duration
    @inbounds for i in 2:11
        values[i] = row[i+1]
    end
    values[12] = row[13]
    @inbounds for i in 13:17
        values[i] = row[i+2]
    end
    values[18] = excursion
    values[19] = excursion/duration
    values[20] = row[9]/max(25f0,excursion)
    values[21] = row[7]-row[6]
    values[22] = clamp(row[16]/duration,0f0,1f0)
    values[23] = ridge_strength(row)
    values[24:34] .= 0f0
    @inbounds for i in 1:PATCH_FEATURES
        values[34+i] = path.values[i]
    end
    return values
end

function context_features!(values, own, index, rows, times, strength)
    start, stop, lower, upper, frequency = own[1:5]
    duration = stop-start
    center = .5*(start+stop)
    first = searchsortedfirst(times,start-MAX_PROPOSAL_SECONDS)
    last = searchsortedfirst(times,stop)-1
    @inbounds for j in first:last
        j == index && continue
        other = rows[j]
        a,b,lo,hi,f = other[1:5]
        intersection = min(stop,b)-max(start,a)
        intersection > 0 || continue
        overlap = intersection/(max(stop,b)-min(start,a))
        df = abs(f-frequency)
        df <= max(280.,min(750., .44*(upper-lower+hi-lo))) || continue
        if own[13] != other[13]
            response = max(0.0,strength[j]-8)*overlap
            if response > values[24]
                values[24],values[25],values[26],values[27] = response, overlap, other[6], df
            end
        end
        if overlap >= .25
            values[28] = max(values[28],max(0.0,strength[j]-strength[index]))
        end
    end
    first = searchsortedfirst(times,center-8)
    last = searchsortedlast(times,center+8)
    last_near = last_far = -1e6
    @inbounds for j in first:last
        strength[j] >= 12.3 || continue
        a,b,lo,hi,f = rows[j][1:5]
        delta = abs(.5*(a+b)-center)
        delta < max(.18,.5*(duration+b-a)+.03) && continue
        delta <= 2 && (values[31] += 1)
        values[34] += 1
        relative_duration = (b-a)/duration
        if relative_duration < .38 || relative_duration > 2.6 || abs(f-frequency) > max(350.0,.22frequency)
            continue
        end
        if a-last_far >= .14
            values[32] += 1
            last_far = a
        end
        values[33] = max(values[33],strength[j])
        if delta <= 2
            if a-last_near >= .14
                values[29] += 1
                last_near = a
            end
            values[30] = max(values[30],strength[j])
        end
    end
    return values
end
