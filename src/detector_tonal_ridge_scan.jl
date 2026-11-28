struct Block
    rows::Vector{Proposal}
    evidence::Vector{PathEvidence}
    stop::Int
end

empty_block() = Block(Proposal[], PathEvidence[], 0)

struct ScoredProposal
    row::Proposal
    score::Float64
    evidence::PathEvidence
end

function analyze_block(buffer, fs, origin, left, right, file_end, channels, model, include_trace)
    rows = Proposal[]
    patch_end = origin + size(buffer, 1)
    raw_origin = max(0,left-2fs)
    raw_end = min(patch_end,right+2fs)
    for (i,scale) in enumerate(model.scales), channel in channels
        samples = view(buffer,raw_origin-origin+1:raw_end-origin,channel)
        ridge_rows!(rows,samples,fs,scale,i-1,channel,raw_origin,left,right,file_end)
    end
    evidence = Vector{PathEvidence}(undef,length(rows))
    workspace = PathWorkspace()
    for channel in channels
        indices = findall(r->r[14]==channel-1,rows)
        isempty(indices) && continue
        native = path_spectra(view(buffer,:,channel),fs)
        for i in indices
            evidence[i] = path_features!(workspace,native,rows[i],origin/fs; include_trace)
        end
    end
    return Block(rows,evidence,right)
end

function score_block!(out, previous, current, next, model, threshold)
    rows = vcat(previous.rows,current.rows,next.rows)
    order = sortperm(rows; by=first, alg=MergeSort)
    sorted = rows[order]
    times = getindex.(sorted,1)
    strength = ridge_strength.(sorted)
    begin_current = length(previous.rows)
    end_current = begin_current+length(current.rows)
    features = zeros(Float32,56)
    @inbounds for (i,original) in enumerate(order)
        begin_current < original <= end_current || continue
        row = sorted[i]
        path = current.evidence[original-begin_current]
        own_features!(features,row,path)
        context_features!(features,row,i,sorted,times,strength)
        value = score(model,features)
        value >= threshold && push!(out,ScoredProposal(row,value,path))
    end
    return length(rows)
end

function suppress_component!(kept, pending, first, last, nms)
    rows = view(pending,first:last)
    priority = sortperm(rows; by=r->-r.score, alg=MergeSort)
    times = [r.row[1] for r in rows]
    muted = falses(length(rows))
    @inbounds for i in priority
        muted[i] && continue
        event = rows[i]
        push!(kept,event)
        start,stop,lo,hi,center = event.row[1:5]
        span = stop-start
        left = searchsortedfirst(times,start-MAX_PROPOSAL_SECONDS)
        right = searchsortedfirst(times,stop)-1
        for j in left:right
            (j == i || muted[j]) && continue
            other = rows[j]
            (other.score > event.score || (other.score == event.score && j < i)) && continue
            a,b,low,high,freq = other.row[1:5]
            overlap = min(stop,b)-max(start,a)
            overlap > 0 || continue
            iou = overlap/(max(stop,b)-min(start,a))
            near = abs(center-freq) <= 450 || min(hi,high) >= max(lo,low)
            ratio = max(center,freq)/max(1.0,min(center,freq))
            harmonic = abs(ratio-round(ratio)) < .11 && ratio > 1.8
            containment = overlap/min(span,b-a)
            if (near && (iou>=nms || containment>.80)) || (harmonic && iou>=max(.52,nms))
                muted[j] = true
            end
        end
    end
    return nothing
end

"""Suppress completed time-overlap components, keeping only boundary proposals."""
function advance_suppression!(kept, pending, watermark, nms)
    isempty(pending) && return
    sort!(pending; by=x->x.row[1],alg=MergeSort)
    removed = 0
    left = 1
    end_time = pending[1].row[2]
    @inbounds for j in 2:length(pending)
        row = pending[j].row
        if row[1] >= end_time
            end_time > watermark && break
            suppress_component!(kept,pending,left,j-1,nms)
            removed = j-1
            left = j
        end
        end_time = max(end_time,row[2])
    end
    # The last component can still merge with a neighboring block.
    if end_time <= watermark
        suppress_component!(kept,pending,left,length(pending),nms)
        empty!(pending)
    elseif removed > 0
        deleteat!(pending,1:removed)
    end
    return nothing
end

function scan_blocks(reader, fs::Int, nchannels::Int, channels, model;
                     threshold=model.threshold, include_trace=false)
    fs > 0 || throw(ArgumentError("Sample rate must be positive"))
    isfinite(threshold) || throw(ArgumentError("Ridge threshold must be finite"))
    isempty(channels) && throw(ArgumentError("Select at least one audio channel"))
    all(c->1<=c<=nchannels,channels) || throw(ArgumentError("Ridge channel is outside the recording"))
    chunk = CHUNK_SECONDS*fs
    context = round(Int,2.5fs)
    previous = empty_block()
    current = empty_block()
    buffer = Matrix{Float32}(undef,0,nchannels)
    kept = ScoredProposal[]
    pending = ScoredProposal[]
    offset = 0
    read_samples = 0
    left = 0
    at_eof = false
    blocks = 0
    peak_samples = peak_context = peak_pending = 0
    while true
        origin = max(0,left-context)
        if origin > offset
            buffer = buffer[origin-offset+1:end,:]
            offset = origin
        end
        need = max(0,left+chunk+context-read_samples)
        if !at_eof && need>0
            data = reader(need)
            received = size(data,1)
            at_eof = received < need
            buffer = vcat(buffer,data)
            read_samples += received
            peak_samples = max(peak_samples,size(buffer,1))
        end
        right = min(left+chunk,read_samples)
        right > left || break
        native = analyze_block(buffer,fs,offset,left,right,
                               at_eof ? read_samples : typemax(Int),channels,model,include_trace)
        if blocks > 0
            peak_context = max(peak_context,
                               score_block!(pending,previous,current,native,model,threshold))
            peak_pending = max(peak_pending,length(pending))
            # Proposals belong to a core by midpoint and span at most 4.6 s.
            # The next core's first possible candidate is therefore bounded.
            advance_suppression!(kept,pending,current.stop/fs-MAX_PROPOSAL_SECONDS/2,model.nms_iou)
        end
        previous,current = current,native
        blocks += 1
        left = right
        at_eof && left==read_samples && break
    end
    if blocks>0
        peak_context = max(peak_context,
                           score_block!(pending,previous,current,empty_block(),model,threshold))
        peak_pending = max(peak_pending,length(pending))
    end
    advance_suppression!(kept,pending,Inf,model.nms_iou)
    sort!(kept; by=x->(x.row[1],x.row[2],-x.score),alg=MergeSort)
    return (;events=kept, fs, samples=read_samples,
            memory=(;blocks, peak_samples_per_channel=peak_samples, peak_context_proposals=peak_context,
                     peak_pending_proposals=peak_pending))
end

@inline to_pcm(x::Signed) = Float32(Float64(x)/(-Float64(typemin(typeof(x)))))
@inline to_pcm(x::Unsigned) = Float32(2.0*Float64(x)/(Float64(typemax(typeof(x)))+1)-1.0)
@inline to_pcm(x::Real) = Float32(x)

function scan_samples(samples, fs, model; channels=nothing, kwargs...)
    data = ndims(samples)==1 ? reshape(samples,:,1) : samples
    nchannels = size(data,2)
    channels = isnothing(channels) ? collect(1:nchannels) : collect(channels)
    position = 0
    function next(n)
        last = min(size(data,1),position+n)
        chunk = to_pcm.(view(data,position+1:last,:))
        position = last
        return chunk
    end
    return scan_blocks(next,Int(fs),nchannels,channels,model;kwargs...)
end

function audio_metadata(path, ffprobe)
    output = read(`$ffprobe -v error -select_streams a:0 -show_entries stream=sample_rate,channels -of json $path`,String)
    streams = JSON.parse(output)["streams"]
    isempty(streams) && throw(ArgumentError("No audio stream in $path"))
    stream = first(streams)
    return parse(Int, string(stream["sample_rate"])),Int(stream["channels"])
end

function scan_file(path, model; ffprobe="ffprobe", kwargs...)
    fs,nchannels = audio_metadata(path,ffprobe)
    return scan_file(path,fs,nchannels,model;kwargs...)
end

function scan_file(path, fs::Int, nchannels::Int, model; channels=nothing, ffmpeg="ffmpeg", kwargs...)
    channels = isnothing(channels) ? collect(1:nchannels) : collect(channels)
    # FLAC, WAV and other containers share the same streaming PCM transport.
    cmd = `$ffmpeg -nostdin -v error -xerror -i $path -map 0:a:0 -c:a pcm_f32le -f f32le -`
    return open(cmd,"r") do pipe
        function next(n)
            bytes = read(pipe,4n*nchannels)
            length(bytes) % (4nchannels) == 0 || error("Incomplete PCM frame while reading $path")
            bits = reinterpret(UInt32,bytes)
            pcm = reinterpret(Float32,ltoh.(bits))
            return Matrix(transpose(reshape(pcm,nchannels,:)))
        end
        scan_blocks(next,fs,nchannels,channels,model;kwargs...)
    end
end
