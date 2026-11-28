# Investigate the first pilot cross-language score residual on its original core.
include(joinpath(@__DIR__,"../../src/detector_tonal_ridge.jl"))

path=ARGS[1]
out=ARGS[2]
fs=48000
model=TonalRidge.load_model()
function read_core(core_seconds)
    left=core_seconds*fs
    origin=left-120000
    raw=read(`ffmpeg -nostdin -v error -ss $(origin/fs) -t 37 -i $path -map 0:a:0 -f f32le -`)
    pcm=reshape(reinterpret(Float32,raw),:,1)
    return TonalRidge.analyze_block(pcm,fs,origin,left,left+32fs,144000000,[1],model,false)
end
previous,current,next=read_core.( (2464,2496,2528) )
rows=vcat(previous.rows,current.rows,next.rows)
order=sortperm(rows;by=first,alg=MergeSort)
sorted=rows[order]
times=getindex.(sorted,1)
strength=TonalRidge.ridge_strength.(sorted)
values=zeros(Float32,56)
open(out,"w") do io
    for (i,j) in enumerate(order)
        index=j-length(previous.rows)
        1<=index<=length(current.rows) || continue
        r=sorted[i]
        p=current.evidence[index]
        TonalRidge.own_features!(values,r,p)
        TonalRidge.context_features!(values,r,i,sorted,times,strength)
        println(io,join((r...,values...,TonalRidge.score(model,values)),','))
    end
end
