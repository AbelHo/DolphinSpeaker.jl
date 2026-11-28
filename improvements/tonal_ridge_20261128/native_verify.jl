using DolphinSpeaker
using JSON
using Test
using Random: MersenneTwister
using WAV: wavwrite

const DS = DolphinSpeaker

function write_capture(out, name, result, seconds)
    mkpath(out)
    res = result.res_tonal
    events = res.events
    open(joinpath(out,name*".csv"),"w") do file
        println(file,"start,end,low,high,center,score,channel,scale")
        for x in events
            println(file,join((x.start_s,x.end_s,x.low_hz,x.high_hz,x.center_hz,
                               x.score,x.channel,x.scale),','))
        end
    end
    stats = (; elapsed_wall_s=seconds, samples=res.len_data, fs=res.fs,
        events=length(events), threshold=res.threshold, result_file=result.fname,
        memory=res.memory, has_impulse=!isnothing(result.res_impulse),
        has_train=!isnothing(result.res_impulsetrain), has_boat=!isnothing(result.res_boat),
        impulse_count=isnothing(result.res_impulse) ? nothing : result.res_impulse.num_detection,
        boat_count=isnothing(result.res_boat) ? nothing : result.res_boat.num_detection)
    open(joinpath(out,name*".json"),"w") do file
        JSON.print(file,stats,2)
        println(file)
    end
    println(JSON.json(stats))
end

function captures(source, out, streaming)
    DS.set_device__hydromoth_dugong()
    for (name,point) in (("review",:review),("primary",:recall_first))
        resdir=joinpath(out,name*"_labels")
        seconds=@elapsed result=DS.detect_impulseNtonal(source,resdir;
            tonal_method=:ridge,tonal_only=streaming,ridge_operating_point=point)
        @test result.res_tonal.method === :ridge
        @test isfile(joinpath(resdir,result.fname))
        @test result.res_tonalsegment.num_detection == length(result.res_tonalsegment.events)
        @test all(result.res_tonalsegment.train_start .<= result.res_tonalsegment.train_end)
        if streaming
            @test isnothing(result.res_impulse) && isnothing(result.res_boat)
            @test result.res_tonal.memory.peak_samples_per_channel <= 37result.fs
        else
            @test result.res_impulse.num_detection >= 0
            @test result.res_impulsetrain.num_detection >= 0
            @test result.res_boat.num_detection >= 0
            @test isdir(result.branch_res_dir)
        end
        write_capture(out,name,result,seconds)
    end
end

function tone!(data,fs,a,b,frequency,slope,amplitude)
    for i in max(1,ceil(Int,a*fs)+1):min(length(data),floor(Int,b*fs))
        t=(i-1)/fs-a
        # Use a tapered onset, with the recording boundary retaining the EOF tone.
        taper=min(1.0,t/.012,(b-a-t)/.012)
        data[i]+=amplitude*taper*sin(2π*(frequency*t+.5slope*t^2))
    end
    return data
end

function edge_checks(empty_audio=nothing)
    DS.set_device__hydromoth_dugong()
    model_args=(;tonal_method=:ridge,tonal_only=true,ridge_score_threshold=-5.0,ridge_trace=true)
    synthetic(data,fs)=DS.detect_impulseNtonal(("synthetic.wav",data,fs,nothing),nothing;model_args...)
    @testset "Ridge public API edge cases" begin
        @test isempty(synthetic(Float32[],48000).res_tonalsegment.events)
        @test isempty(synthetic(zeros(Float32,48000),48000).res_tonalsegment.events)
        if !isnothing(empty_audio)
            native=DS.detect_impulseNtonal(empty_audio,nothing;model_args...)
            @test native.res_tonal.len_data==0
            @test isempty(native.res_tonalsegment.events)
        end
        rng=MersenneTwister(280426)
        for fs in (24000,44100,96000)
            # A small broadband floor makes the high-band impulse cue meaningful.
            y=0.001f0 .* randn(rng,Float32,2fs)
            tone!(y,fs,1.45,2.1,2400,2800,.3)
            r=synthetic(y,fs)
            @test any(e->e.end_s>1.9 && e.start_s<1.8,r.res_tonalsegment.events)
            @test all(e->0<=e.start_s<e.end_s<=2,r.res_tonalsegment.events)
            @test any(e->any(p->p.supported,e.trace),r.res_tonalsegment.events)
        end
        fs=24000
        signal=zeros(Float32,33fs)
        tone!(signal,fs,31.78,32.25,2200,2600,.30)
        tone!(signal,fs,31.85,32.21,5150,-1500,.22)
        signal[round(Int,32.05fs)] += .9
        r=synthetic(signal,fs)
        @test r.res_tonal.memory.blocks==2
        @test any(e->e.start_s<32<e.end_s && e.center_hz<3900,r.res_tonalsegment.events)
        @test any(e->e.start_s<32.2 && e.end_s>31.9 && e.center_hz>4000,r.res_tonalsegment.events)
    end
end

function hooks(source,out)
    DS.set_device__hydromoth_dugong()
    called=Dict{Symbol,Int}()
    hook(f,key)=(args...;kwargs...)->begin
        called[key]=get(called,key,0)+1
        f(args...;kwargs...)
    end
    mkpath(out)
    stem=splitext(basename(source))[1]
    # Only a ridge result exists. The legacy loose skip must still run.
    touch(joinpath(out,stem*"__tonal-ridge-example-score3.5_combined.jld2"))
    r=DS.detect_impulseNtonal(source,out;processed_skip_flag=true,processed_skip_strict=false,
        detect_impulse=hook(DS.detect_impulse,:impulse),detect_impulsetrain=hook(DS.detect_impulsetrain,:train),
        detect_tonal=hook(DS.detect_tonal,:tonal),detect_boat=hook(DS.detect_boat,:boat))
    @test length(called)==4 && all(==(1),values(called))
    @test !hasproperty(r.res_tonal,:method)
    @test isfile(joinpath(out,r.fname))
    println(JSON.json((;hooks=called,legacy_segments=r.res_tonalsegment.num_detection, file=r.fname)))
    rd=joinpath(out,"ridge_stream")
    a=DS.detect_impulseNtonal(source,rd;tonal_method=:ridge,tonal_only=true,
                            ridge_operating_point=:review,processed_skip_flag=true)
    b=DS.detect_impulseNtonal(source,rd;tonal_method=:ridge,tonal_only=true,
                            ridge_operating_point=:recall_first,processed_skip_flag=true)
    @test a.fname!=b.fname
    @test isnothing(DS.detect_impulseNtonal(source,rd;tonal_method=:ridge,tonal_only=true,
                  ridge_operating_point=:review,processed_skip_flag=true))
end

function receiver_checks(out)
    DS.set_device__hydromoth_dugong()
    mkpath(out)
    fs=48000
    excluded_left = [0.0 NaN; 0.0 NaN; 0.0 NaN]
    enabled_right = [NaN 0.0; NaN 0.0; NaN 0.0]
    both = zeros(3,2)
    rng=MersenneTwister(280426)
    signal=0.001f0 .* randn(rng,Float32,4fs)
    tone!(signal,fs,1.45,2.10,2400,2800,.3)
    pcm = hcat(zeros(Int16,length(signal)),round.(Int16,signal.*32767))
    wave = joinpath(out,"20260411_020000.wav")
    wavwrite(pcm,wave;Fs=fs,nbits=16)
    input = (wave,pcm,fs,nothing)
    shared = (;tonal_method=:ridge,ridge_score_threshold=-5.0)
    @testset "Ridge physical receiver selection" begin
        for (source,name) in ((wave,"file"),(input,"tuple"))
            stream_dir=joinpath(out,name*"_tonal_only")
            file_call(geometry,reference;skip=true)=DS.detect_impulseNtonal(source,stream_dir;
                shared...,tonal_only=true,rx_vect=geometry,ref_channel=reference,processed_skip_flag=skip)
            excluded=file_call(excluded_left,2)
            @test isempty(excluded.res_tonalsegment.events)
            @test excluded.res_tonal.channels==[1]
            @test excluded.res_tonal.reference_channel==1
            enabled=file_call(enabled_right,2)
            @test enabled.res_tonal.channels==[2]
            @test enabled.res_tonal.reference_channel==2
            @test any(e->e.start_s < 2 && e.end_s > 1.55, enabled.res_tonalsegment.events)
            @test all(e->e.channel==2,enabled.res_tonalsegment.events)
            @test excluded.fname!=enabled.fname
            @test isnothing(file_call(enabled_right,2))
            @test isnothing(file_call(excluded_left,2))
            @test_throws ArgumentError file_call(fill(NaN,3,2),2)
            nonexistent=hcat(fill(NaN,3,2),zeros(3))
            @test_throws ArgumentError file_call(nonexistent,2)
            @test_throws ArgumentError file_call(nothing,3)
            reference_only=file_call(nothing,2;skip=false)
            @test reference_only.res_tonalsegment.events==enabled.res_tonalsegment.events
            preferred_left=file_call(both,1)
            preferred_right=file_call(both,2)
            @test preferred_left.res_tonal.channels == preferred_right.res_tonal.channels == [1,2]
            @test preferred_left.fname!=preferred_right.fname
            @test preferred_left.res_tonalsegment.events==preferred_right.res_tonalsegment.events
        end
        save_dir=joinpath(out,"actual_combined")
        silent=DS.detect_impulseNtonal(wave,save_dir;shared...,rx_vect=excluded_left,ref_channel=2,
                                     processed_skip_flag=true)
        active=DS.detect_impulseNtonal(wave,save_dir;shared...,rx_vect=enabled_right,ref_channel=2,
                                     processed_skip_flag=true)
        @test isempty(silent.res_tonalsegment.events)
        @test silent.res_tonal.channels==[1] && silent.res_boat.ref_channel==1
        @test active.res_tonal.channels==[2] && active.res_boat.ref_channel==2
        @test !isempty(active.res_tonalsegment.events)
        @test all(e->e.channel==2,active.res_tonalsegment.events)
        @test active.fname!=silent.fname
        @test isnothing(DS.detect_impulseNtonal(wave,save_dir;shared...,rx_vect=enabled_right,
                                              ref_channel=2,processed_skip_flag=true))
        mono=DS.detect_impulseNtonal(("mono.wav",pcm[:,2],fs,nothing),nothing;
            shared...,tonal_only=true,rx_vect=zeros(3,3),ref_channel=3)
        @test mono.res_tonal.channels==[1] && mono.res_tonal.reference_channel==1
        @test !isempty(mono.res_tonalsegment.events)
        @test all(e->e.channel==1,mono.res_tonalsegment.events)
    end
end

if ARGS[1]=="edge"
    edge_checks()
elseif ARGS[1]=="hooks"
    hooks(ARGS[2],ARGS[3])
elseif ARGS[1]=="qa"
    edge_checks(ARGS[4])
    hooks(ARGS[2],ARGS[3])
elseif ARGS[1]=="receivers"
    receiver_checks(joinpath(ARGS[3],"receivers"))
    captures(ARGS[2],joinpath(ARGS[3],"mono_combined"),false)
    captures(ARGS[4],joinpath(ARGS[3],"mono_pilot"),true)
else
    captures(ARGS[2],ARGS[3],ARGS[1]=="stream")
end
