# v2 runner helpers through the legacy include chain (no `using DolphinSpeaker`): detection times, sync model,
# chapter mapping, sync cache, frame convention, guards. No recording folder is processed.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_runner.jl
using Test, LinearAlgebra
include(joinpath(@__DIR__,"v2_common.jl"))
cd(joinpath(V2_REPO_ROOT,"src")) do
    include(joinpath(pwd(),"run_example.jl"))
end
include(joinpath(V2_REPO_ROOT,"src","run_example_2.jl"))
const fixA=joinpath(V2_FIXTURES,"clicker_v2_fixture_A.json")
@testset "v2 runner helpers (include path)" begin
    @test all(n->isdefined(@__MODULE__,n),(:run_contiguous_folders_2,:run_contiguous_folders_calibrated,:write_valid_detection_pixels))
    @test with_clicker_calibration_2(()->active_clicker_calibration()["device"],"A";calibration_path=fixA)=="A"
    @test active_clicker_calibration()===nothing
    rec=(res=(res_impulsetrain=(pind_good_inS=[0.1,0.2,0.3],),res_tonalsegment=(train_start=[1000,5000],train_end=[1500,5600],fs=1000.0,pind_good_inS=[1.0,5.0]),res_tonal=(pind_good_inS=[2.0],)),)
    @test _rc2_detection_times(rec,1,3,10.0)==[0.1,0.2,0.3]
    @test _rc2_detection_times(rec,1,2,10.0)===nothing
    @test _rc2_detection_times(rec,4,1,10.0)==[2.0]
    @test _rc2_detection_times(rec,6,1,10.0)===nothing
    global PARAM_TONALSPREAD=false
    @test _rc2_detection_times(rec,2,2,10.0)==[1.0,5.0]
    global PARAM_TONALSPREAD=true
    n=length(1.0:0.1:1.5)+length(5.0:0.1:5.6)
    @test length(_rc2_detection_times(rec,2,n,10.0))==n
    global PARAM_TONALSPREAD=false
    v2_scratch() do dir
        @test _rc2_sync_model(:constant,0.5,String[],String[],dir)==(scale=1.0,offset=0.5,mode=:constant,timeline=nothing)
        @test_throws ArgumentError _rc2_sync_model(:foo,0.5,String[],String[],dir)
        @test (@test_logs (:warn,r"not valid") _rc2_sync_from_info(Dict("status"=>"insufficient_anchors"),0.5))==(scale=1.0,offset=0.5,mode=:constant,timeline=nothing)
        @test (@test_logs (:warn,r"not valid") _rc2_sync_from_info(Dict("status"=>"valid","scale"=>NaN,"offset_s"=>1.0),0.5)).mode==:constant
        m=_rc2_sync_from_info(Dict("status"=>"valid","scale"=>1.00006,"offset_s"=>-10.0),0.5)
        @test (m.scale,m.offset,m.mode,m.timeline)==(1.00006,-10.0,:affine,nothing)
        # several chapters without a usable timeline / constant fallback: warnings, flat mapping
        @test_logs (:info,r"Affine sync") (:warn,r"no usable video_timeline") _rc2_sync_from_info(Dict("status"=>"valid","scale"=>1.0,"offset_s"=>0.0),0.5,["a.mp4","b.mp4"])
        @test (@test_logs (:warn,r"flat frame mapping") _rc2_sync_from_info(nothing,0.5,["a.mp4","b.mp4"])).timeline===nothing
        # empty file lists make the real fit throw: fall back to the constant delay with a warning
        m=@test_logs (:warn,r"failed") match_mode=:any _rc2_sync_model(:affine,0.5,String[],String[],dir)
        @test m==(scale=1.0,offset=0.5,mode=:constant,timeline=nothing)
    end
    # chapter mapping, synthetic timeline = A's real chapter table (T5 example): audio durations differ from video frames
    tl(;files)=Dict("status"=>"valid","scale"=>1.0,"offset_s"=>0.0,"video_timeline"=>Dict("files"=>files))
    chap(path,gs,n)=Dict("path"=>path,"global_start_s"=>gs,"audio_start_s"=>0.0,"first_pts_s"=>0.0,"n_frames"=>n)
    vids=["/x/c1.MP4","/x/c2.MP4","/x/c3.MP4"]; fps=60000/1001
    files=[chap(vids[1],0.0,31860),chap(vids[2],531.5415,31860),chap(vids[3],1063.083,17916)]
    m=_rc2_sync_from_info(tl(files=files),0.0,vids)
    @test m.mode==:affine && length(m.timeline)==3 && [r.cum_before for r in m.timeline]==[0,31860,63720]
    f,nc=_rc2_frames(m,[0.0,10.0,531.5415,531.5415+10.0,1063.083+5.0],fps)
    @test f==[0,floor(Int,10fps),31860,31860+floor(Int,10fps),63720+floor(Int,5fps)] && nc==0
    # the flat mapping drifts from the chapter mapping by the audio/video duration difference (~10 ms per chapter here)
    flat=floor.(Int,[1063.083+5.0].*fps)
    @test f[5]-flat[1]==63720+floor(Int,5fps)-floor(Int,(1068.083)*fps)
    @test abs(f[5]-flat[1])>=1
    # a non-zero first_pts and audio_start shift the local frame; times past a chapter's frames clamp (and are counted)
    files2=[Dict("path"=>vids[1],"global_start_s"=>0.0,"audio_start_s"=>0.5,"first_pts_s"=>0.25,"n_frames"=>100),chap(vids[2],10.0,50)]
    m2=_rc2_sync_from_info(tl(files=files2),0.0,vids[1:2])
    f2,nc2=_rc2_frames(m2,[1.0,9.99,10.0,20.0],10.0)
    @test f2==[floor(Int,(1.0+0.5-0.25)*10),99,100,149] && nc2==2   # 9.99 → k=(9.99+.5-.25)*10=102 clamps; 20.0 clamps to chapter 2's last
    # mismatched chapter list (different path) is not used
    @test _rc2_timeline(tl(files=files),["/x/c1.MP4","/x/other.MP4","/x/c3.MP4"])===nothing
    @test _rc2_timeline(tl(files=files),vids[1:2])===nothing
    # cache: reused only when path, size and mtime of every input match
    v2_scratch() do dir
        v=joinpath(dir,"v.MP4"); a=joinpath(dir,"a.WAV"); write(v,"vv"); write(a,"aaa")
        CC=ClickerCalibration
        rec(p)=CC._fsync_file_record(p)
        cached=Dict("status"=>"valid","scale"=>1.0,"offset_s"=>0.0,"inputs"=>Dict("videos"=>[rec(v)],"recorders"=>[rec(a)]))
        @test _rc2_sync_cache_ok(cached,[v],[a])
        @test !_rc2_sync_cache_ok(merge(cached,Dict("status"=>"failed")),[v],[a])
        write(v,"vvv"); @test !_rc2_sync_cache_ok(cached,[v],[a])                               # size changed
        write(v,"vv"); run(`touch -d @$(round(Int,time()+100)) $v`); @test !_rc2_sync_cache_ok(cached,[v],[a])   # mtime changed
        @test !_rc2_sync_cache_ok(cached,[v,v],[a]) && !_rc2_sync_cache_ok(nothing,[v],[a]) && !_rc2_sync_cache_ok(Dict("status"=>"valid"),[v],[a])
        # end-to-end through _rc2_sync_model: a matching cache is reused WITHOUT calling the fit; changed inputs refit (real fit fails here -> constant)
        cached["inputs"]=Dict("videos"=>[rec(v)],"recorders"=>[rec(a)])
        cached["video_timeline"]=Dict("files"=>[chap(v,0.0,10)])
        res=joinpath(dir,"res"); mkpath(res); CC.write_json(joinpath(res,"sync_affine.json"),cached)
        mt=@test_logs (:info,r"Affine sync") (:info,r"Reusing cached") match_mode=:any _rc2_sync_model(:affine,0.5,[v],[a],res)
        @test mt.mode==:affine && mt.timeline!==nothing
        write(v,"changed!"); 
        # inputs changed -> the cache is not used and the real (T5) fit runs on the bogus files: status "failed" -> constant delay
        mt2=@test_logs (:warn,r"not valid") match_mode=:any _rc2_sync_model(:affine,0.5,[v],[a],res)
        @test mt2.mode==:constant
    end
    # frame convention: floor(t*fps), 0-based, no +1
    @test _rc2_frames((scale=1.0,offset=0.5,mode=:constant,timeline=nothing),[3.1,3.2],59.94)==([floor(Int,3.6*59.94),floor(Int,3.7*59.94)],0)
    # guards that need no media
    @test_throws ArgumentError run_contiguous_folders_calibrated("/nonexistent",:A;res_dir="")
    @test_throws ErrorException run_contiguous_folders_calibrated("/nonexistent",:B;res_dir=V2_SCRATCH,calibration_path=fixA)
    # pixel_filter=false refuses non-finite rows (the check that precedes the renderer)
    v2_scratch() do dir
        csv=joinpath(dir,"detection_pixels.csv")
        write(csv,"frame,px,py,radius,r,g,b,a,shape\n10,100.0,200.0,20,1,0,0,0.5,circle\n11,NaN,200.0,20,1,0,0,0.5,circle\n12,5000.0,200.0,20,1,0,0,0.5,circle\n")
        v=write_valid_detection_pixels(csv;imsize=(1520,2704))
        @test (v.n_input,v.n_written,v.n_nonfinite,v.n_outside_image)==(3,2,1,1)
    end
end
