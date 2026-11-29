# T20 schema 2.1 (calibration_v2_1.jl) and registry 2.1 (profile_registry_v2_1.jl): 2.0 lifting, validation, the
# brown_conrady family, generic projection equal to the 2.0 code on every installed profile, a non-GoPro 2.1
# profile, and selection by rig identity (installed 1.0 entries lifted; a scratch registry via CLICKER_REGISTRY_V2).
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_1_profile.jl
using Test, Random, LinearAlgebra, Dates
include(joinpath(@__DIR__,"v2_common.jl"))
if !isdefined(@__MODULE__,:ClickerCalibration)
    include(joinpath(V2_REPO_ROOT,"src","clicker_calibration","ClickerCalibration.jl"))
end
const C=ClickerCalibration
const CALDIR=joinpath(V2_REPO_ROOT,"src","clicker_calibration","calibrations")
const PROFILES=sort(filter(f->startswith(f,"clicker_") && endswith(f,"_v2.json"),readdir(CALDIR)))
const TETRA_RIG=joinpath(V2_FIXTURES,"rig_tetra_testcam.json")

@testset "2.0 profiles lift to 2.1 and project identically" begin
    rng=MersenneTwister(11)
    for f in vcat(PROFILES,["../../../test/clicker_calibration/fixtures/clicker_v2_fixture_A.json"])
        path=normpath(joinpath(CALDIR,f));old=C.load_calibration_2(path);new=C.load_calibration_2_1(path)
        @test new["schema_version"]==C.CLICKER_V2_1_SCHEMA && new["source_schema_version"]==C.CLICKER_V2_SCHEMA
        @test new["rig_id"]=="gopro_d3_"*old["device"] && new["array"]["reference_index"]==3 && new["camera_identity"]["source"]=="gpmf"
        @test new["setting_id"] in ("hs_boost","hs_eis","off")
        C.validate_calibration_2_1(C._cf_json_normal(new.data))          # the lifted dict is a valid 2.1 profile
        D=hcat(randn(rng,3000,2).*60,zeros(3000))
        r=C.project_tdoas_2_1(new,D;fs=192000.0)
        worst=0.0;same=true
        for i in 1:size(D,1)
            a=C.project_tdoas(old,D[i,:];fs=192000.0)
            same&=a.status==r.status[i] && a.in_frame==r.in_frame[i]
            a.valid && (worst=max(worst,abs(a.x-r.x[i]),abs(a.y-r.y[i])))
        end
        @test same && worst<=1e-9
        A=hcat(deg2rad.(rand(rng,500).*160 .-80),deg2rad.(rand(rng,500).*120 .-60))
        ra=C.project_angles_2_1(new,A)
        @test all(i->(a=C.project_angles(old,A[i,:]);a.status==ra.status[i] && (!a.valid || hypot(a.x-ra.x[i],a.y-ra.y[i])<=1e-9)),1:500)
        # vector API record has the 2.0 field names
        v=C.project_tdoas_2_1(new,[10.0,-20.0,0.0];fs=192000.0)
        @test keys(v)==keys(C.project_tdoas(old,[10.0,-20.0,0.0];fs=192000.0))
    end
end

@testset "brown_conrady family" begin
    p=Dict{String,Any}("fx"=>1200.0,"fy"=>1210.0,"cx"=>955.0,"cy"=>545.0,"k1"=>-0.12,"k2"=>0.03,"k3"=>-0.002,"p1"=>4e-4,"p2"=>-3e-4)
    rng=MersenneTwister(2);worst=0.0
    for _ in 1:2000
        xn,yn=(rand(rng,2).-0.5).*1.2
        xy=C._v2_lens_project(Val(:brown_conrady),p,xn,yn);xy===nothing && continue
        b=C._v2_lens_unproject(Val(:brown_conrady),p,xy...)
        worst=max(worst,abs(b[1]-xn),abs(b[2]-yn))
    end
    @test worst<1e-9
    # with no distortion it is the pinhole (y up: rows grow downwards)
    q=merge(p,Dict("k1"=>0.0,"k2"=>0.0,"k3"=>0.0,"p1"=>0.0,"p2"=>0.0));cam=Dict("fx"=>1200.0,"fy"=>1210.0,"cx"=>955.0,"cy"=>545.0,"k1"=>0.0,"k2"=>0.0)
    @test all(isapprox.(C._v2_lens_project(Val(:brown_conrady),q,0.2,0.1),C._v2_lens_project(Val(:pinhole),cam,0.2,0.1);atol=1e-12))
    @test C._v2_lens_project(Val(:brown_conrady),p,0.0,0.1)[2]<545.0
    @test all(isnan,C._v2_lens_unproject(Val(:brown_conrady),merge(p,Dict("k1"=>-2.0)),5000.0,5000.0))
end

function tetra_profile(;lens=Dict{String,Any}("family"=>"brown_conrady","params"=>Dict{String,Any}("fx"=>1400.0,"fy"=>1400.0,"cx"=>959.5,"cy"=>539.5,
        "k1"=>-0.05,"k2"=>0.01,"k3"=>0.0,"p1"=>2e-4,"p2"=>-1e-4),"source"=>"synthetic"),R=C._pf_rotation([0.03,-0.02,0.01]),setting="p1080_30")
    rig=C.load_rig(TETRA_RIG)
    ident=Dict{String,Any}("source"=>"container","name"=>"TestCam 1","gpmf"=>nothing,
        "container"=>Dict{String,Any}("make"=>"TestMaker","model"=>"TC-1","serial"=>"TC1-0001","width"=>1920,"height"=>1080,"fps"=>29.97,"codec"=>"h264"))
    return C.calibration_v2_1_profile(;rig=rig,setting_id=setting,rotation=R,lens=lens,width=1920,height=1080,sound_speed_m_s=1500.0,
        model_ladder_choice="M1",metrics=Dict{String,Any}(),provenance=Dict{String,Any}("note"=>"synthetic"),camera_identity=ident,
        sample_rate_hz=96000.0,valid_from="2026-01-01")
end

@testset "a non-GoPro 2.1 profile (tetrahedron, brown_conrady)" begin
    prof=tetra_profile();R=C._pf_rotation([0.03,-0.02,0.01])
    @test prof["device"]===nothing && prof["array"]["planar"]==false && prof["reference_physical_channel"]==1
    cal=C.validate_calibration_2_1(C._cf_json_normal(prof))
    am=C.array_from_profile(cal);P=am.positions;c=1500.0
    rng=MersenneTwister(4);n=300
    U=reduce(hcat,[(v=randn(rng,3);v[3]=abs(v[3])+1.5;v./norm(v)) for _ in 1:n])
    D=reduce(vcat,[permutedims([-(dot(P[i,:].-P[1,:],U[:,k]))/c*96000 for i in 1:4]) for k in 1:n])
    r=C.project_tdoas_2_1(cal,D;fs=96000.0)
    ok=0
    for k in 1:n
        Xc=R*U[:,k];xy=C._v2_lens_project(Val(:brown_conrady),cal["lens"]["params"],Xc[1]/Xc[3],Xc[2]/Xc[3])
        xy===nothing ? (ok+=!r.valid[k]) : (ok+=r.valid[k] && hypot(xy[1]-r.x[k],xy[2]-r.y[k])<1e-6)
    end
    @test ok==n
    # a rear source is behind the camera (non-planar arrays give the full sphere, the camera does not)
    back=C.project_tdoas_2_1(cal,[-(dot(P[i,:].-P[1,:],R'*[0,0,-1.0]))/c for i in 1:4];units="seconds")
    @test back.status=="behind_camera"
    # projector reuse and runtime sound speed override
    pr=C.profile_projector(cal;c_m_s=1480.0);@test pr.c==1480.0
    # refusals
    bad=C._cf_json_normal(prof);bad["relative_delay_offsets_s"]=[0.0,0.0,0.0];@test_throws ErrorException C.validate_calibration_2_1(bad)
    bad=C._cf_json_normal(prof);bad["geometry_m"]=bad["geometry_m"][1:3];@test_throws ErrorException C.validate_calibration_2_1(bad)
    bad=C._cf_json_normal(prof);bad["lens"]["family"]="mystery";@test_throws ErrorException C.validate_calibration_2_1(bad)
    bad=C._cf_json_normal(prof);bad["array"]["planar"]=true;@test_throws ErrorException C.validate_calibration_2_1(bad)
    @test_throws ArgumentError tetra_profile(setting="nope")
end

@testset "registry 2.1 selection" begin
    v2_scratch() do dir
        # the installed 1.0 registry and its files, copied (the installed registry is never touched)
        for f in vcat(PROFILES,["registry_v2.json"]); cp(joinpath(CALDIR,f),joinpath(dir,f)); end
        withenv("CLICKER_REGISTRY_V2"=>dir) do
            @test C.default_registry_location_v2_1()==dir
            for e in C.load_registry_v2(joinpath(dir,"registry_v2.json"))
                date=Date(e["valid_from"])+Day(1)
                old=C.select_profile_v2(e["device"];eis_mode=e["eis_mode"],zfov_deg=e["zfov_deg"],casn=e["CASN"],recording_date=date,registry_path=joinpath(dir,"registry_v2.json"))
                ident=Dict{String,Any}("source"=>"gpmf","name"=>"GoPro","gpmf"=>Dict{String,Any}("CASN"=>e["CASN"],"EISA"=>e["eis_mode"],"ZFOV"=>e["zfov_deg"]),"container"=>nothing)
                new=C.select_profile_v2_1(;rig_id="gopro_d3_"*e["device"],camera_identity=ident,recording_date=date)
                @test new.path==old.path
            end
            # a 2.1 entry for the generic rig, selected by container serial and setting match
            prof=tetra_profile();file="testcam_tetra__p1080_30__20260101.json";C.write_json(joinpath(dir,file),prof)
            entry=Dict("rig_id"=>"testcam_tetra","setting_id"=>"p1080_30","camera_key"=>"TC1-0001",
                "setting_match"=>Dict("width"=>1920,"height"=>1080,"fps"=>30.0),"valid_from"=>"2026-01-01","valid_until"=>nothing,
                "file"=>file,"sha256"=>C.sha256_file(joinpath(dir,file)),"status"=>"provisional","reasons"=>["synthetic"])
            C.write_json(joinpath(dir,"registry_v2_1.json"),Dict("schema_version"=>"clicker-profile-registry/2.1","profiles"=>[entry]))
            ident=prof["camera_identity"]
            s=C.select_profile_v2_1(;rig_id="testcam_tetra",camera_identity=ident,recording_date="2026-03-01")
            @test basename(s.path)==file && any(w->occursin("provisional",w),s.warnings)
            @test basename(C.select_profile_v2_1(;rig_id="testcam_tetra",camera_identity=ident,recording_date="2026-03-01",setting_id="p1080_30").path)==file
            other=deepcopy(ident);other["container"]["serial"]="TC1-9999"
            e1=try C.select_profile_v2_1(;rig_id="testcam_tetra",camera_identity=other,recording_date="2026-03-01") catch x x end
            @test e1 isa ErrorException && occursin("No calibration is installed",e1.msg) && occursin("What to do",e1.msg)
            other=deepcopy(ident);other["container"]["width"]=1280
            @test_throws ErrorException C.select_profile_v2_1(;rig_id="testcam_tetra",camera_identity=other,recording_date="2026-03-01")
            @test_throws ErrorException C.select_profile_v2_1(;rig_id="testcam_tetra",camera_identity=ident,recording_date="2025-12-01")
            # a superseded duplicate is skipped (T17: re-install within a campaign); the listing still shows it
            sup=merge(entry,Dict("status"=>"superseded","superseded_by"=>file,"superseded_utc"=>"2026-11-29T00:00:00Z"))
            C.write_json(joinpath(dir,"registry_v2_1.json"),Dict("schema_version"=>"clicker-profile-registry/2.1","profiles"=>[sup,entry]))
            @test basename(C.select_profile_v2_1(;rig_id="testcam_tetra",camera_identity=ident,recording_date="2026-03-01").path)==file
            C.write_json(joinpath(dir,"registry_v2_1.json"),Dict("schema_version"=>"clicker-profile-registry/2.1","profiles"=>[sup]))
            e3=try C.select_profile_v2_1(;rig_id="testcam_tetra",camera_identity=ident,recording_date="2026-03-01") catch x x end
            @test e3 isa ErrorException && occursin("[superseded]",e3.msg)
            # ambiguous windows
            C.write_json(joinpath(dir,"registry_v2_1.json"),Dict("schema_version"=>"clicker-profile-registry/2.1","profiles"=>[entry,entry]))
            e2=try C.select_profile_v2_1(;rig_id="testcam_tetra",camera_identity=ident,recording_date="2026-03-01") catch x x end
            @test e2 isa ErrorException && occursin("ambiguous",e2.msg)
            # changed file
            C.write_json(joinpath(dir,"registry_v2_1.json"),Dict("schema_version"=>"clicker-profile-registry/2.1","profiles"=>[entry]))
            write(joinpath(dir,file),read(joinpath(dir,file),String)*" ")
            @test_throws ErrorException C.select_profile_v2_1(;rig_id="testcam_tetra",camera_identity=ident,recording_date="2026-03-01")
        end
        # CLICKER_REGISTRY_V2 pointing to one file reads only that file
        withenv("CLICKER_REGISTRY_V2"=>joinpath(dir,"registry_v2.json")) do
            @test all(e->get(e,"lifted_from_registry_1_0",false),C.load_registry_v2_1())
        end
    end
end
