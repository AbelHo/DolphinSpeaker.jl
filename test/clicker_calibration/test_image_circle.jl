# Image circle (T13): synthetic inside/outside/boundary, and no change without the key.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_image_circle.jl
using Test, Random, LinearAlgebra
if !isdefined(@__MODULE__,:ClickerCalibration)
    include(joinpath(@__DIR__,"../../src/clicker_calibration/ClickerCalibration.jl"))
end

@testset "image circle" begin
C=ClickerCalibration
fix=joinpath(@__DIR__,"fixtures","clicker_v2_fixture_A.json")
base=C.load_calibration_2(fix;device="A")
circle=Dict{String,Any}("cx"=>1350.0,"cy"=>760.0,"r"=>900.0,"margin_px"=>9.0,"method"=>"synthetic",
    "n_frames"=>10,"fit_rms_px"=>0.5,"fraction_of_frame_inside"=>0.6)
withcircle(c=circle)=(d=C.read_json(fix);d["image_circle"]=c;C.validate_calibration_2(d))
same(a,b)=isequal(a,b) && reinterpret(UInt64,a.x)==reinterpret(UInt64,b.x) && reinterpret(UInt64,a.y)==reinterpret(UInt64,b.y)
rays=let rng=MersenneTwister(1)
    [(u=randn(rng,3);u[3]=abs(u[3])+(i%5==0 ? -0.2 : 0.4);normalize(u)) for i in 1:4000]
end

@testset "_v2_inside_image_circle" begin
    inside(x,y)=C._v2_inside_image_circle(circle,x,y)
    limit=891.0   # r - margin_px
    @test inside(1350,760) === true
    @test inside(1350+limit,760) && inside(1350-limit,760) && inside(1350,760+limit) && inside(1350,760-limit)
    @test !inside(1350+limit+1e-6,760) && !inside(1350,760-limit-1e-6)
    @test !inside(1350+899,760)          # inside r but within the safety margin
    @test !inside(0,0) && !inside(5000,760)
    @test !inside(NaN,760) && !inside(1350,Inf) && !inside(-Inf,NaN)
    @test hasmethod(C._v2_inside_image_circle,Tuple{AbstractDict,Real,Real})
end

@testset "_v2_apply_image_circle" begin
    record(x,y;valid=true,status="ok")=(x=x,y=y,valid=valid,status=status,direction_array=[0.0,0.0,1.0],
        direction_camera=[0.0,0.0,1.0],in_frame=valid)
    cal=Dict("image_circle"=>circle)
    r=record(1350.0+891,760.0); @test C._v2_apply_image_circle(cal,r)===r
    out=C._v2_apply_image_circle(cal,record(1350.0+891.001,760.0))
    @test !out.valid && !out.in_frame && out.status=="outside_image_circle" && isnan(out.x) && isnan(out.y)
    @test out.direction_array==[0.0,0.0,1.0] && out.direction_camera==[0.0,0.0,1.0]
    @test propertynames(out)==propertynames(r)
    @test C._v2_apply_image_circle(cal,out)===out                 # idempotent
    bad=record(NaN,NaN;valid=false,status="behind_camera"); @test C._v2_apply_image_circle(cal,bad)===bad
    far=record(1.0,1.0)
    @test C._v2_apply_image_circle(Dict(),far)===far && C._v2_apply_image_circle(Dict("image_circle"=>nothing),far)===far
end

@testset "no key: identical results" begin
    nokey=[C._pf_project_direction(base,u) for u in rays]
    @test all(same(a,invoke(C._pf_project_direction,Tuple{Any,Any},base,u)) for (a,u) in zip(nokey,rays))
    nullkey=withcircle(nothing)
    @test all(same(a,C._pf_project_direction(nullkey,u)) for (a,u) in zip(nokey,rays))
    huge=withcircle(merge(circle,Dict("r"=>1e7,"margin_px"=>0.0)))
    @test all(same(a,C._pf_project_direction(huge,u)) for (a,u) in zip(nokey,rays))
end

@testset "projection path ($family)" for family in ("pinhole","superview")
    function profile(ic)
        d=C.read_json(fix)
        if family=="superview"
            cam=d["camera"]
            d["lens"]=Dict{String,Any}("family"=>"superview","source"=>"synthetic","params"=>Dict{String,Any}(
                "inner_family"=>"pinhole","inner"=>Dict{String,Any}("fx"=>1496.0,"fy"=>1496.0,"cx"=>1000.0,"cy"=>760.0,"k1"=>-0.05,"k2"=>0.02),
                "sensor_width_px"=>4/3*1520,"output_width_px"=>2704.0,"remap_coeffs"=>[0.80,0.12]))
        end
        ic===nothing || (d["image_circle"]=ic)
        C.validate_calibration_2(d)
    end
    plain=profile(nothing); masked=profile(circle)
    a=[C._pf_project_direction(plain,u) for u in rays]; b=[C._pf_project_direction(masked,u) for u in rays]
    ins=[p.valid && hypot(p.x-1350,p.y-760)<=891 for p in a]
    cut=[a[i].valid && !ins[i] for i in eachindex(a)]
    @test count(ins)>100 && count(cut)>100
    @test all(same(a[i],b[i]) for i in eachindex(a) if ins[i] || !a[i].valid)
    @test all(!b[i].valid && b[i].status=="outside_image_circle" && isnan(b[i].x) && isnan(b[i].y) &&
        b[i].direction_camera==a[i].direction_camera for i in eachindex(a) if cut[i])
    @test haskey(masked,"image_circle")                            # the profile itself is not modified
    # public entry points
    angles=[0.6 0.0;0.0 0.0]
    pa=C.project_angles(plain,angles); pm=C.project_angles(masked,angles)
    tight=profile(merge(circle,Dict("r"=>1.0,"margin_px"=>0.0)))
    @test same(pa[2],pm[2]) || pm[2].status=="outside_image_circle"
    @test C.project_angles(tight,angles[1,:]).status=="outside_image_circle"
    @test C.project_tdoas(tight,[0.0,0.0];units="seconds").status=="outside_image_circle"
end

@testset "validation" begin
    @test withcircle() isa C.CalibrationV2
    @test withcircle(Dict("cx"=>1,"cy"=>2,"r"=>3,"margin_px"=>0)) isa C.CalibrationV2
    for (key,value) in (("r",0),("r",-5),("r",NaN),("cx",Inf),("cy","1"),("margin_px",-1),("margin_px",900),("fit_rms_px",NaN))
        @test_throws ErrorException withcircle(merge(circle,Dict{String,Any}(key=>value)))
    end
    for key in ("cx","cy","r","margin_px")
        @test_throws ErrorException withcircle(delete!(copy(circle),key))
    end
    @test_throws ErrorException withcircle([1,2,3])
    runtime=C._v2_with_sound_speed(withcircle(),1500.0); @test runtime["image_circle"]["r"]==900.0
end
end
