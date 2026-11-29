# v2 lens families: fisheye/superview/superview2d round trips, invalid rays, Python parity, priors.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_lens.jl
using Test, Random, LinearAlgebra, JSON
include(joinpath(@__DIR__,"v2_common.jl"))
if !isdefined(@__MODULE__,:ClickerCalibration)
    include(joinpath(V2_REPO_ROOT,"src","clicker_calibration","ClickerCalibration.jl"))
end
const C=ClickerCalibration
W,H=2704,1520
fisheye=Dict{String,Any}("fx"=>1150.0,"fy"=>1150.0,"cx"=>1351.5+3.2,"cy"=>759.5-2.1,"k1"=>0.04,"k2"=>-0.012,"k3"=>0.003,"k4"=>-0.0004)
Ws=4/3*H
sv_pin=Dict{String,Any}("inner_family"=>"pinhole","inner"=>Dict{String,Any}("fx"=>980.0,"fy"=>980.0,"cx"=>(Ws-1)/2+1.5,"cy"=>759.5,"k1"=>-0.08,"k2"=>0.01),
    "sensor_width_px"=>Ws,"output_width_px"=>W,"remap_coeffs"=>[0.80,0.17,0.03])
sv_fish=Dict{String,Any}("inner_family"=>"fisheye","inner"=>Dict{String,Any}("fx"=>900.0,"fy"=>900.0,"cx"=>(Ws-1)/2,"cy"=>759.5,"k1"=>0.02,"k2"=>-0.005,"k3"=>0.0,"k4"=>0.0),
    "sensor_width_px"=>Ws,"output_width_px"=>W,"remap_coeffs"=>[0.85,0.15])

rng=MersenneTwister(7)
@testset "lens round trips < 1e-9 px on random in-frame points" begin
    for (family,params) in ((:fisheye,fisheye),(:superview,sv_pin),(:superview,sv_fish))
        worst=0.0;nvalid=0
        for _ in 1:20000
            x=rand(rng)*(W-1);y=rand(rng)*(H-1)
            xn,yn=C._v2_lens_unproject(Val(family),params,x,y)
            isfinite(xn) || continue
            xy=C._v2_lens_project(Val(family),params,xn,yn)
            @test xy!==nothing
            worst=max(worst,hypot(xy[1]-x,xy[2]-y));nvalid+=1
        end
        @test nvalid==20000
        @test worst<1e-9
    end
    # forward-then-inverse on random rays (normalized coordinates)
    for (family,params) in ((:fisheye,fisheye),(:superview,sv_pin),(:superview,sv_fish))
        worst=0.0
        for _ in 1:20000
            xn,yn=(rand(rng)-0.5)*1.6,(rand(rng)-0.5)*1.0
            xy=C._v2_lens_project(Val(family),params,xn,yn);xy===nothing && continue
            a,b=C._v2_lens_unproject(Val(family),params,xy[1],xy[2])
            xy2=C._v2_lens_project(Val(family),params,a,b)
            worst=max(worst,hypot(xy2[1]-xy[1],xy2[2]-xy[2]))
        end
        @test worst<1e-9
    end
end

@testset "superview identity remap equals the translated inner model" begin
    inner=Dict{String,Any}("fx"=>1000.0,"fy"=>1000.0,"cx"=>(Ws-1)/2,"cy"=>759.5,"k1"=>0.0,"k2"=>0.0)
    sv=Dict{String,Any}("inner_family"=>"pinhole","inner"=>inner,"sensor_width_px"=>Ws,"output_width_px"=>W,"remap_coeffs"=>[Ws/W])
    shifted=merge(inner,Dict("cx"=>(W-1)/2))
    for _ in 1:100
        xn,yn=(rand(rng)-0.5),(rand(rng)-0.5)
        a=C._v2_lens_project(Val(:superview),sv,xn,yn);b=C._v2_lens_project(Val(:pinhole),shifted,xn,yn)
        @test hypot(a[1]-b[1],a[2]-b[2])<1e-9
    end
end

@testset "invalid cases are invalid, never clamped" begin
    bad=merge(sv_pin,Dict("remap_coeffs"=>[1.0,-0.8]))    # dt/ds<0 for |s|>0.645
    @test C._v2_lens_project(Val(:superview),bad,1.5,0.0)===nothing
    xn,yn=C._v2_lens_unproject(Val(:superview),bad,W-1.0,700.0)
    @test isnan(xn) && isnan(yn)
    strong=merge(fisheye,Dict("k1"=>-0.6,"k2"=>0.0,"k3"=>0.0,"k4"=>0.0))   # turns over before 90 deg
    @test C._v2_lens_project(Val(:fisheye),strong,20.0,0.0)===nothing
    a,b=C._v2_lens_unproject(Val(:fisheye),strong,1351.5+1150*1.2,759.5)
    @test isnan(a)
end

@testset "CalibrationV2 projection uses the T3 lens methods" begin
    R=C._pf_rotation([0.03,-0.05,0.02])
    for (family,params) in (("fisheye",fisheye),("superview",sv_pin))
        lens=Dict{String,Any}("family"=>family,"params"=>params,"source"=>"synthetic")
        profile=C.calibration_v2_profile(device="A",rotation=R,lens=lens,width=W,height=H,sound_speed_m_s=1530.0,
            model_ladder_choice="M1",metrics=Dict{String,Any}(),provenance=Dict{String,Any}("note"=>"synthetic"))
        v2=C.validate_calibration_2(C._cf_json_normal(profile);device="A")
        for _ in 1:200
            u=C._cf_unit([randn(rng)*0.3,randn(rng)*0.2,1.0])
            p=C._pf_project_direction(v2,u)
            v=R*u;expected=C._cf_project_px(lens,v[1]/v[3],v[2]/v[3])
            @test p.valid && hypot(p.x-expected[1],p.y-expected[2])<1e-9
        end
    end
end

@testset "Euler round trip in the _pf_rotation convention" begin
    for _ in 1:1000
        a=[(rand(rng)-0.5)*2pi,(rand(rng)-0.5)*0.98pi,(rand(rng)-0.5)*2pi]
        R=C._pf_rotation(a)
        @test norm(C._pf_rotation(C._cf_euler_xyz(R))-R)<1e-12
    end
end

@testset "T2 intrinsics.json prior adapter" begin
    v2_scratch() do dir
    path=joinpath(dir,"fake_intrinsics.json")
    C.write_json(path,Dict("schema"=>"checkerboard-intrinsics/1.0","resolution"=>Dict("width"=>W,"height"=>H),
        "model"=>Dict("family"=>"superview","params"=>sv_pin,"variant"=>"superview_pinhole_a3")))
    lens=C._cf_lens_prior_from_intrinsics(path;width=W,height=H)
    @test lens["family"]=="superview" && occursin("sha256:",lens["source"])
    for _ in 1:50
        xn,yn=(rand(rng)-0.5),(rand(rng)-0.5)*0.6
        @test all(C._cf_project_px(lens,xn,yn).==C._v2_lens_project(Val(:superview),sv_pin,xn,yn))
    end
    @test_throws ErrorException C._cf_lens_prior_from_intrinsics(path;width=1920,height=1080)
    pin=Dict("family"=>"pinhole","params"=>Dict(),"camera"=>Dict("fx"=>1600.0,"fy"=>1600.0,"cx"=>1351.5,"cy"=>759.5,"k1"=>-0.1,"k2"=>0.01,"p1"=>0.001,"p2"=>0.0,"k3"=>0.0))
    C.write_json(path,Dict("resolution"=>Dict("width"=>W,"height"=>H),"model"=>pin))
    @test_throws ErrorException C._cf_lens_prior_from_intrinsics(path;width=W,height=H)
    end
end

sv2d_ref=JSON.parsefile(joinpath(V2_FIXTURES,"superview2d_reference.json"))
num(x)=x===nothing ? NaN : Float64(x)

@testset "superview2d: Julia == Python reference (committed fixture), $name" for (name,ref) in sv2d_ref["cases"]
    p=ref["params"];worst_u=0.0;worst_p=0.0;mismatch_nan=0;n_nan=0
    for i in eachindex(ref["u"])
        xn,yn=C._v2_lens_unproject(Val(:superview2d),p,num(ref["u"][i]),num(ref["v"][i]))
        rx,ry=num(ref["xn"][i]),num(ref["yn"][i])
        if isfinite(rx)!=isfinite(xn); mismatch_nan+=1; continue; end
        isfinite(rx) || (n_nan+=1; continue)
        # compare in pixels: project both normalized points through the same Julia model
        a=C._v2_lens_project(Val(:superview2d),p,xn,yn);b=C._v2_lens_project(Val(:superview2d),p,rx,ry)
        worst_u=max(worst_u,hypot(a[1]-b[1],a[2]-b[2]),abs(xn-rx)*1000,abs(yn-ry)*1000)
    end
    for i in eachindex(ref["a"])
        xy=C._v2_lens_project(Val(:superview2d),p,num(ref["a"][i]),num(ref["b"][i]))
        pu,pv=num(ref["pu"][i]),num(ref["pv"][i])
        if (xy===nothing)==isfinite(pu); mismatch_nan+=1; continue; end
        # absolute 1e-6 px; for absurd far-outside rays the floor is float precision
        xy===nothing ? (n_nan+=1) : (worst_p=max(worst_p,hypot(xy[1]-pu,xy[2]-pv)/max(1.0,1e-8*hypot(pu,pv))))
    end
    @test mismatch_nan==0 && worst_u<1e-6 && worst_p<1e-6
    name=="turnover" && @test n_nan>0    # out-of-range handling is exercised
end

@testset "superview2d: round trip < 1e-9 px, mixed easy and hard points" begin
    p=sv2d_ref["cases"]["typical"]["params"];rng=MersenneTwister(3);worst=0.0;W,H=2704,1520
    xs=vcat(rand(rng,5000).*(W-1),[(W-1)/2,0,W-1,-0.5,W-0.5]);ys=vcat(rand(rng,5000).*(H-1),[(H-1)/2,0,H-1,-0.5,H-0.5])
    for (x,y) in zip(xs,ys)                     # scalar solvers: no state shared between points
        xn,yn=C._v2_lens_unproject(Val(:superview2d),p,x,y);xy=C._v2_lens_project(Val(:superview2d),p,xn,yn)
        worst=max(worst,hypot(xy[1]-x,xy[2]-y))
    end
    # the same points again after a hard (out-of-range) point must give identical answers
    before=[C._v2_lens_unproject(Val(:superview2d),p,x,y) for (x,y) in zip(xs[1:50],ys[1:50])]
    C._v2_lens_unproject(Val(:superview2d),p,1e7,-1e7)
    after=[C._v2_lens_unproject(Val(:superview2d),p,x,y) for (x,y) in zip(xs[1:50],ys[1:50])]
    @test worst<1e-9 && before==after
end

@testset "superview2d invalid cases are invalid, never clamped" begin
    p=sv2d_ref["cases"]["typical"]["params"]
    bad=deepcopy(p);bad["remap_coeffs"]=[0.77,-0.3]      # dt/ds <= 0 beyond s = sqrt(0.77/0.9)
    @test C._v2_lens_project(Val(:superview2d),bad,2.5,0.0)===nothing
    xn,_=C._v2_lens_unproject(Val(:superview2d),bad,W+3000.0,760.0);@test isnan(xn)
    bad=deepcopy(p);bad["vremap_coeffs"]=[-0.6,0.0]       # vertical remap turns over at |ty| = 0.745
    @test C._v2_lens_project(Val(:superview2d),bad,0.0,1.2)===nothing
    _,yn=C._v2_lens_unproject(Val(:superview2d),bad,1351.5,-800.0);@test isnan(yn)
    flat=deepcopy(p);flat["remap_y2_coeff"]=0.0;flat["vremap_coeffs"]=[0.0,0.0]   # == superview
    sv=Dict{String,Any}(k=>flat[k] for k in ("inner_family","inner","sensor_width_px","output_width_px","remap_coeffs"))
    for (a,b) in ((0.1,0.2),(-0.7,0.4),(0.9,-0.5))
        x1=C._v2_lens_project(Val(:superview2d),flat,a,b);x2=C._v2_lens_project(Val(:superview),sv,a,b)
        @test hypot(x1[1]-x2[1],x1[2]-x2[2])<1e-9
    end
end

@testset "image circle (T13 hook): copied into the profile, rays outside invalid" begin
    base=C._cf_lens_prior_from_intrinsics(joinpath(V2_FIXTURES,"intrinsics_superview2d_synthetic.json");width=2704,height=1520)
    R_true=C._pf_rotation([0.05,-0.03,0.02]);W,H=2704,1520;c=1530.0
    @test isdefined(C,:_v2_inside_image_circle)        # T13's real function (image_circle.jl)
    lens=deepcopy(base);lens["image_circle"]=Dict("cx"=>1351.5,"cy"=>759.5,"r"=>1500.0,"margin_px"=>20.0)
    @test C._cf_pixel_ray(lens,1351.5,759.5)[2] && !C._cf_pixel_ray(lens,1.0,1.0)[2]
    v,_=C._cf_pixel_ray(base,2.0,2.0);@test all(isnan,C._cf_ray_pixel(lens,v))
    p=C.calibration_v2_profile(device="A",rotation=R_true,lens=lens,width=W,height=H,sound_speed_m_s=c,model_ladder_choice="M1",
        metrics=Dict{String,Any}(),provenance=Dict{String,Any}())
    @test p["image_circle"]==lens["image_circle"] && haskey(p["provenance"],"image_circle_source")
    @test !haskey(C.calibration_v2_profile(device="A",rotation=R_true,lens=base,width=W,height=H,sound_speed_m_s=c,
        model_ladder_choice="M1",metrics=Dict{String,Any}(),provenance=Dict{String,Any}()),"image_circle")
end
