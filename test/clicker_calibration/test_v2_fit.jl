# v2 constrained fit on synthetic events: R/focal recovery with outliers, model selection, profile round trip.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_fit.jl
using Test, Random, LinearAlgebra, Statistics
include(joinpath(@__DIR__,"v2_common.jl"))
if !isdefined(@__MODULE__,:ClickerCalibration)
    include(joinpath(V2_REPO_ROOT,"src","clicker_calibration","ClickerCalibration.jl"))
end
const C=ClickerCalibration
const S=C._cf_settings(C._cf_json_normal(C.constrained_v2_protocol()))
W,H=2704,1520;c=1530.0;fs=192000.0
geometry=C.clicker_geometry();baseline=geometry[1:2,:].-permutedims(geometry[3,:])

function synthetic(;rng,R,f,k1=0.0,n=180,noise_px=8.0,noise_samples=0.15,outlier_fraction=0.12,n_impossible=6,offsets=(0.0,0.0))
    lens=C._cf_pinhole_lens(W,H,f;k1=k1)
    xs=Float64[];ys=Float64[];tau=zeros(0,2)
    while length(xs)<n
        x=200+rand(rng)*(W-400);y=150+rand(rng)*(H-300)
        v,ok=C._cf_pixel_ray(lens,x,y);ok || continue
        u=R'*v;u[3]>0.05 || continue
        dt=-(baseline*u)./c .+ collect(offsets) .+ noise_samples/fs .* randn(rng,2)
        push!(xs,x+noise_px*randn(rng));push!(ys,y+noise_px*randn(rng));tau=vcat(tau,permutedims(dt))
    end
    for i in 1:round(Int,outlier_fraction*n)            # multipath-like wrong directions
        u=C._cf_unit([randn(rng)*0.5,randn(rng)*0.5,1.0]);tau[i,:]=-(baseline*u)./c
    end
    for i in n-n_impossible+1:n                       # impossible TDOAs: |uv| = 1.3
        a=2pi*rand(rng);tau[i,:]=-(baseline[:,1:2]*(1.3 .* [cos(a),sin(a)]))./c
    end
    U,valid,status=C._cf_acoustic(tau,c)
    return (x=xs,y=ys,weight=fill(1/40.0^2,n),block=[mod(i,6) for i in 1:n],frame=["f$i" for i in 1:n],event_row=collect(1:n),
        tau=tau,t=collect(1.0:n),event_id=["e$i" for i in 1:n],c=c,U=U,acoustic_valid=valid,acoustic_status=status)
end

rng=MersenneTwister(20261116)
Rtrue=C._pf_rotation([0.04,-0.06,0.03]);ftrue=1700.0
base=C._cf_pinhole_lens(W,H,(W/2)/tand(40))
bounds=C._cf_focal_bounds(base,W,H,S.hfov_bounds)

@testset "golden section refines off the grid" begin
    g=C._cf_golden(x->(x-0.3123)^2,-1.0,1.0;ngrid=15,tol=1e-7)
    @test abs(g.x-0.3123)<1e-6 && !g.at_lower && !g.at_upper
    g=C._cf_golden(x->x,-1.0,1.0;ngrid=15,tol=1e-7)
    @test g.at_lower
end

@testset "focal bounds match HFOV 60..100 deg" begin
    @test C._cf_fov_deg(C._cf_scaled_lens(base,exp(bounds[1]),nothing),W,H)[1]≈100 atol=1e-6
    @test C._cf_fov_deg(C._cf_scaled_lens(base,exp(bounds[2]),nothing),W,H)[1]≈60 atol=1e-6
end

obs=synthetic(rng=rng,R=Rtrue,f=ftrue)
@testset "invalid rays are counted, not clamped" begin
    @test count(.!obs.acoustic_valid)==6
    @test all(==("impossible_tdoa"),obs.acoustic_status[.!obs.acoustic_valid])
end

fits=Dict(m=>C._cf_fit_model(obs,m,base,W,H,S;log_bounds=bounds) for m in ("M0","M1","M2"))
fits["M3"]=C._cf_fit_model(obs,"M3",base,W,H,S;log_bounds=bounds,m1=fits["M1"])
@testset "M1 recovers R and f with 12% outliers" begin
    @test rad2deg(C._cf_rotation_distance(fits["M1"].R,Rtrue))<0.3
    @test abs(C._cf_lens_focal(fits["M1"].lens)/ftrue-1)<0.015
    @test minimum(abs.(fits["M1"].log_scale .- range(bounds[1],bounds[2];length=S.ngrid)))>1e-9   # not a grid point
    @test fits["M1"].n_population==length(obs.x)-6
    @test fits["M1"].n_lost==0
    @test abs(fits["M2"].shape)<0.05
    @test maximum(abs.(collect(fits["M3"].offsets)))<2e-6
    angles=C._cf_fit_angles(fits["M1"],obs)
    @test count(isnan,angles)==6
    @test median(filter(isfinite,angles))<1.0
end

@testset "selection prefers M2 only when distortion is real" begin
    for (k1,expected) in ((0.0,("M1","gcc")),(-0.25,("M2","gcc")))
        r=MersenneTwister(5)
        o=synthetic(rng=r,R=Rtrue,f=ftrue,k1=k1,n=240,outlier_fraction=0.08)
        training=Dict("gcc"=>o,"srp"=>merge(o,(tau=o.tau.+0.6/fs .* randn(r,size(o.tau)),)))
        U,v,s=C._cf_acoustic(training["srp"].tau,c);training["srp"]=merge(training["srp"],(U=U,acoustic_valid=v,acoustic_status=s))
        lobo=C._cf_lobo(training,0:5,base,W,H,S,bounds);selected,rule=C._cf_select(lobo,S)
        @test selected==expected
    end
end

@testset "schema-2.0 profile round trip" begin
    v2_scratch() do dir
    fit=fits["M1"];path=joinpath(dir,"synthetic_v2.json")
    profile=C.write_calibration_v2(path;device="B",rotation=fit.R,lens=fit.lens,width=W,height=H,sound_speed_m_s=c,
        model_ladder_choice="M1",metrics=Dict{String,Any}("note"=>"synthetic"),provenance=Dict{String,Any}("note"=>"synthetic"),
        lens_mode="S",zfov_deg=138.034,camera_identity=Dict("CASN"=>"synthetic"))
    v2=C.load_calibration_2(path;device="B")
    @test v2["valid_from"]=="2026-02-01" && v2["valid_until"]===nothing && v2["camera_chain"]=="beta_0059-0133"
    @test v2["relative_delay_offsets_s"]==[0.0,0.0,0.0]
    expected=C._cf_fit_pixels(fit,obs)
    worst=0.0
    for i in eachindex(obs.x)
        p=C.project_tdoas(v2,[obs.tau[i,1],obs.tau[i,2],0.0];units="seconds")
        isfinite(expected[i][1]) || (@test !p.valid;continue)
        worst=max(worst,hypot(p.x-expected[i][1],p.y-expected[i][2]))
    end
    @test worst<1e-8
    plain=C.read_json(path)                     # v1 untyped path gives the same pinhole pixels
    p1=C.project_tdoas(plain,[obs.tau[10,1],obs.tau[10,2],0.0];units="seconds")
    @test hypot(p1.x-expected[10][1],p1.y-expected[10][2])<1e-8
end
    end
