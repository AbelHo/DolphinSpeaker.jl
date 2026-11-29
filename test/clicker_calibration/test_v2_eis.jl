# v2 EIS/IORI correction (protocol 3): quaternion identities and recovery of the axis convention.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_eis.jl
using Test, Random, LinearAlgebra, Statistics
include(joinpath(@__DIR__,"v2_common.jl"))
if !isdefined(@__MODULE__,:ClickerCalibration)
    include(joinpath(V2_REPO_ROOT,"src","clicker_calibration","ClickerCalibration.jl"))
end
const C=ClickerCalibration
const S=C._cf_settings(C._cf_json_normal(C.constrained_v2_protocol_v3()))
W,H=2704,1520;c=1530.0;fs=192000.0
geometry=C.clicker_geometry();baseline=geometry[1:2,:].-permutedims(geometry[3,:])
axisangle(a,deg)=(a=a./norm(a);[cosd(deg/2);sind(deg/2).*a])
rodrigues(a,deg)=(a=a./norm(a);K=[0 -a[3] a[2];a[3] 0 -a[1];-a[2] a[1] 0];I+sind(deg)*K+(1-cosd(deg))*K*K)

@testset "quaternion, slerp and axis-map identities" begin
    rng=MersenneTwister(1)
    for _ in 1:200
        a=randn(rng,3);d=360*rand(rng)-180
        Q=C._cf_quat_matrix(axisangle(a,d))
        @test norm(Q-rodrigues(a,d))<1e-12 && abs(det(Q)-1)<1e-12
    end
    q0=axisangle([0,1,0],2.0);q1=axisangle([0,1,0],6.0)
    @test norm(C._cf_slerp(q0,q1,0.0)-q0)<1e-12 && norm(C._cf_slerp(q0,q1,1.0)-q1)<1e-12
    @test norm(C._cf_slerp(q0,q1,0.5)-axisangle([0,1,0],4.0))<1e-9
    @test norm(C._cf_slerp(q0,-q1,0.5)-axisangle([0,1,0],4.0))<1e-9      # shortest arc
    @test C._cf_axis_map("(y,x,-z)")==[0 1 0;1 0 0;0 0 -1]
    @test all(abs(det(C._cf_axis_map(m))-1)<1e-12 for m in S.eis["axis_maps"])   # all declared maps proper
    R=rodrigues([0.3,-0.5,0.8],7.0);T=C._cf_axis_map("(x,-y,z)")          # improper OpenCV map == (-x,y,-z)
    @test norm(T*R*T'-C._cf_axis_map("(-x,y,-z)")*R*C._cf_axis_map("(-x,y,-z)")')<1e-12
    @test C._cf_quat_order([1.0,0,0,0],"xyzw")==[0.0,1,0,0]                # stored identity read as 180 deg about x
    @test length(C._cf_eis_candidates(S.eis))==33
end

function synthetic(rng;R,f,eis_truth,n=200,noise_px=8.0,noise_samples=0.15,outlier_fraction=0.08)
    lens=C._cf_pinhole_lens(W,H,f);candidate=eis_truth===nothing ? nothing : only(x for x in C._cf_eis_candidates(S.eis) if x.name==eis_truth)
    xs=Float64[];ys=Float64[];tau=zeros(0,2);q=zeros(4,0)
    while length(xs)<n
        x=200+rand(rng)*(W-400);y=150+rand(rng)*(H-300)
        v,ok=C._cf_pixel_ray(lens,x,y);ok || continue
        # GoPro-frame IORI: mostly about gopro y, heavy-ish tail (|angle| up to ~10 deg)
        dev=randn(rng)*(rand(rng)<0.2 ? 5.0 : 1.0);qi=axisangle([0.25*randn(rng),1.0,0.25*randn(rng)],dev)
        E=candidate===nothing ? Matrix{Float64}(I,3,3) : (M=candidate.T*C._cf_quat_matrix(C._cf_quat_order(qi,candidate.order))*candidate.T';candidate.s==1 ? M : Matrix(M'))
        u=R'*(E'*v);u[3]>0.05 || continue                                   # image ray v = E*R*u
        dt=-(baseline*u)./c .+ noise_samples/fs .* randn(rng,2)
        push!(xs,x+noise_px*randn(rng));push!(ys,y+noise_px*randn(rng));tau=vcat(tau,permutedims(dt));q=hcat(q,qi)
    end
    for i in 1:round(Int,outlier_fraction*n)
        u=C._cf_unit([randn(rng)*0.5,randn(rng)*0.5,1.0]);tau[i,:]=-(baseline*u)./c
    end
    U,valid,status=C._cf_acoustic(tau,c)
    obs=(x=xs,y=ys,weight=fill(1/40.0^2,n),block=[mod(i,6) for i in 1:n],frame=["f$i" for i in 1:n],event_row=collect(1:n),
        tau=tau,t=collect(1.0:n),event_id=["e$i" for i in 1:n],c=c,U=U,acoustic_valid=valid,acoustic_status=status)
    ev=(q0=q,q1=q,alpha=zeros(n),available=trues(n),clip=fill("syn",n),time=collect(1.0:n),status=fill("ok",n),
        frame_vs_event_time_gap_s=zeros(n),files=Dict{String,Any}(),orientation_dir="synthetic")
    return obs,ev
end

Rtrue=C._pf_rotation([0.04,-0.06,0.03]);ftrue=1700.0
base=C._cf_pinhole_lens(W,H,(W/2)/tand(40));bounds=C._cf_focal_bounds(base,W,H,S.hfov_bounds)
for (truth,label) in (("wxyz/s-1/(y,x,-z)","EIS present"),(nothing,"no EIS effect"))
    @testset "stage B recovers the convention: $label" begin
        obs,ev=synthetic(MersenneTwister(11);R=Rtrue,f=ftrue,eis_truth=truth)
        stage=C._cf_eis_stage(obs,collect(1:length(obs.x)),0:5,"M1",base,W,H,S,bounds,ev)
        rows=stage.evidence["candidates"];none=rows[1]
        if truth===nothing
            @test stage.selected.name=="none"
        else
            @test stage.selected.name==truth
            chosen=only(r for r in rows if r["candidate"]==truth)
            @test chosen["improvement_vs_none_deg"]>0 && !chosen["too_good_to_be_physical"]
            @test rad2deg(C._cf_rotation_distance(stage.fit.R,Rtrue))<0.5
        end
    end
end
