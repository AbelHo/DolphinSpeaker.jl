# T20 generic array model (array_model.jl): refusals, D3 bit-identity with project_tdoas, a tetrahedral (non-planar)
# 4-channel array, a 5-channel planar array, the matrix API, front_hint and the single-rig quality record.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_1_array.jl
using Test, Random, LinearAlgebra, Statistics
include(joinpath(@__DIR__,"v2_common.jl"))
if !isdefined(@__MODULE__,:ClickerCalibration)
    include(joinpath(V2_REPO_ROOT,"src","clicker_calibration","ClickerCalibration.jl"))
end
const C=ClickerCalibration
unitv(v)=v./norm(v)
angle_deg(a,b)=rad2deg(acos(clamp(dot(unitv(a),unitv(b)),-1,1)))
# exact far-field delays (seconds) of direction u for positions P (rows) relative to sensor ref
delays(P,ref,u,c)=[-(dot(P[i,:].-P[ref,:],u))/c for i in 1:size(P,1)]
const TETRA=0.12 .* [1 1 1; 1 -1 -1; -1 1 -1; -1 -1 1] ./ sqrt(3)
const PENTA=hcat(0.15 .* cosd.(0:72:288),0.15 .* sind.(0:72:288),zeros(5))

@testset "rig presets and refusals" begin
    for d in ("A","B")
        rig=C.load_rig(C.rig_preset_path(d));am=C.rig_array(rig)
        @test C.is_d3_array(am) && am.positions==C.clicker_geometry() && am.ids[am.reference]=="h5" && am.channels==[3,4,5]
        @test am.kind===:planar && am.normal==[0.0,0.0,1.0] && rig["rig_id"]=="gopro_d3_$d"
    end
    @test_throws ArgumentError C.ArrayModel([0 0 0; 0.1 0 0.0])                               # 2 channels
    e=try C.ArrayModel([0 0 0; 0.1 0 0; 0.2 0 0.0]) catch x x end                         # collinear
    @test e isa ArgumentError && occursin("one line",e.msg)
    @test_throws ArgumentError C.ArrayModel([0 0 0; 0.001 0 0; 0 0.1 0.0])                    # coincident sensors
    e=try C.ArrayModel([0 0 0; 0.1 0 0; 0 0 0.1]) catch x x end                           # plane contains +z
    @test e isa ArgumentError && occursin("front_hint",e.msg)
    am=C.ArrayModel([0 0 0; 0.1 0 0; 0 0 0.1];front_hint=[0,1,0])                          # ... unless a hint is given
    @test am.kind===:planar && am.normal≈[0,1,0]
    raw=C.read_json(C.rig_preset_path("A"))
    bad=deepcopy(raw);pop!(bad["array"]["sensors"]);@test_throws ArgumentError C.validate_rig(bad)
    bad=deepcopy(raw);bad["array"]["reference"]="h9";@test_throws ArgumentError C.validate_rig(bad)
    bad=deepcopy(raw);bad["array"]["recorders"]=[1,2];e=try C.validate_rig(bad) catch x x end
    @test e isa ArgumentError && occursin("sample-synchronous",e.msg)
    bad=deepcopy(raw);bad["frames"]["array"]="x_right_y_down_z_forward";@test_throws ArgumentError C.validate_rig(bad)
    bad=deepcopy(raw);bad["array"]["sensors"][2]["recorder_channel"]=9;@test_throws ArgumentError C.validate_rig(bad)
    bad=deepcopy(raw);bad["sync"]=Dict("method"=>"offset");@test_throws ArgumentError C.validate_rig(bad)
    bad=deepcopy(raw);bad["sound_speed_m_s"]=340.0;@test_throws ArgumentError C.validate_rig(bad)
    bad["medium"]="air";@test C.validate_rig(bad)["medium"]=="air"
end

@testset "D3 path is bit-identical to project_tdoas" begin
    am=C.rig_array(C.load_rig(C.rig_preset_path("A")))
    cal=Dict{String,Any}("geometry_m"=>C._pf_rows(C.clicker_geometry()),"relative_delay_offsets_s"=>[0.0,0.0,0.0],"sound_speed_m_s"=>1530.0,
        "rotation_array_to_camera"=>C._pf_rows(Matrix(1.0I,3,3)),"width"=>1,"height"=>1,
        "camera"=>Dict{String,Any}("fx"=>1.0,"fy"=>1.0,"cx"=>0.0,"cy"=>0.0,"k1"=>0.0,"k2"=>0.0))
    rng=MersenneTwister(3);D=hcat(randn(rng,3000,2).*70,zeros(3000));D[1,1]=NaN;D[2,3]=1.0
    r=C.delays_to_direction(am,D;c=1530.0,fs=192000.0)
    same=0
    for i in 1:size(D,1)
        a=C.project_tdoas(cal,D[i,:];fs=192000.0)
        ok=all(isfinite,a.direction_array)
        same+=(ok==r.valid[i]) && (ok ? a.direction_array==r.U[:,i] : (a.status==r.status[i]))
    end
    @test same==size(D,1)
    @test r.status[1]=="nonfinite_tdoa" && r.status[2]=="invalid_reference" && count(==("impossible_tdoa"),r.status)>100
    # N-1 input (non-reference only) gives the same result
    @test isequal(C.delays_to_direction(am,D[3:end,1:2];c=1530.0,fs=192000.0).U,r.U[:,3:end])
    # residual is identically zero without redundancy
    @test all(x->!isfinite(x) || x<1e-15,r.residual_s)
end

@testset "tetrahedral non-planar array: full sphere" begin
    am=C.ArrayModel(TETRA;reference_index=1)
    @test am.kind===:nonplanar
    rng=MersenneTwister(5);c=1500.0;n=500
    U=reduce(hcat,[unitv(randn(rng,3)) for _ in 1:n])
    D=reduce(vcat,[permutedims(delays(TETRA,1,U[:,i],c)) for i in 1:n])
    r=C.delays_to_direction(am,D;c=c,units="seconds")
    @test all(r.valid) && maximum(norm.(eachcol(r.U.-U)))<1e-9
    @test count(<(0),U[3,:])>100                                   # rear directions are recovered too
    # an impossible delay set (scaled ×1.5) is refused, never clamped
    bad=C.delays_to_direction(am,1.5 .* D[1,:];c=c,units="seconds")
    @test !bad.valid && bad.status=="impossible_tdoa" && all(isnan,bad.u)
    # noisy delays: residual > 0 and redundancy 0 (N-1 = 3 unknowns) -> residual still 0; quality gain finite
    q=C.click_quality(am,D[1:10,:];c=c,fs=192000.0,units="seconds")
    @test q.n_redundant==0 && all(isfinite,q.angle_gain_deg_per_sample)
end

@testset "5-channel planar array: redundancy and residual" begin
    am=C.ArrayModel(PENTA;reference_index=5)
    @test am.kind===:planar && am.normal==[0.0,0.0,1.0]
    rng=MersenneTwister(9);c=1500.0;fs=96000.0;n=400
    U=reduce(hcat,[(v=unitv(randn(rng,3));v[3]=abs(v[3]);v) for _ in 1:n])
    D=reduce(vcat,[permutedims(delays(PENTA,5,U[:,i],c)) for i in 1:n])
    r=C.delays_to_direction(am,D;c=c,units="seconds")
    @test all(r.valid) && maximum(norm.(eachcol(r.U.-U)))<1e-9
    q=C.click_quality(am,D .* fs .+ 0.3 .* randn(rng,n,5) .* (1:5 .!= 5)';c=c,fs=fs,closure_samples=fill(0.2,n))
    @test q.n_redundant==2 && all(q.residual_s[q.valid] .> 0) && all(q.closure_samples.==0.2)
    # a one-channel outlier raises the residual (a single-rig quality signal)
    Dbad=copy(D);Dbad[1:50,2].+=40/fs
    qb=C.click_quality(am,Dbad;c=c,fs=fs,units="seconds")
    @test median(filter(isfinite,qb.residual_s[1:50]))>1e-5>maximum(filter(isfinite,qb.residual_s[51:end]))
    # angle gain: grazing directions are worse conditioned than broadside
    g_broad=C.angle_gain_deg_per_sample(am,[0,0,1.0];c=c,fs=fs);g_graze=C.angle_gain_deg_per_sample(am,unitv([1,0,0.05]);c=c,fs=fs)
    @test 0<g_broad<g_graze
    # the plane rotated (normal along -y with front_hint): same directions in the rotated frame
    Rx=C._pf_rotation([pi/2,0,0]);P2=PENTA*Rx'
    am2=C.ArrayModel(P2;reference_index=5,front_hint=Rx*[0,0,1.0])
    r2=C.delays_to_direction(am2,reduce(vcat,[permutedims(delays(P2,5,Rx*U[:,i],c)) for i in 1:n]);c=c,units="seconds")
    @test all(r2.valid) && maximum(norm.(eachcol(r2.U.-Rx*U)))<1e-9
end

@testset "matrix API does not allocate per click beyond outputs" begin
    am=C.rig_array(C.load_rig(C.rig_preset_path("B")));D=randn(MersenneTwister(1),20000,2).*50
    C.delays_to_direction(am,D[1:10,:];c=1530.0,fs=192000.0)
    bytes=@allocated C.delays_to_direction(am,D;c=1530.0,fs=192000.0)
    @test bytes<20000*200        # outputs plus one tiny solve result per click
    @test (@elapsed C.delays_to_direction(am,D;c=1530.0,fs=192000.0))<1.0
end
