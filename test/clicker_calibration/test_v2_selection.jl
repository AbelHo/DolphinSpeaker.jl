# v2 pre-registered selection rules (protocols 1 and 2) and the preregistration writers.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_selection.jl
using Test, Random, LinearAlgebra
include(joinpath(@__DIR__,"v2_common.jl"))
if !isdefined(@__MODULE__,:ClickerCalibration)
    include(joinpath(V2_REPO_ROOT,"src","clicker_calibration","ClickerCalibration.jl"))
end
const C=ClickerCalibration
const S1=C._cf_settings(C._cf_json_normal(C.constrained_v2_protocol()))
const S2=C._cf_settings(C._cf_json_normal(C.constrained_v2_protocol_v2()))

fake(scores)=Dict(m=>Dict(model=>(aggregate=scores[model*"/"*m][1],pooled_p90=scores[model*"/"*m][2]) for model in ("M0","M1","M2","M3")) for m in ("gcc","srp"))
base=Dict("M0/gcc"=>(6.0,30.0),"M0/srp"=>(6.1,30.0),"M1/gcc"=>(5.0,25.0),"M1/srp"=>(4.00,20.0),
    "M2/gcc"=>(4.30,5.0),"M2/srp"=>(4.20,12.0),"M3/gcc"=>(1.0,1.0),"M3/srp"=>(1.0,1.0))

@testset "v1 rule: simplest within max(0.1, 2%)" begin
    selected,rule=C._cf_select(fake(base),S1)
    @test selected==("M1","srp")                # M2/srp 4.20 is outside 4.00+0.1
    @test rule["protocol_rule"]=="version 1"
end

@testset "v2 rule: tail guard among candidates within 0.25 deg" begin
    selected,rule=C._cf_select(fake(base),S2)
    @test selected==("M2","srp")                # M2/gcc has the lowest p90 but 4.30 > 4.00+0.25
    @test Set(rule["tail_guard_set"])==Set(["M1/srp","M2/srp"])
    tie=merge(base,Dict("M1/gcc"=>(4.10,12.05)))  # p90 tie (tolerance max(0.1,0.24)) -> simplest order
    @test first(C._cf_select(fake(tie),S2))==("M1","gcc")
    nan=merge(base,Dict("M2/srp"=>(4.20,NaN)))
    @test first(C._cf_select(fake(nan),S2))==("M1","srp")
    @test all(s->!startswith(s,"M3"),C._cf_select(fake(base),S2)[2]["order"])   # M3 never a candidate
end

@testset "protocol versions are distinct and declared" begin
    protocols=[C.constrained_v2_protocol(),C.constrained_v2_protocol_v2(),C.constrained_v2_protocol_v3(),
        C.constrained_v2_protocol_v4(),C.constrained_v2_protocol_v5(),C.constrained_v2_protocol_v6()]
    @test allunique(C._cf_json_normal.(protocols))
    @test all(p->C._cf_json_normal(p) in C._cf_known_protocols(),protocols)
    @test S1.tail_window===nothing && S2.tail_window==0.25
end

@testset "preregistration and amendment writers never edit the earlier file" begin
    v2_scratch() do dir
        v1=joinpath(dir,"preregistration.json");v2=joinpath(dir,"preregistration_v2.json")
        first_record=C.preregister_constrained_v2(v1;reason="test")
        @test C.preregister_constrained_v2(v1;reason="again")["reason"]=="test"
        before=C.sha256_file(v1)
        amend(path;kw...)=C.preregister_constrained_v2_amendment(path;supersedes=v1,amendments=["a"],disclosures=["d"],declared_before="y",kw...)
        @test_throws ArgumentError amend(v1;reason="x")
        r=amend(v2;reason="test")
        @test r["supersedes"]["sha256"]==before && C.sha256_file(v1)==before && r["protocol_version"]==2
        @test amend(v2;reason="other")["reason"]=="test"
        @test_throws Exception amend(joinpath(dir,"skip.json");reason="x",protocol_version=4)   # must supersede version 3
        @test first_record["protocol"]==C._cf_json_normal(C.constrained_v2_protocol())
    end
end
