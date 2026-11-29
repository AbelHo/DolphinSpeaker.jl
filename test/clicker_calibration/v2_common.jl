# Shared setup for the v2 tests: git-ignored scratch (never /tmp) and a private error log, so tests that
# provoke failures never append to docs/error.log. Included by each test_v2_*.jl; safe to include twice.
if !isdefined(@__MODULE__,:V2_REPO_ROOT)
    const V2_REPO_ROOT=normpath(joinpath(@__DIR__,"..",".."))
    const V2_FIXTURES=joinpath(@__DIR__,"fixtures")
    const V2_SCRATCH=joinpath(V2_REPO_ROOT,"calibration_runs","test_v2_scratch")
    mkpath(V2_SCRATCH)
    get!(ENV,"CLICKER_ERROR_LOG",joinpath(V2_SCRATCH,"test_error.log"))
    # A fresh directory under the scratch root, removed after `f` returns.
    v2_scratch(f)=mktempdir(f,V2_SCRATCH)
end
