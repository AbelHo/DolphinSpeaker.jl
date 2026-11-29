# Data-dependent v2 checks. Each skips cleanly when its inputs (named in the file header) are absent.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/data/runtests_v2_data.jl
# CALF_ROOT selects the calf data mount; CLICKER_DATA_HEAVY=1 also runs the real folder sync (about 13 min).
include(joinpath(@__DIR__,"v2_data_common.jl"))

@testset verbose=true "clicker calibration v2: data checks" begin
    for file in ("test_v2_data_protocols.jl","test_v2_data_intrinsics.jl","test_v2_data_iori.jl","test_v2_data_folder_sync.jl")
        @testset "$file" begin
            m=Core.eval(Main,:(module $(Symbol("V2Data_",replace(file,".jl"=>""))) end))
            Core.eval(m,:(const ClickerCalibration=$ClickerCalibration))
            Base.include(m,joinpath(@__DIR__,file))
        end
    end
end
