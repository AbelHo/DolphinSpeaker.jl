# NaN-safe detection-pixel CSV (write_valid_detection_pixels): statuses, kept rows, edge cases.
#   julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_v2_detection_pixels.jl
using Test, CSV, DataFrames
include(joinpath(@__DIR__,"v2_common.jl"))
include(joinpath(V2_REPO_ROOT,"src","detection_pixels_valid.jl"))

const HEADER="frame,px,py,radius,r,g,b,a,shape\n"
row(frame,px,py)="$frame,$px,$py,20,1,0,0,0.5,circle\n"

@testset "write_valid_detection_pixels" begin
    v2_scratch() do dir
        csv(name,rows)=(path=joinpath(dir,name);write(path,HEADER*join(rows));path)
        @testset "statuses; outside rows kept, never clamped" begin
            path=csv("detection_pixels.csv",[row(10,100.0,200.0),row(11,"NaN",200.0),row(12,5000.0,200.0),
                row(13,-1.0,10.0),row("NaN",1.0,1.0),row(14,"Inf",3.0),row(15,2704.0,1520.0),row(16,"",5.0)])
            r=write_valid_detection_pixels(path;imsize=(1520,2704))
            @test (r.n_input,r.n_written,r.n_ok,r.n_outside_image,r.n_nonfinite)==(8,4,2,2,4)
            @test r.out_path==joinpath(dir,"detection_pixels_valid.csv") && r.status_path==joinpath(dir,"detection_pixels_status.csv")
            status=CSV.read(r.status_path,DataFrame)
            @test status.row==1:8
            @test status.status==["ok","nonfinite","outside_image","outside_image","nonfinite","nonfinite","ok","nonfinite"]
            valid=CSV.read(r.out_path,DataFrame)
            @test valid.frame==[10,12,13,15] && valid.px==[100.0,5000.0,-1.0,2704.0]
            @test names(valid)==split(strip(HEADER),",")
        end
        @testset "all non-finite and header-only inputs" begin
            r=write_valid_detection_pixels(csv("allnan.csv",[row(1,"NaN","NaN"),row("NaN","NaN","NaN")]);imsize=(1520,2704))
            @test (r.n_input,r.n_written,r.n_nonfinite)==(2,0,2) && nrow(CSV.read(r.out_path,DataFrame))==0
            r=write_valid_detection_pixels(csv("header.csv",String[]);imsize=(1520,2704))
            @test (r.n_input,r.n_written)==(0,0) && isfile(r.out_path) && isfile(r.status_path)
        end
        @testset "missing column is refused" begin
            path=joinpath(dir,"bad.csv");write(path,"frame,px\n1,2\n")
            @test_throws ArgumentError write_valid_detection_pixels(path;imsize=(1520,2704))
        end
    end
end
