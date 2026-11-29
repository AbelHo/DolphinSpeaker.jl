# Rough clicker positions for the pre-check, from an installed ("previous") v2 profile.
# Used only by the prepare_v2 adapter in tools/calibrate_rig_reports.py.
#
#   julia --project=. --startup-file=no tools/calibrate_rig_reports_rough.jl IN.csv OUT.csv
#
# IN.csv : key,profile,d1,d2,d3,fs   (profile = path of a schema-2.0 profile; delays in samples, d3 = reference)
# OUT.csv: key,x,y,status            (original-video pixels, x right / y down; status as project_tdoas)

include(joinpath(@__DIR__, "..", "src", "clicker_calibration", "ClickerCalibration.jl"))
using .ClickerCalibration: load_calibration_2, project_tdoas
using CSV, DataFrames

function main(input, output)
    rows = CSV.read(input, DataFrame; types=Dict(:key => String, :profile => String))
    cache = Dict{String,Any}()
    out = DataFrame(key=String[], x=Float64[], y=Float64[], status=String[])
    for r in eachrow(rows)
        cal = get!(() -> load_calibration_2(r.profile), cache, r.profile)
        delays = [coalesce(r.d1, NaN), coalesce(r.d2, NaN), coalesce(r.d3, NaN)]
        record = project_tdoas(cal, Float64.(delays); fs=Float64(r.fs))
        push!(out, (r.key, record.x, record.y, record.status))
    end
    CSV.write(output, out)
end

length(ARGS) == 2 || error("usage: calibrate_rig_reports_rough.jl IN.csv OUT.csv")
main(ARGS[1], ARGS[2])
