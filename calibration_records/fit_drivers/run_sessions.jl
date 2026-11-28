include(joinpath(@__DIR__, "../../../src/clicker_calibration/ClickerCalibration.jl")); C = ClickerCalibration
P = "calibration_runs/clicker_20261125/prepare_v2"; O = "calibration_runs/clicker_20261125/constrained_v2"
prereg = "calibration_runs/clicker_20260209/constrained_v2/preregistration_v4.json"
I = "calibration_runs/intrinsics/A"; S = "src/clicker_calibration/calibrations"
jobs = [  # (session, device, lens prior, transfer profiles, status label)
    ("On/A",    "A", "$I/hs_eis/intrinsics.json",   String[],                       nothing),
    ("Boost/A", "A", "$I/hs_boost/intrinsics.json", ["$S/clicker_20260209_A_v2.json"], nothing),
    ("On/B",    "B", "$I/hs_eis/intrinsics.json",   ["$S/clicker_20260209_B_v2.json"], "provisional_A_derived_lens_shape"),
    ("Boost/B", "B", "$I/hs_boost/intrinsics.json", String[],                       "provisional_A_derived_lens_shape"),
]
for (s, d, lens, tr, lab) in jobs
    out = joinpath(O, s)
    isdir(out) && (println("skip existing ", out); continue)
    t = time()
    try
        C.fit_constrained_v2_session(joinpath(P, s); device=d, out_dir=out, preregistration=prereg,
            lens_prior=lens, transfer_profiles=tr, fit_status_label=lab)
        println("DONE ", s, " in ", round(time() - t; digits=1), " s")
    catch e
        println("FAIL ", s, ": ", sprint(showerror, e)[1:min(end, 600)])
    end
end
