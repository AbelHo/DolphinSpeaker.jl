# T3: protocol-6 (marked-only, re-sealed) gated refits of the 2026-11-25 sessions (same jobs as the lead's constrained_v2/run_sessions.jl).
# julia --project=. --startup-file=no --threads=auto calibration_runs/clicker_20261125/constrained_v2_gated/run_sessions_gated.jl
include(joinpath(@__DIR__,"../../../src/clicker_calibration/ClickerCalibration.jl"));const C=ClickerCalibration
P="calibration_runs/clicker_20261125/prepare_v2";O="calibration_runs/clicker_20261125/constrained_v2_gated_r2"
prereg="calibration_runs/clicker_20260209/constrained_v2/preregistration_v6.json"
I="calibration_runs/intrinsics/A";S="src/clicker_calibration/calibrations"
jobs=[("On/A","A","$I/hs_eis/intrinsics.json",String[],nothing),
      ("Boost/A","A","$I/hs_boost/intrinsics.json",["$S/clicker_20260209_A_v2.json"],nothing),
      ("On/B","B","$I/hs_eis/intrinsics.json",["$S/clicker_20260209_B_v2.json"],"provisional_A_derived_lens_shape"),
      ("Boost/B","B","$I/hs_boost/intrinsics.json",String[],"provisional_A_derived_lens_shape")]
for (s,d,lens,tr,lab) in jobs
    out=joinpath(O,s);isdir(out) && (println("skip existing ",out);continue)
    t=time()
    try
        r=C.fit_constrained_v2_session(joinpath(P,s);device=d,out_dir=out,preregistration=prereg,lens_prior=lens,
            transfer_profiles=tr,fit_status_label=lab,event_gate=:primary)
        g=r["event_gate"];m=r["metrics"]
        println("DONE ",s," in ",round(time()-t;digits=1)," s: ",r["selected"]," EIS ",r["eis_convention"]," gate ",g["rule"]," pass ",g["n_pass"],"/",g["n_eligible"],
            " (train ",g["n_train_pass"],", held ",g["n_heldout_pass"],") held-out v2 ",round(m["heldout_reused_training_only"]["median_deg"];digits=2),
            " baseline ",round(m["heldout_d3_baseline"]["median_deg"];digits=2))
    catch e
        println("FAIL ",s,": ",sprint(showerror,e)[1:min(end,600)])
    end
end
