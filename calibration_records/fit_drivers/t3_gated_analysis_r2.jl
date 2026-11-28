# T3 protocol-5 report: gated vs ungated, f vs checkerboard, rotation agreement, transfer, the
# 2026-02-09 closure-only re-score and the medium-rule cost. Descriptive; no selection.
# r2: re-sealed sessions (protocol 6), compared with the pre-reseal gated fits and the ungated v4 fits.
# julia --project=. --startup-file=no --threads=auto calibration_runs/clicker_20261125/constrained_v2_gated_r2/t3_gated_analysis_r2.jl
using Statistics, LinearAlgebra, CSV, DataFrames
include(joinpath(@__DIR__,"../../../src/clicker_calibration/ClickerCalibration.jl"));const C=ClickerCalibration
root=abspath(joinpath(@__DIR__,"../../.."));P5=C.read_json(joinpath(root,"calibration_runs/clicker_20260209/constrained_v2/preregistration_v6.json"))["protocol"]
S=C._cf_settings(P5);gate_spec=P5["event_gate"]
prep=joinpath(root,"calibration_runs/clicker_20261125/prepare_v2");gated_dir=joinpath(root,"calibration_runs/clicker_20261125/constrained_v2_gated_r2");pre_dir=joinpath(root,"calibration_runs/clicker_20261125/constrained_v2_gated")
ungated_dir=joinpath(root,"calibration_runs/clicker_20261125/constrained_v2");I=joinpath(root,"calibration_runs/intrinsics/A")
priors=Dict("On"=>joinpath(I,"hs_eis/intrinsics.json"),"Boost"=>joinpath(I,"hs_boost/intrinsics.json"))
out=Dict{String,Any}();io=IOBuffer()
fmt(x;d=2)=C._cf_fmt(x;digits=d)
row(label,s)="| $label | $(s["n_eligible"]) | $(fmt(s["median_deg"])) | $(fmt(s["p90_deg"])) | $(fmt(s["pct_within_5_deg"];d=1)) | $(fmt(s["coverage"];d=2)) |"
println(io,"# Protocol 6: gated refits of the re-sealed sessions (T3, r2)\n")
println(io,"Angles in deg through each fit's own training-only lens; held-out = split.json blocks floor(t/30)%5==4.\n")
rot=Dict{String,Matrix{Float64}}();focal=Any[]
for session in ("On","Boost"),device in ("A","B")
    s="$session/$device";dir=joinpath(prep,s);L=C._cf_session_load(dir);ev=L.input.events;W,H=L.input.width,L.input.height
    obs=Dict(m=>C._cf_observations(L.methods[m],ev,S.c) for m in ("gcc","srp"))
    g=C._cf_event_gate_mask(dir,ev,obs["gcc"].event_row,obs["gcc"].event_id,device,gate_spec)
    held=L.heldout;held_gated=[i for i in held if g.pass[i]]
    fits=Dict{String,Any}()
    for (label,d) in (("gated fit",gated_dir),("pre-reseal gated fit",pre_dir),("ungated fit (v4)",ungated_dir))
        sel=C.read_json(joinpath(d,s,"selection.json"));f=C._cf_fit_from_dict(sel["full_training_fit"])
        get(sel,"eis_selected_convention","none")=="none" || error("analysis assumes EIS none ($s $label)")
        fits[label]=(fit=f,method=sel["selected_estimator"],model=sel["selected_model"])
    end
    tab=Dict{String,Any}()
    println(io,"## $s (gate: $(g.rule); $(count(g.pass))/$(length(g.pass)) eligible pass; held-out $(length(held_gated))/$(length(held)))\n")
    println(io,"| fit / held-out events | n | median | p90 | ≤5° % | coverage |\n|---|---:|---:|---:|---:|---:|")
    for (label,f) in fits, (hl,idx) in (("gated held-out",held_gated),("all held-out",held))
        o=C._cf_take(obs[f.method],idx);sm=C._cf_common(C._cf_fit_pixels(f.fit,o),o.x,o.y,f.fit.lens,W,H).summary
        tab["$label | $hl"]=sm;println(io,row("$label $(f.model)/$(f.method) · $hl",sm))
    end
    ref=fits["gated fit"].fit.lens
    for (hl,idx) in (("gated held-out",held_gated),("all held-out",held))
        o=C._cf_take(obs["gcc"],idx);sm=C._cf_common(C._cf_baseline_pixels(o,W,H),o.x,o.y,ref,W,H).summary
        tab["D3 baseline (gcc) | $hl"]=sm;println(io,row("D3 baseline (gcc) · $hl",sm))
    end
    println(io)
    # f vs checkerboard: diagnostic M1 on all gated events, both estimators (selection unchanged).
    base=C._cf_lens_prior_from_intrinsics(priors[session];width=W,height=H);bounds=C._cf_focal_bounds(base,W,H,S.hfov_bounds)
    for m in ("gcc","srp")
        o=C._cf_take(obs[m],findall(g.pass));f1=C._cf_fit_model(o,"M1",base,W,H,S;log_bounds=bounds)
        o2=obs[m];f2=C._cf_fit_model(o2,"M1",base,W,H,S;log_bounds=bounds)
        push!(focal,Dict("session"=>s,"estimator"=>m,"checkerboard_inner_f"=>C._cf_lens_focal(base),
            "gated_M1_f"=>C._cf_lens_focal(f1.lens),"gated_ratio"=>C._cf_lens_focal(f1.lens)/C._cf_lens_focal(base),"gated_n"=>length(o.x),
            "ungated_M1_f"=>C._cf_lens_focal(f2.lens),"ungated_ratio"=>C._cf_lens_focal(f2.lens)/C._cf_lens_focal(base),
            "gated_at_bound"=>f1.at_lower || f1.at_upper))
    end
    prof=C.read_json(joinpath(gated_dir,s,"calibration_v2.json"));rot["Nov-$session/$device"]=C._pf_matrix(prof["rotation_array_to_camera"])
    rep=C.read_json(joinpath(gated_dir,s,"report.json"))
    out[s]=Dict("gate"=>Dict("rule"=>g.rule,"n_pass"=>count(g.pass),"n_eligible"=>length(g.pass),"n_fail_match"=>count(.!g.pass_match),
        "n_fail_closure"=>count(.!g.pass_closure),"n_heldout_pass"=>length(held_gated),"n_heldout"=>length(held)),
        "heldout_tables"=>tab,"transfer"=>rep["metrics"]["transfer"],"gated_selected"=>rep["selected"])
end
# 2026-02-09 profiles: rotations, and closure-only re-score of their training-only held-out predictions.
feb=joinpath(root,"calibration_runs/clicker_20260209")
println(io,"## 2026-02-09 v2 profiles re-scored on closure-gated held-out events (no partner rig; no refit)\n")
println(io,"| device / model / held-out events | n | median | p90 | ≤5° % | coverage |\n|---|---:|---:|---:|---:|---:|")
for (device,input) in (("A",joinpath(feb,"20261030_v2_fit/A")),("B",joinpath(feb,"20261030_v2/B")))
    b=C._cf_binding(input,joinpath(root,"src/clicker_calibration/calibrations/clicker_20260209_$(device).json"));L=C._mr_load(b.output_dir,b)
    W,H=L.input.width,L.input.height;fin=joinpath(feb,"constrained_v2/final_t2",device)
    sel=C.read_json(joinpath(fin,"selection.json"));f=C._cf_fit_from_dict(sel["full_training_fit"]);m=sel["selected_estimator"]
    o=C._cf_observations(L.methods[m],L.input.events,S.c);v1m=string(b.v1["method"]);o1=C._cf_observations(L.methods[v1m],L.input.events,S.c)
    gm=C._cf_event_gate_mask(joinpath(fin,"no_partner"),L.input.events,o.event_row,o.event_id,device,gate_spec)   # no match file -> closure-only
    hg=[i for i in L.heldout if gm.pass[i]];v1eval=b.v1_evaluation["evaluation_calibration"];res=Dict{String,Any}("rule"=>gm.rule)
    for (hl,idx) in (("closure-gated held-out",hg),("all held-out",L.heldout))
        a=C._cf_take(o,idx);a1=C._cf_take(o1,idx)
        cmp=C._cf_compare(f,a,v1eval,a1,W,H)
        for (k,lab) in (("v2","v2 $(sel["selected_model"])/$m"),("v1","v1 eval ($v1m)"),("d3_baseline","D3 baseline ($v1m)"))
            res["$k | $hl"]=cmp.summary[k];println(io,row("$device $lab · $hl",cmp.summary[k]))
        end
    end
    out["2026-02-09/$device"]=res
    rot["Feb/$device"]=C._pf_matrix(C.read_json(joinpath(fin,"calibration_v2_candidate.json"))["rotation_array_to_camera"])
end
println(io)
ang(a,b)=rad2deg(C._cf_rotation_distance(rot[a],rot[b]))
pairs=[("Feb/A","Nov-On/A"),("Feb/A","Nov-Boost/A"),("Nov-On/A","Nov-Boost/A"),("Feb/B","Nov-On/B"),("Feb/B","Nov-Boost/B"),("Nov-On/B","Nov-Boost/B"),
    ("Feb/A","Feb/B"),("Nov-On/A","Nov-On/B"),("Nov-Boost/A","Nov-Boost/B")]
out["rotation_agreement_deg"]=Dict("$a vs $b"=>ang(a,b) for (a,b) in pairs)
out["rotation_euler_deg"]=Dict(k=>rad2deg.(C._cf_euler_xyz(v)) for (k,v) in rot)
println(io,"## Rotation agreement (rotation_array_to_camera, deg)\n\n| pair | angle |\n|---|---:|")
for (a,b) in pairs; println(io,"| $a vs $b | $(fmt(ang(a,b))) |"); end
println(io,"\nEuler xyz (deg): ",join(["$k $(round.(rad2deg.(C._cf_euler_xyz(v));digits=2))" for (k,v) in sort(collect(rot);by=first)],"; "),"\n")
out["focal_vs_checkerboard"]=focal
println(io,"## Fitted inner f vs checkerboard (diagnostic M1 on all events of the population)\n\n| session | est | checkerboard f | gated M1 f (ratio, n) | ungated M1 f (ratio) |\n|---|---|---:|---:|---:|")
for x in focal
    println(io,"| $(x["session"]) | $(x["estimator"]) | $(fmt(x["checkerboard_inner_f"];d=1)) | $(fmt(x["gated_M1_f"];d=1)) ($(fmt(x["gated_ratio"];d=3)), $(x["gated_n"])$(x["gated_at_bound"] ? ", at bound" : "")) | $(fmt(x["ungated_M1_f"];d=1)) ($(fmt(x["ungated_ratio"];d=3))) |")
end
println(io,"\n## Transfer tests (no refit)\n")
for s in ("Boost/A","On/B"), t in out[s]["transfer"]
    h=t["heldout_ref_v2_training_lens"];a=t["all_eligible_ref_v2_deploy_lens"]
    println(io,"- $s ← $(basename(t["profile"])): rotation vs this session $(fmt(t["rotation_vs_this_session_deg"])) deg; gated held-out median $(fmt(h["median_deg"])) (n $(h["n_eligible"])), all gated eligible median $(fmt(a["median_deg"])) (n $(a["n_eligible"]))")
end
# Label policy (protocol 6): eligible and gate-passing events gained by the re-seal.
println(io,"\n## Events gained by the marked-only label policy (re-seal)\n\n| session | eligible pre / r2 | gate pass pre / r2 | held-out pass pre / r2 |\n|---|---:|---:|---:|")
gains=Dict{String,Any}()
for session in ("On","Boost"),device in ("A","B")
    s="$session/$device";a=C.read_json(joinpath(pre_dir,s,"selection.json"))["event_gate"];b=C.read_json(joinpath(gated_dir,s,"selection.json"))["event_gate"]
    gains[s]=Dict("pre"=>a,"r2"=>b)
    println(io,"| $s | $(a["n_eligible"]) / $(b["n_eligible"]) | $(a["n_pass"]) / $(b["n_pass"]) | $(a["n_heldout_pass"]) / $(b["n_heldout_pass"]) |")
end
out["label_policy_gains"]=gains
mkpath(joinpath(gated_dir,"analysis"));C.write_json(joinpath(gated_dir,"analysis","t3_gated_analysis.json"),out)
write(joinpath(gated_dir,"analysis","t3_gated_analysis.md"),String(take!(io)))
println(read(joinpath(gated_dir,"analysis","t3_gated_analysis.md"),String))
