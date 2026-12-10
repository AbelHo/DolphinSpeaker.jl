"""Write <out_dir>/notes.md: inputs, decisions, counts, method, what is least certain, warnings, how to redo.

Everything comes from files the other steps wrote (work/summary.json, work/profile.json, review/summary.json,
work/null_test.json if it exists, reading_*/README.md) and from re-validating the label files, so the notes match
the outputs. Rerun it after make_reading.py so the readings are listed.

Run:  python3 report.py --params <out_dir>/params.toml
"""
import os, sys, json, glob, datetime
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_params, parser, work
from validate import validate

ARRIVAL = {"first": "the first consistently detected arrival (the direct path); louder later arrivals are `false echo`",
           "loudest": "requested: the loudest arrival. NOT what the scripts do (they keep the first); see "
                      "review/06_louder_later_arrivals for where the two differ"}


def num(v):
    """a count with thousands separators, or ? when the review lists are missing"""
    return f"{v:,}" if isinstance(v, (int, float)) else "?"


def jload(p):
    return json.load(open(p)) if os.path.isfile(p) else None


def pct(a, b):
    return f"{100 * a / b:.1f} %" if b else "-"


def main():
    cfg = load_params(parser(__doc__).parse_args().params)
    out = cfg["inputs"]["out_dir"]
    S = jload(work(cfg, "summary.json"))
    if S is None:
        sys.exit("work/summary.json is missing: run the pipeline (stage3) first")
    P = jload(work(cfg, "profile.json")) or {}
    V = jload(os.path.join(cfg["review_dir"], "summary.json")) or {}
    N = jload(work(cfg, "null_test.json"))
    ok, vmsg, _ = validate(cfg["inputs"]["labels_txt"], out, int(cfg["species"]["min_train_clicks"]))
    dec = cfg["decisions"]
    readings = sorted(glob.glob(os.path.join(out, "reading_*", "README.md")))
    n = S["detections"]
    L = []
    w = L.append
    w(f"# Click trains: notes\n")
    w(f"Made with the clicktrain-annotation skill (the \"light\" method) on {datetime.date.today().isoformat()}. "
      f"Validation: {'OK' if ok else 'FAILED'}: {vmsg}.\n")
    w("## Inputs\n")
    w(f"- Feature table: `{cfg['inputs']['features_csv']}` ({n:,} detections"
      + (f" over {P['duration_s']:,} s, {P['rate_per_s']} per second" if P else "") + ")")
    w(f"- Detection label file: `{cfg['inputs']['labels_txt']}` (its times are copied unchanged into the outputs)")
    d = cfg["_d"]; A = cfg["array"]
    w(f"- Parameters: `{cfg['params_path']}` (preset `{cfg['preset']}`; every value used: `work/params_resolved.json`)")
    w(f"- Array: {d['N']} sensors, {A['sample_rate_hz']:g} Hz, sound speed {A['sound_speed_m_s']:g} m/s, reference "
      f"channel ch{d['ref']}, TDOA channels " + ", ".join(f"ch{c}" for c in d["tdoa_channels"]) + "; physical TDOA limits "
      + ", ".join(f"{m / d['tdoa_scale']:.1f}" for m in d["max_tdoa"]) + f" samples; plausibility check `{A['check']}`; "
      f"direction weight {d['direction_weight']:.2f} (baseline rank {d['baseline_rank']})")
    w(f"- Cue values: {d['cues_source']}; timing threshold: {d['timing_threshold_source']}")
    w("- Audio: not used by the method (only the feature table).\n")
    w("## Decisions\n")
    w("| Question | Used |")
    w("|---|---|")
    w(f"| Which detection is the click | {ARRIVAL.get(dec.get('arrival', 'first'), dec.get('arrival'))} |")
    c0, c1 = S["by_interval"]["limits_ms"]
    cl = cfg["review"]["copy_lag_ms"]
    w(f"| Do burst pulses (intervals under {c0:g} ms) count as trains | "
      f"{'yes' if dec.get('bursts_are_trains', True) else 'no: the default labels count them; the reading folder below has them as `false burst`'} |")
    w(f"| Minimum clicks per train | {S['min_train_clicks']} |")
    cc_dec = str(dec.get("close_copies", "both"))
    cc_txt = {"echo": "echo (the default labels; no other reading)",
              "train": "a second train: use the reading folder below (the default labels keep them as echo)",
              "both": "undecided: echo in the default labels, trains of their own in the reading folder below"}
    w(f"| A regular copy at a locked {cl[0]:g}-{cl[1]:g} ms lag | {cc_txt.get(cc_dec, cc_dec)} |")
    w(f"| Timing-evidence threshold for trains without direction support | {S['accept_timing_threshold']}"
      + (f" (null test recommends {N['recommended_threshold']})" if N else " (not re-tested on this recording)") + " |\n")
    w("## Result\n")
    w("| | count |")
    w("|---|---|")
    w(f"| trains (`clicktrains__audacity.txt`) | {S['trains']:,} |")
    w(f"| detections labelled `train_NNN` | {S['clicks_in_trains']:,} ({pct(S['clicks_in_trains'], n)}) |")
    for k, v in sorted(S["false_by_tag"].items(), key=lambda x: -x[1]):
        w(f"| `false {k}` | {v:,} |")
    w(f"| total detections | {n:,} |\n")
    bi = S["by_interval"]
    w(f"Trains by median interval: {bi['burst']['trains']:,} under {c0:g} ms ({bi['burst']['clicks']:,} "
      f"clicks), {bi['regular']['trains']:,} at {c0:g}-{c1:g} ms ({bi['regular']['clicks']:,}), "
      f"{bi['slow']['trains']:,} above {c1:g} ms ({bi['slow']['clicks']:,}). Median train length "
      f"{S['train_length']['median']:g} clicks, longest {S['train_length']['max']:,}. Accepted on: "
      + ", ".join(f"{k} {v:,}" for k, v in S["accept_reasons"].items()) + f". Missed clicks filled from existing "
      f"detections: {S['filled_clicks']:,}; second arrivals of one click dropped from trains: "
      f"{S['duplicate_arrivals_dropped']:,}.\n")
    if readings:
        w("Other readings delivered (same detections, different decisions):\n")
        for r in readings:
            txt = open(r).read().strip().split("\n")
            w(f"- `{os.path.relpath(os.path.dirname(r), out)}/`: " + " ".join(l.lstrip('- ') for l in txt[2:] if l.strip()
                                                                       and not l.startswith("Validation")))
        w("")
    w("## Method\n")
    w("Scripted, deterministic (the \"light\" method; details in the skill's references/method.md):")
    ci, si, ed = cfg["species"]["click_interval_ms"], cfg["species"]["slow_interval_ms"], cfg["environment"]["echo_delay_ms"]
    w(f"1. **Chains.** Every pair of detections {ci[0]:g}-{ci[1]:g} ms apart gets a log-likelihood ratio \"same path vs "
      "chance\" from the TDOA change on every TDOA channel (weighted by xcorr), the level change, the change of the channel level "
      "pattern and of the band-spectrum shape. A dynamic programme adds a timing term per pair of consecutive "
      "intervals (one or two missed clicks allowed at a cost) against the local rate of detections at least as loud. "
      "The best chain is taken out and the search repeated.")
    w(f"2. **Slow pass.** The same search on the unchained detections for intervals of {si[0]:g}-{si[1]:g} ms"
      + ("." if cfg["species"]["slow_pass"] else " (switched off for this job)."))
    w("3. **Clean-up.** Split a chain where the TDOAs jump together on several channels; join chains that continue each other.")
    w(f"4. **Echo families.** A chain whose clicks follow another chain's by a smoothly changing delay (up to {ed[1]:g} ms) "
      "is a delayed copy: the earlier path is the train if it accompanies at least half of the later path's clicks.")
    w(f"5. **Acceptance.** A train needs an echo family, direction support on half its links, a timing-evidence sum "
      f"of at least {S['accept_timing_threshold']}, or very even spacing, and at least {S['min_train_clicks']} clicks.")
    w("6. **Finish.** Fill missed clicks at the expected times from existing detections, drop second arrivals of one "
      f"click, cut at gaps longer than {cfg['finishing']['cut_gap_ici']:g} intervals, number trains by start time.\n")
    w("## Least sure about\n")
    cc, lo, ov = V.get("close_copies", {}), V.get("low_evidence_trains", {}), V.get("same_interval_overlaps", {})
    wp, mc, la = V.get("weak_pieces_near_trains", {}), V.get("missing_clicks", {}), V.get("louder_later_arrivals", {})
    w(f"- **Echo or second animal** (`review/01_close_copies`): {cc.get('trains', '?')} regular copies at a locked "
      f"{cl[0]:g}-{cl[1]:g} ms lag from a train ({cc.get('after', '?')} behind it, {cc.get('before', '?')} ahead of it; "
      f"{num(cc.get('copy_clicks'))} detections) are labelled `false echo`/`multipath`. On the recording the method "
      f"was built on, a listener marked such copies as a second train in 4 of 12 test windows and doubted 2 of them; "
      f"the requester should decide (make_reading.py --copies-as-trains).")
    w(f"- **Trains on timing alone** (`review/02_low_evidence_trains`): {lo.get('trains', '?')} trains "
      f"({num(lo.get('clicks'))} clicks) have no direction or echo-family support (on the recording the method was "
      f"built on, mostly short quiet pieces of ~2 ms bursts). Some may be echo paths or fragments of a neighbouring "
      f"train.")
    w(f"- **Same-interval overlaps** (`review/03_same_interval_overlaps`): {ov.get('pairs', '?')} pairs of overlapping "
      f"trains share an interval ({ov.get('overlap_s', '?')} s; {ov.get('locked', '?')} with a locked lag, i.e. likely "
      f"unlinked echo copies; the rest drift, i.e. likely two animals).")
    w(f"- **Rejected pieces next to trains** (`review/04_weak_pieces_near_trains`): {wp.get('pieces', '?')} pieces "
      f"({num(wp.get('clicks'))} clicks) sit at a train's interval (or twice it) next to the train; weak bursts masked "
      f"by louder clicks of another animal end up here.")
    w(f"- **Clicks the detector missed** (`review/05_missing_clicks`): {num(mc.get('positions'))} expected positions "
      f"in {num(mc.get('trains'))} trains have no detection. The method cannot label clicks the detector did not "
      f"catch (on the recording the method was built on, a listener found 135 of 848 clicks without a detection).")
    w(f"- **Arrival choice** (`review/06_louder_later_arrivals`): in {la.get('trains', '?')} trains a later arrival is "
      f"more than {cfg['review']['copy_max_level_gain_db']:g} dB louder than the kept first arrival. If the loudest arrival should be the click, labels move "
      f"inside those clusters; train count and timing stay almost the same.")
    w("- **Fragmentation.** One emitted train can be several numbered trains (pauses, dropouts longer than "
      f"{cfg['cleanup']['merge_max_gap_ici']:g} intervals); a train can also continue on another path with one odd interval at the switch.\n")
    w("## Warnings for the next person\n")
    for x in P.get("warnings", []):
        w(f"- {x}")
    w("- The detector's minimum spacing merges arrivals closer than it; the reported peak then hops between them, "
      "which shows up as sub-millisecond jitter and sudden spectrum changes inside a steady train.")
    w("- A TDOA jump on one channel alone is usually a cross-correlation cycle slip, not a new direction.")
    if d["cues_source"].startswith("fallback"):
        w("- The cue values were not calibrated on this recording (fallback values scaled to the array); run "
          "calibrate.py, or treat the direction/level evidence as approximate.")
    if d["cues_source"].startswith("calibrated"):
        g = (jload(os.path.join(cfg["work_dir"], "calibration.json")) or {}).get("diagnostics", {})
        if g.get("fallback"):
            w("- Calibration: these cues kept their preset values (too few or contaminated anchors): "
              + ", ".join(sorted(g["fallback"])) + " (work/calibration.md).")
        if g.get("clipped"):
            w("- Calibration: these fitted values hit their bounds and were clipped: " + "; ".join(g["clipped"])
              + " (work/calibration.md).")
    if d["timing_threshold_source"].startswith("fallback"):
        w("- The timing threshold was not tested on this recording (null test not run).")
    w("- In dense passages a regular 20 ms train cannot be proven by timing alone; direction or an echo family carries "
      "those trains.\n")
    w("## Files and how to redo\n")
    w("- `clicktrains__audacity.txt` (one line per train), `impulses_relabeled__audacity.txt` (one line per detection, "
      "columns 1-2 copied from the label file)")
    w("- `review/`: listening lists for a human (Audacity label files) and `review/summary.md`")
    w("- `work/`: intermediate files, the input profile, counts, the pipeline log")
    here = os.path.dirname(os.path.abspath(__file__))
    w(f"- Redo: `bash {os.path.join(here, 'run_pipeline.sh')} {cfg['params_path']}` (deterministic: same inputs, "
      f"same labels)")
    with open(os.path.join(out, "notes.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(f"notes.md written ({len(L)} lines): {os.path.join(out, 'notes.md')}")


if __name__ == "__main__":
    main()
