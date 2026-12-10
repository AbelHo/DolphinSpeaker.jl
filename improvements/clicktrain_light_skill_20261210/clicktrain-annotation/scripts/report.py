"""Write <out_dir>/notes.md: inputs, decisions, counts, method, what is least certain, warnings, how to redo.

Everything comes from files the other steps wrote (work/summary.json, work/profile.json, review/summary.json,
work/null_test.json if it exists, reading_*/README.md) and from re-validating the label files, so the notes match
the outputs. Rerun it after make_reading.py so the readings are listed.

Run:  python3 report.py --config <out_dir>/config.json
"""
import os, sys, json, glob, datetime
sys.dont_write_bytecode = True   # keep the skill folder free of __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_config, parser, work
from validate import validate

ARRIVAL = {"first": "the first consistently detected arrival (the direct path); louder later arrivals are `false echo`",
           "loudest": "requested: the loudest arrival. NOT what the scripts do (they keep the first); see "
                      "review/06_louder_later_arrivals for where the two differ"}


def jload(p):
    return json.load(open(p)) if os.path.isfile(p) else None


def pct(a, b):
    return f"{100 * a / b:.1f} %" if b else "-"


def main():
    cfg = load_config(parser(__doc__).parse_args().config)
    out = cfg["out_dir"]
    S = jload(work(cfg, "summary.json"))
    if S is None:
        sys.exit("work/summary.json is missing: run the pipeline (stage3) first")
    P = jload(work(cfg, "profile.json")) or {}
    V = jload(os.path.join(cfg["review_dir"], "summary.json")) or {}
    N = jload(work(cfg, "null_test.json"))
    ok, vmsg, _ = validate(cfg["labels_txt"], out, int(cfg["min_train_clicks"]))
    dec = cfg["decisions"]
    readings = sorted(glob.glob(os.path.join(out, "reading_*", "README.md")))
    n = S["detections"]
    L = []
    w = L.append
    w(f"# Click trains: notes\n")
    w(f"Made with the clicktrain-annotation skill (the \"light\" method) on {datetime.date.today().isoformat()}. "
      f"Validation: {'OK' if ok else 'FAILED'}: {vmsg}.\n")
    w("## Inputs\n")
    w(f"- Feature table: `{cfg['features_csv']}` ({n:,} detections"
      + (f" over {P['duration_s']:,} s, {P['rate_per_s']} per second" if P else "") + ")")
    w(f"- Detection label file: `{cfg['labels_txt']}` (its times are copied unchanged into the outputs)")
    w(f"- Recording facts used: {cfg['sample_rate_hz']} Hz; reference channel ch{cfg['ref_channel']}; TDOA channels "
      f"ch{cfg['tdoa_channels'][0]} and ch{cfg['tdoa_channels'][1]}; physical TDOA limit {cfg['max_tdoa_samples']} "
      f"samples; equilateral array: {'yes' if cfg['equilateral_array'] else 'no'}")
    w("- Audio: not used by the method (only the feature table).\n")
    w("## Decisions\n")
    w("| Question | Used |")
    w("|---|---|")
    w(f"| Which detection is the click | {ARRIVAL.get(dec.get('arrival', 'first'), dec.get('arrival'))} |")
    w(f"| Do burst pulses (intervals under 5 ms) count as trains | "
      f"{'yes' if dec.get('bursts_are_trains', True) else 'no: the default labels count them; the reading folder below has them as `false burst`'} |")
    w(f"| Minimum clicks per train | {S['min_train_clicks']} |")
    cc_dec = str(dec.get("close_copies", "both"))
    cc_txt = {"echo": "echo (the default labels; no other reading)",
              "train": "a second train: use the reading folder below (the default labels keep them as echo)",
              "both": "undecided: echo in the default labels, trains of their own in the reading folder below"}
    w(f"| A regular copy at a locked 0.3-1.5 ms lag | {cc_txt.get(cc_dec, cc_dec)} |")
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
    w(f"Trains by median interval: {bi['burst_under_5ms']['trains']:,} under 5 ms ({bi['burst_under_5ms']['clicks']:,} "
      f"clicks), {bi['regular_5_to_100ms']['trains']:,} at 5-100 ms ({bi['regular_5_to_100ms']['clicks']:,}), "
      f"{bi['slow_over_100ms']['trains']:,} above 100 ms ({bi['slow_over_100ms']['clicks']:,}). Median train length "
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
    w("1. **Chains.** Every pair of detections 1-250 ms apart gets a log-likelihood ratio \"same path vs chance\" from "
      "the TDOA change on both channels (weighted by xcorr), the level change, the change of the channel level "
      "pattern and of the band-spectrum shape. A dynamic programme adds a timing term per pair of consecutive "
      "intervals (one or two missed clicks allowed at a cost) against the local rate of detections at least as loud. "
      "The best chain is taken out and the search repeated.")
    w("2. **Slow pass.** The same search on the unchained detections for intervals of 30-500 ms.")
    w("3. **Clean-up.** Split a chain where both TDOAs jump together; join chains that continue each other.")
    w("4. **Echo families.** A chain whose clicks follow another chain's by a smoothly changing delay (up to 30 ms) "
      "is a delayed copy: the earlier path is the train if it accompanies at least half of the later path's clicks.")
    w(f"5. **Acceptance.** A train needs an echo family, direction support on half its links, a timing-evidence sum "
      f"of at least {S['accept_timing_threshold']}, or very even spacing, and at least {S['min_train_clicks']} clicks.")
    w("6. **Finish.** Fill missed clicks at the expected times from existing detections, drop second arrivals of one "
      "click, cut at gaps longer than 7 intervals, number trains by start time.\n")
    w("## Least sure about\n")
    cc, lo, ov = V.get("close_copies", {}), V.get("low_evidence_trains", {}), V.get("same_interval_overlaps", {})
    wp, mc, la = V.get("weak_pieces_near_trains", {}), V.get("missing_clicks", {}), V.get("louder_later_arrivals", {})
    w(f"- **Echo or second animal** (`review/01_close_copies`): {cc.get('trains', '?')} regular copies at a locked "
      f"0.3-1.5 ms lag from a train ({cc.get('after', '?')} behind it, {cc.get('before', '?')} ahead of it; "
      f"{cc.get('copy_clicks', '?'):,} detections) are labelled `false echo`/`multipath`. A listener "
      f"marked such copies as a second train in 4 of 12 test windows and doubted 2 of them; the requester should "
      f"decide (make_reading.py --copies-as-trains).")
    w(f"- **Trains on timing alone** (`review/02_low_evidence_trains`): {lo.get('trains', '?')} trains "
      f"({lo.get('clicks', '?'):,} clicks) have no direction or echo-family support, mostly short quiet pieces of "
      f"~2 ms bursts. Some may be echo paths or fragments of a neighbouring train.")
    w(f"- **Same-interval overlaps** (`review/03_same_interval_overlaps`): {ov.get('pairs', '?')} pairs of overlapping "
      f"trains share an interval ({ov.get('overlap_s', '?')} s; {ov.get('locked', '?')} with a locked lag, i.e. likely "
      f"unlinked echo copies; the rest drift, i.e. likely two animals).")
    w(f"- **Rejected pieces next to trains** (`review/04_weak_pieces_near_trains`): {wp.get('pieces', '?')} pieces "
      f"({wp.get('clicks', '?'):,} clicks) sit at a train's interval (or twice it) next to the train; weak bursts masked "
      f"by louder clicks of another animal end up here.")
    w(f"- **Clicks the detector missed** (`review/05_missing_clicks`): {mc.get('positions', '?'):,} expected positions "
      f"in {mc.get('trains', '?'):,} trains have no detection. The method cannot label clicks the detector did not "
      f"catch; a listener found 135 of 848 clicks without a detection in the test windows.")
    w(f"- **Arrival choice** (`review/06_louder_later_arrivals`): in {la.get('trains', '?')} trains a later arrival is "
      f"more than 6 dB louder than the kept first arrival. If the loudest arrival should be the click, labels move "
      f"inside those clusters; train count and timing stay almost the same.")
    w("- **Fragmentation.** One emitted train can be several numbered trains (pauses, dropouts longer than 6.5 "
      "intervals); a train can also continue on another path with one odd interval at the switch.\n")
    w("## Warnings for the next person\n")
    for x in P.get("warnings", []):
        w(f"- {x}")
    w("- The detector's minimum spacing merges arrivals closer than it; the reported peak then hops between them, "
      "which shows up as sub-millisecond jitter and sudden spectrum changes inside a steady train.")
    w("- A TDOA jump on one channel alone is usually a cross-correlation cycle slip, not a new direction.")
    w("- In dense passages a regular 20 ms train cannot be proven by timing alone; direction or an echo family carries "
      "those trains.\n")
    w("## Files and how to redo\n")
    w("- `clicktrains__audacity.txt` (one line per train), `impulses_relabeled__audacity.txt` (one line per detection, "
      "columns 1-2 copied from the label file)")
    w("- `review/`: listening lists for a human (Audacity label files) and `review/summary.md`")
    w("- `work/`: intermediate files, the input profile, counts, the pipeline log")
    here = os.path.dirname(os.path.abspath(__file__))
    w(f"- Redo: `bash {os.path.join(here, 'run_pipeline.sh')} {cfg['config_path']}` (deterministic: same inputs, "
      f"same labels)")
    with open(os.path.join(out, "notes.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(f"notes.md written ({len(L)} lines): {os.path.join(out, 'notes.md')}")


if __name__ == "__main__":
    main()
