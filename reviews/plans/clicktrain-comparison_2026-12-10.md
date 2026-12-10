# Click-train annotation comparison: spec

Status: **draft, revised after the user's answers on 2026-12-10**; not yet sent to anyone. Written by clicktrain-lead1
(Claude Opus). Executed by clicktrain-lead1 and clicktrain-lead2 (Claude Sonnet) as set out in section 9.

## 0. Decisions already made by the user

- Compare only the five **accepted** runs: A, C, D, E and light. B (not accepted), G, i, j (file check only), F
  (incomplete), h and eyes (not run) are left out; REPORT.md says so in one short note, with the reason for each.
- Ground truth: after the first pass, the user labels a **ranked** list of listening windows in their own tool
  (`/home/spin/Documents/GitHub/util_many/audio_annotatorv2.html`), from the top, for about one hour. The study then
  scores the runs on however many windows were labelled.
- Deliverables: `REPORT.md` with charts, statistics and worked example cases; a merged guideline; consensus and
  disputed label files; everything in one folder `manual_click_comparison/` in the data folder, including the moved
  `manual_click.md` and `manual_click.csv`; the code committed on `dev2`. An interactive HTML page only if it turns out
  to be clearly useful (not planned).
- Work split (section 9): lead1 writes the core engine; lead2 does everything around it, in parallel.
- Eszter's labels (section 5) are an initial, rough gauge only: not ground truth, not used to train or tune anything,
  not used in the listening-window ranking, and no conclusion depends on them.

## 1. Questions the study answers

1. How much do the five annotations agree, at three levels: (a) is there a train click here, (b) which detection is
   the click, (c) which clicks belong to the same train?
2. Where do they disagree (loudness, interval class, parts of the recording), and why (echo vs burst, weak trains,
   splits and merges, two animals)?
3. What does a majority (consensus) annotation look like, and how far is each run from it?
4. Which run is closest to the user's labels on the listening windows (section 6)? Eszter's labels (section 5) give
   only a first, rough gauge.
5. What should the next annotator, human or automatic, do and avoid (merged guideline)?

## 2. Inputs (read only)

Data folder `D = /media/spin/anas2/data/calf/upload/results/tmp_20261007/Two-way_2males_06_10_2025/New_device_short`.

| Run | Folder in D | Model | Access | Trains | Detections in trains |
|---|---|---|---|---|---|
| A | `manual_clicktrains_20261108` | Opus | plots + audio | 726 | 49,471 |
| C | `manual_clicktrains_20261108_c` | Sonnet | plots + audio | 1,689 | 57,300 |
| D | `manual_clicktrains_20261108_d` | Sonnet | CSV + plots | 2,075 | 68,527 |
| E | `manual_clicktrains_20261108_e` | Opus | CSV + plots | 768 | 51,448 |
| light | `manual_clicktrains_20261112_light` | Fable | CSV, own algorithm | 1,204 | 59,774 |

- Per run: `impulses_relabeled__audacity.txt` (135,200 lines; column 3 = `train_NNN` or `false[ tag]`) and
  `clicktrains__audacity.txt`. Detection times: column 1 of `D/combined_impulse__audacity.txt` (same line order).
- Features: `D/combined_impulse__audacity__features.csv` (`pp_db`, `centroid_khz`, `tdoa_ch3_smp`, `xcorr_ch3`,
  `tdoa_ch4_smp`, `xcorr_ch4`, `bout_id`, `ici_prev_ms`, ...).
- Audio (for figures only): `D/combined__251006_001_0001.WAV_251006_001_0002.WAV_251006_001_0003.WAV.WAV` (RF64,
  192 kHz, 5 ch; hydrophones ch3-5, detector ran on ch5). Read short windows with `soundfile`.
- Rough human gauge: `D/manual/manual_eszter_251006.txt_edited.txt` (section 5). Use the `_edited` copy: it is the
  original shifted by +5.298 s (the sync delay) onto the audio time base (checked: train clicks fall inside her
  vocal segments at 131 /s at +5.3 s against 35-57 /s at other offsets; 85 % of her segments contain train clicks).
- Each run's `LESSONS.md` (A, C, D, E, light) for the guideline.

## 3. Ground rules

- Never write into a run folder. Record the md5 of every run's two label files before and after; they must not change.
- Python 3 base env (numpy, pandas, matplotlib, soundfile). `scipy.signal` is broken there: do not use scipy.
  Spectrograms with `matplotlib.mlab.specgram` or numpy FFT.
- Code in the repo: `tools/clicktrain_compare/` (parameters in `config.json`; one `run_all.sh` that rebuilds every
  table, label file and chart from the inputs, deterministic, fixed seeds). Outputs in `D/manual_click_comparison/`.
- Run stage scripts through `tools/clicktrain_agent_template/tools/run_logged.sh` so failures land in
  `docs/error.log`. If the drive returns Input/output errors, stop and report; do not move work elsewhere.
- No new agents. lead2 runs `/compact` before starting (it is far past 300k context) and works from this file.

## 4. Comparison methods

### 4.1 Train clicks and local interval

A run's **train clicks** are the detections it labels `train_*`. For a train click c, its **local interval**
ℓ(c) = the smaller of the gaps to the previous and next click of the same train (one neighbour: that gap).

### 4.2 Pairwise click matching (runs X, Y)

- A pair (x, y) is a candidate if |t_x − t_y| ≤ τ(x, y) = min(T_MAX, 0.5 · min(ℓ(x), ℓ(y))). Main T_MAX = 6 ms
  (covers the 2-6 ms path offsets the runs reported); sensitivity T_MAX = 1 and 3 ms.
- One-to-one: sort candidates by |Δt| (ties: same detection first, then earlier time), accept a pair if both are free.
- Metrics: matched / |X| (P), matched / |Y| (R), F1; share of matches that are the **same detection**; histogram of
  signed Δt = t_y − t_x (arrival choice). Also a **strict** detection-level Cohen's kappa (train vs false, no
  tolerance), to show how much the tolerance matters.
- Pilot values to reproduce (T_MAX 6 ms): A vs E P 0.836, R 0.804, F1 0.819, same detection 0.929; A vs light
  P 0.923, R 0.764, F1 0.836, same detection 0.897.

### 4.3 Links (same train or not)

- X's **links** are the consecutive click pairs inside each X train.
- A link (a, b) is **supported** by Y if both a and b are matched in Y and their partners are in the same Y train;
  **split** if both are matched but in different Y trains; **undecided** if either is unmatched.
- Link agreement X→Y = supported / (supported + split). Report both directions and their mean.

### 4.4 Train matching

For each X train: shared clicks with every Y train (through matches); best-match Jaccard = shared / (|x| + |y| −
shared); **split count** = Y trains holding ≥ max(3 clicks, 10 %) of it; the reverse gives merges. A train with best
Jaccard < 0.1 is "found only by X".

### 4.5 Union events and consensus

- Build a graph over all train clicks of the five runs, with an edge for every matched pair from all ten pairwise
  matchings. Each connected component is an **event**. If a component holds more than one click of the same run,
  split it: the run with the most clicks in the component supplies anchors, every other click joins its nearest
  anchor in time, and each anchor group is an event.
- votes(e) = number of distinct runs in the event (1-5). Representative detection = the detection most members chose
  (tie: closest to the members' median time).
- **Consensus click**: votes ≥ 3. **Consensus link** between two consensus events that are adjacent in at least one
  run's train: s = runs with both events in the same train, d = runs with both in different trains; keep if s > d and
  s ≥ 2. **Consensus trains** = connected components of kept links with ≥ 5 events; numbered by start time.
- Write the consensus as a sixth labelling in the runs' own format (representative detections get `train_NNN`,
  everything else `false`), so it passes `check_outputs.py` and can be compared like a run.
- **Disputed events**: votes 1-4; strong disputes: votes 2 or 3. Disputed links: s > 0 and d > 0.

### 4.6 Stratification and uncertainty

- Interval class of an event: median ℓ over its members: < 2, 2-5, 5-20, 20-100, > 100 ms. Level: `pp_db` of the
  representative detection, bins < −80, −80…−70, −70…−60, ≥ −60 dB. Also per bout and along time.
- Map false tags to common groups for the secondary tag comparison: echo-like {echo, multipath, reverb}, noise-like
  {noise, clutter, tonal}, isolated-like {isolated, weak}, untagged.
- 95 % intervals by bootstrap over bouts (1,000 resamples, seed 0). No significance tests: five annotators with
  confounded model, access and review depth do not support causal claims; method differences are reported as
  observations.

## 5. Initial gauge: Eszter's labels

- 193 labels, 305-1494 s after the shift, by a person (Eszter) who names the animal (Ginger, Ginsan, both), the call
  type (clicks / click train, burst, whistle, mouthing, down, up) and certainty (medium, uncertain, unreliable, "?").
  She worked against the video timing and audio channel 1 (the mixdown, not a hydrophone), so her boundaries are coarse,
  and she missed many calls. Use them **only as an initial, rough gauge** (section 0).
- Codes (from the user): **OD** = known from the Old Device recording (not device A or B); **ND** = New Device
  (usually device A, sometimes B); **not marked** = the video overlay marked no pixel for the source, but the sound is
  in the hydrophone recording.
- Parse into `eszter_segments.csv`: start, end, raw label, animal {Ginger, Ginsan, Both, unknown}, type {clicks,
  burst, whistle, mixed, none}, certainty {normal, medium, low}, device {OD, ND, both, blank}, overlay_marked {no,
  blank}, is_note (non-call notes such as "Acoustic in", "Recall", "Adjusting the acoustic device", "Toys in",
  "Device in"). lead1 approves the mapping table before it is used.
- Gauge, for each run and the consensus, over her click and burst segments with normal or medium certainty, using only
  her positives, with a ±0.5 s margin (sensitivity 0.25 and 1 s), reported separately for ND / "not marked" segments
  (heard on this device) and OD segments:
  - segment recall: share of segments holding ≥ 3 of the run's train clicks;
  - type: the run's within-segment median interval by her type (clicks vs burst), descriptive only;
  - cross-animal merges: trains with clicks inside both a Ginger-only and a Ginsan-only segment, as a rough check.
- Report it as one short "initial gauge" section with figure 9 and these caveats.

## 6. Listening set for the user

### 6.1 Candidate windows and categories

- Slide a 2.5 s window (0.5 s step) over every bout. Disagreement D(w) = Σ over events in w of min(votes, 5 − votes)
  + number of disputed links in w.
- Category of a window = its dominant dispute:
  - **burst_vs_echo**: disputed events with a gap to the previous detection < 2 ms, where the runs that include them
    have local interval < 5 ms;
  - **weak_train**: disputed events with local interval ≥ 5 ms (a slower train that only some runs found);
  - **split_merge**: events mostly agreed (≥ 4 votes) but links disputed;
  - **two_animals**: ≥ 2 consensus trains overlapping in time, with disputed links;
  - **control**: no dispute (two windows: one clean train, one stretch of detections everyone calls false).
- Category importance = its share of the total D over the whole recording (the categories that explain the most
  disagreement come first).

### 6.2 Ranking

- The ranking uses only the five runs' disagreement; Eszter's labels play no part in it.
- Greedy round-robin over categories in importance order, each time taking that category's best remaining window;
  no overlaps; at most 1 window per bout in the top 12 and 2 overall. Controls at ranks 6 and 12. Stop at 40 windows
  (about 2-3 min each, so the top 20-30 fit into an hour, and every category is in the top 8).
- Each window gets a one-sentence question naming what to decide and which runs disagree, e.g. "W03 burst_vs_echo,
  451.31-451.62 s: A and E call these 1.2 ms detections echoes of a 38 ms train; C, D and light call them a burst."

### 6.3 Review pack (`manual_click_comparison/review/`)

All Audacity TXT on the audio time base, imported into the user's tool with **Stack** (one row per file); label
texts carry a bracketed prefix so the tool's import turns it into a coloured tag.

| File | Content |
|---|---|
| `00_windows_ranked__audacity.txt` | one range per window: `[W] W01 burst_vs_echo: <question>` |
| `10_consensus__audacity.txt` | points: consensus events in windows (±1 s), `[C] v3 T12` (votes, consensus train) |
| `21_A__audacity.txt` … `25_light__audacity.txt` | points: each run's train clicks in windows (±1 s), `[A] t12` |
| `30_eszter__audacity.txt` | optional: copy of her `_edited` labels, `[Z] <label>` (coarse; may anchor judgement) |
| `HOWTO.md` | the steps below |

HOWTO for the user (lead2 writes it from this list):
1. Open the combined WAV. Spectrograms of ch5 and ch3, waveform of ch5; high-pass 5,000 Hz; FFT 256 or 512; 0-96 kHz.
   Listen at 0.05-0.1× speed.
2. Import the files above with Stack. Use the annotation table to jump to W01, W02, ... in order; stop whenever.
3. In each window, draw a **time range over every click train or burst** you can make out (overlapping ranges for
   simultaneous trains), tag `t`, label `<number> <type>` with type `e` (regular clicks), `z` (buzz, accelerating
   to fast clicks) or `b` (burst pulse), and the animal if you know it. A window with no train gets one range tagged
   `n`. Add `?` to any label you are unsure of. Every window you reviewed must have at least one range; windows
   without any of your ranges count as not reviewed.
4. Export JSON and Audacity TXT to `review/user_labels_<date>.{json,txt}`.

### 6.4 Scoring once labelled (reviewed windows only, where the user's labels are complete)

- Train-click precision: share of a run's train clicks in reviewed windows that lie inside a user train range (margin
  50 ms). Recall: share of user train ranges holding ≥ 3 of the run's train clicks; time coverage.
- burst_vs_echo decisions: for detections with gap < 2 ms inside user ranges, the run is right if it calls them train
  clicks where the user says `b` or `z`, and false where the user says `e`.
- Count errors per user range: splits (run trains overlapping it − 1) and merges (run trains spanning two user ranges).
- The same scores for the consensus. Where reviewed windows happen to overlap Eszter's segments, a side note on how
  the user's and her labels compare.

## 7. REPORT.md, figures, cases and guideline

### 7.1 Figures (`figures/`, PNG, one per item, consistent run colours)

1. Per run: trains, clicks in trains, false by tag group (consensus added as a sixth bar).
2. Train size and median train interval distributions per run (ECDF).
3. Pairwise click F1 at 6 ms next to strict kappa (heatmaps), plus the F1 sensitivity to T_MAX.
4. Signed Δt histogram of matched pairs (arrival choice).
5. Link agreement heatmap; split and merge counts.
6. Votes histogram of union events, overall and by interval class.
7. Each run against the consensus by level bin and by interval class.
8. Timeline of disagreement along the recording, with bouts, Eszter coverage and listening windows marked.
9. Initial gauge (Eszter): segment recall per run by her type and device code; within-segment interval by her type.
10. Ground-truth scores per run with intervals (after the user's labels).

### 7.2 Example cases (`cases/`)

`plot_case.py --t0 --t1`: ch5 spectrogram (5 kHz high-pass) and waveform; below, one row per run (train clicks
coloured by their consensus train, false detections grey), then consensus, Eszter and user rows. lead1 picks 6-8
cases after stage 1: full agreement; burst vs echo; weak train found by 1-2 runs; split or merge; two animals;
arrival choice (|Δt| 2-6 ms); a noise cluster everyone rejects.

### 7.3 REPORT.md outline

Summary and conclusions (lead1); runs compared and runs left out; how the comparison works (section 4 in plain
words); results 1-10 with figures and tables; example cases; listening-set scores; the Eszter initial gauge (short,
with its caveats); method observations
(model, audio access, review depth: observational only); limitations (consensus is not truth; arrival choice is not
judged by ear; reviewed windows are few); files and how to rebuild.

### 7.4 Merged guideline (`GUIDELINE.md`)

lead2 extracts every concrete claim from the five `LESSONS.md` files into `data/lessons_claims.csv` (run, file:line,
short quote, topic, parameter and value if any; topics: association cues, false rejection, burst vs echo, two
animals vs path change, pitfalls, detector and feature limits, automatic method, error estimate). lead1 writes the
guideline: rules the runs agree on, contradictions, and for each claim whether the comparison or the listening set
supports it, contradicts it, or leaves it untested (Eszter's labels at most as a rough hint).

## 8. Output layout (`D/manual_click_comparison/`)

```
REPORT.md  GUIDELINE.md  manual_click.md  manual_click.csv   (the last two moved here from D)
data/      runs_summary.csv, pairwise_click.csv (incl. sensitivity), pairwise_link.csv, train_matches.csv,
           events.csv, consensus_detections.csv, eszter_segments.csv, eszter_eval.csv, windows_ranked.csv,
           ground_truth_eval.csv, lessons_claims.csv, md5_before_after.csv
labels/    consensus__impulses_relabeled__audacity.txt, consensus__clicktrains__audacity.txt, disputed__audacity.txt
review/    the review pack (6.3) and the user's exported labels
figures/   cases/
```

Moving `manual_click.md/.csv`: keep their warning header, update the paths that point to them (grep the run folders'
`REVIEW.md`, the template README and the memory note `clicktrain-annotation-runs-review.md`).

## 9. Work split and stages

Split by difficulty, not by stage. The core engine (sections 4.2-4.5 and 6.1-6.2) is small (about 300-400 lines) but
every rule in it changes the conclusions, so lead1 writes it: reviewing someone else's version line by line would cost
as much. Everything around it is large but well specified, so lead2 does it, in parallel, against the table formats
below.

- lead1 = clicktrain-lead1 (Opus): `tools/clicktrain_compare/compare_core.py` (matching, links, train matching,
  events, consensus, consensus label files, window scoring and ranking), spot checks, Eszter mapping approval, case
  choice, interpretation, conclusions, GUIDELINE.md, final review.
- lead2 = clicktrain-lead2 (Sonnet, effort high): Eszter parsing and evaluation, all figures and case plots, review pack
  and HOWTO, claims table, stratified tables and bootstrap intervals, ground-truth scoring, REPORT.md draft with every
  number, `run_all.sh`, md5 bookkeeping, the move of `manual_click.*`, commit preparation.
- Both run `/compact` before starting; this file is the shared reference. Messages:
  `hagent send clicktrain-lead1 "..."` / `hagent send clicktrain-lead2 "..."` (lead2 rebound with
  `hagent init clicktrain-lead2 --rebind`, so the shared-session-id conflict is fixed).

Table formats written by `compare_core.py` into `data/` (lead2 builds figures and reports against these from the
start):

| File | Columns |
|---|---|
| `train_clicks.csv` | run, idx, t, train, ell_ms, pp_db, bout_id |
| `matches_tmax<T>.csv` | run_x, run_y, idx_x, idx_y, dt_ms, same_detection |
| `pairwise_click.csv` | run_x, run_y, tmax_ms, n_x, n_y, matched, P, R, F1, same_detection_share, kappa_strict |
| `pairwise_link.csv` | run_x, run_y, links_x, supported, split, undecided, agreement |
| `train_matches.csv` | run_x, train_x, n_x, run_y, best_train_y, shared, jaccard, n_split |
| `events.csv` | event_id, t_median, rep_idx, votes, runs, interval_ms, interval_class, pp_db, bout_id, consensus_train |
| `event_members.csv` | event_id, run, idx |
| `windows_ranked.csv` | rank, start, end, bout_id, category, D, disputed_events, disputed_links, runs_disagreeing, question |

| Stage | Who | Work | Done when |
|---|---|---|---|
| 1a | lead1 | `compare_core.py`: 4.2-4.5, consensus label files, the tables above | pilot values reproduced; matching symmetric; every train click in exactly one event; consensus files pass `check_outputs.py`; md5 unchanged |
| 1b | lead2 (parallel) | Eszter parsing (5) and mapping table; figure and case-plot code against the formats; claims table (7.4) | mapping table ready for lead1; figure code runs on the first real tables |
| 1r | lead1 | read 10 disputed events and 10 disputed links in the rows, approve the Eszter mapping, adjust parameters, pick the example cases | OK or change list |
| 2 | lead1 + lead2 | lead1: window scoring and ranking (6.1-6.2). lead2: Eszter evaluation, figures 1-9, stratified tables and intervals, review pack and HOWTO (6.3), case figures (7.2) | windows non-overlapping; all categories in top 8; review files parse as Audacity TXT |
| 2r | lead1 | check ranking and questions; give the pack to the user | user has the pack |
| 3 | user | label windows from the top | labels exported |
| 4 | lead2 | ground-truth scoring (6.4) and figure 10, REPORT.md draft with all numbers, move of `manual_click.*`, `run_all.sh` | `run_all.sh` rebuilds everything identically |
| 4r | lead1 | summary, interpretation, conclusions, limitations, GUIDELINE.md, final review | user review |

Stages 1-2 do not wait for the user; stage 4 scoring waits for the user's labels, the rest of stage 4 can start.

## 10. Commits (branch `dev2`, small, explicit paths, plain messages, never other pending changes)

1. `src/click_features.jl` (feature table function).
2. `tools/clicktrain_agent_template/` (agent templates, checker, README).
3. This spec in `reviews/plans/` once approved.
4. `tools/clicktrain_compare/` after stage 2, and again after stage 4.

Not committed: `docs/error.log`, `.CondaPkg/meta`, and the other modified or untracked files that are not part of
this work.

## 11. Open questions

None. The user's answers of 2026-12-10 are folded into sections 0, 5, 6 and 9.

## 12. Resume here (state when both leads were compacted, 2026-12-10)

- Spec reviewed with the user; the user is about to say "go". Nothing has been sent to lead2 yet; no comparison code
  exists except `tools/clicktrain_compare/prototype_matching.py` (lead1's matching prototype that produced the pilot
  values in 4.2; numpy only, run with `python3 -I`).
- Next for lead1 on "go": (1) send lead2 stage 1b via `hagent send clicktrain-lead2 "..."`, pointing it at
  this file; (2) write `tools/clicktrain_compare/compare_core.py` (stage 1a), starting from the prototype.
- Names: lead1 = hagent `clicktrain-lead1` (pane wQ:pW), lead2 = `clicktrain-lead2` (pane wQ:p3B). Old names
  clicktrain-lead-1108a / -1110a are unbound.
- Not committed yet (section 10): `src/click_features.jl`, `tools/clicktrain_agent_template/`, this file,
  `tools/clicktrain_compare/`. Repo branch `dev2` has other people's pending changes: never stage those.
- The prepared but never spawned `manual_clicktrains_20261112_eyes/` (no-code agent) stays unspawned unless the user
  asks.
