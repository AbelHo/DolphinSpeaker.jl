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
| `10_consensus__audacity.txt` | points: consensus events in windows (±1 s), `[cons] v3 T12` (votes, consensus train) |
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

- Update 2026-12-10 afternoon: stages 1a, 1b, 1r and lead1's part of 2 are done (section 13); compare_core.py,
  config.json and the plan are committed (7135074). lead2 is on stage 2: Eszter evaluation (mapping approved with the
  rules 'heard here' = ND + not marked + both, 'OD', 'uncoded'; the one clicks+burst 'mixed' segment counts for
  recall only), figures 1-9, strata and bootstrap, case plots, review pack + HOWTO. Next for lead1: check the review
  pack (stage 2r) and give it to the user; then wait for the user's labels (stage 3).
- (Original state at "go": nothing sent to lead2 yet; only `prototype_matching.py` existed.)
- Update 2026-12-10 evening: stages 1-2r done and committed (code up to 8fdbc23). The user has the review pack
  (40 frozen windows, blind-first HOWTO) and is labelling (stage 3). REPORT.md (all sections except 5 and the final
  conclusions) and GUIDELINE.md + `data/lessons_claims_verdicts.csv` are drafted in the data folder; claims marked
  "pending listening set" and conclusion 4 wait for the labels. Next on the user's export
  (`review/user_labels_<date>.*`): lead2 scores (6.4) and makes figure 10; lead1 revises the summary, conclusions,
  GUIDELINE verdicts, and runs the final review.
- Update 2026-12-10 late: the presence set was superseded by the association set (section 14). The user has the
  association pack (20 frozen windows, phases A/B). On the user's export `review/user_assoc_<date>.json`: lead2 runs
  run_all.sh (assoc_score.py + report_assoc.py + figure 10) and pastes `data/report_section5_tables.md` into
  REPORT section 5; lead1 then writes conclusion 4 (which run assigns clicks best, overall and at overlap times; the
  consensus against single runs), revises the GUIDELINE claims marked [listening set] from the overlap and
  second_source windows, and runs the final review.
- Update 2026-12-10 night: the user's phase-A marks arrived as `review/user/user_assoc_A_20261210_194400.json`
  (12 of 20 windows; no phase-B ranges yet). Scored (14.4); lead2 re-ran run_all.sh --skip-core and filled REPORT
  section 5; lead1 wrote conclusion 4, the section 5 reading, the GUIDELINE [listening set] verdicts and section 8,
  and updated `data/lessons_claims_verdicts.csv` (no claim left pending). Open: phase B if the user does it (the
  scorer and report pick it up from j ranges), and the user's call on the locked-lag copies (echo or second train).
- Names: lead1 = hagent `clicktrain-lead1` (pane wQ:pW), lead2 = `clicktrain-lead2` (pane wQ:p3B). Old names
  clicktrain-lead-1108a / -1110a are unbound.
- Not committed yet (section 10): `src/click_features.jl`, `tools/clicktrain_agent_template/`, this file,
  `tools/clicktrain_compare/`. Repo branch `dev2` has other people's pending changes: never stage those.
- The prepared but never spawned `manual_clicktrains_20261112_eyes/` (no-code agent) stays unspawned unless the user
  asks.

## 13. Stage 1a/1r results and changes (lead1, 2026-12-10)

Stage 1a done: `compare_core.py` reproduces the pilot values, every matching is symmetric (checked at all three
T_MAX), every train click is in exactly one event, the consensus files pass `check_outputs.py`, the run files are
unchanged (md5). 87,526 events (votes 1-5: 17,351 / 13,464 / 12,491 / 16,332 / 27,888), 56,711 consensus events,
1,020 consensus trains. 5,969 components needed the anchor split.

Changes from the spot checks (10 disputed events, 10 disputed links, read row by row):

1. **Consensus trains (4.5)**: the plain rule (connected components of kept links) let one weak link join two whole
   trains. At 1720.8 s two interleaved trains (about 20 ms each, different TDOA) that A, E and light keep apart became
   one consensus train; the plain rule gave 726 trains (equal to A's count by coincidence; median Jaccard with A's
   trains 0.77), 50 of them interleaved merges by 3 or more runs and 19 split by all 5 runs.
   Now kept links are joined strongest first ((s - d), then s), and two groups join only if the runs agree at group
   level: per run, rate = share of its cross pairs in one of its trains; 'same' if rate > 0.5, 'different' if rate
   < 0.1, abstain in between; join if same > different and same >= 2. Result: 1,020 trains, 8 interleaved by 3+
   runs, none split by 4+ runs. (A pair-majority vote without abstain gave 1,101 trains but let D, which fragments
   its own trains, decide splits, e.g. at 686.8 s.)
2. **Candidate consensus links**: consecutive *consensus* events within a run's train (a run's clicks that are not
   consensus events are skipped), so one extra click does not cut a train.
3. **"Found only by X" (4.4)**: share of the X train's clicks matched to any Y train click < 0.1 (`matched_frac`), not
   Jaccard < 0.1, which counts a train cut into pieces as not found (C 0.40 vs 0.19, D 0.46 vs 0.23).
4. **Tolerance**: kept alpha 0.5. In dense fields of two interleaved sources (890.56 s: about 1.9 ms per source,
   0.4 ms apart) a match can pair different sources; alpha 0.25 raises the same-detection share from 0.917 to 0.947
   and lowers the mean F1 from 0.773 to 0.747 (`pairwise_click_alpha.csv`, reported as sensitivity). 9 % of events hold
   more than one detection (4-5 % below 5 ms, 23 % at 20-100 ms: arrival choice at slow rates).

What the 20 rows showed (for the report; all need the listening set to settle):
- D picks a later arrival (0.5 ms or 3 ms after the loudest) in slow trains (938.4 s, 1720.8 s), halves the rate of
  clean 2 ms trains (1258.8 s: every other click 'echo') or splits one train into two alternating trains (763.0 s),
  and moves single clicks into other trains (459.1 s, 1436.3 s). C does the same single-click moves (1409.3 s).
- A calls a clean 2.2 ms train (622.4 s, 4 runs agree) all echo, and once follows the wrong source in a two-source
  field (890.56-890.76 s).
- Two sources at a fixed 0.5-0.7 ms offset with a different TDOA (447.0 s, 454.1 s, 1678.3 s): A and E call the
  second one echo; D and light (447.0 s) or C (1678.3 s) call it a second train. Multipath or second animal is the key
  open question for the listening set (two_animals / burst_vs_echo).
- light alone finds weak, regular trains with a stable TDOA (773.3 s: 11 clicks, td3 -19 ± 0.6, -78 dB) that the
  others call echo or isolated: minority-correct candidates, so a 1-2 vote event is not automatically wrong.

Example cases for 7.2 (lead2 plots them with `plot_case.py`; window lengths can be widened for context):

| Case | Window (s) | What it shows |
|---|---|---|
| agreement | 1409.30-1409.40 | clean 2 ms train, all five runs and the consensus agree |
| burst_vs_echo | 1093.70-1093.76 | dense 0.5-1 ms detection field: A takes every other detection, D two interleaved trains, C/E/light echo or noise |
| weak_train | 773.33-773.39 | weak regular train with stable TDOA, found only by light (D 2 clicks) |
| split_merge | 602.90-603.30 | A and light keep one long train (A train_147); C, D, E cut it at 603.06 s |
| two_animals | 1720.79-1720.85 | two interleaved ~20 ms trains (different TDOA); A, E, light separate them, C merges, D picks the 0.5 ms later arrival |
| multipath_or_second_source | 447.00-447.05 | two 2 ms trains 0.7 ms apart, TDOA -4 vs -17: A/E echo, D/light second train |
| arrival_choice | 938.35-938.41 | D takes the arrival 3 ms after the one the others chose |
| rate_halving | 1258.82-1258.85 | clean 2 ms train; D keeps every other click |
| noise_rejected | 357.13-357.18 | 42 detections in 50 ms, all five runs call them false |

Stage 2 (lead1 part) done: window scoring and ranking in `compare_core.py`; `data/windows_scored.csv` (949 windows,
all bouts), `data/windows_ranked.csv` (40), `data/dispute_categories.csv`. Rules as in 6.1-6.2, made exact:
- Every disputed event (votes 1-4, weight min(v, 5 - v)) is **burst_vs_echo** if its representative detection is
  < 2 ms after the previous detection and its interval < 5 ms, else **weak_train** (a train only some runs found, at
  any rate). Every disputed link (weight 1) is **two_animals** if 2 or more consensus trains are active at its
  midpoint, else **split_merge**.
- Shares of the total disagreement: weak_train 0.49, burst_vs_echo 0.34, split_merge 0.13, two_animals 0.05; this is
  the round-robin order.
- A window is picked for a category by that category's own weight in it (not total D), so each category gets the
  windows richest in its dispute; `dominant` records the largest category. Controls: clean = D 0 with the most agreed
  clicks; noise = no train click in any run, most detections.
- Checks: windows do not overlap; all four categories in the top 8; at most one window per bout in the top 12 and two
  overall. The questions name the runs on each side by majority over the window's items of that category.

Later changes (lead1, 2026-12-10, after lead2's case plots):
- **Local group vote** (`group_vote_local_events` = 10): at 603.06 s A, C and light keep one train, D cuts it and E
  starts a new train after a run of false clicks, yet the consensus split it: C abstained because it cuts the train
  elsewhere in the same group. Now each run judges a join only by its 10 events of each group nearest the link in
  time (its view at the junction). 603.06 s and 686.8 s are now one train each; the two interleaved trains at 1720.8 s
  stay apart. 953 consensus trains; 44 are cut by 3 or more runs and 10 interleaved by 3 or more runs. Checked one:
  at 1689.6-1690.2 s (window W04) light and D keep everything in one train and C mostly too, while A and E track two
  trains: the join follows the majority, so it is a real dispute for the listening set, not an engine fault.
  `consensus_links.csv` now records the group vote per judged link (`group_same`, `group_diff`; -1 = already joined).
- **Frozen listening set**: the consensus change moved the ranking from W09 down. The user already has the pack, so
  `data/windows_frozen.csv` (the 40 windows handed out, rebuilt from `review/00_windows_ranked__audacity.txt`) is
  the listening set; `windows_ranked.csv` re-scores those windows with the current tables and keeps their question
  text; `windows_ranked_recomputed.csv` keeps what the ranking would be now.
- **Run folders**: the rule in section 3 protects the runs' own outputs. Path lines in our own `REVIEW.md` files there
  may be updated for the move of `manual_click.*` (label-file md5 checked after).
- Commits 1-3 of section 10 are done (dd93ed2, a56a462, 7135074).

## 14. Association listening set (replaces 6.2-6.4; user decision 2026-12-10 evening)

The user: the 40 presence windows do not answer the question, since every window holds trains. The question is
**which method assigns individual clicks to the right train, especially where trains overlap**. Decided (AskUserQuestion):
blind click marking first, then judging the runs' assignments under neutral names; windows mostly overlapping trains.
The 40-window pack is superseded (moved to `review/superseded_presence_windows/`, kept for the record; its tables and
figure 8 stay as descriptions of where the runs disagree).

### 14.1 Windows (`data/assoc_windows.csv`, lead1, `compare_core.py`)

- Candidate windows centred on disputed consensus links (s > 0 and d > 0), grown symmetrically until they hold
  `assoc_target_events` = 50 consensus events, between 0.05 and 1.0 s long; candidates closer than 50 ms are deduped.
- Per window:
  - `runs_overlap`: number of runs with at least two trains of ≥ 3 clicks in the window whose time spans overlap;
  - `disputed_links`: disputed links with both ends in it;
  - `second_source_items`: disputed events < 2 ms after another detection at an interval < 5 ms;
  - `n_consensus`, `n_detections`, `median_interval_ms`.
- Category:
  - **overlap**: runs_overlap ≥ 2 and disputed_links ≥ 5;
  - **second_source**: second_source_items are at least half of the disputed items;
  - **split_merge**: other windows with disputed_links ≥ 5;
  - **control**: two or more consensus trains overlapping with no disputed link (else one clean train).
- Ranking, 20 windows, non-overlapping, one per bout (`assoc_max_per_bout`), so the 20 windows come from 20 bouts:
  - split_merge at ranks 3, 10 and 16; second_source at 8 and 14; control at 6; overlap everywhere else (14, 70 %);
  - overlap windows alternate fast (median interval < 5 ms) and slow, each list ordered by
    disputed_links + 10 × runs_overlap.
- Each edge is moved to the middle of the widest gap between detections within ±5 ms, so no click sits on an edge
  (lead2's check: growing to exactly 50 events had put 19 of 20 edges on a click). Every edge is now ≥ 0.6 ms from a
  detection.
- Frozen when handed out (`data/assoc_windows_frozen.csv`, 2026-12-10); `00_assoc_windows` md5 acd09207.

### 14.2 Review pack (`review/`, lead2, `review_pack_assoc.py`)

| File | Content |
|---|---|
| `00_assoc_windows__audacity.txt` | one range per window: `[W] A01 overlap, <t0>-<t1> s: about N clicks` (no run names: blind) |
| `01_detections__audacity.txt` | optional: every detection in the windows as a neutral point `[det]` (where the detector fired) |
| `41_R1__audacity.txt` … `45_R5__audacity.txt` | phase B only: each run's train clicks in each window. The run behind R1-R5 is shuffled per window (seed 0); its trains are lettered A, B, C ... by first click in the window. Tag `A R1`, `B R1`, `C R1`, `D R1`, `E+ R1`, `Fk R1` (names chosen so the tool's hashed colours differ), label `R1 A` |
| `HOWTO_assoc.md` | the steps below |

The key (window, R1-R5 → run) is `data/assoc_judge_key.csv`; the user does not open it until the scores are out.

User protocol:
- **Phase A (blind).**
  - Import only `00` (and optionally `01`), with Stack. Once, set distinct colours for tags a-h and u in the Tags panel.
  - In each window, hold a letter and click each click of one train: a = first train, b = second, ... (letters are per
    window). Hold u for a click whose train you cannot tell. Leave echoes and noise unmarked.
  - Mark **every** click you can see or hear in a window you review; a window with any a-h/u point counts as reviewed.
- **Phase B (after phase A for the session).**
  - Import 41-45 with Stack.
  - Per reviewed window, hold j and drag one range over the window, labelled e.g. `best R3 R5; R1 merge; R2 split;
    R4 swap`. Error words: merge (joins two of your trains), split (cuts one), swap (clicks in the wrong train),
    miss, extra (echo or noise added), arrival (another arrival of the click).
- Export JSON and TXT to `review/user_assoc_<date>.{json,txt}`.

### 14.3 Scoring (lead1: `assoc_score.py`, tested on synthetic marks; lead2: figure 10, REPORT section 5)

On reviewed windows only, per run and for the consensus:
1. **Clicks.** The user's a-h and u points form a labelling; each user train is (window, letter), and a u point is a
   click with no train. Match each run's train clicks in the window to the user's points one-to-one with
   τ = min(6 ms, 0.5 · local interval). Click recall = matched user clicks / user clicks; click precision = matched run
   clicks / run train clicks in the window.
2. **Association** (on matched clicks with a letter): pairwise co-membership precision, recall and F1, B-cubed F1, and
   ARI per window.
3. **Headline: share of the user's train clicks assigned to the right train.** User trains and the run's trains are
   paired one-to-one by shared clicks (largest first). A user click counts as right if it is matched to a click of
   the paired run train. Missed clicks count as wrong.
4. **The same three on overlap times only**: clicks while two or more user trains are active.
5. **Phase B.** Per run: windows judged best, and error-word counts (after the key is applied).
6. Intervals: bootstrap over windows (1,000, seed 0). The user's marks are one listener's reading. Where phase A and
   phase B disagree for a run, report both.

### 14.4 Reading the user's export (lead1, 2026-12-10 night; `assoc_score.py`, commit 997f4ad)

What the export held and how it is read:
- 848 points tagged a/b/c in 12 windows (window names as in the pack: A01-06, A08-11, A14, A19); 13 points just outside a window edge are dropped;
  2 untagged points and one range tagged a are ignored.
- `u` was used as **ranges**, not points (5: one in A09, four in A11, each around a loud click that hides the other
  train). Read as "my marks are incomplete here": the user's points inside stay, and run clicks inside that match no
  user point are left out of click precision (`assoc_user_unsure.csv`).
- `o` holds the user's comments (2): A10 "b is potentially all echos only", A14 "could be just one clicktrain with
  multipath reflections". These windows are **flagged**; every table is also given without them
  (`assoc_scores_unflagged.csv`).
- The marks are not sample-precise (user's note; median 0.06 ms from a detection, 90 % within 0.3 ms) and were placed
  on the last channel (ch5, the detection channel). Each point is matched one-to-one to the detections with the same
  tolerance as the runs (min(6 ms, half the user's own interval)). **135 points have no detection in reach**: A19 (79;
  a 2.07 ms train mostly below the detector's threshold), A14 (45; the user's train c, 0.33 ms before a, never
  detected), A10 (6), A02 (4), A06 (1). No run can label these, so they leave every score and are reported per window.

Added outputs: `wrong_train_share` and `missed_share` (all and at overlap times; right + wrong + missed = 1),
`assoc_paired_diffs.csv` (run minus run on the same bootstrap resamples; `p_a_better`), and the **echo reading**
(`--echo-reading`, `data/assoc_echo_reading/`): the later-arrival train of each locked-lag pair the user marked (A08 a,
A10 b, A14 b; config `assoc_echo_reading_drop`) is left out, as every run's rule would treat it.
