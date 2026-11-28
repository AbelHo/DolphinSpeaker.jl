# Clicker preparation and annotation workflow: audit and v2 design (T12, 2026-11-28)

Scope: the preparation and annotation path that feeds the clicker fitters. The audit covers
`src/clicker_calibration/{prepare.jl, sync_eligibility.jl, workflow.jl, full_workflow.jl,
annotation_tools.py, interactive_review.py, three_way_review.py, video_export.py,
fit_annotation_policy.py}` and `tools/run_clicker_job.py`. The replacement is new code only;
no existing function was edited.

Recorded cost of the old path (docs/clicker_calibration.md §Device A/B preparation):
- `prepare_A_01`: 6950 s and 17.3 GB peak RSS (sampled), for 2 WAVs (about 21 min of audio) and 3 chapters:
  - about 90 min of sequential audio detection, TDOA and snippets;
  - about 21 min of video probing and sync;
  - 78 s of PNG writing.
- `prepare_B_01`: 6983 s and 17.6 GB.
- Terra then labelled every frame on its own, and the labels were sealed with no human check. Most labels were "uncertain".

## 1. Bottlenecks and their causes

| # | Where | What happens | Effect |
|---|---|---|---|
| B1 | `prepare.jl:62-72` `prep_read_selected` | WAV.jl `wavread(subrange)` in 1.92 M-sample chunks decodes **all 5 channels** to Float64, then keeps 3. | Measured 1.0 s per 10 s of audio, about 75 s per 745 s file, single-threaded. The output is samples×3 Float64, 3.4 GB per 745 s file. |
| B2 | `prepare.jl:158-179` `prep_detect` | Whole-file `filtfilt` into `filtered` (3×n Float64), plus `hilbert` of the whole file at its natural length (ComplexF64 n plus FFT work arrays). | **Memory:** 3.4 GB filtered + 2.3 GB complex + FFT buffers + the B1 array ≈ the recorded 17 GB peak. **Time:** FFT lengths are whatever the file length is (e.g. 143,029,286 = 2·3461·20663), so FFTW runs its slow large-prime algorithms. Blockwise, the same detector costs 0.22 s per 10 s of audio (measured). This is the most likely cause of the 90 min; the old run's per-stage timing is not finer than "audio stage". |
| B3 | `prepare.jl:693-717` | One WAV at a time; per event, `prep_gcc` and the snippet run serially. `GC.gc()` after every file. | All 28 cores idle except one. |
| B4 | `prepare.jl:221-236` `prep_video_info` | `ffprobe -show_frames` **decodes every picture** (2.7K H.264 at 60 fps) just to read timestamps. | Most of the 21 min video stage. Container packet PTS are identical: 720/720 frames matched exactly on a real A Off excerpt, max difference 0.0 s. |
| B5 | `prepare.jl:356-371` `prep_synchronize` | Chapter bases come from the 2 kHz decode length (`length(camera)/sync_fs`, L362), off by 167 or 334 µs. | Fixed afterwards by `review_sync_eligibility` (`sync_eligibility.jl:146-214`), a separate post-processing pass with its own rewrite and preserve logic. |
| B6 | `prepare.jl:464-467` | If any chapter lacks 2 inlier anchors, the whole session becomes `incomplete_source_coverage`. `prepare.jl:746-748` then marks **every** event unmapped. | One chapter the recorder does not overlap discards the whole session. |
| B7 | `prepare.jl:167-176` (with per-file detection, L693) | `Peaks.findmaxima(envelope, 15000)` ignores maxima within 15000 samples (78 ms) of an array end. Detection runs per WAV, so clicks near a split-take boundary (`_0001`/`_0002`) are lost. `_prep_cross_snip` (L188-206) filters the neighbour file independently. | Synthetic check: 2 of 36 clicks lost at a 20 s boundary. A Off and B Off are split takes. |
| B8 | `prepare.jl:614-633`, L684-687 | `_prep_inventory` SHA-256s every input with SHA.jl at the start, and `_prep_resume_valid` re-hashes every output to resume. Any mismatch reruns **everything**. | GBs re-read on every resume. A one-line output change restarts the 2 h job. |
| B9 | `prepare.jl:504-534` `prep_extract_frames` | One ffmpeg process at a time. | 78 s. Small, but serial. |
| B10 | Source drive | All inputs are on one USB HDD (`/dev/sda`, rotational, ~210 MB/s measured). The old code had no read ordering. | Parallel readers would thrash the disk. Large reads must be serialized. |
| B11 | `workflow.jl:51-123`, `141-179` | The Terra prompt writes final `annotations.csv` **and seals it**. There is no human confirmation step. `human_review_selection.json` only selects an interval. | Labels mostly "uncertain"; `fit_annotation_policy.py` exists only to admit uncertain labels to the fit (its L1-5 docstring). |
| B12 | `workflow.jl:315-364` | `run_clicker_calibration` polls `sleep(5)` in-process for up to 6 h waiting for annotations, one device after the other. | Ties a Julia process to a human or agent wait. |
| B13 | `interactive_review.py:37-120`, `three_way_review.py:60-140` | Read-only Plotly slider and matplotlib renders of finished comparisons. | Cannot record a human decision, so they cannot be used for confirmation. |
| B14 | `full_workflow.jl:46-61` → `video_export.py:751-761` | Full-chapter decode and encode for review video. | Fine for delivery, but must stay off the preparation critical path. |

## 2. What to keep, and what is poor

**Keep, reused unchanged by v2:**
- the detector definition (HP 1 kHz Butterworth-4 filtfilt, |analytic| of physical ch5, Q75×12, 15000-sample spacing, endpoint rule);
- `prep_minmax`, `prep_gcc`, and SRP (`review_srp_phat`);
- waveform synchronization: `prep_synchronize`, `prep_wave_match`, `prep_fit_sync`, `prep_sync_diagnostics`;
- `prep_sync_uncertainty`, `prep_frame_ambiguous`, `prep_match_frame`;
- the snippet cache format and `read_event_snippet(verify=true)`;
- `_prep_window_sources`, the atomic writers, and `annotation_tools.py validate/seal`;
- `run_clicker_job.py` (heavy-job lock, RSS sampling, error log);
- the `_pf_load` directory format.

**Poor:**
- B1–B4 (whole-file Float64, unparallelized, picture decode for timestamps);
- B6 and B7 (silent data loss at chapter or file boundaries);
- B8 (all-or-nothing resume by re-hashing);
- B11 (no human in the loop, so truth is weak);
- B12 (in-process waiting);
- the post-hoc base-rounding fix (B5) living in a separate rewrite pass.

## 3. v2 design (implemented)

**Files (all new):**
- `src/clicker_calibration/prepare_v2.jl`: Julia; included from `ClickerCalibration.jl`;
- `tools/clicker_session_v2.py`: Python;
- `tools/run_clicker_prepare_v2.jl`: CLI for `run_clicker_job.py`;
- tests `test/clicker_calibration/test_prepare_v2.jl` and `test/clicker_calibration/test_clicker_session_v2.py`.

**Entry points:**
- `prepare_session_v2(spec; output_dir)`;
- `prepare_sessions_v2(specs; output_root)`: several sessions in one process, then the A/B cross-check;
- `p2_cross_device_match(dirA, dirB; out_dir)`;
- `p2_write_estimator_review(dir)`: after sealing.

**Per session.** `spec = {device, session, wavs (ordered take), videos (ordered chapters)}`. `_002` pre-roll takes are excluded by listing only the take. Each stage writes `stages/<stage>.json` with the request digest and exact SHA-256 of its outputs:
1. **inputs**: exact SHA-256 of every source (coreutils `sha256sum`, 1.4 GB/s from cache), one serialized sequential read per file. The digests are cached by stat fingerprint (size, mtime, ctime, inode), so a resume re-reads nothing. `verify=true` forces a re-hash. Recorder identity is path + iXML `FILE_UID`/`FAMILY_UID` + bext (`inputs.json`), because names repeat between A and B.
2. **audio**:
   - The PCM of selected channels 3–5 is decoded straight from the RIFF data chunk into Int32: exact integers, 4 B/sample, scaled exactly as WAV.jl; equal to `prep_read_selected` in the test.
   - The take is held as one concatenated array, about 2.1 GB for 918 s.
   - The envelope is computed on 10 s blocks with 0.25 s context, 16 blocks in parallel, into a Float32 vector. Peaks are found on the **continuous take**, with a per-WAV Q75 threshold (fixes B7).
   - Snippets are filtered locally on the continuous take (48000-sample context; equal to whole-file filtering to 1e-9 relative).
   - minmax, minmax2, GCC and SRP are computed per event in parallel threads. SRP goes to `event_estimates_v2.csv`.
   - The snippet cache is written in event order.
3. **video**: packet PTS (`-show_entries packet=pts_time`), checked against `nb_frames`, one ffprobe per chapter in parallel; no picture decode (fixes B4).
4. **sync**:
   - `prep_synchronize` runs unchanged.
   - `p2_exact_sync` then re-bases its anchors on the exact declared chapter starts and refits (fixes B5 at the source).
   - Coverage is judged per chapter: `covered`, `no_recorder_overlap` (allowed; those events stay unmapped as `uncovered_chapter`/`outside_video`) or `uncovered` (session not valid). This fixes B6.
   - Written as `sync_affine.json` in the T5 convention `t_video = scale·t_rec + offset_s`, plus `synchronization.json` and `synchronization_approx.json`.
5. **map**: `events.csv` (`PREPARE_COLUMNS` + `session`, `audio_file_uid`) and `frames.csv` (`PREPARE_FRAME_COLUMNS`), exactly the `_pf_load` columns.
6. **split.json**:
   - The rule is 30 s blocks, every 5th block held out, 2 s purge, from `recording_time_s` only.
   - It stores the `rule_sha256`, `events_sha256` and `created_utc`.
   - It is written **before** any sealing. It refuses to change once `annotations.complete.json` exists.
7. **lens + iori**: per chapter, `VFOV`, `ZFOV`, `EISA`, `EISE`, `CASN`, `LINF` and `PIMN`/`PIMX` from udta GPMF go to `lens_chapters.json`. The CORI/IORI series goes to `orientation/<clip>_orientation.csv`, the format `_cf_event_iori` reads. `event_iori.csv` holds the slerped IORI/CORI at each event frame's PTS.
8. **frames**: only event frames, through `prep_extract_frames` on 24-frame groups, with 6 ffmpeg processes at once. PNGs that already have the right size are kept.
9. **session.json**: device, `eis_mode`, `zfov_deg`, `lens_mode`, `CASN`, per-chapter lens records, the sync model path + SHA-256 + status, the IORI sidecar, the split hash, and recorder `FILE_UID`s. `prepare_manifest.json` stays in the `read_event_snippet` format.

**Memory bound.** One session is in memory at a time: PCM about 2.1 GB, envelope 0.7 GB, and 16 block workers at about 0.1 GB each. The expected peak is about 4–6 GB; 1.8–1.9 GB was measured on the 30 s smoke runs. Large reads take one lock (B10); compute is parallel.

**A/B cross-check** (`p2_cross_device_match`, advisory):
- Prior: chapter-1 `creation_time` ±2 s.
- The A→B offset is the mode of pairwise event-time differences on the video timelines (1 ms bins, 21 ms window, with an ambiguity ratio).
- That offset is refined by a linear fit, then events are re-matched within ±5 ms.
- Output: `cross_device_matches.csv` and `cross_device_summary.json`. The review UI shows the matching event on the other rig. Nothing is excluded automatically.

**Annotation (Terra pre-labels plus human confirmation):**
1. `clicker_session_v2.py previews DIR` writes half-resolution JPEG previews and the automatic pre-rejection.
   - **Pre-rejection:** each frame's largest foreground blob against the per-chapter **median background** (the rigs are static tripods; the black port vignette is masked). Below 300 px at 1/8 resolution, the frame is an `auto_absent_candidate`.
   - On the real A Off excerpt, empty-pool frames had blobs of ≤ 198 px (floor caustics) and diver frames ≥ 1858 px.
   - A colour (blue-housing) test was tried first and rejected: about half of every pool frame passes it.
   - Failure mode: a clicker held at one spot for most of a chapter becomes part of the background. Candidates are therefore only sorted last and never dropped.
2. `terra-prompt DIR` tells Terra to write **`prelabels.csv` only**: no `annotations.csv`, no sealing.
3. `review DIR` serves a local page (127.0.0.1, stdlib HTTP server):
   - Enter/a accepts (or accepts the pre-label's absent/occluded); u marks uncertain; x absent; o occluded.
   - Arrows nudge by 1 px (Shift 10); a click on the image or the 4× zoom places the point.
   - `[` `]` change the radius; m cycles the medium; n/p next/previous; g first undecided; z undo.
   - f cycles the filter (all, undecided, auto-absent, changed from pre-label).
   - Pressing B twice bulk-marks the undecided auto-absent candidates absent.
   - Every key press is autosaved to `review_work/review_state.json`, with a localStorage backup, and the next three frames are prefetched. Resumable.
4. `ingest DIR --reviewer NAME`:
   - It refuses while any frame is undecided, if `split.json` is missing, or if `split.json` does not bind the current events.
   - It writes `annotations.csv` with annotator `human:NAME+prelabel:gpt-6.1-terra` and notes on what changed from the pre-label, then seals with the existing `annotation_tools.py`.
   - It writes `human_confirmation.json` with counts and hashes.
5. `p2_write_estimator_review(dir)` writes `estimator_review.csv` (minmax2, gcc, srp) for every framed event with a train or heldout split; the fitter intersects it with its eligibility.

**Contract for the binding-free fit entry (T3).** The fitter receives:
- `events.csv`, `frames.csv`, `annotations.csv`, `annotations.complete.json` and `prepare_manifest.json` (`_pf_load` format; checked: `_pf_load(dir,"gcc")` loads the synthetic session);
- `estimator_review.csv`;
- `split.json`;
- `session.json`, `orientation/`, `event_iori.csv` and `sync_affine.json`.

## 4. Verification so far

- `julia --project=. --startup-file=no --threads=auto test/clicker_calibration/test_prepare_v2.jl`: **86/86 pass** (about 40 s). Synthetic split take (20 s + 16 s, 5 ch, 24-bit, 36 clicks, one crossing the file boundary) and two H.264 + AAC chapters, true scale 1+50 ppm, offset 0.5 s. The tests check:
  - decoder parity with WAV.jl (16- and 24-bit);
  - detector parity with `prep_detect` (same peaks, threshold within 1e-5);
  - snippet parity (1e-9) and Hilbert parity;
  - sync recovery (< 5 ppm, < 1 ms) and the frame index of every mapped event (±1);
  - all 36 clicks detected, including the boundary one;
  - snippets authenticate through `read_event_snippet(verify=true)`;
  - the split and its sealing guard;
  - resume reusing receipts, and a touched output rerunning only its stage;
  - sealing → `estimator_review.csv` → `_pf_load`;
  - the A/B self-match;
  - a chapter with no recorder overlap not invalidating the session.
- `.venv/bin/python -I test/clicker_calibration/test_clicker_session_v2.py`: **4/4 pass**. They cover IORI slerp and status, background screening, the review server (GET/POST, invalid ids rejected, ordering), ingest refusal until complete, sealing, and the Terra prompt. The page's JS passes `node --check`.
- **Real smoke tests** (`calibration_runs/t12_scratch/smoke_A_Off{,2}/`): 30 s of `A/2.Off/261125_004_0001.WAV` (from 100 s and from 400 s) plus a 38 s stream copy of GH012079, each via `run_clicker_job.py`:
  - 27.7 and 28.7 s wall; peak RSS 1.79 and 1.94 GB;
  - sync `valid` with drift 61.77 ppm (the old A session measured 61.45 ppm), max residual 6 µs;
  - 2 and 11 events, all mapped, frames extracted;
  - screening flagged 7 of 11 frames (empty pool or legs only).
  - On an original A On chapter (GH022080), the lens tool reads `HS EIS`, `ZFOV 138.034`, `CASN C3441325988007`, `PIMN/PIMX 100/1600` and 10,836 IORI samples (max 5.0° from identity) in 1.8 s.
- **Failure path:** a bad plan through `run_clicker_job.py --error-log <scratch>` produced both the worker's `prepare_session_v2` record (full stack trace) and the launcher's non-zero-exit record.
  - The exercise used a scratch log because `docs/error.log` is append-only here. Archiving a resolved test entry would require rewriting it.
  - Real runs use the default `docs/error.log`.
  - A hard kill cannot log; the stage receipts are the checkpoints.

## 5. Run plan (awaiting GO)

**Plans** (written, not launched): `calibration_runs/clicker_20261125/prepare_v2/plan_offon.json`, then `plan_boost.json`.
- Sessions in order: A Off, B Off, A On, B On; then B Boost, A Boost.
- Files: Boost `003` only (the `_002` pre-roll is excluded); Off `004_0001`+`004_0002`; A On `005_0001`; B On `005`. Each session's two chapters are included.
- Outputs go to `calibration_runs/clicker_20261125/prepare_v2/<session>/<device>/`; the A/B cross-check goes to `<session>/`.

**Launch** (heavy-job lock, serialized; the source is one HDD):
```
.venv/bin/python -I tools/run_clicker_job.py --job-dir calibration_runs/jobs/p2-offon-<ts> --timeout-s 3600 --rss-limit-gib 12 \
  -- julia --project=. --startup-file=no --threads=auto tools/run_clicker_prepare_v2.jl calibration_runs/clicker_20261125/prepare_v2/plan_offon.json
```

**Expected per session:**

| session | source bytes (WAV + MP4) | read + hash (HDD 210 MB/s) | audio | sync | frames | total | peak RSS |
|---|---|---|---|---|---|---|---|
| A Off / B Off | 2.6 + 6.7 GB | ~45 s | 15–30 s | 30–60 s | 20–40 s | **~2.5–4 min** | ~5–6 GB |
| A On / B On | 2.1 + 5.4 GB | ~36 s | 15–25 s | 30–60 s | 20–40 s | **~2–3.5 min** | ~4–5 GB |
| A Boost / B Boost | 1.9 + 4.1 GB | ~29 s | 10–20 s | 25–50 s | 15–30 s | **~1.5–3 min** | ~4 GB |

- **offon:** 33.7 GB read, **~10–16 min**. **boost:** 11.9 GB, **~5–8 min**.
- The page cache (about 60 GB available) keeps each session's files between the hash pass and the decode passes. Under memory pressure the second passes fall back to the disk and add up to about 1 min per session.
- The sync and frame-stage times are extrapolated from the 30 s smoke runs (sync 5.6 s for 6 anchors) and the old run's anchor counts. They are not yet measured on full sessions.

**After the jobs.** Per session:
1. `previews` (~10 s).
2. `terra-prompt`.
3. Terra launch, which needs GO: names like `t12terra-off-a`, `t12terra-off-b`, ...; prompt `review_work/terra_prelabel_prompt.txt`.
4. The user runs `review` (one session at a time, or with different ports).
5. `ingest`, then `p2_write_estimator_review`.

Human time per session: about 1–1.5 s per accepted frame, and one double key press for the auto-absent batch. A few hundred frames take about 5–10 min.

## 6. Open issues

- Binding-free fit entry: T3, queued by the lead.
- The pre-rejection threshold (300 px at 1/8 resolution) was set on one 11-frame A Off excerpt; re-check it on the first full session. EIS On/Boost reframing may raise the background MAD; it stays advisory.
- The lens identity of the smoke excerpts is null by construction: stream-copied excerpts lose the udta box. Full sessions read the original chapters.
- `prepare_device` is kept for the v1 sessions and is not used for 2026-11-25.

## 7. Observed: plan_offon (2026-11-28, GO-PREP)

Numbers from `calibration_runs/clicker_20261125/prepare_v2/report_offon.json`.

**Job 1.** `p2-offon-20261128-150555` failed after 566 s, with 7.15 GB peak sampled tree RSS.
- One frame batch of A On GH022080 crashed with ffmpeg SIGSEGV. Rerun alone, that batch decodes cleanly.
- Fix: `_p2_extract_group` retries a failed group up to 2 times. Every attempt is still logged. Test: a fake ffmpeg that crashes once.

**Job 2.** Resumed and completed in 345 s, with 9.22 GB peak sampled tree RSS (including up to 6 ffmpeg children).
- Off A and Off B were recomputed from the audio stage on, because every stage request includes the source hash of `prepare_v2.jl`; the inputs were taken from the hash cache. The recomputed outputs were checked against the split binding.
- A clean full session (On B, every stage fresh) took 125 s: inputs 33, audio 28, video 18, sync 12, frames 33.

Per session:

| session | events | mapped/ambiguous | sync drift ppm, anchors, max residual | EISA / ZFOV | IORI at events (median/p90/max °) | train/heldout/purged | frames / auto-absent |
|---|---|---|---|---|---|---|---|
| Off A | 381 | 378/3 | 62.55, 13, 93 µs | N/A / 148.277 | 0/0/0 | 302/30/49 | 381 / 87 |
| Off B | 374 | 360/14 | 66.02, 13, 273 µs | N/A / 148.277 | 0/0/0 | 308/28/38 | 374 / 96 |
| On A | 499 | 494/5 | 63.35, 10, 39 µs | HS EIS / 138.034 | 0.008/1.37/4.64 | 358/84/57 | 499 / 159 |
| On B | 449 | 443/6 | 66.54, 10, 43 µs | HS EIS / 138.034 | 0.022/0.67/4.88 | 319/77/53 | 449 / 140 |

A/B cross-check:

| session | matched | A matched | B matched | B−A camera-clock offset | median residual | RMS residual | mode ambiguity |
|---|---|---|---|---|---|---|---|
| Off | 264 | 69% | 71% | 1.049 s | 0.58 ms | 0.97 ms | 7.7 |
| On | 356 | 71% | 79% | 0.070 s | 0.04 ms | 0.78 ms | 10.1 |

Screening spot check (Off A, 8 flagged and 8 kept frames chosen at random):
- every flagged frame is an empty pool (blobs 1–287 px);
- every kept frame shows a diver or a deck scene (785–52286 px).

The 785 px case, a distant diver, shows the margin is about 2.6× at long range.
