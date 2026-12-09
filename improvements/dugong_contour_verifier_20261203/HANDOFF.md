# Dugong contour verifier continuation

## Resume here

The open task is to finish the **corrected owner-review paired comparison
at admission floor 0.075**, verify its saved held-date predictions and
Raven exports, and report its effect relative to the box-only 0.075 run.
The user asked for exact Raven counts, equal review budgets, eight paired
date deltas, outcomes for the six owner-corrected chirps, and verification
of both separately frozen research scanners.

**Snapshot at 22:11 MYT on 9 Dec 2026.** The corrected run was active under
the user service `dugong-contour-raven-corrected-retry.service`. Its
wrapper PID was `41361` and its actual Python worker PID was `41366`.
`wake-on-exit` was monitoring the worker via Herdr pane `wQ:p2N`.
All four fits and all 150 calibration recordings were complete. Held
scores were saved for 81 of 150 recordings (A 27, B 48, C 6, D 0).
At roughly 32–39 seconds per full recording, about 40–45 minutes
remained at the snapshot. This is historical status. Check the service,
log and artifacts before acting on a restored context.

- [Corrected run log](runs/april_raven_review_corrected.log)
- Expected held summary `artifacts/evaluation/raven-20261209-corrected/floor-0.075/summary.json`
- [Corrected annotation record](REVIEW_RAVEN_20261209.md)
- [Original experiment plan](../../reviews/plans/dugong-chirp-trill-contour-verifier_2026-12-03.md)
- [Reproduction guide](REPRODUCE.md)

The worker runs with `--no-freeze`. This is a development comparison
against the original April reference. Both existing scanner manifests
are separate research artifacts. Do not use the received labels to
modify the original tables or score the historical June benchmark.

## Owner annotations and adjudication

The user chose a Raven-style return instead of the review interface.
The source is
`artifacts/review/public/human_annotation/20261209_171730.txt` with its
companion `20261209_171730.json`. `import_review_raven.py` matched the
two exports by their geometry and checked all 64 clip WAVs against
original April PCM, allowing only PCM16 quantization. The exports
contained 83 selections. The first overlay admitted 30 training
boxes. The owner then confirmed the following corrections.

- I036 selections 40–44 and I051 selection 68 are **chirps**. They
  correspond to original Raven trills 271–275 and 148, respectively.
  Replace the subtype for the matching target identity in the relevant
  fitting-group copy of the original records. Retain original target
  coordinates and use the reviewer box as an additional geometric mark.
  Matching for the original evaluation stays on its original reference.
- Selection 17 belongs entirely to I017. The corrected mark is clip-local
  0–0.05352083333333333 s at 2.61–5.21 kHz. It agrees with an original
  chirp. The portion extending into I016 was an annotation error.
- Engine marks are approximate presence across seven unique marked review
  clips. Keep the original intervals as provenance. Engine, vocal
  harmonics and the uncertain biotic mark are diagnostic observations.
  They can overlap calls. Missing rows and unreviewed audio carry no
  assumption of call absence.

`review_adjudication_20261209.json` records the owner decisions and pins
the returned table hash. The reviewed-fit input is
`artifacts/review/raven-20261209-corrected/overlay.json`, SHA-256
`1f6b8d3d66d4bd86f5c510c3d590a51b0d6c1fe3d793a0dd5be5735cd7485a99`.
The same directory contains `annotation_audit.json` with the row-level
geometry, repeat decisions and split provenance. It admits 37 marks
(28 chirps and nine trills), including six confirmed subtype corrections.
The earlier run under tag `raven-20261209` was intentionally stopped
with its watcher when the user authorized the restart. Use the
`raven-20261209-corrected` tag. The corrected fit gets 27, 24, 10
and 13 owner marks in rotations A–D respectively. The six replacement
labels enter those fits in counts 6, 5, 0 and 1.

The original frozen source hashes were checked after introducing the
new review entry point. `review_reference.py` changes a copy of fitting
records at group scope. Calibration and held reporting still use the
canonical April records. The owner confirmed all six differences and
the clip seam, so there is no pending clarification about these rows.
The review return is from April development clips and does not supply
independent continuous coverage.

## If the run completed

Start in `/home/spin/Documents/GitHub/DolphinSpeaker.jl` on branch `dev2`.
Use separate output names so the corrected verification cannot overwrite
`primary_held_verification.json` or the earlier box-only verification.

```bash
run=improvements/dugong_contour_verifier_20261203
tag=raven-20261209-corrected
overlay="$run/artifacts/review/$tag/overlay.json"
out="$run/artifacts/evaluation/$tag/floor-0.075"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
python "$run/verify_results.py" --held-only --tag "$tag" \
  --output "$run/artifacts/verified_raven_20261209_corrected.json"
python "$run/compare_review.py" --review-tag "$tag" --overlay "$overlay" \
  --output "$out/paired_comparison.json"
```

`verify_results.py` reopens the original proposal and score receipts,
applies the saved cuts or budget masks and recounts TP, unmatched and
FN at time IoU 0.30 and 0.50. It checks selected Raven rows and their
candidate IDs and SHA-256 digests. `compare_review.py` produces exact
matched-budget and date deltas. It uses the full recording reference
for the one-to-one match on each of the six corrected targets, and
reports timing match, joint time-and-band match, predicted type and
candidate ID for both arms. It loads and verifies both scanner manifests,
their source files, generator, selected verifier and calibration hashes.
The comparator passed a smoke test with box-only on both sides and
correctly produced zero paired deltas. The original held result was
recounted and exactly matched `primary_held_verification.json`.

Write a tracked report such as `REVIEW_COMPARISON_20261209.md` from the
verified outcome. Include the fixed F2 and F1 profiles and the same
247, 1,233 and 6,166 selection budgets (2, 10 and 50 per hour).
Show chirp and trill hits, TP, unmatched, FN, precision and F2 at the
principal cuts. Include paired F2/TP/unmatched changes for all eight
dates, the six per-selection outcomes at F2 and a useful fixed review
budget, and separate the official reference from the supplemental
owner-adjudicated outcome. Compare common scoring arms as well as the
calibration-selected pipelines if their chosen arms differ. Link exact
Raven evidence and the local comparison JSON. Summarize durable findings
in `learnings.md`. Commit only the report and other intended files.
Use a small, scoped `docs(dugong): …` commit. Do not assume review
supervision improved F2 before seeing verified counts.

## If it failed or is still active

Inspect these first. A collected service may have an empty or misleading
status value. The run log and complete output receipts determine success.

```bash
run=improvements/dugong_contour_verifier_20261203
tail -40 "$run/runs/april_raven_review_corrected.log"
systemctl --user status dugong-contour-raven-corrected-retry.service
journalctl --user -u dugong-contour-raven-corrected-retry.service --no-pager -n 20
HERDR_ENV=1 HERDR_PANE_ID=wQ:p2N wake-on-exit --status 41366
```

The two earlier worker attempts failed with CUDA’s unspecified launch
failure on different recordings at 19:59:14 and 20:57:43 MYT. The first
recovery reused all fits and scored the first interrupted file. The
third worker is running with `--cuda-retries 3`. This retries that exact
transient error by re-executing the same Python worker with the same PID
and options. Completed, atomic score files are reused. The retry limit
was tested with a representative exception and subsequent re-raise.
Do not launch a duplicate worker if scoring is still progressing.

If the worker exits without completing, keep the same tag, overlay,
rotations, device, and workspace. Use a fresh service name. Restart
only after checking the exact failure and verifying that no live worker
is already processing the same checkpoints. The persistent launch
used the following configuration.

```bash
run=improvements/dugong_contour_verifier_20261203
tag=raven-20261209-corrected
overlay="$run/artifacts/review/$tag/overlay.json"
py=$(command -v python)
cuda_lib=$("$py" -c 'from pathlib import Path; import sysconfig; print(Path(sysconfig.get_paths()["purelib"]) / "nvidia/cu13/lib")')
unit=dugong-contour-raven-corrected-resume-next
systemd-run --user --unit="$unit" --property=WorkingDirectory="$PWD" \
  --property=Restart=no --setenv="LD_LIBRARY_PATH=$cuda_lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
  --setenv=OMP_NUM_THREADS=2 --setenv=OPENBLAS_NUM_THREADS=2 --setenv=MPLBACKEND=Agg \
  --setenv=PYTORCH_KERNEL_CACHE_PATH=/tmp/dugong-pytorch-kernels \
  "$py" improvements/dugong_chirp_trill_20261201/run_job.py \
  "$run/runs/april_raven_review_corrected.log" "$py" -u "$run/experiment.py" \
  run --tag "$tag" --overlay "$overlay" --no-freeze --rotations C A B D --workers 4 --cuda-retries 3
wrapper=$(systemctl --user show -p MainPID --value "$unit")
worker=$(pgrep -P "$wrapper" -f 'experiment[.]py run --tag raven-20261209-corrected')
HERDR_ENV=1 HERDR_PANE_ID=wQ:p2N wake-on-exit "$worker" \
  'Inspect the corrected dugong score log and finish HANDOFF.md verification and reporting.'
HERDR_ENV=1 HERDR_PANE_ID=wQ:p2N wake-on-exit --status "$worker"
```

If the worker is not visible immediately, repeat the PID lookup after a
brief delay. Verify that it is the Python child and that the current
Herdr pane is valid. Register on that child PID. The user asked to give
an ETA after launch and verified watcher registration, then end the
turn if there is no productive work during a long run. The long-task
wait and error-log skills were already applied in this conversation.

When the recovery has been verified, archive only the resolved matching
CUDA records and wrapper exits to `docs/error_archive.log` with their
resolution. Preserve other entries in `docs/error.log`. The two initial
corrected-run failures produced records beginning at UTC
`2026-12-09T11:59:12.995763+00:00` and
`2026-12-09T12:57:42.729168+00:00`. There may be further retry records.
The April cohort comes from
`/media/spin/anas2/data/marecet/Acoustics-Abel/Hydromoth - PAM/DRC - dugong`.
Training and scoring resumability depends on that source and the verified
`artifacts/generators/` proposal caches.

## Established results and constraints

The source plan uses guarded April groups A (8 and 15), B (9 and 14),
C (10 and 13) and D (11 and 12). For each held rotation, two groups fit
both stages and one disjoint group calibrates. The final research pair
was fitted on A+C+D and calibrated on B. Generator checkpoints cover
all nine fits and 675 proposal shards. The 150 held recordings provide
123.31889 hours and 834 chirp/240 trill references including zero-frame
inventory handling. See [the verified protocol](EXPERIMENT_PROTOCOL.md)
and [generator audit](generator_verification.json).

| Primary 0.075 result | Value |
|---|---:|
| Box-only calibration-selected held F2 | 0.3729 |
| Same-split acoustic held F2 | 0.2389 |
| Box-only F2 profile | 474 chirps, 140 trills, 614 TP, 3,322 unmatched, 460 FN |
| Box-only F1 profile | 361 chirps, 103 trills, 464 TP, 1,860 unmatched, 610 FN |
| Box-only equal-budget matches at 2 / 10 / 50 per hour | 76 / 285 / 677 |

The separately fitted 0.05 trial lowered calibration-selected held F2 to
0.2771. Its recall-first cut reached 739/834 chirps and 218/240 trills at
0.201% Raven-relative precision. The 0.075 mined-trace version is the
preferred research scanner for human review. The qualification gate
requires an independent fixed-cutoff pass above 90% recall for **each**
type and above 80% precision. No fresh exhaustive continuous reference
is available. Julia promotion is pending that gate. Unmatched means a
proposal with no match in the reference, and the focused clip packet
cannot establish biological precision.

- [Primary held results](APRIL_RESULTS.md)
- [Lower-floor results](LOWER_FLOOR_RESULTS.md)
- [Primary frozen scanner](FROZEN_APRIL.json), SHA-256 `a349d619969dbca0a2577190540d046e2bba3964ce001d49bd91684bc4a52237`
- [Lower-floor frozen scanner](FROZEN_LOWER_FLOOR.json), SHA-256 `ae022dbe586d914430b9cb9124b63b9a6ebfbaad7c1ac659df5f203b326e9acd`
- Box-only summary SHA-256 `14cde237d08b14bacf1e07a66b2f7c8aaac304c6b8fc23f716583592f27735b9`

Prior benchmark files are under `improvements/dugong_chirp_trill_20261201/`.
The older June manifest matched its published SHA-256
`03d62183a81b45e73990bf41b676ae15741a2db794c0d9dd42898d8375cd50a0`.
Only use the relevant archival reports for historical comparisons.
`REPRODUCE.md` and `MODEL_CARD.md` describe the research scanner,
48 kHz mono audio inputs and Raven export. All heavy artifacts, review
data, models and logs are local and ignored by Git.

Relevant commits include `02ee511` for the primary held results,
`f5e86b6` for the primary scanner freeze, `ed178aa` for the lower-floor
trial, `123ae6f` for the Raven importer, `5291797` for the confirmed
review corrections, `f315876` for the paired comparison tool and
`87a0fb5` for bounded CUDA checkpoint recovery. The shared worktree
contains unrelated user edits. Stage and commit exact experiment paths.
The user asked to keep critical research and validation work with the
main agent. The earlier scoped helper assignments are closed.
