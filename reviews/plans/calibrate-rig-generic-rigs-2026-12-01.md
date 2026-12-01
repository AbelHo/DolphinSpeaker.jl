# Plan: make the "any rig" promise true (review group B) — 2026-12-01

Status: **approved by the user 2026-12-01, with phase 2 (the old device) added.** Owner: one fresh **claude opus / high** agent (the work is mostly
Julia design across preparation, fit and runtime; one agent, no hand-offs). Source:
`reviews/calibrate_rig_review_2026-12-01.md`, group B (I03, I05, I06, I08, I12, I21, M02), plus the items T28
left open.

## Goal

The turnkey process must calibrate and run a rig that is neither GoPro nor a three-hydrophone D3 array, e.g. a
generic camera without serial number, a four-hydrophone tetrahedron, a microphone array in air, AIFF/FLAC audio.
Today such a rig passes S0–S5 and then fails at S6 or gives wrong directions. The A/B (GoPro + D3) results must
not change: the D3 protocol, preregistrations v1–v7 and acceptance_v1 stay frozen.

## Work items

1. **Generic estimator and gate for the fit (I03).**
   - Preparation already writes GCC delays for any N. S6 must use only estimators the rig has: GCC least squares
     for every rig; SRP only where preparation produced it (D3 today).
   - New generic quality gate: the least-squares delay residual (`click_quality`, T20) with the rig's own
     reference sensor and geometry, in place of the D3 closure (which only exists for N = 3 and the D3 layout).
   - The criteria go into a NEW preregistration (`preregistration_generic_v1`, written BEFORE any generic fit
     is evaluated): gate threshold, model ladder, held-out rule. D3 keeps v6/v7 and acceptance_v1.
   - The legacy three-channel delay-table helper (sensor 3 = reference) stays untouched; a `_2` copy takes the
     reference from `rig.json`.
2. **Image circle only where it exists (I05).** Require a circle in S6 only for a camera + mode known to have one
   (GoPro Off) or when S2 detected one. Store where the stabilisation label came from (metadata vs default) and
   the detected circle separately. A rectangular non-GoPro "Off" camera then fits normally.
3. **One camera identity, end to end (I06).** One canonical key function used by board output, session,
   fit, acceptance, install and runtime. Order: serial when present; else make + model + the user's camera
   name from `rig.json` (`camera.match`). Per-clip identities are kept and must agree across the calibration
   inputs. Files with no identifying metadata use the rig's camera name (the person chose the rig).
4. **Fit uses the calibration take's sound speed (I08).** The rig's (or the person's measured) speed goes into
   the generic fit config and the profile's provenance. D3 keeps 1530 (frozen protocol); deployment speed stays
   configurable per run.
5. **Array-aware Impulse6 / SRP and flags (I12).** New `_2` SRP search and three-channel gate using the profile's
   array basis: full sphere for non-planar arrays, the front hemisphere (`front_hint`) for planar ones; the gate
   flags are computed only when a gated method is requested. D3 keeps the existing estimator for compatibility.
6. **Any accepted audio format at runtime (I21).** The calibrated runners (`run_contiguous_folders_multitdoa_2`,
   `run_contiguous_folders_calibrated_2_1`, the setter) use the same ffprobe-based inventory as S0 and decode
   non-WAV through ffmpeg; until a format decodes, refuse it plainly instead of silently dropping a chapter.
7. **Degenerate delays (M02).** Reject a zero or non-normalisable direction before the norm tolerance
   (`impossible_tdoa`), so a compact array never returns `ok` with NaN.
8. **T28 leftovers.**
   - `run_contiguous_folders_calibrated_2_1` (through `run_contiguous_folders_2`) still maps frames by nominal fps
     and places files by container durations: move it to T28's exact-PTS / sample-timeline helpers (new `_2`
     functions; the legacy mapper stays). Prove Tutti A frames identical where the GoPro is constant-frame-rate.
   - Chapter-setting checks compare GoPro keys only: add the generic equivalent from item 3.
   - The fit-protocol readability check also before S1 ("Check my data").

9. **The best lens model is found automatically (user, 2026-12-01).** S2 fits every supported lens family
   (brown_conrady, a fisheye/Kannala–Brandt family, superview2d, …) and picks the one with the lowest held-out
   board error by a rule fixed in advance (written in the generic preregistration, with a tie rule that prefers
   the simpler family). The choice and every family's error go into the report. No camera-name rule decides it.
10. **Recordings that are not continuous: each pair synced on its own.** A `sync.mode = "per_recording"` (or
    detected from gaps between files) processes every video + recorder pair separately, with its own sync,
    in discovery, preparation, the runtime and the spot check.
11. **Sync tone method.** New `rig.json` sync method `sync_tone`: a tone fed to the camera audio and to one recorder
    channel (band, channel). It reuses the logic of `findVidAudioBlip` / `findAudioBlip` (`src/synchronization.jl`,
    as `process_one_set` does with band 2900–3100 Hz) through new `_2` wrappers; the old functions stay untouched.

## Phase 2: the old device (after phase 1 passes)

Rig "OLD" (`rigs/calf_hk_old.json`): IP camera, HEVC 3840×2160 at 20 fps, μ-law 8 kHz camera audio; NI recorder
FLAC 4 channels at 500 kHz. Array = `set_device__calf_hk` (0.4 m triangle, angles 150°/−90°/30°, channels 1–3,
reference 3); channel 4 = sync tone. The user confirmed the rig did not change from 2023-03 to 2025-10.
- Checkerboard: `$CALF_ROOT/Calibration/Checkerboard_Calibration/2023-03-31` (three `.mkv`; a folder of 352 PNG
  frames from one of them).
- Clicker: `$CALF_ROOT/Clicktest/20231006` (two 6-min pairs).
- Dolphin recording (S8 spot check): `$CALF_ROOT/upload/Two-way/Two-way_2males_06_10_2025/Old_device` (six pairs
  with small gaps; ignore the `UW taptest` subfolder).
- The whole campaign runs through the driver/app as a biologist would. **AI pre-marks: codex terra, but STOP and
  ask (lead → user) before launching them.**
- **Compare** the old way (`set_device__calf_hk()` + `process_folder`, linear 54°×34° field of view) with the new
  profile + `run_contiguous_folders_multitdoa_2`-style per-pair runs (Impulse1–6): held-out clicker angular error
  per method, and the dolphin spot check (galleries for the user to judge).

## Validation

- **Synthetic end to end through the driver (no AI, no person: the review is simulated with the true marks):**
  (a) a non-GoPro camera with no serial, rectangular image, Brown–Conrady lens, four-hydrophone tetrahedron,
  FLAC; (b) a planar three-microphone array in air (343 m/s) with AIFF audio; (c) a non-D3 triangle in the XZ
  plane with a front hint. Each must reach "fitted", select its profile at runtime and put the dots within the
  expected error on the synthetic source.
- **A/B unchanged:** the T18 comparison (lenses, events, fits within 0.018°, verdicts) and Tutti A Impulse1 frames
  and pixels identical; all existing suites green.
- If the user has a real non-GoPro or 4+ channel recording with a clicker and a checkerboard, run it once at the
  end (the agent asks before runs > 30 min).

## Rules

- No git (the lead commits). Pre-2026-11-16 functions untouched (`_2` copies). No AI annotation runs.
  Heavy Julia on this machine: `taskset -c 16-27`, one at a time (local note, never in code).
- `brown_conrady` focal scaling (M1) for non-GoPro cameras: in scope only if item 1 needs it for case (a);
  otherwise M0 (rotation only) for brown_conrady stays, refused clearly for M1.
- DONE: per item fixed / changed approach / not done, tests, files, open issues.

## Out of scope

Windows/macOS test runs; M3 delay offsets for N > 3 (diagnostic only); the guide's screenshots.
