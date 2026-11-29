# Calibration records (committed provenance)

Small, durable copies of the inputs and decisions behind the installed v2 profiles
(`src/clicker_calibration/calibrations/`). The full working outputs live in the git-ignored
`calibration_runs/`, which a fresh checkout does not have.

- `preregistration/`: the pre-registered selection protocols v1 to v6. Each later version amends and never edits the earlier ones. The disclosures inside each file record what had been seen.
- `intrinsics/A/<mode>/`: checkerboard lens models (`intrinsics.json`, which the profiles reference by sha256) and their reports. `COVERAGE.md` and `SUMMARY.md` summarise all A runs; the images are in `calibration_runs/intrinsics/A/<mode>/qa/`.
- `fit_drivers/`: the exact scripts that produced the 2026-11-25 session fits and the gated analysis.
- `rollout/`: drivers of the real-recording rollouts of the calibrated runner (results in the process doc §5).
- `prepare_plans/`: the prepare_v2 session plans (input files, pairing, settings).
- `fit_reports/`: per-session comparison tables (held-out, baseline, transfer, EIS stage).

Sealed annotations and prepared events are not copied here because of their size. They are under
`calibration_runs/clicker_20261125/prepare_v2/<Mode>/<rig>/`, and their hashes are bound in the
pre-registrations and profiles.
