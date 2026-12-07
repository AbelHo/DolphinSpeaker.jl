# Archived calibration profiles

Profiles that were installed and later **superseded** by a revision of the same calibration campaign. Their registry
entries (in `../registry_v2_1.json`) have `status: superseded` and name `archive/<file>`, so profile selection never picks
them. They are kept, unchanged (same sha256), so that results made with them stay traceable. Do not delete them, and do
not use them for new work. The profiles in use are listed in [`../README.md`](../README.md).

| Archived file | Superseded by | Why |
|---|---|---|
| `calf_hk_old__uhd_20__20231006.json` | `calf_hk_old__uhd_20__20231006__r2.json` | First old-device fit under protocol generic-3. |
| `gopro_d3_A__hs_boost__20261203.json` | `gopro_d3_A__hs_boost__20261203__r2.json` | First install of the merged 11-25 + 12-03 fit, made before the focal-bounds fix (commit ac45ecf). The refit is identical except for provenance. |
| `gopro_d3_A__off__20261203.json` | `gopro_d3_A__off__20261203__r2.json` | Same as above; identical refit except for provenance. |
| `gopro_d3_B__hs_eis__20261203.json` | `gopro_d3_B__hs_eis__20261203__r2.json` | Same as above; identical refit except for provenance. |
| `gopro_d3_B__off__20261203.json` | `gopro_d3_B__off__20261203__r2.json` | Same campaign, before the focal-bounds fix. The bug stopped the focal correction (M1) from competing, so this fit used rotation only. |

**More about the first two rows.**
- **Old device (generic-3):** sync was timed by the tone-onset rule, and there was no picture-lag correction. Held-out was
  2.44° vs 2.22° uncalibrated. r2 uses the matched-filter sync and the 0.207 s picture lag (generic-4), the user's
  re-review, and the refit.
- **B off:** this fit's held-out was 2.45° (B's own board focal 1370 px). r2 uses M1 at 1240 px: held-out 1.81°.

Details:
- `calibration_records/fit_reports/t30_transfer_20261207.md` (the 12-03 profiles and the fix);
- `docs/clicker_calibration_v2_handoff.md` §7 (old device);
- `registry_changes.log` (the supersede and archive steps).

**Installs never reuse a name that exists here.** A future install picks the next free `__rN` name: names in this folder
count as taken.
