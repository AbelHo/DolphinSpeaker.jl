# Registry snapshot (test fixture)

`registry_v2.json` and the eight profiles it lists, exactly as committed at 089feaa ("mark the Nov-2026 A profiles
provisional per acceptance_v1"), the last commit before the 2026-12-03 installs. The registry tests
(test_profile_registry.jl, test_v2_install.jl, test_t28_fixes.jl) read THIS copy, so a real install into
src/clicker_calibration/calibrations/ does not change what they expect. The live registry has its own light
validity check (schema, files, hashes, one active entry per selection key) in test_profile_registry.jl.
Do not update these files when profiles are installed.
