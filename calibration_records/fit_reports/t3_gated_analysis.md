# Protocol 6: gated refits of the re-sealed sessions (T3, r2)

Angles in deg through each fit's own training-only lens; held-out = split.json blocks floor(t/30)%5==4.

## On/A (gate: cross_device_match_and_closure; 74/157 eligible pass; held-out 18/35)

| fit / held-out events | n | median | p90 | ≤5° % | coverage |
|---|---:|---:|---:|---:|---:|
| gated fit M0/gcc · gated held-out | 18 | 1.53 | 23.26 | 77.8 | 1.0 |
| gated fit M0/gcc · all held-out | 35 | 14.81 | 56.47 | 40.0 | 1.0 |
| ungated fit (v4) M0/gcc · gated held-out | 18 | 3.2 | 24.38 | 66.7 | 1.0 |
| ungated fit (v4) M0/gcc · all held-out | 35 | 16.6 | 56.44 | 34.3 | 1.0 |
| pre-reseal gated fit M1/gcc · gated held-out | 18 | 1.76 | 22.62 | 83.3 | 1.0 |
| pre-reseal gated fit M1/gcc · all held-out | 35 | 13.9 | 56.0 | 42.9 | 1.0 |
| D3 baseline (gcc) · gated held-out | 18 | 4.57 | 23.04 | 55.6 | 1.0 |
| D3 baseline (gcc) · all held-out | 35 | 13.0 | 59.46 | 28.6 | 1.0 |

## On/B (gate: cross_device_match_and_closure; 56/139 eligible pass; held-out 17/41)

| fit / held-out events | n | median | p90 | ≤5° % | coverage |
|---|---:|---:|---:|---:|---:|
| gated fit M0/srp · gated held-out | 17 | 3.13 | 53.64 | 52.9 | 1.0 |
| gated fit M0/srp · all held-out | 41 | 7.07 | 50.84 | 43.9 | 0.98 |
| ungated fit (v4) M0/gcc · gated held-out | 17 | 4.51 | 53.59 | 58.8 | 1.0 |
| ungated fit (v4) M0/gcc · all held-out | 41 | 8.17 | 54.47 | 39.0 | 0.98 |
| pre-reseal gated fit M0/srp · gated held-out | 17 | 3.13 | 53.64 | 52.9 | 1.0 |
| pre-reseal gated fit M0/srp · all held-out | 41 | 7.07 | 50.84 | 43.9 | 0.98 |
| D3 baseline (gcc) · gated held-out | 17 | 5.77 | 54.89 | 41.2 | 1.0 |
| D3 baseline (gcc) · all held-out | 41 | 11.49 | 57.07 | 31.7 | 1.0 |

## Boost/A (gate: cross_device_match_and_closure; 68/155 eligible pass; held-out 12/39)

| fit / held-out events | n | median | p90 | ≤5° % | coverage |
|---|---:|---:|---:|---:|---:|
| gated fit M0/gcc · gated held-out | 12 | 3.6 | 18.28 | 58.3 | 1.0 |
| gated fit M0/gcc · all held-out | 39 | 11.76 | 27.01 | 28.2 | 1.0 |
| ungated fit (v4) M0/gcc · gated held-out | 12 | 8.29 | 10.55 | 8.3 | 1.0 |
| ungated fit (v4) M0/gcc · all held-out | 39 | 8.69 | 25.97 | 12.8 | 1.0 |
| pre-reseal gated fit M0/gcc · gated held-out | 12 | 3.6 | 18.28 | 58.3 | 1.0 |
| pre-reseal gated fit M0/gcc · all held-out | 39 | 11.76 | 27.01 | 28.2 | 1.0 |
| D3 baseline (gcc) · gated held-out | 12 | 3.44 | 18.15 | 58.3 | 1.0 |
| D3 baseline (gcc) · all held-out | 39 | 11.14 | 27.92 | 30.8 | 1.0 |

## Boost/B (gate: cross_device_match_and_closure; 71/142 eligible pass; held-out 13/38)

| fit / held-out events | n | median | p90 | ≤5° % | coverage |
|---|---:|---:|---:|---:|---:|
| gated fit M1/srp · gated held-out | 13 | 1.87 | 14.6 | 69.2 | 1.0 |
| gated fit M1/srp · all held-out | 38 | 3.55 | 25.73 | 60.5 | 1.0 |
| ungated fit (v4) M1/gcc · gated held-out | 13 | 6.4 | 28.99 | 46.2 | 1.0 |
| ungated fit (v4) M1/gcc · all held-out | 38 | 7.94 | 26.21 | 31.6 | 1.0 |
| pre-reseal gated fit M1/srp · gated held-out | 13 | 2.16 | 14.34 | 69.2 | 1.0 |
| pre-reseal gated fit M1/srp · all held-out | 38 | 3.63 | 25.72 | 60.5 | 1.0 |
| D3 baseline (gcc) · gated held-out | 13 | 2.57 | 30.45 | 53.8 | 1.0 |
| D3 baseline (gcc) · all held-out | 38 | 8.18 | 26.53 | 36.8 | 1.0 |

## 2026-02-09 v2 profiles re-scored on closure-gated held-out events (no partner rig; no refit)

| device / model / held-out events | n | median | p90 | ≤5° % | coverage |
|---|---:|---:|---:|---:|---:|
| A v2 M1/srp · closure-gated held-out | 24 | 1.28 | 30.09 | 54.2 | 0.83 |
| A v1 eval (gcc) · closure-gated held-out | 24 | 1.58 | 27.96 | 58.3 | 0.83 |
| A D3 baseline (gcc) · closure-gated held-out | 24 | 2.04 | 45.26 | 58.3 | 1.0 |
| A v2 M1/srp · all held-out | 39 | 1.47 | 28.63 | 56.4 | 0.9 |
| A v1 eval (gcc) · all held-out | 39 | 5.65 | 15.69 | 43.6 | 0.9 |
| A D3 baseline (gcc) · all held-out | 39 | 8.17 | 41.5 | 43.6 | 1.0 |
| B v2 M1/gcc · closure-gated held-out | 21 | 4.11 | 22.52 | 57.1 | 0.76 |
| B v1 eval (srp) · closure-gated held-out | 21 | 4.14 | 50.1 | 52.4 | 1.0 |
| B D3 baseline (srp) · closure-gated held-out | 21 | 5.25 | 51.67 | 47.6 | 1.0 |
| B v2 M1/gcc · all held-out | 40 | 4.71 | 22.79 | 55.0 | 0.88 |
| B v1 eval (srp) · all held-out | 40 | 3.55 | 47.33 | 70.0 | 1.0 |
| B D3 baseline (srp) · all held-out | 40 | 3.9 | 47.05 | 62.5 | 1.0 |

## Rotation agreement (rotation_array_to_camera, deg)

| pair | angle |
|---|---:|
| Feb/A vs Nov-On/A | 1.2 |
| Feb/A vs Nov-Boost/A | 0.21 |
| Nov-On/A vs Nov-Boost/A | 1.23 |
| Feb/B vs Nov-On/B | 3.12 |
| Feb/B vs Nov-Boost/B | 3.59 |
| Nov-On/B vs Nov-Boost/B | 1.71 |
| Feb/A vs Feb/B | 3.86 |
| Nov-On/A vs Nov-On/B | 0.17 |
| Nov-Boost/A vs Nov-Boost/B | 0.82 |

Euler xyz (deg): Feb/A [0.77, -0.79, 0.56]; Feb/B [4.32, 0.54, 1.29]; Nov-Boost/A [0.76, -0.63, 0.43]; Nov-Boost/B [1.25, -0.55, -0.23]; Nov-On/A [1.38, -0.16, 1.38]; Nov-On/B [1.32, -0.29, 1.46]

## Fitted inner f vs checkerboard (diagnostic M1 on all events of the population)

| session | est | checkerboard f | gated M1 f (ratio, n) | ungated M1 f (ratio) |
|---|---|---:|---:|---:|
| On/A | gcc | 1333.7 | 1383.1 (1.037, 74) | 1656.4 (1.242) |
| On/A | srp | 1333.7 | 1385.7 (1.039, 74) | 1872.3 (1.404) |
| On/B | gcc | 1333.7 | 1329.3 (0.997, 56) | 1362.3 (1.021) |
| On/B | srp | 1333.7 | 1325.5 (0.994, 56) | 1366.6 (1.025) |
| Boost/A | gcc | 1520.1 | 1577.9 (1.038, 68) | 1797.7 (1.183) |
| Boost/A | srp | 1520.1 | 1575.4 (1.036, 68) | 1665.8 (1.096) |
| Boost/B | gcc | 1520.1 | 1603.4 (1.055, 71) | 1758.3 (1.157) |
| Boost/B | srp | 1520.1 | 1638.3 (1.078, 71) | 1673.3 (1.101) |

## Transfer tests (no refit)

- Boost/A ← clicker_20260209_A_v2.json: rotation vs this session 0.21 deg; gated held-out median 2.99 (n 12), all gated eligible median 1.87 (n 68)
- On/B ← clicker_20260209_B_v2.json: rotation vs this session 3.12 deg; gated held-out median 5.98 (n 17), all gated eligible median 5.61 (n 56)

## Events gained by the marked-only label policy (re-seal)

| session | eligible pre / r2 | gate pass pre / r2 | held-out pass pre / r2 |
|---|---:|---:|---:|
| On/A | 122 / 157 | 66 / 74 | 15 / 18 |
| On/B | 139 / 139 | 56 / 56 | 17 / 17 |
| Boost/A | 153 / 155 | 68 / 68 | 12 / 12 |
| Boost/B | 131 / 142 | 64 / 71 | 13 / 13 |
