### Session B device B: v2 M1/srp, EIS none

#### Held-out replay (reference = v2 training lens)

| metric | v2 training-only | D3 baseline |
|---|---:|---:|
| eligible events | 13 | 13 |
| median angle (deg) | 1.87 | 1.67 |
| p80 angle (deg) | 9.9 | 10.48 |
| p90 angle (deg) | 14.6 | 15.45 |
| within 5 deg (% of eligible) | 69.2 | 69.2 |
| within 10 deg (% of eligible) | 76.9 | 76.9 |
| coverage valid/eligible | 1.0 | 1.0 |
| in frame / eligible | 1.0 | 1.0 |
| median px (in frame) | 55.9 | 56.4 |
| p90 px (in frame) | 431.4 | 457.0 |

#### All eligible (reference = v2 deployment lens)

| metric | v2 deploy | D3 baseline |
|---|---:|---:|
| eligible events | 71 | 71 |
| median angle (deg) | 3.01 | 2.56 |
| p80 angle (deg) | 23.84 | 22.24 |
| p90 angle (deg) | 42.15 | 37.78 |
| within 5 deg (% of eligible) | 64.8 | 64.8 |
| within 10 deg (% of eligible) | 67.6 | 67.6 |
| coverage valid/eligible | 1.0 | 1.0 |
| in frame / eligible | 0.859 | 0.901 |
| median px (in frame) | 86.7 | 71.8 |
| p90 px (in frame) | 762.4 | 758.8 |

#### EIS (IORI) convention, stage B on training blocks (model M1; selected: none)

| candidate | LOBO mean-median | pooled p90 | improvement vs none | median train dev | small-dev change | image rot change | too good |
|---|---:|---:|---:|---:|---:|---:|---|
| none | 8.288 | 45.97 | 0.0 | – | – | – |  |
| wxyz/s+1/(x,y,z) | 8.287 | 45.97 | 0.0 | 0.01 | 0.01 | 0.01 | false |
| wxyz/s+1/(-x,-y,z) | 8.284 | 45.96 | 0.003 | 0.01 | 0.0 | 0.01 | false |
| wxyz/s+1/(-y,x,z) | 8.286 | 45.98 | 0.002 | 0.01 | 0.01 | 0.0 | false |
| wxyz/s+1/(y,-x,z) | 8.286 | 45.96 | 0.002 | 0.01 | 0.0 | 0.01 | false |
| wxyz/s+1/(x,-y,-z) | 8.289 | 45.97 | -0.001 | 0.01 | 0.01 | 0.01 | false |
| wxyz/s+1/(-x,y,-z) | 8.29 | 45.97 | -0.002 | 0.01 | 0.0 | 0.01 | false |
| wxyz/s+1/(y,x,-z) | 8.288 | 45.97 | -0.0 | 0.01 | 0.01 | 0.0 | false |
| wxyz/s+1/(-y,-x,-z) | 8.29 | 45.98 | -0.003 | 0.01 | 0.0 | 0.01 | false |
| wxyz/s-1/(x,y,z) | 8.288 | 45.97 | -0.0 | 0.01 | 0.01 | 0.01 | false |
| wxyz/s-1/(-x,-y,z) | 8.291 | 45.97 | -0.003 | 0.01 | 0.0 | 0.01 | false |
| wxyz/s-1/(-y,x,z) | 8.289 | 45.96 | -0.002 | 0.01 | 0.01 | 0.0 | false |
| wxyz/s-1/(y,-x,z) | 8.289 | 45.98 | -0.002 | 0.01 | 0.0 | 0.01 | false |
| wxyz/s-1/(x,-y,-z) | 8.287 | 45.97 | 0.001 | 0.01 | 0.01 | 0.01 | false |
| wxyz/s-1/(-x,y,-z) | 8.285 | 45.97 | 0.002 | 0.01 | 0.0 | 0.01 | false |
| wxyz/s-1/(y,x,-z) | 8.287 | 45.97 | 0.0 | 0.01 | 0.01 | 0.0 | false |
| wxyz/s-1/(-y,-x,-z) | 8.284 | 45.96 | 0.003 | 0.01 | 0.0 | 0.01 | false |
| xyzw/s+1/(x,y,z) | 8.283 | 45.97 | 0.005 | 0.01 | 0.01 | 0.12 | false |
| xyzw/s+1/(-x,-y,z) | 8.288 | 45.96 | -0.0 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s+1/(-y,x,z) | 8.286 | 45.96 | 0.002 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s+1/(y,-x,z) | 8.29 | 45.98 | -0.002 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s+1/(x,-y,-z) | 8.287 | 45.98 | 0.0 | 0.01 | 0.01 | 0.12 | false |
| xyzw/s+1/(-x,y,-z) | 8.285 | 45.96 | 0.003 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s+1/(y,x,-z) | 8.284 | 45.98 | 0.004 | 0.01 | 0.01 | 0.11 | false |
| xyzw/s+1/(-y,-x,-z) | 8.288 | 45.96 | -0.0 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s-1/(x,y,z) | 8.286 | 45.96 | 0.002 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s-1/(-x,-y,z) | 8.288 | 45.98 | -0.0 | 0.01 | 0.01 | 0.12 | false |
| xyzw/s-1/(-y,x,z) | 8.289 | 45.96 | -0.001 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s-1/(y,-x,z) | 8.284 | 45.98 | 0.003 | 0.01 | 0.01 | 0.11 | false |
| xyzw/s-1/(x,-y,-z) | 8.287 | 45.96 | 0.0 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s-1/(-x,y,-z) | 8.285 | 45.97 | 0.003 | 0.01 | 0.01 | 0.12 | false |
| xyzw/s-1/(y,x,-z) | 8.289 | 45.98 | -0.002 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s-1/(-y,-x,-z) | 8.285 | 45.96 | 0.002 | 0.01 | 0.01 | 0.01 | false |

