### Session A device A: v2 M0/gcc, EIS none

#### Held-out replay (reference = v2 training lens)

| metric | v2 training-only | D3 baseline |
|---|---:|---:|
| eligible events | 18 | 18 |
| median angle (deg) | 1.53 | 4.57 |
| p80 angle (deg) | 4.35 | 6.62 |
| p90 angle (deg) | 23.26 | 23.04 |
| within 5 deg (% of eligible) | 77.8 | 55.6 |
| within 10 deg (% of eligible) | 83.3 | 83.3 |
| coverage valid/eligible | 1.0 | 1.0 |
| in frame / eligible | 1.0 | 0.944 |
| median px (in frame) | 47.8 | 154.4 |
| p90 px (in frame) | 638.2 | 680.2 |

#### All eligible (reference = v2 deployment lens)

| metric | v2 deploy | D3 baseline |
|---|---:|---:|
| eligible events | 74 | 74 |
| median angle (deg) | 2.08 | 4.69 |
| p80 angle (deg) | 19.05 | 19.87 |
| p90 angle (deg) | 34.96 | 37.54 |
| within 5 deg (% of eligible) | 60.8 | 52.7 |
| within 10 deg (% of eligible) | 66.2 | 64.9 |
| coverage valid/eligible | 1.0 | 1.0 |
| in frame / eligible | 0.959 | 0.905 |
| median px (in frame) | 56.5 | 154.9 |
| p90 px (in frame) | 757.3 | 844.8 |

#### EIS (IORI) convention, stage B on training blocks (model M0; selected: none)

| candidate | LOBO mean-median | pooled p90 | improvement vs none | median train dev | small-dev change | image rot change | too good |
|---|---:|---:|---:|---:|---:|---:|---|
| none | 6.286 | 33.01 | 0.0 | – | – | – |  |
| wxyz/s+1/(x,y,z) | 6.285 | 33.01 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-x,-y,z) | 6.287 | 33.01 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-y,x,z) | 6.285 | 33.01 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(y,-x,z) | 6.286 | 33.01 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(x,-y,-z) | 6.285 | 33.01 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-x,y,-z) | 6.287 | 33.01 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(y,x,-z) | 6.285 | 33.01 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-y,-x,-z) | 6.286 | 33.01 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(x,y,z) | 6.287 | 33.01 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-x,-y,z) | 6.285 | 33.01 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-y,x,z) | 6.286 | 33.01 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(y,-x,z) | 6.285 | 33.01 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(x,-y,-z) | 6.287 | 33.01 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-x,y,-z) | 6.285 | 33.01 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(y,x,-z) | 6.286 | 33.01 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-y,-x,-z) | 6.285 | 33.01 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(x,y,z) | 6.286 | 33.01 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-x,-y,z) | 6.286 | 33.01 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-y,x,z) | 6.286 | 33.01 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(y,-x,z) | 6.286 | 33.01 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(x,-y,-z) | 6.286 | 33.01 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-x,y,-z) | 6.286 | 33.01 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(y,x,-z) | 6.286 | 33.01 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-y,-x,-z) | 6.286 | 33.01 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(x,y,z) | 6.286 | 33.01 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-x,-y,z) | 6.286 | 33.01 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-y,x,z) | 6.286 | 33.01 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(y,-x,z) | 6.286 | 33.01 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(x,-y,-z) | 6.286 | 33.01 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-x,y,-z) | 6.286 | 33.01 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(y,x,-z) | 6.286 | 33.01 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-y,-x,-z) | 6.286 | 33.01 | -0.0 | 0.0 | 0.0 | 0.0 | false |

