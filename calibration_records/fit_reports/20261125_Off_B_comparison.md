### Session B device B: v2 M1/srp, EIS none

#### Held-out replay (reference = v2 training lens)

| metric | v2 training-only | D3 baseline |
|---|---:|---:|
| eligible events | 10 | 10 |
| median angle (deg) | 15.44 | 7.99 |
| p80 angle (deg) | 40.93 | 43.76 |
| p90 angle (deg) | 43.91 | 47.07 |
| within 5 deg (% of eligible) | 40.0 | 0.0 |
| within 10 deg (% of eligible) | 40.0 | 50.0 |
| coverage valid/eligible | 0.9 | 0.8 |
| in frame / eligible | 0.9 | 0.7 |
| median px (in frame) | 432.6 | 267.9 |
| p90 px (in frame) | 1065.1 | 1112.9 |

#### All eligible (reference = v2 deployment lens)

| metric | v2 deploy | D3 baseline |
|---|---:|---:|
| eligible events | 59 | 59 |
| median angle (deg) | 1.4 | 6.25 |
| p80 angle (deg) | 8.84 | 11.2 |
| p90 angle (deg) | 33.17 | 27.07 |
| within 5 deg (% of eligible) | 71.2 | 25.4 |
| within 10 deg (% of eligible) | 81.4 | 71.2 |
| coverage valid/eligible | 0.966 | 0.932 |
| in frame / eligible | 0.949 | 0.831 |
| median px (in frame) | 40.2 | 204.1 |
| p90 px (in frame) | 554.6 | 465.0 |

#### EIS (IORI) convention, stage B on training blocks (model M1; selected: none)

| candidate | LOBO mean-median | pooled p90 | improvement vs none | median train dev | small-dev change | image rot change | too good |
|---|---:|---:|---:|---:|---:|---:|---|
| none | 5.16 | 10.17 | 0.0 | – | – | – |  |
| wxyz/s+1/(x,y,z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-x,-y,z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-y,x,z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(y,-x,z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(x,-y,-z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-x,y,-z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(y,x,-z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-y,-x,-z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(x,y,z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-x,-y,z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-y,x,z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(y,-x,z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(x,-y,-z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-x,y,-z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(y,x,-z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-y,-x,-z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(x,y,z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-x,-y,z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-y,x,z) | 5.16 | 10.17 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(y,-x,z) | 5.16 | 10.17 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(x,-y,-z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-x,y,-z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(y,x,-z) | 5.16 | 10.17 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-y,-x,-z) | 5.16 | 10.17 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(x,y,z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-x,-y,z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-y,x,z) | 5.16 | 10.17 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(y,-x,z) | 5.16 | 10.17 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(x,-y,-z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-x,y,-z) | 5.16 | 10.17 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(y,x,-z) | 5.16 | 10.17 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-y,-x,-z) | 5.16 | 10.17 | -0.0 | 0.0 | 0.0 | 0.0 | false |

