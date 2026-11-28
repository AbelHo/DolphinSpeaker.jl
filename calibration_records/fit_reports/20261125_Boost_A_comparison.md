### Session A device A: v2 M0/gcc, EIS none

#### Held-out replay (reference = v2 training lens)

| metric | v2 training-only | D3 baseline | transfer clicker_20260209_A_v2.json |
|---|---:|---:|---:|
| eligible events | 12 | 12 | 12 |
| median angle (deg) | 3.6 | 3.44 | 2.99 |
| p80 angle (deg) | 15.58 | 16.25 | 16.57 |
| p90 angle (deg) | 18.28 | 18.15 | 19.24 |
| within 5 deg (% of eligible) | 58.3 | 58.3 | 58.3 |
| within 10 deg (% of eligible) | 66.7 | 58.3 | 58.3 |
| coverage valid/eligible | 1.0 | 1.0 | 1.0 |
| in frame / eligible | 1.0 | 1.0 | 1.0 |
| median px (in frame) | 144.6 | 132.6 | 100.7 |
| p90 px (in frame) | 523.2 | 530.7 | 554.8 |

#### All eligible (reference = v2 deployment lens)

| metric | v2 deploy | D3 baseline | transfer clicker_20260209_A_v2.json |
|---|---:|---:|---:|
| eligible events | 68 | 68 | 68 |
| median angle (deg) | 1.97 | 2.33 | 1.87 |
| p80 angle (deg) | 21.04 | 21.43 | 21.61 |
| p90 angle (deg) | 40.89 | 42.87 | 42.15 |
| within 5 deg (% of eligible) | 64.7 | 64.7 | 64.7 |
| within 10 deg (% of eligible) | 66.2 | 66.2 | 66.2 |
| coverage valid/eligible | 1.0 | 1.0 | 1.0 |
| in frame / eligible | 0.897 | 0.912 | 0.882 |
| median px (in frame) | 56.7 | 70.3 | 57.5 |
| p90 px (in frame) | 772.2 | 723.4 | 784.9 |

#### EIS (IORI) convention, stage B on training blocks (model M0; selected: none)

| candidate | LOBO mean-median | pooled p90 | improvement vs none | median train dev | small-dev change | image rot change | too good |
|---|---:|---:|---:|---:|---:|---:|---|
| none | 7.551 | 47.05 | 0.0 | – | – | – |  |
| wxyz/s+1/(x,y,z) | 7.551 | 47.05 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-x,-y,z) | 7.551 | 47.05 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-y,x,z) | 7.55 | 47.05 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(y,-x,z) | 7.552 | 47.05 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(x,-y,-z) | 7.551 | 47.05 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-x,y,-z) | 7.55 | 47.05 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(y,x,-z) | 7.551 | 47.05 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-y,-x,-z) | 7.55 | 47.05 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(x,y,z) | 7.551 | 47.05 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-x,-y,z) | 7.551 | 47.05 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-y,x,z) | 7.552 | 47.05 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(y,-x,z) | 7.55 | 47.05 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(x,-y,-z) | 7.55 | 47.05 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-x,y,-z) | 7.551 | 47.05 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(y,x,-z) | 7.55 | 47.05 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-y,-x,-z) | 7.551 | 47.05 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(x,y,z) | 7.551 | 47.05 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-x,-y,z) | 7.551 | 47.05 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-y,x,z) | 7.552 | 47.05 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(y,-x,z) | 7.55 | 47.05 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(x,-y,-z) | 7.551 | 47.05 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-x,y,-z) | 7.551 | 47.05 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(y,x,-z) | 7.55 | 47.05 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-y,-x,-z) | 7.551 | 47.05 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(x,y,z) | 7.551 | 47.05 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-x,-y,z) | 7.551 | 47.05 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-y,x,z) | 7.552 | 47.05 | -0.001 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(y,-x,z) | 7.55 | 47.05 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(x,-y,-z) | 7.551 | 47.05 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-x,y,-z) | 7.551 | 47.05 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(y,x,-z) | 7.55 | 47.05 | 0.001 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-y,-x,-z) | 7.551 | 47.05 | -0.001 | 0.0 | 0.0 | 0.0 | false |

