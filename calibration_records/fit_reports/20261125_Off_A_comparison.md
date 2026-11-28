### Session A device A: v2 M1/srp, EIS none

#### Held-out replay (reference = v2 training lens)

| metric | v2 training-only | D3 baseline |
|---|---:|---:|
| eligible events | 10 | 10 |
| median angle (deg) | 28.15 | 30.92 |
| p80 angle (deg) | 41.06 | 42.96 |
| p90 angle (deg) | 42.17 | 44.62 |
| within 5 deg (% of eligible) | 40.0 | 20.0 |
| within 10 deg (% of eligible) | 40.0 | 40.0 |
| coverage valid/eligible | 0.9 | 0.9 |
| in frame / eligible | 0.9 | 0.6 |
| median px (in frame) | 650.9 | 214.3 |
| p90 px (in frame) | 1043.2 | 786.7 |

#### All eligible (reference = v2 deployment lens)

| metric | v2 deploy | D3 baseline |
|---|---:|---:|
| eligible events | 63 | 63 |
| median angle (deg) | 1.49 | 6.32 |
| p80 angle (deg) | 8.11 | 12.15 |
| p90 angle (deg) | 23.2 | 21.92 |
| within 5 deg (% of eligible) | 66.7 | 27.0 |
| within 10 deg (% of eligible) | 81.0 | 71.4 |
| coverage valid/eligible | 0.968 | 0.937 |
| in frame / eligible | 0.937 | 0.841 |
| median px (in frame) | 43.2 | 212.4 |
| p90 px (in frame) | 456.9 | 402.4 |

#### EIS (IORI) convention, stage B on training blocks (model M1; selected: none)

| candidate | LOBO mean-median | pooled p90 | improvement vs none | median train dev | small-dev change | image rot change | too good |
|---|---:|---:|---:|---:|---:|---:|---|
| none | 3.153 | 10.31 | 0.0 | – | – | – |  |
| wxyz/s+1/(x,y,z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-x,-y,z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-y,x,z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(y,-x,z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(x,-y,-z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-x,y,-z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(y,x,-z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s+1/(-y,-x,-z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(x,y,z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-x,-y,z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-y,x,z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(y,-x,z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(x,-y,-z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-x,y,-z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(y,x,-z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| wxyz/s-1/(-y,-x,-z) | 3.153 | 10.31 | 0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(x,y,z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-x,-y,z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-y,x,z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(y,-x,z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(x,-y,-z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-x,y,-z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(y,x,-z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s+1/(-y,-x,-z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(x,y,z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-x,-y,z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-y,x,z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(y,-x,z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(x,-y,-z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-x,y,-z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(y,x,-z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |
| xyzw/s-1/(-y,-x,-z) | 3.153 | 10.31 | -0.0 | 0.0 | 0.0 | 0.0 | false |

