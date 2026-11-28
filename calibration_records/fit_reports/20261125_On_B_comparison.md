### Session B device B: v2 M0/srp, EIS none

#### Held-out replay (reference = v2 training lens)

| metric | v2 training-only | D3 baseline | transfer clicker_20260209_B_v2.json |
|---|---:|---:|---:|
| eligible events | 17 | 17 | 17 |
| median angle (deg) | 3.13 | 6.5 | 5.98 |
| p80 angle (deg) | 33.39 | 35.64 | 32.28 |
| p90 angle (deg) | 53.64 | 54.81 | 52.64 |
| within 5 deg (% of eligible) | 52.9 | 29.4 | 11.8 |
| within 10 deg (% of eligible) | 52.9 | 52.9 | 58.8 |
| coverage valid/eligible | 1.0 | 1.0 | 1.0 |
| in frame / eligible | 1.0 | 0.941 | 0.765 |
| median px (in frame) | 129.7 | 289.3 | 290.0 |
| p90 px (in frame) | 1566.2 | 1655.0 | 1750.4 |

#### All eligible (reference = v2 deployment lens)

| metric | v2 deploy | D3 baseline | transfer clicker_20260209_B_v2.json |
|---|---:|---:|---:|
| eligible events | 56 | 56 | 56 |
| median angle (deg) | 2.54 | 5.27 | 5.61 |
| p80 angle (deg) | 21.02 | 21.56 | 21.2 |
| p90 angle (deg) | 39.8 | 47.26 | 38.37 |
| within 5 deg (% of eligible) | 58.9 | 46.4 | 37.5 |
| within 10 deg (% of eligible) | 64.3 | 58.9 | 62.5 |
| coverage valid/eligible | 0.964 | 1.0 | 0.964 |
| in frame / eligible | 0.929 | 0.911 | 0.768 |
| median px (in frame) | 73.7 | 198.1 | 177.2 |
| p90 px (in frame) | 1001.8 | 1113.5 | 1068.9 |

#### EIS (IORI) convention, stage B on training blocks (model M0; selected: none)

| candidate | LOBO mean-median | pooled p90 | improvement vs none | median train dev | small-dev change | image rot change | too good |
|---|---:|---:|---:|---:|---:|---:|---|
| none | 8.254 | 41.98 | 0.0 | – | – | – |  |
| wxyz/s+1/(x,y,z) | 8.256 | 41.99 | -0.002 | 0.01 | 0.01 | 0.03 | false |
| wxyz/s+1/(-x,-y,z) | 8.256 | 41.97 | -0.002 | 0.01 | 0.01 | 0.01 | false |
| wxyz/s+1/(-y,x,z) | 8.255 | 41.98 | -0.0 | 0.01 | 0.0 | 0.01 | false |
| wxyz/s+1/(y,-x,z) | 8.258 | 41.98 | -0.004 | 0.01 | 0.01 | 0.01 | false |
| wxyz/s+1/(x,-y,-z) | 8.253 | 41.97 | 0.001 | 0.01 | 0.01 | 0.03 | false |
| wxyz/s+1/(-x,y,-z) | 8.252 | 41.98 | 0.003 | 0.01 | 0.01 | 0.01 | false |
| wxyz/s+1/(y,x,-z) | 8.253 | 41.97 | 0.002 | 0.01 | 0.01 | 0.02 | false |
| wxyz/s+1/(-y,-x,-z) | 8.252 | 41.98 | 0.002 | 0.01 | 0.0 | 0.01 | false |
| wxyz/s-1/(x,y,z) | 8.252 | 41.96 | 0.002 | 0.01 | 0.01 | 0.03 | false |
| wxyz/s-1/(-x,-y,z) | 8.252 | 41.99 | 0.002 | 0.01 | 0.01 | 0.0 | false |
| wxyz/s-1/(-y,x,z) | 8.254 | 41.98 | 0.0 | 0.01 | 0.0 | 0.01 | false |
| wxyz/s-1/(y,-x,z) | 8.251 | 41.97 | 0.004 | 0.01 | 0.01 | 0.02 | false |
| wxyz/s-1/(x,-y,-z) | 8.256 | 41.99 | -0.002 | 0.01 | 0.01 | 0.03 | false |
| wxyz/s-1/(-x,y,-z) | 8.257 | 41.97 | -0.003 | 0.01 | 0.01 | 0.01 | false |
| wxyz/s-1/(y,x,-z) | 8.256 | 41.99 | -0.002 | 0.01 | 0.01 | 0.02 | false |
| wxyz/s-1/(-y,-x,-z) | 8.257 | 41.98 | -0.002 | 0.01 | 0.0 | 0.01 | false |
| xyzw/s+1/(x,y,z) | 8.253 | 41.97 | 0.002 | 0.01 | 0.01 | 0.02 | false |
| xyzw/s+1/(-x,-y,z) | 8.255 | 41.99 | -0.001 | 0.01 | 0.01 | 0.02 | false |
| xyzw/s+1/(-y,x,z) | 8.253 | 41.97 | 0.001 | 0.01 | 0.01 | 0.02 | false |
| xyzw/s+1/(y,-x,z) | 8.255 | 41.99 | -0.001 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s+1/(x,-y,-z) | 8.253 | 41.99 | 0.001 | 0.01 | 0.01 | 0.02 | false |
| xyzw/s+1/(-x,y,-z) | 8.256 | 41.97 | -0.002 | 0.01 | 0.01 | 0.02 | false |
| xyzw/s+1/(y,x,-z) | 8.252 | 41.97 | 0.003 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s+1/(-y,-x,-z) | 8.258 | 41.99 | -0.004 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s-1/(x,y,z) | 8.255 | 41.97 | -0.001 | 0.01 | 0.01 | 0.02 | false |
| xyzw/s-1/(-x,-y,z) | 8.252 | 41.99 | 0.002 | 0.01 | 0.01 | 0.02 | false |
| xyzw/s-1/(-y,x,z) | 8.257 | 41.99 | -0.003 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s-1/(y,-x,z) | 8.251 | 41.97 | 0.003 | 0.01 | 0.01 | 0.01 | false |
| xyzw/s-1/(x,-y,-z) | 8.256 | 41.99 | -0.002 | 0.01 | 0.01 | 0.02 | false |
| xyzw/s-1/(-x,y,-z) | 8.253 | 41.97 | 0.001 | 0.01 | 0.01 | 0.02 | false |
| xyzw/s-1/(y,x,-z) | 8.256 | 41.99 | -0.001 | 0.01 | 0.01 | 0.02 | false |
| xyzw/s-1/(-y,-x,-z) | 8.254 | 41.97 | 0.0 | 0.01 | 0.01 | 0.01 | false |

