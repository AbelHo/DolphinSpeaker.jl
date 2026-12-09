# Event assembly findings

- Score-preserving path grouping freed 189 and 209 review slots on the
  two April fits at 10 reviews/hour, with 35 and 29 additional matches.
  Exporting the supported extents increased the gains to 45 and 43.
  Long-call repeat waste and event truncation require different comparisons.
- At equal or higher held recall for both types under separately
  calibrated cuts, supported extents reduced Raven-unmatched burden
  from 26.94 to 22.54/h and 35.44 to 32.07/h at IoU 0.30. At both types
  above 90% recall retrospectively, the improvement was below 1%.
  Local grouping addresses the review list more than the weak-score tail.
- Two owner-confirmed water alerts had qualifying continuous paths.
  Only two of eight calls did. A continuity requirement used as a nuisance
  veto would reject many of these diagnostic calls. Preserve a route
  for unsupported boxes and validate nuisance models on independent
  call-plus-interference and verified background examples.
- Segments that are separated by a gap or an ambiguous crossing may
  remain separate under conservative grouping. The real disjoint-band
  633/634 pair stayed distinct in the pool and remained below the tested
  operating points. Use band-aware separate-call checks alongside
  canonical temporal matching.
