# Short windows and harmonic families

[**Explore the 28 previously missed chirps**](results/index.html) · [Results and decision](REPORT.md) · [Methods](PROTOCOL.md) · [Rebuild](REPRODUCE.md) · [Learnings](learnings.md)

**Keep the original ranking. Skip the interval-model fit.** The finer scans really do find signal the original detector missed. The available proposals can exceed 95% one-to-one coverage for both subtypes only at a substantially higher candidate burden. At 3,450 alerts, using both shorter windows after the existing R28 list gave three extra actual time-and-band matches on each front end. This does not justify a replacement production detector.

**The useful part is a 512-sample second look around alerts.** Preserve all measured harmonics with the original alert. The 512 view supplies almost all the new unrestricted matches, with far fewer proposals than adding the 256 view too. Use it as optional evidence for locating a brief sound. A second line does not imply a second animal or a new emission.

No new human judgments, review ratings or June labels were used. The two front ends saw the same April audio. All figures are development results. The viewer contains measured spectrograms and observed points. Its optional WAVs remain local.

| Evidence | Inspect |
|---|---|
| What the old detector missed | [Baseline](baseline/BASELINE.md), [case ledger](baseline/ledger.tsv), [shared 28](results/shared28.tsv) |
| What could be matched with the answers | [Bounds](results/ceilings.tsv), [decision](results/decision.json), [independent optimizer](results/certificate.json) |
| What was actually emitted | [Fixed outputs](results/concrete.tsv), [paired changes](results/changes.tsv), [Raven recount](results/audit.json) |
| How much a search costs | [Rows and seconds](results/workload.tsv), [cost curves](results/cost.tsv), [restricted scan](results/restricted.json) |
| What rules out coincidence | [Same-cutoff controls](results/controls.tsv), [short sweeps](results/sweeps.tsv), [fades and stops](results/gaps.tsv) |

### Research exports

Each archive includes a Raven table for every April file. The companion TSV is keyed by family. These are out-of-fold research candidates, without species names or confirmed counts. A 3,450-row list requires the pooled archive. The transferred list uses fixed numerical cutoffs.

| Queue | Main | Repeat |
|---|---|---|
| Transferred primary | [Raven](results/june_b2/short_S_cut_raven.zip) · [Rows](results/june_b2/short_S_cut_alerts.tsv) · [All lines](results/june_b2/short_S_cut_members.tsv.gz) | [Raven](results/april_b/short_S_cut_raven.zip) · [Rows](results/april_b/short_S_cut_alerts.tsv) · [All lines](results/april_b/short_S_cut_members.tsv.gz) |
| R28 plus short proposals, 3,450 | [Raven](results/june_b2/short_R28_size_raven.zip) · [Rows](results/june_b2/short_R28_size_alerts.tsv) · [All lines](results/june_b2/short_R28_size_members.tsv.gz) | [Raven](results/april_b/short_R28_size_raven.zip) · [Rows](results/april_b/short_R28_size_alerts.tsv) · [All lines](results/april_b/short_R28_size_members.tsv.gz) |
| R28 plus 512 only, 3,450 | [Raven](results/june_b2/short512_R28_size_raven.zip) · [Rows](results/june_b2/short512_R28_size_alerts.tsv) · [All lines](results/june_b2/short512_R28_size_members.tsv.gz) | [Raven](results/april_b/short512_R28_size_raven.zip) · [Rows](results/april_b/short512_R28_size_alerts.tsv) · [All lines](results/april_b/short512_R28_size_members.tsv.gz) |

[Continuation handoff](HANDOFF.md)
