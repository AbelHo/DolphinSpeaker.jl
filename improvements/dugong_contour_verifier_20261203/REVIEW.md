# Blinded development review packet

This packet is for one focused developmental review. The public material is `artifacts/review/public/`; the separate private key, draw manifest and provenance are in `artifacts/review/private/`. Neither is versioned. Do not give the reviewer the private directory. From the repository root serve the **public directory only**:

```sh
cd improvements/dugong_contour_verifier_20261203/artifacts/review/public
python -m http.server 8765 --bind 127.0.0.1
```

Open <http://127.0.0.1:8765/>. The interface plays quiet-original-rate audio (adjust system volume), with optional slower playback. All coordinates remain on the original clock. The reviewer can record several co-occurring sounds, separate confidence and visibility, and optional contour points entered as `segment,time_s,frequency_hz`, with a new segment for each gap. Use up to eight clear contours, ideally four chirps and four trills. Mark all recognizable sounds in each continuous window. Save/download `responses.json`; browser local storage is only a backup, and an earlier download can be restored. The image's upper panel is wide context, lower panel is the frequency zoom. A cyan line is a neutral time cue, not a predicted class. No sound saved is a reviewed empty item, not proof of absence outside the clip or of a negative in a particular frequency band.

## Reproduction and selection

`python improvements/dugong_contour_verifier_20261203/packet.py build` creates fresh public and private paths; it refuses to overwrite either. `--output` and `--private` choose new, disjoint paths; `--seed` defaults to 6041203. The private key records each recording, exact clip sample limits, target or candidate coordinates and source ID, acquisition group ancestry, and repeat mapping. The manifest includes model digests. Candidate records include exact archived shard path, digest, row and score; the generator is held-fold `mining/foldN/base.pt`, trained on the other three April groups. The selected recording's own group is also part of acquisition ancestry because the data and reference-informed selection originate there. Such candidates therefore depend on all four groups and are **diagnostics only in every rotation**, not verifier fitting data.

Each pair contributes 14 unique items: four random annotated controls (two per type when available), three high-scoring Raven-unmatched proposals, three matched approximately on duration and band to a control (prefer same file), two sampled unmatched proposal IDs, and two continuous windows. Eight independently interspersed repeats give 64 displays. Continuous-window starts are uniform over all valid 20-second starts in decodable recordings within the group. Controls use directly sampled Raven annotations from the same group, with no model scoring; windows also depend only on their own group. Raven-unmatched is not a verified negative.

Practical deviations from the proposed ideal: candidate selection samples at most 25 random unmatched proposal IDs and the five highest unmatched scores **per file**, then chooses high scores across those subsamples with distinct-file preference. The two random IDs are uniform within this subsampled candidate pool, not all candidate IDs; their global inclusion probabilities are not supplied. Similarity uses duration, band and same-file preference, but not the score of the reference call. Controls were not stratified explicitly by faintness, visibility, score, isolation or pulse overlap. No assertion is made that the high-score group covers particular noise types. These purposive/subsampled examples cannot estimate population prevalence or all-hours recall. The short windows cover only 160 seconds.

## Validated import and split-safe overlay

```sh
python improvements/dugong_contour_verifier_20261203/packet.py import \
  --responses /path/to/responses.json --output /tmp/review-overlay.json
python improvements/dugong_contour_verifier_20261203/packet.py split \
  --overlay /tmp/review-overlay.json --fit-groups C,D --excluded-groups A,B \
  --output /tmp/review-cd.json
python improvements/dugong_contour_verifier_20261203/packet.py agreement \
  --overlay /tmp/review-overlay.json --output /tmp/review-agreement.json
```

Alternatively, add `--points /path/to/points.csv` with the exact header `item_id,segment,time_s,frequency_hz`. Each row must lie in exactly one annotated event on that item; ambiguous or out-of-region rows are rejected. Inline and imported points are combined.

The default private key is `artifacts/review/private/key.json`; use `--key` if it has moved. The importer rejects unknown IDs, missing or invalid categories, confidence, visibility, non-finite or out-of-range intervals/bands, invalid contour segments and points outside their annotated box. Each event is an explicit reviewed time–frequency region. The overlay does not modify Raven labels or match reviews to detector proposals; training must associate regions with the actual split-specific proposals, mask uncertain events, and never infer hard negatives from unmarked audio.

The normalized JSON is `{"schema":"dugong-review-overlay-v1","items":[...]}`. Each item has `item_id`, `unique_id`, `recording` (folder/name), `group`, `reviewed_start_sample`, `reviewed_end_sample`, `sample_rate`, `acquisition_groups`, `annotations` and `notes`. An annotation has `start_sample`, `end_sample`, `low_hz`, `high_hz`, `classes`, `confidence`, `visibility`, `points`; each point has `sample`, `frequency_hz`, `segment`. Samples are recording-relative integers and event ends are exclusive. Points retain explicit segment IDs across gaps. Bands are Hz. The sample mapping is `clip_start_sample + round(time_s * sample_rate)`; the inverse subtracts the start and divides by sample rate.

The split command requires fit and excluded groups to partition A,B,C,D; it retains only recordings and every acquisition group within the fit groups. It keeps the lexicographically first display of each repeat, recording the number omitted, so repeats cannot overweight a training example. Review disagreements should be inspected via the agreement output and unresolved examples masked; repeat observations are retained in the original overlay. Agreement reports completed repeat pairs, class-set agreement and individual class disagreements, not an inter-rater statistic or evidence of population accuracy. Incomplete responses remain absent.

The generated packet was checked for 64 displays, 56 unique items, eight repeat pairs and matching WAV/image counts. Synthetic intervals and gap-separated contour points on all 64 mappings converted from clip time to recording samples and back exactly, with frequency preserved. A C+D fit excluding A+B retained 12 unique split-clean control/window items from the synthetic complete response; all learned candidate-acquired reviews were excluded. Eight synthetic repeat pairs were recovered. These are software checks, not actual reviewer agreement.

## Import a Raven table from the review WAVs

You can annotate the original `public/audio/*.wav` review clips in Raven
or a compatible annotator. For the current returned batch, the verified
import uses the selection table and its companion session JSON, which
records the order and sample lengths of the virtually concatenated clips.

```bash
run=improvements/dugong_contour_verifier_20261203
review="$run/artifacts/review"
python "$run/import_review_raven.py" \
  "$review/public/human_annotation/20261209_171730.txt" \
  --adjudication "$run/review_adjudication_20261209.json" \
  --out "$review/raven-20261209-corrected"
python "$run/experiment.py" run --tag raven-20261209-corrected \
  --overlay "$review/raven-20261209-corrected/overlay.json" --no-freeze --rotations C A B D
```

The import checks clip PCM, row geometry, original annotation overlaps
and repeat agreement before producing the fitting overlay. Give each
selection a single clip. In the returned batch, boat-engine sound,
vocalization harmonics and uncertain biotic sounds are diagnostic labels.
The audit retains differences in event class and segmentation for review.
[December 9 return and adjudication details](REVIEW_RAVEN_20261209.md).
