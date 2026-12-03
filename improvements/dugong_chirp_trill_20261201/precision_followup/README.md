# April precision follow-up

The three-folder bundle of released CNN detections is in [artifacts/published_raven](artifacts/published_raven/). It contains 73 tables for `D1_080426`, 77 for `D1_120426`, and 99 for `D1_180626`. Open a recording in Raven, then import its matching `<recording>.Table.1.selections.txt`. Time and channel are local to that recording. April contains held-date CNN detections at the selected cutoff. The June tables are byte-for-byte copies from the frozen benchmark. The [bundle manifest](artifacts/published_raven/manifest.json) stores selection counts and table digests.

From this directory, rebuild the bundle or run the April experiment.

```sh
python export_raven.py --released
bash run_followup.sh
```

The ranker run automatically produces per-recording Raven tables for the CNN, metadata ranker, and metadata plus acoustic ranker. For each arm it exports the training-calibrated cutoff and review profiles at up to 10 and 50 detections per hour. Reload saved scores and export another inspection profile with the same script.

```sh
python export_raven.py --arm acoustic --detections-per-hour 20
python export_raven.py --arm metadata --train-cutoffs
```

Ranker exports include the predicted CNN subtype and head, original CNN confidence, and the score used by the chosen arm. The per-hour budget describes pooled April coverage, so an individual recording can have more or fewer selections. Ties are kept together and can leave part of the review budget unused.

## Experimental design

- Audit the **published** April held-date mined detections at cutoff 0.10669060051441193. Give priority to one-to-one matches, then unused proposals eligible at temporal IoU 0.30, then proposals within 250 ms of any target box. Split timing-compatible duplicates by whether they also achieve frequency IoU 0.10 with a compatible target. Attribute remaining overlaps to other annotated intervals and distinguish distant proposals in target files from files without chirp/trill labels.
- Compare the original CNN score and two histogram gradient-boosted rankers on the **same base-generator** pools. Each outer date pair uses its frozen base fit, reading its own `mining` proposals on the three training date pairs and its `base_held` proposals on the held pair. The common post-suppression floor is 0.075. The verified zero-frame file contributes no candidates. Results use the existing one-to-one temporal IoU 0.30 matcher with the Raven call types and the full April audio denominator.
- Rerank with CNN score, predicted subtype, head, frequency bounds and width, and interval duration. The acoustic arm adds local, label-free evidence from an independent 1,024-point Hann STFT at an 8 ms hop. Features include ordered ridge-path contrast and continuity, sideband contrast, broadband transients, and tonal occupancy just before and after the candidate. Neither arm uses filenames, dates, clock time, annotation neighborhoods, or hard recurrence/frequency gates at inference.
- Fit on all training positives eligible at temporal IoU 0.30 and frequency IoU 0.10. Weight each annotated event by the inverse number of associated proposals. Sample up to 1,600 provisional negatives per file from candidates more than 250 ms from a target, restore their file-level representation with sampling weights, and cap total negative weight at 30 times positive weight. Unannotated background supplies weak negative evidence.
- For ranker thresholds, cross-fit on the three outer-training date pairs, each time calibrating from the pair that the ranker fit excluded. Each proposal in that calibration remains in-sample to the base **generator**, as does the CNN baseline calibration. Refit the ranker on all outer-training dates and score the outer held pair once. All model design and comparisons use April. June enters only the released-table copy operation.
- Select a training cutoff for highest precision with both recalls above 90%, or highest minimum recall when the joint target is unreachable. Separately evaluate common review budgets from pooled held scores without using labels to set the budget. A retrospective pooled threshold search uses held labels and describes the achievable ranking frontier. It has no role in fitting or selecting the training cutoffs. Track recall for isolated annotations, high-band targets, and faint calls in the operating-point metrics.


## Optional independent-neighbor test

The fixed April test reuses the saved acoustic scores. It writes its own scores, metrics, and Raven profiles in `artifacts/context/`. See the [registered rule](CONTEXT_PROTOCOL.md).

```sh
python ../run_job.py runs/context.log python -u context.py
python export_raven.py --arm contextual --run-dir artifacts/context --detections-per-hour 10
```

See the [equal-pool ranker results](RESULTS.md) and [fixed context results](CONTEXT_RESULTS.md).


To reproduce the fixed half-acoustic review allocation, run `python review_mix.py`. This writes separate Raven profiles for the three review budgets. [Allocation results](REVIEW_MIX_RESULTS.md)

For arbitrary audio paths, see [scan new recordings and export Raven tables](NEW_RECORDINGS.md) for the CLI, model pairs, and validation status.
