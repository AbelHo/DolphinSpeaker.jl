# Review guide: the lists in `review/` and what a listener should check

The pipeline does not need a review to produce its labels, and you (the agent) should not change labels from these
lists. They exist so the requester, or a person they choose, can listen to the places where this method is known to
be weakest (`findings.md`, section 3) and decide. The numbers quoted below come from the D3 recording
`Two-way_2males_06_10_2025/New_device_short`, where the lists were designed; on another recording the counts differ,
but the questions are the same. Tell the requester they exist, with the counts from
`review/summary.md`.

## How to listen

1. Open the recording in Audacity (or the DolphinSpeaker annotator, `audio_annotatorv2.html`).
2. Import `impulses_relabeled__audacity.txt` and `clicktrains__audacity.txt` as label tracks, then one review list.
3. Click a label to jump to it. Zoom to 20-100 ms around it; look at the reference channel (the one the detector ran
   on) and listen slowed down. Each list's label text says what to look for.

## The lists

| File | What it marks | What to decide |
|---|---|---|
| `01_close_copies__audacity.txt` | a train and a second regular sequence of detections at a locked lag (`review.copy_lag_ms`, default 0.3-1.5 ms; label: the lag and the level difference). The method labelled the copy `false echo` or `false multipath` | Is the copy an echo (a reflection of the same clicks) or a second animal clicking in step? If the requester says "second animal", set `decisions.close_copies = "train"` and rerun `run_pipeline.sh ... --from readings`. Hints: an echo keeps the train's interval sequence **exactly**, including its irregularities; a second animal drifts. A locked lag over hundreds of clicks points to an echo |
| `02_low_evidence_trains__audacity.txt` | trains accepted on timing alone (`why` = timing or regular): no direction support, no echo family | Real train, echo path of a train nearby, or chance? On D3 most were short, quiet pieces of ~2 ms bursts |
| `03_same_interval_overlaps__audacity.txt` | two overlapping trains with the same interval (within 10 %); the label says whether the lag between them is locked or drifting | Locked: probably an echo copy the method did not link (one of the two should be `false echo`). Drifting: probably two animals at a similar rate (both trains right) |
| `04_weak_pieces_near_trains__audacity.txt` | rejected chains (`false weak`) next to an accepted train, at its interval or twice it (a chain that took every other click) | Missed clicks of that train? Typical case (D3): a weak ~2 ms burst masked by the loud clicks of another animal |
| `05_missing_clicks__audacity.txt` | points where a train should have a click (a gap of 2-6 intervals) and the detector found nothing | Is there a click below the detector's threshold? (On D3 a listener found 135 of 848 clicks without a detection in the test windows.) These cannot be fixed in the labels, only by re-detecting at a lower threshold |
| `06_louder_later_arrivals__audacity.txt` | trains where a later arrival of each click is more than 6 dB louder than the first arrival the method kept | Only matters if the requester wants the loudest arrival as "the click" (decision 1). Not a second animal |

## Two readings, and how to present them

When decision 4 (copies at a locked short lag) is open or "both", deliver both:

- the default labels in the output folder (copies are echoes: the rule every annotator in the comparison used);
- `reading_copies_as_trains/` (copies are trains of their own).

Say which one the requester asked for, give the train counts of both (from `notes.md` and the reading's README), and point to
`review/01_close_copies__audacity.txt` so they can check a few by ear. In the D3 comparison, the copies-as-trains reading
matched the listener better (0.73 against 0.61 of clicks in the right train), but the listener doubted two of the
three cases and the number comes from the same windows that showed the problem.
