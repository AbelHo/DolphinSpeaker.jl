# Handoff: the trial with vision transformers

State: 29 December 2026, 08:55. The report is [vit_trial.ipynb](vit_trial.ipynb) (text and code, in git) and `vit_trial_real.ipynb` (the same with results, real pictures and sounds, ignored by git). Everything is committed up to `f402946` and this file, nothing is pushed.

**How every run was made: [REPRODUCE.md](REPRODUCE.md).** Mention it in section 18 of the notebook. As a last test run `uv run run.py --again` once (four hours), if the owner agrees.

**What could come next: [IDEAS.md](IDEAS.md)**, four ideas without new recordings or annotation, none tested. No. 1 first. Nothing is started before the owner says so. Mention the file in section 16 of the notebook.

## What is running

The service `vit-repeats` (`systemctl --user status vit-repeats`) teaches what is missing and then runs `evaluate.py`:

1. ConvNeXt with swapped water, 2. ViT-S with swapped water, draw 2, 3. the same, draw 3. About 85 minutes, then the comparison, 15 minutes. **Done about 10:30.** It does not depend on any session. Its last line in `artifacts/tune_repeats.log` is `exit 0` if all went well.

If it has died: `uv run run.py` goes on where it stopped (finished networks are kept, one that was half done starts again).

## What is left to do

1. Check `artifacts/tune_repeats.log` (`exit 0`) and `artifacts/evaluate.log`. `.venv/bin/python extra/show.py` prints the numbers for swapped water.
2. `.venv/bin/python figures.py` draws the figures again.
3. Put the new results into the text of `vit_trial.ipynb`. **Edit that notebook directly** (with nbformat, no output in it). `artifacts/builder/` holds the scripts that first made it, their paths point to a temporary folder. Places that say "still running" or depend on it:
   - the top: the line in italics, and "84 and 81%", "five recordings", if the repetitions change that
   - section 6: end time of the last row
   - section 11: one more point about the repetitions, the three draws together, and the conventional network
   - section 14: row 2d. Expected were 78 to 88% of the whistles in both repetitions, the conventional network within 8 points
   - section 15: "Section 11 says how solid that is", and the sentence before it
   - section 16, no. 3
   - section 13 names only the ViTs as green, the conventional network with swapped water will be green, too
   - `../README.md`: "(being repeated)"
4. **Leave sections 1, 2, 2b, 2c and 2d as they are.** They were committed before the results.
5. `.venv/bin/python -c "import run; run.notebook()"` makes `vit_trial_real.ipynb` (15 seconds). Check that it has no errors, and that `vit_trial.ipynb` has no output.
6. Commit by explicit path (`results/` too), never push. Attribution lines as the session says.
7. Tell the owner the result. Then tell the main session `dugong_marine` (SendMessage), whose `proposals/20261229_next_moves.md` no. 13 waits for it: not better at the dugong site, so it does not move to the top. The swap test is worth taking over.

## The results in short

| | Irrawaddy whistles recognised (2% of the calls lost) | Dugong calls recognised in other water | April, June: real or wrong (AUC) | False from elsewhere (95% of calls kept) |
|---|---:|---:|---:|---:|
| Version 4 | 41% | 96% | 0.86, 0.66 | 3.9% |
| Our 34 measurements | 69% | 95% | 0.82, 0.61 | 9.6% |
| ViT-S, taught, sees the place | 98% | 36% | 0.88, 0.67 | 0.7% |
| Bird-MAE, the same | 98% | 21% | 0.87, 0.68 | 0.2% |
| ConvNeXt, the same | 95% | 53% | 0.86, 0.68 | 1.2% |
| ViT-S, swapped water | 84% | 84% | 0.86, 0.67 | 9.3% |
| Bird-MAE, swapped water | 81% | 83% | 0.88, 0.64 | 9.7% |
| Our 34 and ViT-S swapped | 84% | | 0.85, 0.63 | 5.9% |

The lead of ViT-S for the whistles goes from -5 to +30 points (five recordings).

## Good to know

- **The large ViT gives only invalid numbers in float16.** bfloat16 works, `embed.py` stops otherwise.
- **One job at a time on the graphics card.** Two at once ran out of memory once, and make `evaluate.py` four times slower.
- `evaluate.py` takes a quarter of an hour, nearly all of it for the trees and the regressions. `extra/quick_evaluate.py` takes the unchanged scores from `artifacts/scores.npz` and needs half a minute. It is only for a first look: the official numbers come from `evaluate.py`.
- For the networks that were taught, the last stage counts, not the best of three (changed on the way, see 2d).
- **Pictures, sounds and tables made from recordings do not go into git.** `results/views.png` shows artificial sounds.
- No names of people in documents. Outside facts need their source, see the end of the notebook.
- The owner asked for: a folder of its own under `research/`, everything reproducible by code, one notebook as log and report with expectations, discussion and conclusion, and real examples in a notebook that git ignores. No separate worktree.
- Temporary files in `/tmp/vit_test.bTt7` (about 3 GB) are from this trial and can go when it is finished.
