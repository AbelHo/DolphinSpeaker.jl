"""The whole trial with one command.

    uv run run.py            # about half an hour, with the drive and an NVIDIA card. Steps whose results are there already are left out
    uv run run.py --again    # everything anew

It needs what trials/model_card.py heard and stored in local/card, and makes that first if it is missing. The models come from Hugging Face, once. For the two of
DINOv3 you have to accept their licence there and log in with `uv run hf auth login`.
"""
import subprocess
import sys
import time

from marine_sound import HOME, LOCAL
from pictures import ARTIFACTS, HERE, RESULTS

STEPS = (("crops.py", ARTIFACTS / "rows.pkl"), ("embed.py", ARTIFACTS / "frozen_B_slowed_down.npy"), ("tune.py", ARTIFACTS / "tuned_B.npz"), ("evaluate.py", RESULTS / "answers.json"), ("figures.py", RESULTS / "answers.png"))


def main():
    t, anew = time.time(), "--again" in sys.argv
    if not (LOCAL / "card" / "predictions.pkl").exists():
        print("What was heard is not there. trials/model_card.py makes it, some minutes:", flush=True)
        subprocess.run(["uv", "run", "trials/model_card.py"], cwd=HOME, check=True)
    for script, result in STEPS:
        if result.exists() and not anew:
            print(f"{script}: is there already")
            continue
        anew = True                                                  # what comes after a new step has to be made again, too
        print(f"\n{script}", flush=True)
        if subprocess.run([sys.executable, script], cwd=HERE).returncode:
            sys.exit(f"{script} failed")
    print(f"\n{(time.time() - t) / 60:.0f} minutes. The answers are in {RESULTS}")


if __name__ == "__main__":
    main()
