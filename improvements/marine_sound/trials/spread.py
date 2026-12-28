"""How much do the checks of the gate change by chance? Version 3 is taught several times with other random numbers, and every time all checks are run.

    uv run trials/spread.py [8]           # half an hour with 14 cores. Writes spread.tsv, which the training command uses

The models stay in local/models/names_v3 and names_v3_again_1 and so on. The first are what a new model is compared with, as long as version 3 is in use.
"""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import sys
import time

import numpy as np

from marine_sound import HOME, LOCAL, computer, find, gate, sources, teach, train

folder = lambda seed: LOCAL / "models" / ("names_v3" if seed == 0 else f"names_v3_again_{seed}")
quiet = lambda *a: None


def cards(seed):
    s, words = sources.read(HOME / "sources.toml")
    recordings, tests = sources.material(s, words, find.EAR, quiet), sources.selftests(s, find.EAR, quiet)
    return gate.card(gate.finish(train.kept(folder(seed)), recordings), recordings, tests)[0]


if __name__ == "__main__":
    seeds, t = range(int(sys.argv[1]) if len(sys.argv) > 1 else 8), time.time()
    new = [k for k in seeds if not (folder(k) / "names.npz").exists()]
    if new:
        recordings = sources.material(*sources.read(HOME / "trials/version3.toml"), find.EAR, quiet)
        for k, models in zip(new, teach.with_tests(recordings, new, lambda n, of: print(f"taught {n} of {of} models, {time.time() - t:.0f} s", flush=True))):
            train.keep(folder(k), models)
    with ProcessPoolExecutor(min(len(seeds), computer.workers(3)), mp_context=multiprocessing.get_context("spawn")) as pool:
        got = list(pool.map(cards, seeds))
    with (HOME / "spread.tsv").open("w", encoding="utf-8") as f:
        print("check", "better", "mean", "spread", *(f"again_{k}" for k in seeds), sep="\t", file=f)
        for check, (_, better, unit, _) in got[0].items():
            v = np.array([c[check][0] for c in got])
            print(check, better, f"{v.mean():.3f}", f"{v.std(ddof=1):.3f}", *v, sep="\t", file=f)
    print((HOME / "spread.tsv").read_text(), f"{time.time() - t:.0f} s")
