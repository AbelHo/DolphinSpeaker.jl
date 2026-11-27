"""Early physical operating curves on the completed full-file pilot."""
from pathlib import Path
import json
import numpy as np

from event import dedup, evaluate, hand_score
from labels import load

folder = "D1_080426"
file = "20260411_020000.flac"
headers, labels, coverage = load(folder)
seconds = headers[file]["seconds"]
path = Path("cache") / folder / (file + ".npz")
x = np.load(path)["rows"]
score = hand_score(x)
results = {}
for name, selection in (("short_only", x[:,12] == 0), ("long_only", x[:,12] == 1), ("both", np.ones(len(x), bool))):
    results[name] = []
    rows = x[selection]
    s = score[selection]
    for threshold in (11, 12, 13, 14, 15, 16, 17, 18, 20, 22, 24):
        keep = dedup(rows, s, threshold, 0.40)
        metrics = evaluate(rows[keep], labels[file], seconds, 0.30)[0]
        results[name].append(dict(threshold=threshold, **metrics))
for point in results["both"]:
    print(point["threshold"], point["tp"], point["fp"], point["fn"], flush=True)
Path("pilot_first.json").write_text(json.dumps(dict(file=file, audio=headers[file], candidates=len(x), curves=results), indent=2) + "\n")
