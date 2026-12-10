"""Unit tests for clicktrain-annotation/scripts/score_truth.py on toy, hand-checkable labellings.

run: python3 -I -B -m pytest -q regression/tests/test_score_truth.py   (from the improvements folder)
"""
import math
import os
import subprocess
import sys

import pandas as pd
import pytest

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "clicktrain-annotation", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))
import score_truth as st  # noqa: E402


def toy_truth():
    """Two true trains: A = (src 1, train 1) with clicks 1-4, B = (src 2, train 1) with clicks 1-3; every click has a
    `first` and a `later` detection; then one clutter and one unmatched detection. Rows:
    0-7 A (first, later per click), 8-13 B (first, later per click), 14 clutter, 15 unmatched."""
    rows = []
    for s, nclk in ((1, 4), (2, 3)):
        for c in range(1, nclk + 1):
            rows.append(("first", s, 1, c, 0, 0.0))
            rows.append(("later", s, 1, c, 1, 0.6))
    rows += [("clutter", 0, 0, 0, 0, 0.0), ("unmatched", 0, 0, 0, 0, 0.0)]
    df = pd.DataFrame(rows, columns=["kind", "src", "train", "click", "order", "lag_ms"])
    df.insert(0, "idx", range(1, len(df) + 1))
    df.insert(1, "t", [0.01 * i for i in range(len(df))])
    return df


A_FIRST, A_LATER = [0, 2, 4, 6], [1, 3, 5, 7]
B_FIRST, B_LATER = [8, 10, 12], [9, 11, 13]
CLUTTER, UNMATCHED = 14, 15


def labels(assign, n=16):
    lab = ["false noise"] * n
    for name, idx in assign.items():
        for i in idx:
            lab[i] = name
    return lab


def perfect():
    return labels({"train_001": A_FIRST, "train_002": B_FIRST})


def test_perfect_labels():
    r = st.score(perfect(), toy_truth())
    assert r["right"] == 1 and r["wrong"] == 0 and r["missed"] == 0
    assert r["pair_precision"] == 1 and r["pair_recall"] == 1 and r["pair_f1"] == 1
    assert r["arrival_first"] == 1 and r["click_precision"] == 1 and r["any_arrival_precision"] == 1
    assert r["false_trains"] == 0 and r["copy_trains"] == 0 and r["duplicates"] == 0
    assert r["fragmentation"] == 1
    assert r["n_clicks_detected"] == 7 and r["n_true_trains"] == 2 and r["n_pred_trains"] == 2 and r["n_detections"] == 16
    assert r["mapping"] == {"train_001": [1, 1], "train_002": [2, 1]}
    t = r["table"]
    assert list(t["n_clicks_detected"]) == [4, 3] and list(t["right"]) == [4, 3] and list(t["n_pred_trains"]) == [1, 1]


def test_everything_false():
    r = st.score(["false"] * 16, toy_truth())
    assert r["missed"] == 1 and r["right"] == 0 and r["wrong"] == 0
    # no predicted pairs: precision NaN; true pairs exist: recall 0 and F1 0
    assert math.isnan(r["pair_precision"]) and r["pair_recall"] == 0 and r["pair_f1"] == 0
    assert math.isnan(r["arrival_first"]) and math.isnan(r["click_precision"]) and math.isnan(r["fragmentation"])
    assert r["n_pred_trains"] == 0 and r["false_trains"] == 0


def test_fragmentation():
    r = st.score(labels({"train_001": A_FIRST[:2], "train_003": A_FIRST[2:], "train_002": B_FIRST}), toy_truth())
    assert r["right"] == 1 and r["pair_precision"] == 1 and r["pair_recall"] < 1
    # true pairs: C(4,2) + C(3,2) = 9; found: 1 + 1 + 3 = 5
    assert r["pair_recall"] == pytest.approx(5 / 9)
    t = r["table"].set_index("src")
    assert t.loc[1, "n_pred_trains"] == 2 and t.loc[2, "n_pred_trains"] == 1
    assert r["fragmentation"] == 1.5      # mean over both true trains
    r1 = st.score(labels({"train_001": A_FIRST[:2], "train_003": A_FIRST[2:]}), toy_truth())
    assert r1["fragmentation"] == 2       # only train A has right clicks


def test_merge():
    r = st.score(labels({"train_001": A_FIRST + B_FIRST}), toy_truth())
    assert r["mapping"]["train_001"] == [1, 1]           # A holds more detections
    assert r["n_right"] == 4 and r["n_wrong"] == 3 and r["wrong"] == pytest.approx(3 / 7)
    assert r["pair_precision"] < 1 and r["pair_precision"] == pytest.approx((6 + 3) / 21)
    t = r["table"].set_index("src")
    assert t.loc[2, "wrong"] == 3 and t.loc[2, "n_pred_trains"] == 0


def test_tie_maps_to_smaller_true_train():
    r = st.score(labels({"train_001": A_FIRST[:2] + B_FIRST[:2]}), toy_truth())
    assert r["mapping"]["train_001"] == [1, 1]


def test_arrival_swap():
    r = st.score(labels({"train_001": A_LATER, "train_002": B_FIRST}), toy_truth())
    assert r["right"] == 1
    assert r["arrival_first"] == pytest.approx(3 / 7)
    r = st.score(labels({"train_001": A_LATER}), toy_truth())
    assert r["right"] == pytest.approx(4 / 7) and r["arrival_first"] == 0
    assert r["click_precision"] == 0 and r["any_arrival_precision"] == 1
    assert r["copy_trains"] == 1          # a train of later arrivals is also a copy train


def test_clutter_train():
    r = st.score(perfect()[:CLUTTER] + ["train_009", "train_009"], toy_truth())
    assert r["false_trains"] == 1 and r["right"] == 1
    assert r["click_precision"] == pytest.approx(7 / 9) and r["any_arrival_precision"] == pytest.approx(7 / 9)


def test_copy_train():
    r = st.score(labels({"train_001": A_FIRST, "train_002": B_FIRST, "train_003": A_LATER}), toy_truth())
    assert r["copy_trains"] == 1 and r["false_trains"] == 0
    assert r["right"] == 1 and r["arrival_first"] == 1
    assert r["fragmentation"] == 1.5 and r["fragmentation_excl_copies"] == 1
    # each click is counted once in the pairs, so the copy train does not lower pair precision
    assert r["pair_f1"] == 1


def test_duplicates():
    r = st.score(labels({"train_001": A_FIRST + A_LATER[:2], "train_002": B_FIRST}), toy_truth())
    assert r["duplicates"] == 2 and r["right"] == 1 and r["copy_trains"] == 0


def test_errors():
    with pytest.raises(st.ScoreError, match="15 lines but truth has 16"):
        st.score(perfect()[:15], toy_truth())
    with pytest.raises(st.ScoreError, match="lacks column"):
        st.score(perfect(), toy_truth().drop(columns=["click"]))
    with pytest.raises(st.ScoreError, match="neither"):
        st.score(["noise"] + perfect()[1:], toy_truth())


def write_case(tmp_path, labs, truth):
    lp = tmp_path / "reading_x" / "impulses_relabeled__audacity.txt"
    lp.parent.mkdir()
    lp.write_text("".join(f"{0.01 * i:.6f}\t{0.01 * i:.6f}\t{lab}\n" for i, lab in enumerate(labs)))
    tp = tmp_path / "truth.csv"
    truth.to_csv(tp, index=False)
    return lp, tp


def run_cli(*args):
    return subprocess.run([sys.executable, "-I", "-B", os.path.join(SCRIPTS, "score_truth.py"), *map(str, args)],
                          capture_output=True, text=True)


def test_files_and_cli(tmp_path):
    lp, tp = write_case(tmp_path, perfect(), toy_truth())
    assert st.score_files(lp, tp)["pair_f1"] == 1
    assert st.score_files(lp.parent, tp)["right"] == 1           # a reading_*/ folder works too
    p = run_cli(lp, tp, "--json", tmp_path / "s.json", "--table", tmp_path / "t.csv")
    assert p.returncode == 0, p.stderr
    assert "pair_f1 1.000" in p.stdout
    assert pd.read_json(tmp_path / "s.json", typ="series")["right"] == 1
    assert len(pd.read_csv(tmp_path / "t.csv")) == 2


def test_cli_errors(tmp_path):
    lp, tp = write_case(tmp_path, perfect()[:10], toy_truth())
    p = run_cli(lp, tp)
    assert p.returncode != 0 and "10 lines but truth has 16" in p.stderr
    toy_truth().drop(columns=["kind"]).to_csv(tp, index=False)
    lp.write_text("".join(f"0\t0\t{lab}\n" for lab in perfect()))
    p = run_cli(lp, tp)
    assert p.returncode != 0 and "lacks column" in p.stderr and "kind" in p.stderr
