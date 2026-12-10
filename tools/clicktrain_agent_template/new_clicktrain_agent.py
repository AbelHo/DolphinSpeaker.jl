#!/usr/bin/env python3
"""Prepare (and optionally spawn) an independent click-train annotation agent.

Creates a fresh work folder next to the data, copies the error-logging helpers into it, renders TASK.md from
task_template.md and a dataset profile, and prints the `hagent spawn` command (runs it with --spawn).

usage (from the repo root, inside a Herdr pane where `hagent init <your-name>` was run once):
  python3 -I tools/clicktrain_agent_template/new_clicktrain_agent.py --name clicktrain-me-1110a --folder 20261110_me \
      --mode numbers --kind claude --model opus --effort xhigh [--spawn]

modes:
  audio    plots + tables, may check waveforms/spectrograms in the audio file
  csv      plots + tables, feature CSV only (no audio)
  numbers  no plots or images: decide from the numbers printed from the feature CSV only
"""
import argparse, csv, json, os, shlex, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))

REVIEW = {
    "plots": """   This is a manual annotation: inspect every bout yourself (plots such as time vs ICI, time vs pp_db, time vs
   TDOA, time vs centroid, and tables of rows) and make the grouping decisions yourself. You may write small scripts
   to plot, to print rows, and to apply a rule you designed for a stretch you have inspected (e.g. "bout 36,
   451.0–455.2 s, clicks with tdoa_ch3 ≈ −8 and ICI 30–50 ms → train A"), but check the result of every such rule
   and correct it. Do not run one unsupervised clustering over the whole file and accept it unreviewed. Split large
   bouts into windows (about 2 s or 300 detections) so single clicks are readable; a plot you made but did not open
   does not count as reviewed. You can view your own PNG plots with your image-viewing tool.""",
    "numbers": """   This is a manual annotation done by reading numbers, not pictures: do NOT make plots or view images. Read the
   rows of the table as text (print the rows of a bout or window in time order, with the columns you need) and
   summary numbers you compute (per-candidate-track ICI medians and percentiles, level, spectrum and TDOA
   statistics, gaps, offsets between parallel tracks), think about what is best, and make the grouping decisions
   yourself. You may write scripts to compute derived numbers, to print rows and tables, and to apply a rule you
   designed for a stretch whose numbers you have read, but check the result of every such rule in the printed
   numbers and correct it. Do not run one unsupervised clustering over the whole file and accept it unreviewed.
   Print large bouts in windows (about 300 rows) so that you actually read each stretch.""",
}
AUDIO_EXTRA = ("   Where the table is not enough, check waveforms or spectrograms in the audio (read short windows only, e.g.\n"
               "   `soundfile.read(path, start=..., frames=...)`; never load the whole file).")
CSV_ONLY = """Work purely from the feature CSV (`{features}`). Do NOT open, read or load the audio (`*.WAV`, `*.wav`,
`*.flac`, `*.mp4`), any other raw or derived data in the base folder (jld2, other csv/txt files) or anything else
outside your work folder. The only exception: you may read the label file (`{labels}`) solely to copy its
columns 1-2 verbatim into `impulses_relabeled__audacity.txt` (and to take train start/end text); do not use it for
analysis. No waveform or spectrogram checks are possible; decide from the CSV columns only, and say so where it
limits you."""
AUDIO_RULES = """Read only the feature CSV, the label file and short windows of the audio file. Do not read any other file in
the base folder (`{base}`) or outside your work folder."""
NO_IMAGES = "\n\nDo not create plots or image files and do not view images: every decision must come from numbers you read."


def bullet_list(items):
    return ", ".join(f"`{x}`" for x in items)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--name", required=True, help="unique agent name (hagent names are reserved forever)")
    p.add_argument("--folder", required=True, help="work folder name or suffix (prefix from the profile is added)")
    p.add_argument("--mode", required=True, choices=["audio", "csv", "numbers"])
    p.add_argument("--profile", default="D3_two_males_20251006", help="profile JSON in profiles/ (without .json)")
    p.add_argument("--kind", default="claude", choices=["claude", "codex"])
    p.add_argument("--model", default=None, help="e.g. fable, opus, sonnet (claude) or a codex model")
    p.add_argument("--effort", default=None, help="low/medium/high/xhigh/max")
    p.add_argument("--spawn", action="store_true", help="run the hagent spawn command after preparing the folder")
    a = p.parse_args()

    prof = json.load(open(os.path.join(HERE, "profiles", a.profile + ".json")))
    base = prof["base"]
    prefix = prof["folder_prefix"]
    folder = a.folder if a.folder.startswith(prefix) else prefix + a.folder
    W = os.path.join(base, folder)
    if os.path.exists(W) and os.listdir(W):
        sys.exit(f"refusing to reuse non-empty work folder {W}")
    features = os.path.join(base, prof["features"])
    labels = os.path.join(base, prof["labels"])
    audio = os.path.join(base, prof["audio"])
    for f in (features, labels):
        if not os.path.isfile(f):
            sys.exit(f"missing input {f}")

    with open(features, newline="") as fh:
        r = csv.reader(fh)
        header = next(r)
        ib = header.index("bout_id")
        n_rows, n_bouts = 0, 0
        for row in r:
            n_rows += 1
            n_bouts = max(n_bouts, int(row[ib]))

    others = sorted(d + "/" for d in os.listdir(base) if d.startswith(prefix) and d != folder)
    independence = (
        f"Other agents are doing (or did) the same task independently. Their results must not influence yours. Do NOT\n"
        f"read, list, or open anything in any `{prefix}*` folder except your own `{folder}/` (existing now:\n"
        f"{bullet_list(others) if others else 'none'}), or in {bullet_list(prof.get('other_protected', [])) or 'none'};\n"
        f"do not use `hagent read`/`list` on other agents or read their panes; do not read other agents' records in\n"
        f"`docs/error.log` (only append your own); do not look at recently modified files outside your folder (e.g. /tmp,\n"
        f"scratchpads) that you did not write. Do not read the earlier automatic train outputs in the base folder:\n"
        f"{bullet_list(prof.get('earlier_automatic_outputs', []))}.")

    review = REVIEW["numbers" if a.mode == "numbers" else "plots"]
    if a.mode == "audio":
        review += "\n" + AUDIO_EXTRA
        data_rules = AUDIO_RULES.format(base=base)
        audio_input = (f"- The audio, for waveform or spectrogram checks ({prof.get('audio_note', '')}; read short windows only):\n"
                       f"  `{audio}`\n")
    else:
        data_rules = CSV_ONLY.format(features=prof["features"], labels=prof["labels"])
        audio_input = ""
    if a.mode == "numbers":
        data_rules += NO_IMAGES

    facts = open(os.path.join(HERE, "profiles", prof["facts"])).read().rstrip()
    text = open(os.path.join(HERE, "task_template.md")).read()
    for k, v in {"AGENT": a.name, "W": W, "N_ROWS": f"{n_rows:,}", "N_COLS": str(len(header)), "N_BOUTS": str(n_bouts),
                 "FEATURES": features, "LABELS": labels, "AUDIO_INPUT": audio_input, "REPO": REPO, "FACTS": facts,
                 "REVIEW_RULES": review, "DATA_RULES": data_rules, "INDEPENDENCE": independence}.items():
        text = text.replace("{{" + k + "}}", v)
    if "{{" in text:
        sys.exit("unfilled placeholder in template: " + text[text.index("{{"):text.index("{{") + 40])

    os.makedirs(os.path.join(W, "tools"), exist_ok=True)
    for f in ("log_error.py", "run_logged.sh"):
        shutil.copy2(os.path.join(HERE, "tools", f), os.path.join(W, "tools", f))
    with open(os.path.join(W, "TASK.md"), "w") as fh:
        fh.write(text)

    restriction = {"audio": "", "csv": " working purely from the feature CSV (no audio or other raw data)",
                   "numbers": " working purely from the numbers in the feature CSV (no audio, no plots or images)"}[a.mode]
    kickoff = (f"Your agent name is {a.name}. Read the full brief at {W}/TASK.md and carry it out exactly: manually group "
               f"the {n_rows:,} detected impulses into dolphin click trains{restriction}, covering every bout, then write "
               f"the outputs, review_log.csv, METHODS.md and LESSONS.md in {W}. Obey its 'Data access' and 'Independence' "
               f"sections strictly. Use {W}/tools/run_logged.sh and log_error.py for error logging.")
    cmd = ["hagent", "spawn", a.kind, a.name]
    if a.model:
        cmd += ["--model", a.model]
    if a.effort:
        cmd += ["--effort", a.effort]
    cmd += ["--add-dir", base, "--", kickoff]
    with open(os.path.join(W, "spawn_command.sh"), "w") as fh:
        fh.write("#!/usr/bin/env bash\n# run from the repo root inside a Herdr pane\ncd " + shlex.quote(REPO) + "\n"
                 + " ".join(shlex.quote(c) for c in cmd) + "\n")
    print(f"prepared {W}\n  TASK.md, tools/, spawn_command.sh  ({n_rows:,} rows, {n_bouts} bouts, mode {a.mode})")
    if a.spawn:
        subprocess.run(cmd, cwd=REPO, check=True)
    else:
        print("spawn with:\n  bash " + shlex.quote(os.path.join(W, "spawn_command.sh")))


if __name__ == "__main__":
    main()
