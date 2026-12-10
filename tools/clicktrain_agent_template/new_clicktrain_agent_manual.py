#!/usr/bin/env python3
"""Prepare a "by eye, no analysis code" click-train agent (task_template_manual.md).

The agent may not write or run code to do the assignment. It reads rows printed by tools/manual_view_rows.py, decides
right away, writes decisions.txt, and tools/manual_build_outputs.py turns that into the label files. This script never
spawns anything: it writes TASK.md, config.json, the helpers and spawn_command.sh into the new work folder, so you can
read the brief first and then run `bash <work folder>/spawn_command.sh` yourself.

Reading every row costs tokens (about 13-17 tokens per row, so roughly 2 M for all 135,200 rows). Use --idx-from/--idx-to
to give the agent only part of the table; rows outside the range are labelled `unreviewed`.

usage (from the repo root):
  python3 -I tools/clicktrain_agent_template/new_clicktrain_agent_manual.py --name clicktrain-eyes-1112a \
      --folder 20261112_eyes [--idx-from N --idx-to M] [--kind claude] [--model opus] [--effort xhigh]
"""
import argparse, json, os, shlex, shutil, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))


def ticks(items):
    return ", ".join(f"`{x}`" for x in items) or "none"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--name", required=True, help="unique agent name (hagent names are reserved forever)")
    p.add_argument("--folder", required=True, help="work folder name or suffix (the profile's prefix is added)")
    p.add_argument("--idx-from", type=int, default=1, help="first row (idx) the agent decides (default 1)")
    p.add_argument("--idx-to", type=int, default=None, help="last row (idx) the agent decides (default: last row)")
    p.add_argument("--profile", default="D3_two_males_20251006", help="profile JSON in profiles/ (without .json)")
    p.add_argument("--kind", default="claude", choices=["claude", "codex"])
    p.add_argument("--model", default=None, help="e.g. opus, sonnet, fable (claude); omitted = the CLI default")
    p.add_argument("--effort", default=None, help="low/medium/high/xhigh/max; omitted = the CLI default")
    a = p.parse_args()

    prof = json.load(open(os.path.join(HERE, "profiles", a.profile + ".json")))
    base, prefix = prof["base"], prof["folder_prefix"]
    folder = a.folder if a.folder.startswith(prefix) else prefix + a.folder
    W = os.path.join(base, folder)
    if os.path.exists(W) and os.listdir(W):
        sys.exit(f"refusing to reuse non-empty work folder {W}")
    features, labels = os.path.join(base, prof["features"]), os.path.join(base, prof["labels"])
    for f in (features, labels):
        if not os.path.isfile(f):
            sys.exit(f"missing input {f}")
    with open(features) as fh:
        fh.readline()
        n_rows = sum(1 for _ in fh)
    lo, hi = a.idx_from, a.idx_to or n_rows
    if not 1 <= lo <= hi <= n_rows:
        sys.exit(f"bad range {lo}..{hi} for {n_rows} rows")
    full = (lo, hi) == (1, n_rows)
    range_note = (f"Your range is every row, idx 1 to {n_rows:,}." if full else
                  f"Your range is idx {lo:,} to {hi:,} (of {n_rows:,}). Rows outside it are not yours: the build helper "
                  f"labels them `unreviewed`, and you do not look at them.")

    values = {
        "AGENT": a.name, "W": W, "FOLDER": folder, "PREFIX": prefix, "REPO": REPO,
        "FEATURES": features, "LABELS": labels, "N_ROWS": f"{n_rows:,}", "RANGE_NOTE": range_note,
        "FACTS": open(os.path.join(HERE, "profiles", prof["facts"])).read().rstrip(),
        "PROTECTED": ticks(prof.get("other_protected", [])),
        "EARLIER": ticks(prof.get("earlier_automatic_outputs", [])),
    }
    text = open(os.path.join(HERE, "task_template_manual.md")).read()
    for k, v in values.items():
        text = text.replace("{{" + k + "}}", v)
    if "{{" in text:
        sys.exit("unfilled placeholder: " + text[text.index("{{"):text.index("{{") + 40])

    os.makedirs(os.path.join(W, "tools"), exist_ok=True)
    for f in ("log_error.py", "run_logged.sh", "manual_view_rows.py", "manual_build_outputs.py"):
        shutil.copy2(os.path.join(HERE, "tools", f), os.path.join(W, "tools", f))
    with open(os.path.join(W, "TASK.md"), "w") as fh:
        fh.write(text)
    json.dump({"features": features, "labels": labels, "n_rows": n_rows, "idx_from": lo, "idx_to": hi},
              open(os.path.join(W, "config.json"), "w"), indent=1)
    open(os.path.join(W, "decisions.txt"), "w").write("# train <name> <idx list>   |   false <tag> <idx list>\n")

    kickoff = (f"Your agent name is {a.name}. Read the brief at {W}/TASK.md and carry it out: read the rows, decide the click "
               f"trains by eye without writing analysis code, and write the outputs it lists in {W}.")
    cmd = ["hagent", "spawn", a.kind, a.name]
    if a.model:
        cmd += ["--model", a.model]
    if a.effort:
        cmd += ["--effort", a.effort]
    cmd += ["--add-dir", base, "--", kickoff]
    with open(os.path.join(W, "spawn_command.sh"), "w") as fh:
        fh.write("#!/usr/bin/env bash\n# run from a Herdr pane whose agent has a registered name (hagent init <name>)\n"
                 f"cd {shlex.quote(REPO)}\n" + " ".join(shlex.quote(c) for c in cmd) + "\n")
    print(f"prepared (NOT spawned) {W}\n  TASK.md, config.json, decisions.txt, tools/, spawn_command.sh   (rows {lo:,}..{hi:,} of {n_rows:,})\n"
          f"review the brief, then: bash {shlex.quote(os.path.join(W, 'spawn_command.sh'))}")


if __name__ == "__main__":
    main()
