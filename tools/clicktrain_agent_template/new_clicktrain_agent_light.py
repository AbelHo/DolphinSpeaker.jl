#!/usr/bin/env python3
"""Prepare a light-touch click-train agent: a short brief, numbers only, no prescribed workflow.

Like new_clicktrain_agent.py, but the brief (task_template_light.md) only states the data, the goal, the outputs and
the rules. It does not ask for plots, images, bout-by-bout review, logs or write-ups beyond a short notes.md, and the
agent may not open the audio. This script never spawns anything: it writes TASK.md and spawn_command.sh in the new
work folder, so you can read the brief first and then run `bash <work folder>/spawn_command.sh` yourself.

usage (from the repo root):
  python3 -I tools/clicktrain_agent_template/new_clicktrain_agent_light.py --name clicktrain-light-1112a \
      --folder 20261112_light [--kind claude] [--model opus] [--effort xhigh]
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
        n_cols = len(fh.readline().split(","))
        n_rows = sum(1 for _ in fh)

    values = {
        "AGENT": a.name, "W": W, "FOLDER": folder, "PREFIX": prefix, "REPO": REPO,
        "FEATURES": features, "LABELS": labels, "N_ROWS": f"{n_rows:,}", "N_COLS": str(n_cols),
        "FACTS": open(os.path.join(HERE, "profiles", prof["facts"])).read().rstrip(),
        "PROTECTED": ticks(prof.get("other_protected", [])),
        "EARLIER": ticks(prof.get("earlier_automatic_outputs", [])),
    }
    text = open(os.path.join(HERE, "task_template_light.md")).read()
    for k, v in values.items():
        text = text.replace("{{" + k + "}}", v)
    if "{{" in text:
        sys.exit("unfilled placeholder: " + text[text.index("{{"):text.index("{{") + 40])

    os.makedirs(os.path.join(W, "tools"), exist_ok=True)
    for f in ("log_error.py", "run_logged.sh"):
        shutil.copy2(os.path.join(HERE, "tools", f), os.path.join(W, "tools", f))
    with open(os.path.join(W, "TASK.md"), "w") as fh:
        fh.write(text)

    kickoff = (f"Your agent name is {a.name}. Read the brief at {W}/TASK.md and carry it out: find the click trains in the "
               f"feature table and write the outputs it lists in {W}.")
    cmd = ["hagent", "spawn", a.kind, a.name]
    if a.model:
        cmd += ["--model", a.model]
    if a.effort:
        cmd += ["--effort", a.effort]
    cmd += ["--add-dir", base, "--", kickoff]
    with open(os.path.join(W, "spawn_command.sh"), "w") as fh:
        fh.write("#!/usr/bin/env bash\n# run from a Herdr pane whose agent has a registered name (hagent init <name>)\n"
                 f"cd {shlex.quote(REPO)}\n" + " ".join(shlex.quote(c) for c in cmd) + "\n")
    print(f"prepared (NOT spawned) {W}\n  TASK.md, tools/, spawn_command.sh   ({n_rows:,} rows, {n_cols} columns)\n"
          f"review the brief, then: bash {shlex.quote(os.path.join(W, 'spawn_command.sh'))}")


if __name__ == "__main__":
    main()
