# Setting up the Calibration Assistant

For the person who installs software. Do this once per computer; afterwards the user only double-clicks an
icon. Run the commands in the program folder (the folder that holds `Project.toml` and `pyproject.toml`).
The app's **Setup check** page tests each item and shows the command for anything missing.

| Needed | Why |
|---|---|
| uv + the repo `.venv` | the app and the Python steps |
| Julia (juliaup) + the project packages | the calculations |
| ffmpeg and ffprobe | reading video and sound |
| Codex or Claude Code (optional) | AI pre-marking before the human review |

Tested status (2026-11-29): the app, launcher and pre-label runner were tested on **Linux only**.
**macOS and Windows are untested.**

## Linux

```sh
sudo apt install ffmpeg
curl -LsSf https://astral.sh/uv/install.sh | sh
curl -fsSL https://install.julialang.org | sh
# open a new terminal, then, in the program folder:
uv sync
julia --project=. -e 'using Pkg; Pkg.instantiate()'
sh tools/launchers/install_linux_shortcut.sh        # icon on the desktop and in the menu
```

Start: double-click **Calibration Assistant** on the desktop. Some file managers first ask to "allow
launching" the icon. Without installing, `tools/launchers/Calibration Assistant.desktop` also works from its
folder in file managers that support it.

## macOS (untested)

```sh
brew install ffmpeg
curl -LsSf https://astral.sh/uv/install.sh | sh
curl -fsSL https://install.julialang.org | sh
# open a new terminal, then, in the program folder:
uv sync
julia --project=. -e 'using Pkg; Pkg.instantiate()'
chmod +x "tools/launchers/Calibration Assistant.command" tools/launchers/run_calibration_assistant.sh
```

Start: double-click `tools/launchers/Calibration Assistant.command` (drag it to the Dock's right side or make
an alias on the desktop). The first time, macOS may block it: right-click the file and choose **Open**.
A Terminal window stays open while the program runs.

## Windows (untested)

In PowerShell:

```powershell
winget install Gyan.FFmpeg
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
winget install --name Julia --id 9NJNWW8PVKMN -e -s msstore
# open a new PowerShell, then, in the program folder:
uv sync
julia --project=. -e "using Pkg; Pkg.instantiate()"
```

Then double-click `tools\launchers\Create desktop shortcut (Windows).bat`.
Start: double-click **Calibration Assistant** on the desktop (or `tools\launchers\Calibration Assistant.bat`).

## Optional: AI pre-marking

- Codex: install the CLI (<https://developers.openai.com/codex/cli>), then run `codex login` once.
- Claude Code: install it (<https://code.claude.com/docs/en/setup>), then run `claude` once and sign in.
- Another tool: type its command in the app under **AI settings → Other command**. Placeholders:
  `{prompt_file}` `{images_dir}` `{out_csv}` `{model}` `{effort}`.

Without any of them the person marks every picture by hand; nothing else changes.

## If a program is not found

The app looks on the `PATH` and in the usual install folders. When ffmpeg lives somewhere else, set the
variables `FFMPEG` and `FFPROBE` to the full paths of the two programs before starting.

## Where things are kept

- Settings, saved rigs, logs: `~/.calibration_assistant/` (Windows: `%USERPROFILE%\.calibration_assistant`).
  The variable `CALIBRATION_ASSISTANT_HOME` moves it.
- Results: chosen on the Setup check page. Default: `$CALF_ROOT/upload/results/calibrate_rig` when
  `CALF_ROOT` is set, else `~/CalibrationAssistant/calibrations`. Allow many GB.
- The app listens on `127.0.0.1` only.

## Command line (maintainer)

```sh
.venv/bin/python -I tools/calibrate_rig_app.py --demo         # simulated mode, nothing is measured
.venv/bin/python -I tools/calibrate_rig_app.py --no-browser --port 8765
.venv/bin/python -I tools/prelabel_runner.py detect           # which AI tools are ready (sends no prompt)
.venv/bin/python -I -m pytest -p no:cacheprovider -q tools/test_calibrate_rig_app.py tools/test_prelabel_runner.py
```
(Windows: `.venv\Scripts\python.exe`.)
