#!/bin/sh
# Starts the Calibration Assistant (used by the Linux icon and by the macOS .command file).
# Options are passed on to tools/calibrate_rig_app.py (for example --demo).
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(CDPATH= cd -- "$here/../.." && pwd)
python="$repo/.venv/bin/python"
home="${CALIBRATION_ASSISTANT_HOME:-$HOME/.calibration_assistant}"

show() {   # open a help page in the web browser
    if [ -n "$CALIBRATION_ASSISTANT_NO_OPEN" ]; then
        echo "Please open this file: $1"
    elif [ "$(uname)" = "Darwin" ]; then
        open "$1"
    elif command -v xdg-open >/dev/null 2>&1; then
        xdg-open "$1" >/dev/null 2>&1
    else
        echo "Please open this file: $1"
    fi
}

if [ ! -x "$python" ]; then
    echo "The program is not set up on this computer yet: $repo/.venv is missing."
    show "$here/venv_missing.html"
    exit 1
fi

mkdir -p "$home"
"$python" -I -X utf8 "$repo/tools/calibrate_rig_app.py" "$@" 2>>"$home/launcher.log"
status=$?
if [ "$status" -ne 0 ]; then
    echo "The program stopped with an error. Details are in $home/launcher.log"
    show "$here/start_failed.html"
fi
exit "$status"
