#!/bin/sh
# macOS: double-click this file to start the Calibration Assistant.
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
exec "$here/run_calibration_assistant.sh" "$@"
