#!/bin/sh
# Linux: puts a "Calibration Assistant" icon on the desktop and in the applications menu.
#   sh tools/launchers/install_linux_shortcut.sh
set -e
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
apps="${XDG_DATA_HOME:-$HOME/.local/share}/applications"
desktop=""
if command -v xdg-user-dir >/dev/null 2>&1; then
    desktop=$(xdg-user-dir DESKTOP)
fi
[ -n "$desktop" ] && [ "$desktop" != "$HOME" ] || desktop="$HOME/Desktop"

case "$here" in
    *\"* | *\\* | *\$* | *\`*)
        echo "The program folder's name contains a character that icons cannot use: $here"
        exit 1 ;;
esac
chmod +x "$here/run_calibration_assistant.sh"

write_entry() {
    mkdir -p "$(dirname -- "$1")"
    {
        echo "[Desktop Entry]"
        echo "Type=Application"
        echo "Version=1.0"
        echo "Name=Calibration Assistant"
        echo "Comment=Calibrate a camera with a hydrophone or microphone array"
        echo "Exec=\"$here/run_calibration_assistant.sh\""
        echo "Terminal=false"
        echo "Icon=camera-video"
        echo "Categories=Science;"
        echo "StartupNotify=false"
    } >"$1"
    chmod +x "$1"
}

write_entry "$apps/calibration-assistant.desktop"
if [ -d "$desktop" ]; then
    write_entry "$desktop/Calibration Assistant.desktop"
    # GNOME asks before running a new desktop icon unless it is marked as trusted
    command -v gio >/dev/null 2>&1 && gio set "$desktop/Calibration Assistant.desktop" metadata::trusted true 2>/dev/null || true
    echo "Done: 'Calibration Assistant' is on the desktop and in the applications menu."
else
    echo "Done: 'Calibration Assistant' is in the applications menu (no desktop folder was found)."
fi
