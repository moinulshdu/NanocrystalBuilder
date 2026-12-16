"""Tools > Create Desktop Shortcut, for Windows, macOS and Linux.

The shortcut points at this folder. If the folder is moved or renamed, start
the app once from its new place and create the shortcut again.
"""
from __future__ import annotations

import os
import stat
import subprocess
import sys
from pathlib import Path

APP_DIR = Path(__file__).resolve().parent.parent
LAUNCHER = APP_DIR / "Nanocrystal Builder.pyw"
ICONS = Path(__file__).resolve().parent
APP_NAME = "Nanocrystal Builder"
DESCRIPTION = "Nanocrystal models (.xyz) from CIF files"


def gui_python():
    """The Python that starts the app without a console window."""
    exe = Path(sys.executable)
    if sys.platform.startswith("win") and exe.name.lower() == "python.exe":
        w = exe.with_name("pythonw.exe")
        if w.exists():
            return str(w)
    return str(exe)


def create_shortcut():
    """Creates the shortcut(s); returns a description of where. Raises on failure."""
    if sys.platform.startswith("win"):
        return _windows()
    if sys.platform == "darwin":
        return _macos()
    return _linux()


def _ps_quote(s):
    return "'" + str(s).replace("'", "''") + "'"


def _windows():
    script = """
$ws = New-Object -ComObject WScript.Shell
foreach ($dir in @([Environment]::GetFolderPath('Desktop'), [Environment]::GetFolderPath('Programs'))) {
  $lnk = $ws.CreateShortcut((Join-Path $dir %s))
  $lnk.TargetPath = %s
  $lnk.Arguments = %s
  $lnk.WorkingDirectory = %s
  $lnk.IconLocation = %s
  $lnk.Description = %s
  $lnk.Save()
}
""" % (_ps_quote(APP_NAME + ".lnk"), _ps_quote(gui_python()), _ps_quote('"%s"' % LAUNCHER),
       _ps_quote(APP_DIR), _ps_quote(ICONS / "icon.ico"), _ps_quote(DESCRIPTION))
    r = subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-Command", script],
                       capture_output=True, text=True, creationflags=0x08000000)
    if r.returncode != 0:
        raise RuntimeError(r.stderr.strip() or "PowerShell could not create the shortcut.")
    return "on the desktop and in the Start menu"


def _macos():
    app = Path.home() / "Desktop" / (APP_NAME + ".app")
    macos = app / "Contents" / "MacOS"
    res = app / "Contents" / "Resources"
    macos.mkdir(parents=True, exist_ok=True)
    res.mkdir(parents=True, exist_ok=True)
    run = macos / "run"
    run.write_text('#!/bin/sh\ncd "%s"\nexec "%s" "%s"\n' % (APP_DIR, gui_python(), LAUNCHER), encoding="utf-8")
    run.chmod(run.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    icns = ICONS / "icon.icns"
    if icns.exists():
        (res / "icon.icns").write_bytes(icns.read_bytes())
    (app / "Contents" / "Info.plist").write_text("""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
<key>CFBundleName</key><string>%s</string>
<key>CFBundleIdentifier</key><string>com.moinulshdu.nanocrystalbuilder</string>
<key>CFBundleExecutable</key><string>run</string>
<key>CFBundleIconFile</key><string>icon</string>
<key>CFBundlePackageType</key><string>APPL</string>
<key>NSHighResolutionCapable</key><true/>
</dict></plist>
""" % APP_NAME, encoding="utf-8")
    return "on the desktop (drag it to the Dock to keep it there)"


def _linux():
    entry = """[Desktop Entry]
Type=Application
Name=%s
Comment=%s
Exec="%s" "%s"
Path=%s
Icon=%s
Terminal=false
Categories=Science;Education;
""" % (APP_NAME, DESCRIPTION, gui_python(), LAUNCHER, APP_DIR, ICONS / "icon.png")
    where = []
    apps = Path.home() / ".local" / "share" / "applications"
    apps.mkdir(parents=True, exist_ok=True)
    targets = [apps / "nanocrystal-builder.desktop"]
    desk = Path.home() / "Desktop"
    if desk.is_dir():
        targets.append(desk / "nanocrystal-builder.desktop")
    for t in targets:
        t.write_text(entry, encoding="utf-8")
        t.chmod(t.stat().st_mode | stat.S_IXUSR)
        where.append(str(t.parent))
    return "in the applications menu" + (" and on the desktop" if len(targets) > 1 else "")
