"""Checks the Python packages the app needs and offers to install missing ones.
This file uses only the Python standard library, so it runs before anything
else is installed."""
from __future__ import annotations

import importlib
import subprocess
import sys
import threading


class Package:
    def __init__(self, pip_name, module, purpose, required=True):
        self.pip_name, self.module, self.purpose, self.required = pip_name, module, purpose, required

    def version(self):
        """Installed version text, or None if the package is missing."""
        try:
            importlib.invalidate_caches()
            m = importlib.import_module(self.module)
            return str(getattr(m, "__version__", "installed"))
        except Exception:
            return None


PACKAGES = [
    Package("numpy", "numpy", "Builds the atom positions, finds bonds, calculates distances"),
    Package("Pillow", "PIL", "Draws the 3D picture and saves PNG images"),
]
BUILT_IN = [
    ("tkinter", "Windows, menus and buttons (comes with Python)"),
]


def missing(required_only=False):
    return [p for p in PACKAGES if p.version() is None and (p.required or not required_only)]


def tk_version():
    try:
        import tkinter
        return str(tkinter.TkVersion)
    except Exception:
        return None


def pip_command(pkgs):
    return [sys.executable, "-m", "pip", "install", "--user" if _needs_user() else "--upgrade"] + \
           [p.pip_name for p in pkgs]


def _needs_user():
    # Inside a virtual or conda environment install into it; otherwise per user.
    import os
    in_env = sys.prefix != getattr(sys, "base_prefix", sys.prefix) or "CONDA_PREFIX" in os.environ
    return not in_env


def install_with_progress(parent, pkgs):
    """Runs pip in the background and shows its output. Returns True on success."""
    import tkinter as tk
    from tkinter import ttk
    win = tk.Toplevel(parent) if parent is not None else tk.Tk()
    win.title("Installing packages")
    win.geometry("620x320")
    ttk.Label(win, text="Installing: " + ", ".join(p.pip_name for p in pkgs), padding=8).pack(anchor="w")
    bar = ttk.Progressbar(win, mode="indeterminate")
    bar.pack(fill="x", padx=8)
    bar.start(12)
    text = tk.Text(win, height=10, wrap="word")
    text.pack(fill="both", expand=True, padx=8, pady=8)
    btn = ttk.Button(win, text="Close", state="disabled", command=win.destroy)
    btn.pack(pady=(0, 8))
    result = {"ok": False, "done": False, "lines": []}

    def work():
        try:
            kw = {}
            if sys.platform.startswith("win"):
                kw["creationflags"] = 0x08000000          # no console window
            proc = subprocess.Popen(pip_command(pkgs), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True, **kw)
            for line in proc.stdout:
                result["lines"].append(line)
            result["ok"] = proc.wait() == 0
        except Exception as err:
            result["lines"].append("Could not start pip: %s\n" % err)
        result["done"] = True

    def poll():
        while result["lines"]:
            text.insert("end", result["lines"].pop(0))
            text.see("end")
        if result["done"]:
            bar.stop()
            importlib.invalidate_caches()
            text.insert("end", "\nFinished. You can close this window.\n" if result["ok"] else
                        "\nThe installation did not work. See Help > Troubleshooting.\n")
            text.see("end")
            btn.config(state="normal")
        else:
            win.after(150, poll)

    threading.Thread(target=work, daemon=True).start()
    poll()
    win.transient(parent)
    win.grab_set()
    win.wait_window()
    return result["ok"]


def main():
    """Start of the app: check packages, then open the main window."""
    try:
        import tkinter as tk
        from tkinter import messagebox
    except Exception:
        print("Nanocrystal Builder needs tkinter, which is missing from this Python.\n"
              "Windows/macOS: install Python from python.org (tkinter is included).\n"
              "Linux: install the package python3-tk (for example: sudo apt install python3-tk).")
        return 1
    try:
        from . import winshell
        winshell.set_process_id()             # the taskbar shows Nanocrystal Builder, not Python, from the first window on
    except Exception:
        pass
    need = missing(required_only=True)
    if need:
        root = tk.Tk()
        root.withdraw()
        lines = "\n".join("  • %s – %s" % (p.pip_name, p.purpose) for p in need)
        ok = messagebox.askyesno(
            "Nanocrystal Builder",
            "These Python packages are needed and not installed yet:\n\n%s\n\n"
            "Install them now? They are downloaded from the official Python Package Index "
            "(an internet connection is needed)." % lines)
        if ok:
            install_with_progress(root, need)
        still = missing(required_only=True)
        root.destroy()
        if still:
            r = tk.Tk()
            r.withdraw()
            messagebox.showerror("Nanocrystal Builder", "The app cannot start without: %s.\n\n"
                                 "You can also install them yourself:\n%s"
                                 % (", ".join(p.pip_name for p in still), " ".join(pip_command(still))))
            r.destroy()
            return 1
    from .app import main as app_main
    return app_main()
