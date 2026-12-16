"""Help window (manual pages), Python Packages window and About window."""
from __future__ import annotations

import sys
import tkinter as tk
import webbrowser
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

from . import (APP_NAME, __ai_assistance__, __author__, __concept__, __date__, __email__, __license_note__,
               __version__, acknowledgment, bootstrap)
from .manual import PAGES, full_text

HERE = Path(__file__).resolve().parent


class HelpWindow(tk.Toplevel):
    _open = None

    @classmethod
    def show(cls, parent, page=0):
        if cls._open is not None and cls._open.winfo_exists():
            cls._open.lift()
            cls._open.select(page)
            return cls._open
        cls._open = cls(parent, page)
        return cls._open

    def __init__(self, parent, page=0):
        super().__init__(parent)
        self.title("%s – Help" % APP_NAME)
        self.geometry("940x640")
        left = ttk.Frame(self, padding=6)
        left.pack(side="left", fill="y")
        self.list = tk.Listbox(left, width=24, exportselection=False, activestyle="none", font=("", 10))
        self.list.pack(fill="y", expand=True)
        for title, _ in PAGES:
            self.list.insert("end", "  " + title)
        self.list.bind("<<ListboxSelect>>", lambda e: self.select(self.list.curselection()[0])
                       if self.list.curselection() else None)
        ttk.Button(left, text="Save Manual as File…", command=self.save).pack(fill="x", pady=(6, 0))
        right = ttk.Frame(self, padding=(0, 6, 6, 6))
        right.pack(side="left", fill="both", expand=True)
        self.text = tk.Text(right, wrap="word", padx=16, pady=12, font=("", 10), spacing1=2, spacing3=4)
        sb = ttk.Scrollbar(right, command=self.text.yview)
        self.text.config(yscrollcommand=sb.set)
        sb.pack(side="right", fill="y")
        self.text.pack(fill="both", expand=True)
        self.text.tag_config("h1", font=("", 16, "bold"), spacing3=10)
        self.text.tag_config("h2", font=("", 12, "bold"), spacing1=12, spacing3=4)
        self.text.tag_config("li", lmargin1=18, lmargin2=32)
        self.text.tag_config("code", font=("TkFixedFont", 9), lmargin1=24, lmargin2=24, background="#f1f1f1")
        self.bind("<Escape>", lambda e: self.destroy())
        self.select(page)

    def select(self, i):
        i = max(0, min(i, len(PAGES) - 1))
        self.list.selection_clear(0, "end")
        self.list.selection_set(i)
        title, body = PAGES[i]
        t = self.text
        t.config(state="normal")
        t.delete("1.0", "end")
        t.insert("end", title + "\n", "h1")
        for line in body.strip("\n").split("\n"):
            if line.startswith("## "):
                t.insert("end", line[3:] + "\n", "h2")
            elif line.startswith("- "):
                t.insert("end", "• " + line[2:] + "\n", "li")
            elif line.startswith("    "):
                t.insert("end", line[4:] + "\n", "code")
            else:
                t.insert("end", line + "\n")
        t.config(state="disabled")

    def save(self):
        path = filedialog.asksaveasfilename(parent=self, title="Save the manual", defaultextension=".md",
                                            initialfile="Nanocrystal_Builder_Manual.md",
                                            filetypes=[("Markdown text", "*.md"), ("Plain text", "*.txt")])
        if path:
            Path(path).write_text(full_text(), encoding="utf-8")


class PackagesWindow(tk.Toplevel):
    def __init__(self, parent):
        super().__init__(parent)
        self.title("Python Packages")
        self.geometry("760x330")
        f = ttk.Frame(self, padding=10)
        f.pack(fill="both", expand=True)
        ttk.Label(f, text="Python in use:  %s   (version %s)" % (sys.executable, sys.version.split()[0]),
                  wraplength=730).pack(anchor="w")
        cols = ("package", "status", "version", "purpose")
        self.tree = ttk.Treeview(f, columns=cols, show="headings", height=6)
        for c, w in zip(cols, (110, 90, 90, 430)):
            self.tree.heading(c, text=c.title())
            self.tree.column(c, width=w, anchor="w")
        self.tree.pack(fill="both", expand=True, pady=8)
        self.msg = ttk.Label(f, text="")
        self.msg.pack(anchor="w")
        row = ttk.Frame(f)
        row.pack(fill="x", pady=(8, 0))
        self.btn = ttk.Button(row, text="Install Missing Packages…", command=self.install)
        self.btn.pack(side="left")
        ttk.Button(row, text="Check Again", command=self.refresh).pack(side="left", padx=6)
        ttk.Button(row, text="Close", command=self.destroy).pack(side="right")
        self.refresh()

    def refresh(self):
        self.tree.delete(*self.tree.get_children())
        n_missing = 0
        for p in bootstrap.PACKAGES:
            v = p.version()
            n_missing += v is None
            self.tree.insert("", "end", values=(p.pip_name, "Installed" if v else "MISSING", v or "–",
                                                p.purpose + ("" if p.required else " (optional)")))
        for name, purpose in bootstrap.BUILT_IN:
            self.tree.insert("", "end", values=(name, "Built in", bootstrap.tk_version() or "–", purpose))
        self.btn.config(state="normal" if n_missing else "disabled")
        self.msg.config(text="%d package(s) missing." % n_missing if n_missing else
                        "Everything the app needs is installed.")

    def install(self):
        pkgs = bootstrap.missing()
        if not pkgs:
            return
        lines = "\n".join("  • %s – %s" % (p.pip_name, p.purpose) for p in pkgs)
        if messagebox.askyesno("Install packages", "Install these packages now?\n\n%s\n\n"
                               "They are downloaded from the official Python Package Index "
                               "(an internet connection is needed)." % lines, parent=self):
            bootstrap.install_with_progress(self, pkgs)
            self.refresh()


class AboutWindow(tk.Toplevel):
    def __init__(self, parent, open_privacy=None):
        super().__init__(parent)
        self.title("About %s" % APP_NAME)
        self.resizable(False, False)
        f = ttk.Frame(self, padding=20)
        f.pack()
        try:
            self._img = tk.PhotoImage(file=str(HERE / "icon.png")).subsample(2, 2)
            ttk.Label(f, image=self._img).pack()
        except Exception:
            pass
        ttk.Label(f, text=APP_NAME, font=("", 17, "bold")).pack(pady=(8, 0))
        ttk.Label(f, text="Version %s  ·  %s" % (__version__, __date__)).pack()
        ttk.Label(f, text="Atomistic nanocrystal models (.xyz) from CIF files,\nfor PDF analysis and figures.",
                  justify="center").pack(pady=(6, 10))
        ttk.Label(f, text="Idea, design and direction", font=("", 10, "bold")).pack()
        ttk.Label(f, text=__author__).pack()
        mail = tk.Label(f, text=__email__, fg="#1a55c0", cursor="hand2")
        mail.pack()
        mail.bind("<Button-1>", lambda e: webbrowser.open("mailto:" + __email__))
        for text in (__concept__, __ai_assistance__, __license_note__):
            ttk.Label(f, text=text, wraplength=460, justify="center").pack(pady=(10, 0))
        ttk.Label(f, text="Privacy: the app works offline and sends nothing anywhere.",
                  foreground="#555").pack(pady=(12, 0))
        if open_privacy:
            link = tk.Label(f, text="Read Privacy & Safety", fg="#1a55c0", cursor="hand2")
            link.pack()
            link.bind("<Button-1>", lambda e: open_privacy())
        self.copied = ttk.Label(f, text="")
        row = ttk.Frame(f)
        row.pack(pady=(14, 0))
        ttk.Button(row, text="Copy Acknowledgment Text", command=self.copy).pack(side="left", padx=4)
        ttk.Button(row, text="Close", command=self.destroy).pack(side="left", padx=4)
        self.copied.pack(pady=(6, 0))
        self.bind("<Escape>", lambda e: self.destroy())
        self.transient(parent)

    def copy(self):
        self.clipboard_clear()
        self.clipboard_append(acknowledgment())
        self.copied.config(text="Copied: " + acknowledgment())
