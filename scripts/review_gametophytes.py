"""
review_gametophytes.py
----------------------
Check and correct the gametophyte outline in every well by hand, and record
total surface area and largest-fragment area.

The same well is shown at every time point side by side (earliest on
the left), so the same clump can be judged and thresholded the same way on every
date. Each panel is edited on its own, but the wand threshold is shared: wand
the clump in each panel, then scroll, and all the selections re-grow at the new
threshold together. Enter saves every panel and moves to the next well.

Each image opens with the automatic outline from measure_gametophytes.py
(orange). Fix it with the mouse; the panel you are over is the one you edit:

    left click      add: selects everything connected to the click that is
                    darker than the background (the "wand"), filaments included
    scroll wheel    loosen / tighten the wand threshold; re-grows the last wand
                    selection in EVERY panel that has one (works anywhere)
    right click     remove the piece under the click (e.g. bacteria, debris)
    a  then drag    lasso ADD: dark pixels inside the loop are added
    x  then drag    lasso REMOVE THE REST: keeps only what is inside the loop
                    and removes all other outlined material in that panel
                    (circle the clump you want, drop the rest in one go)
    e  then drag    lasso EXCLUDE: everything inside the loop is left out
                    (bacterial contamination tangled with filaments)
    u               undo            r   reset to the automatic outline
    c               can't measure (toggle); asks for a reason in the Terminal
    t               add a note (typed in the Terminal)
    space           show / hide the outline (all panels)
    Enter or ->     save every panel and go to the next well
    <-              go back one well (saves only the panels you changed)
    j               jump to a well (typed in the Terminal, e.g. 2 B5)
    q               quit (saves the panels you changed)

u / r / c / t act on the panel under the mouse. With --single there is one
panel per screen, as before.

Zoom / pan with the toolbar buttons (magnifier, cross); click them again to
get back to editing. The panels share axes, so zooming one zooms them all. Up to
three dates sit in one row; four or more are laid out on two rows.

You must give your name when it starts; it is saved with every well.
Progress is saved after every well, so you can quit and carry on later: it
starts at the first well with an unreviewed time point.

Areas: total = all outlined pixels; largest = the largest connected piece
(8-connected), both in mm2 at the measurement scale (1/4 size).

Male wells: if MALES_LARGEST_ONLY is True (settings.py), a well nobody has checked
yet opens with only the largest clump selected, also after r. Left click adds
another piece. Everything selected when you save counts, e.g. two clumps on the
first date that have merged by the second. Checked wells open exactly as saved.

Saved in <root>/results/manual/:
    review_log.csv              every save (history, who and when)
    gametophyte_reviewed.csv    latest result per well
    edits/<date>/plate_<N>/<well>.png   your corrections (1 = added,
                                2 = excluded; 0 = automatic), so the outline
                                can be rebuilt
One row per image per date, as before; `seconds` is the time spent on the
well as a whole, so every date of a well carries the same value.

Usage:
    python scripts/review_gametophytes.py [--name "Your Name"] [--date 041226]
                                  [--plate 2] [--start "2 B5"] [--single]
                                  [--zeroed]

--zeroed   second look at every PLANTED well that is "can't measure" or under
           MIN_AREA_MM2 (list kept in recheck_zeroed.csv; resumes at the first
           unchecked well; move that file away to start a new round).
           Outlining something, or r, clears "can't measure" on that panel.
           Enter = checked: an unchanged "can't measure" stays as it is.
           Enter asks twice before leaving a planted well at exactly 0.
"""
import argparse
import csv
import re
import sys
import time
from datetime import datetime
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # for settings.py
import measure_gametophytes as mg  # noqa: E402
from settings import WORKBOOK  # noqa: E402

WAND_START = 0.20      # wand threshold (darker than background); lower = looser
WAND_STEP = 0.02
LOG_COLS = ["date_folder", "plate", "well", "image", "culture", "reviewer",
            "reviewed_at", "status", "total_mm2", "largest_mm2", "n_pieces",
            "auto_total_mm2", "auto_largest_mm2", "edited", "reason", "note",
            "added_mm2", "removed_mm2", "change_pct", "seconds"]


def edit_stats(auto, m):
    """How much the manual outline differs from the automatic one."""
    added = float((m & ~auto).sum() * mg.PX_UM2 / 1e6)
    removed = float((auto & ~m).sum() * mg.PX_UM2 / 1e6)
    a = float(auto.sum() * mg.PX_UM2 / 1e6)
    pct = 100 * (added - removed) / a if a > 0 else float("nan")
    return added, removed, pct


def areas(mask):
    n, lab, st, _ = cv2.connectedComponentsWithStats(mask.astype(np.uint8), connectivity=8)
    sizes = st[1:, 4] * mg.PX_UM2 / 1e6
    return (float(mask.sum() * mg.PX_UM2 / 1e6),
            float(sizes.max()) if len(sizes) else 0.0, int(n - 1))


def key_of(p):
    m = mg.IMG_RE.search(p.name)
    return p.parent.parent.name, int(m.group(1)), mg.well_name(m.group(2))


def well_no(p):
    return int(mg.IMG_RE.search(p.name).group(2))


def pretty_date(folder):
    try:
        return mg.folder_date(folder).strftime("%d-%m-%y")
    except ValueError:
        return folder


class Panel:
    """One image (one time point) of the well being reviewed."""

    def __init__(self, rev, path):
        self.rev = rev
        self.path = path
        self.k = key_of(path)
        res, small, auto = mg.segment(path)
        gray = small.mean(axis=2).astype(np.float32)
        self.rel = 1 - gray / np.maximum(mg.background(gray), 1)
        self.auto = auto
        self.auto_total, self.auto_largest = res["area_mm2"], res["largest_mm2"]
        e = rev.edit_path(self.k)
        self.edit = (np.asarray(Image.open(e)).copy() if e.exists()
                     else np.zeros(auto.shape, np.uint8))
        prev = rev.latest.get(self.k, {})
        self.cant = prev.get("status") == "cant_measure"
        self.reason = "" if pd.isna(prev.get("reason", "")) else str(prev.get("reason", ""))
        self.note = "" if pd.isna(prev.get("note", "")) else str(prev.get("note", ""))
        self.undo_stack, self.pending, self.pending_xy = [], None, None
        self.dirty = False
        self.male = self.k[1:] in rev.males
        # what the well starts from: in male wells only the largest clump
        self.start = mg.largest_piece(auto) if self.male else auto
        self.trimmed = np.zeros(auto.shape, bool)
        if not prev:                     # a checked outline is never trimmed
            self.trim()
        self.disp = np.asarray(Image.open(path).convert("RGB"))[::2, ::2]
        self.ax = self.im = self.ov = self.lasso = None

    def attach(self, ax, lasso_cls):
        """Put the image on an axes and arm its lasso."""
        self.ax = ax
        h, w = self.auto.shape
        ext = (0, w, h, 0)               # display in measurement (1/4) coords
        ax.set_axis_off()
        self.im = ax.imshow(self.disp, extent=ext, interpolation="antialiased")
        self.ov = ax.imshow(np.zeros((h, w, 4)), extent=ext, interpolation="nearest")
        ax.set_xlim(0, w)
        ax.set_ylim(h, 0)
        self.lasso = lasso_cls(ax, lambda verts, p=self: self.rev.on_lasso(p, verts),
                               useblit=False, props=dict(color="cyan", linewidth=1.5))
        self.lasso.set_active(False)

    # ------------------------------------------------------------ edits ----
    def mask(self):
        return (self.auto | (self.edit == 1)) & (self.edit != 2)

    def trim(self):
        """Male wells: deselect every piece except the largest. Stored as
        'excluded' edits, so the saved outline rebuilds from the edit file."""
        if self.male:
            m = self.mask()
            self.trimmed = m & ~mg.largest_piece(m)
            self.edit[self.trimmed] = 2

    def push(self):
        self.dirty = True
        self.undo_stack.append(self.edit.copy())
        self.undo_stack = self.undo_stack[-50:]

    def grow(self, x, y, wand):
        """Everything 8-connected to (x, y) that is darker than `wand`."""
        h, w = self.rel.shape
        x, y = int(round(x)), int(round(y))
        if not (0 <= x < w and 0 <= y < h):
            return None
        y0, y1, x0, x1 = max(y - 4, 0), min(y + 5, h), max(x - 4, 0), min(x + 5, w)
        win = self.rel[y0:y1, x0:x1]
        if self.rel[y, x] < wand:          # snap to the darkest pixel nearby
            yy, xx = np.unravel_index(np.argmax(win), win.shape)
            y, x = y0 + yy, x0 + xx
            if self.rel[y, x] < wand:
                return None
        n, lab = cv2.connectedComponents((self.rel > wand).astype(np.uint8), connectivity=8)
        return lab == lab[y, x]

    def regrow_pending(self, wand):
        """Re-grow the last wand click at a new threshold."""
        if self.pending is None or not self.undo_stack:
            return
        base = self.undo_stack[-1].copy()
        reg = self.grow(*self.pending_xy, wand)
        if reg is None:
            self.edit, self.pending = base, None
        else:
            base[reg] = 1
            self.edit, self.pending = base, reg

    # ------------------------------------------------------------- draw ----
    def draw(self, show_ov, latest):
        m = self.mask()
        h, w = m.shape
        ov = np.zeros((h, w, 4), np.float32)
        if show_ov:
            ov[m] = (1.0, 0.45, 0.0, 0.45)
            ov[(self.edit == 2) & ~self.trimmed] = (0.1, 0.4, 1.0, 0.30)
            # outline, so the tissue edge stays visible
            edge = m & ~cv2.erode(m.astype(np.uint8), np.ones((3, 3), np.uint8)).astype(bool)
            ov[edge] = (1.0, 0.0, 0.0, 1.0)
        self.ov.set_data(ov)
        tot, big, n = areas(m)
        prev = latest.get(self.k)
        done = f"reviewed by {prev['reviewer']}" if prev else "not reviewed"
        status = "CAN'T MEASURE" + (f" ({self.reason})" if self.reason else "") if self.cant \
            else f"total {tot:.3f} mm²   largest {big:.3f} mm²   ({n} pieces)"
        add, rem, pct = edit_stats(self.start, m)
        self.ax.set_title(
            f"{pretty_date(self.k[0])}   {done}\n{status}\n"
            f"auto {self.auto_largest if self.male else self.auto_total:.3f} mm²   |   vs auto: "
            f"+{add:.3f} / -{rem:.3f} mm² ({pct:+.0f}%)"
            + (f"\nnote: {self.note}" if self.note else ""),
            fontsize=9, color="red" if self.cant else "black")


class Reviewer:
    def __init__(self, groups, paths, root, name, start_i, culture, recheck=None):
        self.recheck, self.warned = recheck, None     # recheck = path of the --zeroed list
        import matplotlib.pyplot as plt
        from matplotlib.widgets import LassoSelector
        self.plt, self.Lasso = plt, LassoSelector
        self.groups, self.paths, self.name, self.i = groups, paths, name, start_i
        self.culture = culture
        self.males = mg.male_wells()
        self.out = root / "results" / "manual"
        (self.out / "edits").mkdir(parents=True, exist_ok=True)
        self.log = self.out / "review_log.csv"
        self.upgrade_log()
        self.latest = self.load_latest()
        self.session_t0, self.session_n = time.time(), 0

        for k in list(plt.rcParams):
            if k.startswith("keymap."):
                plt.rcParams[k] = []
        wide = max(len(g) for g in groups) > 1
        self.fig = plt.figure(figsize=(19, 10.5) if wide else (13, 11))
        # up to 3 dates in one row; more go on two rows so each photo stays usable
        self.grid = lambda n: (1, n) if n <= 3 else (2, -(-n // 2))
        self.fig.text(0.01, 0.01,
                      "left click add | scroll looser/tighter (all panels) | right click remove | "
                      "a lasso add | x lasso keep-only | e lasso exclude | u undo | r reset | c can't measure | "
                      "t note | space outline | Enter/-> next well | <- back | j jump | q quit",
                      fontsize=9)
        self.panels = []
        self.lasso_mode = self.lasso_panel = None
        self.show_ov = True
        self.fig.canvas.mpl_connect("button_press_event", self.on_click)
        self.fig.canvas.mpl_connect("scroll_event", self.on_scroll)
        self.fig.canvas.mpl_connect("key_press_event", self.on_key)
        self.load()
        plt.show()

    # ------------------------------------------------------------ state ----
    def upgrade_log(self):
        """Add the new columns to a log written by an older version."""
        if self.log.exists():
            with open(self.log) as f:
                head = f.readline().strip().split(",")
            if head != LOG_COLS:
                d = pd.read_csv(self.log, dtype=str)
                d.reindex(columns=LOG_COLS).to_csv(self.log, index=False)

    def load_latest(self):
        if not self.log.exists():
            return {}
        d = pd.read_csv(self.log, dtype={"date_folder": str, "note": str, "reason": str})
        d = d.drop_duplicates(["date_folder", "plate", "well"], keep="last")
        return {(r.date_folder, int(r.plate), r.well): r._asdict() for r in d.itertuples()}

    def edit_path(self, k):
        return self.out / "edits" / k[0] / f"plate_{k[1]}" / f"{k[2]}.png"

    def load(self):
        group = self.groups[self.i]
        for p in self.panels:          # drop the old panels' canvas callbacks
            if p.lasso is not None:
                p.lasso.set_active(False)
                p.lasso.disconnect_events()
        for ax in list(self.fig.axes):
            self.fig.delaxes(ax)
        self.panels = [Panel(self, p) for p in group]
        if self.recheck:
            for p in self.panels:          # bookkeeping note, not the reviewer's
                if p.note.startswith("relabelled from area 0"):
                    p.note = ""
        self.gkey = key_of(group[0])[1:]
        # one field of view per well, so share the zoom between the dates
        share = len(self.panels) > 1 and len({p.auto.shape for p in self.panels}) == 1
        nr, nc = self.grid(len(self.panels))
        axs = self.fig.subplots(nr, nc, squeeze=False, sharex=share, sharey=share).ravel()
        for ax in axs[len(self.panels):]:          # odd number of dates: hide the spare
            ax.set_visible(False)
        self.fig.subplots_adjust(left=0.01, right=0.99, bottom=0.05,
                                 top=0.86 if len(self.panels) > 1 else 0.90, wspace=0.03,
                                 hspace=0.22)
        for pan, ax in zip(self.panels, axs):
            pan.attach(ax, self.Lasso)
        self.lasso_mode = self.lasso_panel = None
        self.focus = 0
        self.wand = WAND_START
        self.show_ov = True
        self.t0 = time.time()
        self.redraw()

    def redraw(self):
        for p in self.panels:
            p.draw(self.show_ov, self.latest)
        pl, wl = self.gkey
        cult = self.culture.get((pl, wl), "not in plate list")
        self.fig.suptitle(f"plate {pl}  {wl}  [{cult}]      well {self.i + 1}/{len(self.groups)}"
                          f"      wand {self.wand:.2f}", fontsize=12)
        self.fig.canvas.draw_idle()

    # ------------------------------------------------------------ tools ----
    def uncant(self, p):
        """Recheck only: an outline you draw should count, so measure again."""
        if self.recheck and p.cant:
            p.cant, p.reason = False, ""

    def zero_planted(self):
        """Panels about to be left at exactly 0 although the well was planted."""
        return [p for p in self.panels if not p.cant and not p.mask().any()
                and self.gkey in self.culture]

    def stamp_checked(self):
        d = pd.read_csv(self.recheck, dtype=str, keep_default_na=False)
        me = (d.plate == str(self.gkey[0])) & (d.well == self.gkey[1])
        d.loc[me, ["checked_at", "checked_by"]] = [datetime.now().isoformat(timespec="seconds"), self.name]
        d.to_csv(self.recheck, index=False)
        left = d[d.checked_at == ""].drop_duplicates(["plate", "well"])
        print(f"recheck: {len(left)} wells left")

    def toolbar_busy(self):
        tb = getattr(self.fig.canvas, "toolbar", None)
        mode = getattr(tb, "mode", "")
        return bool(str(getattr(mode, "value", mode)))

    def panel_at(self, ev):
        """The panel under the mouse, else the last one edited if there is
        only one, else None."""
        for p in self.panels:
            if ev.inaxes is p.ax:
                return p
        return self.panels[0] if len(self.panels) == 1 else None

    def on_click(self, ev):
        p = self.panel_at(ev)
        if getattr(self, "asking", False) or p is None or ev.inaxes is not p.ax or self.toolbar_busy() \
                or self.lasso_mode or ev.xdata is None:
            return
        self.focus = self.panels.index(p)
        if ev.button == 1:
            reg = p.grow(ev.xdata, ev.ydata, self.wand)
            if reg is None:
                return
            p.push()
            self.uncant(p)
            p.edit[reg] = 1
            p.pending = reg
            p.pending_xy = (ev.xdata, ev.ydata)
        elif ev.button == 3:
            m = p.mask()
            n, lab = cv2.connectedComponents(m.astype(np.uint8), connectivity=8)
            x, y = int(round(ev.xdata)), int(round(ev.ydata))
            win = lab[max(y - 4, 0):y + 5, max(x - 4, 0):x + 5]
            ids = win[win > 0]
            if not len(ids):
                return
            p.push()
            p.edit[lab == np.bincount(ids).argmax()] = 2
            p.pending = None
        self.redraw()

    def on_scroll(self, ev):
        """One threshold for the whole well: every pending wand selection
        re-grows together, so both dates get the same rule."""
        self.wand = float(np.clip(self.wand + (-WAND_STEP if ev.button == "up" else WAND_STEP),
                                  0.04, 0.8))
        for p in self.panels:
            p.regrow_pending(self.wand)
        self.redraw()

    def on_lasso(self, p, verts):
        from matplotlib.path import Path as MPath
        mode, self.lasso_mode = self.lasso_mode, None
        p.lasso.set_active(False)
        self.lasso_panel = None
        if mode is None or len(verts) < 3:
            return
        h, w = p.edit.shape
        yy, xx = np.mgrid[0:h, 0:w]
        inside = MPath(verts).contains_points(
            np.c_[xx.ravel() + 0.5, yy.ravel() + 0.5]).reshape(h, w)
        m = p.mask()
        p.push()
        if mode == "add":
            self.uncant(p)
        if mode == "exclude":
            p.edit[inside] = 2
        elif mode == "keep":
            # everything outlined outside the loop goes; pixels that were not
            # outlined are left alone, so the panel does not fill with blue
            p.edit[~inside & m] = 2
        else:
            p.edit[inside & (p.rel > self.wand)] = 1
        p.pending = None
        self.redraw()

    # ------------------------------------------------------------- keys ----
    def ask(self, text):
        """Question in the Terminal. Keys and clicks in the window are ignored until
        it is answered: macOS keeps sending them, and a second question crashed."""
        self.asking = True
        try:
            print(text, end="", flush=True)
            return input().strip()
        finally:
            self.asking = False

    def on_key(self, ev):
        if getattr(self, "asking", False):
            print("\n(answer the question here in the Terminal first)", flush=True)
            return
        k = ev.key
        if k in ("enter", "right", "n"):
            zero = self.zero_planted() if self.recheck else []
            if zero and self.warned != self.gkey:
                self.warned = self.gkey
                for p in zero:
                    p.ax.set_title(f"{pretty_date(p.k[0])}: this planted well would be saved as 0 mm².\n"
                                   "Press Enter again if it is truly empty, or c if it can't be measured.",
                                   fontsize=11, color="red")
                self.fig.canvas.draw_idle()
                return
            self.save_group()
            if self.recheck:
                self.stamp_checked()
            self.go(self.i + 1)
        elif k == "left":
            self.save_group_if_changed()
            self.go(self.i - 1)
        elif k == "q":
            self.save_group_if_changed()
            self.summary(final=True)
            self.plt.close(self.fig)
        elif k == " ":
            self.show_ov = not self.show_ov
            self.redraw()
        elif k == "escape":
            self.lasso_mode = None
            for p in self.panels:
                p.lasso.set_active(False)
            self.redraw()
        elif k == "j":
            self.jump()
        elif k in ("u", "r", "c", "t", "a", "x", "e"):
            p = self.panel_at(ev)
            if p is None:
                print(f"'{k}': put the mouse over the image you mean first")
                return
            self.focus = self.panels.index(p)
            self.panel_key(k, p)

    def panel_key(self, k, p):
        if k == "u" and p.undo_stack:
            p.edit = p.undo_stack.pop()
            p.pending = None
            self.redraw()
        elif k == "r":
            p.push()
            self.uncant(p)
            p.edit[:] = 0
            p.trim()
            p.pending = None
            self.redraw()
        elif k in ("a", "x", "e"):
            self.lasso_mode = {"a": "add", "x": "keep", "e": "exclude"}[k]
            self.lasso_panel = p
            p.lasso.set_active(True)
            hint = {"add": "drag a loop around the area to add",
                    "keep": "drag a loop around what to KEEP - everything else "
                            "in this panel is removed",
                    "exclude": "drag a loop around the area to leave out"}[self.lasso_mode]
            p.ax.set_title(f"LASSO {self.lasso_mode.upper()}: {hint}",
                           fontsize=11, color="blue")
            self.fig.canvas.draw_idle()
        elif k == "c":
            p.cant = not p.cant
            if p.cant and self.recheck:
                p.reason = "rechecked: can't be measured"      # no Terminal prompt in a recheck
            elif p.cant:
                p.reason = self.ask(f"\n{p.k}: reason it can't be measured (Enter to skip): ")
            else:
                p.reason = ""
            p.dirty = True
            self.redraw()
        elif k == "t":
            s = self.ask(f"\n{p.k}: note (Enter keeps '{p.note}'): ")
            p.note = s or p.note
            p.dirty = p.dirty or bool(s)
            self.redraw()

    def jump(self):
        parts = self.ask("\njump to (e.g. 2 B5, or 041226 2 B5): ").split()
        try:
            if len(parts) >= 3:
                tgt = (parts[0], int(parts[1]), parts[2].upper())
                j = next(n for n, g in enumerate(self.groups)
                         if any(key_of(q) == tgt for q in g))
            else:
                tgt = (int(parts[0]), parts[1].upper())
                j = next(n for n, g in enumerate(self.groups) if key_of(g[0])[1:] == tgt)
        except (IndexError, ValueError, StopIteration):
            print("not found")
            return
        self.save_group_if_changed()
        self.go(j)

    def go(self, j):
        if j >= len(self.groups):
            print("last well reached - all done. Press q to quit.")
            return
        self.i = max(j, 0)
        self.load()

    # ------------------------------------------------------------- save ----
    def save_group(self):
        """Enter: record every panel that is new or that you changed. A panel
        already reviewed and left alone is not rewritten, so revisiting a well
        to do its other time point keeps the first reviewer and date."""
        for p in self.panels:
            if p.dirty or p.k not in self.latest:
                self.save(p)

    def save_group_if_changed(self):
        """Going back / jumping / quitting only saves panels you changed."""
        for p in self.panels:
            if p.dirty:
                self.save(p)

    def save(self, p):
        e = self.edit_path(p.k)
        edited = bool((p.mask() != p.start).any())     # trimming alone is not an edit
        if (p.edit > 0).any():
            e.parent.mkdir(parents=True, exist_ok=True)
            Image.fromarray(p.edit).save(e)
        elif e.exists():
            e.unlink()
        m = p.mask()
        tot, big, n = areas(m)
        add, rem, pct = edit_stats(p.start, m)
        row = dict(date_folder=p.k[0], plate=p.k[1], well=p.k[2],
                   image=p.path.name,
                   culture=self.culture.get((p.k[1], p.k[2]), ""),
                   reviewer=self.name, reviewed_at=datetime.now().isoformat(timespec="seconds"),
                   status="cant_measure" if p.cant else ("edited" if edited else "accepted"),
                   total_mm2="" if p.cant else round(tot, 4),
                   largest_mm2="" if p.cant else round(big, 4),
                   n_pieces="" if p.cant else n,
                   auto_total_mm2=round(p.auto_total, 4),
                   auto_largest_mm2=round(p.auto_largest, 4),
                   edited=edited, reason=p.reason, note=p.note,
                   added_mm2=round(add, 4), removed_mm2=round(rem, 4),
                   change_pct="" if p.cant or np.isnan(pct) else round(pct, 1),
                   seconds=round(time.time() - self.t0))
        new = not self.log.exists()
        with open(self.log, "a", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=LOG_COLS)
            if new:
                wr.writeheader()
            wr.writerow(row)
        self.latest[p.k] = row
        pd.DataFrame(self.latest.values(), columns=LOG_COLS).sort_values(
            ["date_folder", "plate", "well"]).to_csv(self.out / "gametophyte_reviewed.csv",
                                                     index=False)
        self.session_n += 1
        p.dirty = False
        self.summary()

    def summary(self, final=False):
        """Running tally: how much manual review is changing the numbers."""
        d = pd.DataFrame(self.latest.values(), columns=LOG_COLS)
        d = d[d.status != "cant_measure"]
        if d.empty:
            return
        pct = pd.to_numeric(d.change_pct, errors="coerce").dropna()
        tot = pd.to_numeric(d.total_mm2, errors="coerce")
        aut = pd.to_numeric(d.auto_total_mm2, errors="coerce")
        n_edit = int((d.edited.astype(str) == "True").sum())
        line = (f"[{len(d)} wells] edited {n_edit} ({100 * n_edit / len(d):.0f}%) | "
                f"area vs auto: median {pct.median():+.1f}%, "
                f"median |change| {pct.abs().median():.1f}%, "
                f">10% off: {(pct.abs() > 10).mean() * 100:.0f}%")
        if len(d) >= 5:
            rho = tot.rank().corr(aut.rank())
            line += f" | rank agreement rho {rho:.2f}"
        print(line)
        if final:
            mins = (time.time() - self.session_t0) / 60
            left = sum(key_of(p) not in self.latest for p in self.paths)
            if self.session_n:
                per = mins / self.session_n
                print(f"this session: {self.session_n} images in {mins:.0f} min "
                      f"({per * 60:.0f} s/image); {left} images left = about "
                      f"{left * per / 60:.1f} h at this pace")
            print("run extras/review_worth.py for the full comparison")


def zeroed_list(man, culture):
    """Planted wells set to 0 or can't measure; made once, then kept as the to-do list."""
    f = man / "recheck_zeroed.csv"
    if not f.exists():
        d = pd.read_csv(man / "review_log.csv", dtype={"date_folder": str})
        d = d.drop_duplicates(["date_folder", "plate", "well"], keep="last")
        d = d[[(int(p), w) in culture for p, w in zip(d.plate, d.well)]]
        d = d[(d.status == "cant_measure") | (d.total_mm2 < mg.MIN_AREA_MM2)]
        d = d[["plate", "well", "date_folder", "culture", "status", "auto_total_mm2"]]
        d.assign(checked_at="", checked_by="").sort_values(["plate", "well"]).to_csv(f, index=False)
    return f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=mg.ROOT)
    ap.add_argument("--name")
    ap.add_argument("--date", help="only this date folder, e.g. 041226")
    ap.add_argument("--plate", type=int)
    ap.add_argument("--start", help='start at a well, e.g. "2 B5" or "041226 2 B5"')
    ap.add_argument("--single", action="store_true",
                    help="one image per screen (the old behaviour) instead of "
                         "the time points side by side")
    ap.add_argument("--zeroed", action="store_true",
                    help="recheck only the planted wells set to 0 or can't measure")
    ap.add_argument("--wells", help='only these wells, in this order, e.g. "7 C9, 1 H9"')
    a = ap.parse_args()

    name = (a.name or "").strip()
    while not name:
        name = input("Your name (saved with every well you review): ").strip()

    paths = sorted(p for p in (a.root / "Microscope images").glob("*/*/*")
                   if mg.PLATE_DIR_RE.match(p.parent.name) and mg.IMG_RE.search(p.name))
    print("checking for duplicate images ...")
    paths, _ = mg.drop_duplicates(paths)
    if a.date:
        paths = [p for p in paths if p.parent.parent.name == a.date]
    if a.plate:
        paths = [p for p in paths if key_of(p)[1] == a.plate]
    if not paths:
        sys.exit("no images")

    if a.single:
        # chronological, then plate, then well A1..H12; one image per screen
        paths.sort(key=lambda p: (mg.folder_date(key_of(p)[0]), key_of(p)[1], well_no(p)))
        groups = [[p] for p in paths]
    else:
        # one screen per well, every date for it side by side, earliest first
        by_well = {}
        for p in paths:
            by_well.setdefault(key_of(p)[1:], []).append(p)
        for g in by_well.values():
            g.sort(key=lambda p: mg.folder_date(key_of(p)[0]))
        groups = [by_well[k] for k in
                  sorted(by_well, key=lambda kw: (kw[0], well_no(by_well[kw][0])))]
        paths = [p for g in groups for p in g]
        n_pair = sum(len(g) > 1 for g in groups)
        print(f"{n_pair}/{len(groups)} wells have more than one time point")

    pl = pd.read_excel(WORKBOOK, sheet_name="Plates - list")
    culture = {(int(r["Plate ID"]), r["Well ID"]): f"{r['Culture ID']} {r['Culture - sex']}"
               for _, r in pl.iterrows()}

    log = a.root / "results" / "manual" / "review_log.csv"
    done = set()
    if log.exists():
        d = pd.read_csv(log, dtype={"date_folder": str})
        done = set(zip(d.date_folder, d.plate.astype(int), d.well))
    if a.start:
        s = a.start.split()
        if len(s) >= 3:
            tgt = (s[0], int(s[1]), s[2].upper())
            start = next((n for n, g in enumerate(groups)
                          if any(key_of(p) == tgt for p in g)), 0)
        else:
            tgt = (int(s[0]), s[1].upper())
            start = next((n for n, g in enumerate(groups) if key_of(g[0])[1:] == tgt), 0)
    else:
        # first well with a time point nobody has reviewed
        start = next((n for n, g in enumerate(groups)
                      if any(key_of(p) not in done for p in g)), 0)
    recheck = None
    if a.zeroed:
        recheck = zeroed_list(a.root / "results" / "manual", culture)
        z = pd.read_csv(recheck, dtype=str, keep_default_na=False)
        todo = {(int(p), w): c for p, w, c in zip(z.plate, z.well, z.checked_at)}
        groups = [g for g in groups if key_of(g[0])[1:] in todo]
        if not groups:
            sys.exit("no zeroed wells in this selection")
        paths = [p for g in groups for p in g]
        want = next((key_of(g[0])[1:] for g in groups if key_of(g[0])[1:] == tgt[-2:]), None) if a.start else None
        start = next((n for n, g in enumerate(groups) if key_of(g[0])[1:] == want), None) if want else \
            next((n for n, g in enumerate(groups) if not todo[key_of(g[0])[1:]]), 0)
        start = start or 0
        print(f"recheck: {len(groups)} wells, {sum(not todo[key_of(g[0])[1:]] for g in groups)} still to check")
    if a.wells:
        want = [(int(p), f"{r.upper()}{int(c)}")
                for p, r, c in re.findall(r"(\d+)\s*([A-Ha-h])(\d{1,2})", a.wells)]
        missing = [k for k in want if not any(key_of(g[0])[1:] == k for g in groups)]
        groups = [g for k in want for g in groups if key_of(g[0])[1:] == k]
        if not groups:
            sys.exit("none of those wells were found")
        paths = [p for g in groups for p in g]
        start = next((n for n, g in enumerate(groups) if a.start and key_of(g[0])[1:] == tgt[-2:]), 0)
        print(f"chosen wells: {len(groups)}" + (f", not found: {missing}" if missing else ""))
    print(f"{len(paths)} images in {len(groups)} screens, {len(done)} images already "
          f"reviewed; starting at plate {key_of(groups[start][0])[1]} "
          f"{key_of(groups[start][0])[2]}")
    Reviewer(groups, paths, a.root, name, start, culture, recheck)


if __name__ == "__main__":
    main()
