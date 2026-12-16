"""Growth figure from the manually reviewed areas at the two dates in
settings.py.

    python scripts/figure_growth.py

Reads results/manual/gametophyte_reviewed.csv and the workbook's plate list,
counts the largest clump only in male wells if MALES_LARGEST_ONLY is True, keeps
planted wells measured on both dates with area >= MIN_AREA_MM2, and writes
results/manual/growth/ : growth_per_well.csv, growth_by_site.csv,
growth_figure.png.
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from matplotlib import font_manager

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # for settings.py
import measure_gametophytes as mg  # noqa: E402
from settings import DAYS, EARLY, LATE, MIN_AREA_MM2 as MIN_MM2, ROOT, WORKBOOK, label  # noqa: E402

BLUE, INK, MUTED, GRID = "#257de0", "#191919", "#666666", "#e4e4e4"
POS_ORDER = ["Inner", "Row A", "Column 1", "Column 12", "Row H"]


def load(root):
    r = pd.read_csv(root / "results/manual/gametophyte_reviewed.csv", dtype={"date_folder": str})
    r["date_folder"] = r.date_folder.str.zfill(6)
    r = r[r.status != "cant_measure"].copy()
    males = mg.male_wells()
    male = [(p, x) in males for p, x in zip(r.plate, r.well)]
    r["counted_mm2"] = np.where(male, r.largest_mm2, r.total_mm2)
    w = r.pivot_table(index=["plate", "well"], columns="date_folder", values="counted_mm2")
    w = w.rename(columns={EARLY: "early_mm2", LATE: "late_mm2"}).reset_index()
    d = pd.read_excel(WORKBOOK, sheet_name="Plates - list")
    d = d[["Site ID", "Culture ID", "Plate ID", "Well ID", "Culture - sex"]]
    d.columns = ["site", "culture", "plate", "well", "sex"]
    g = w.merge(d, on=["plate", "well"]).dropna(subset=["early_mm2", "late_mm2"])
    g = g[(g.early_mm2 >= MIN_MM2) & (g.late_mm2 >= MIN_MM2)].copy()
    g["fold"] = g.late_mm2 / g.early_mm2
    g["rgr_per_day"] = np.log(g.fold) / DAYS
    row, col = g.well.str[0], g.well.str[1:].astype(int)
    g["position"] = np.select([row == "H", col == 12, col == 1, row == "A"],
                              ["Row H", "Column 12", "Column 1", "Row A"], "Inner")
    terms = [f"C({c})" for c in ("plate", "position") if g[c].nunique() > 1]
    fit = smf.ols("rgr_per_day ~ " + (" + ".join(terms) or "1"), g).fit()
    g["rgr_adjusted"] = fit.resid + g.rgr_per_day.mean()
    return g


def strip(ax, groups, labels, rng):
    for i, v in enumerate(groups):
        x = i + rng.uniform(-0.22, 0.22, len(v))
        ax.scatter(x, v, s=7, color=BLUE, alpha=0.28, linewidths=0, zorder=2)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([i, i], [q1, q3], color=INK, lw=2, zorder=3, solid_capstyle="round")
        ax.scatter([i], [med], s=46, color="white", edgecolors=INK, linewidths=1.6, zorder=4)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([f"{l}\n(n={len(v)})" for l, v in zip(labels, groups)])
    ax.set_xlim(-0.6, len(groups) - 0.4)


def pct_axis(ax, lo, hi):
    ax.set_yscale("log")
    ticks = [t for t in (0.25, 0.5, 1, 2, 3) if lo <= t <= hi]
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{(t - 1) * 100:+.0f}%" if t != 1 else "0%" for t in ticks])
    ax.minorticks_off()
    ax.set_ylim(lo, hi)
    ax.axhline(1, color=MUTED, lw=1, zorder=1)


def style(ax, title):
    ax.set_title(title, loc="left", fontsize=11, color=INK, pad=8)
    ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9, length=3)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    a = ap.parse_args()
    out = a.root / "results/manual/growth"
    out.mkdir(parents=True, exist_ok=True)
    g = load(a.root)
    if len(g) < 3:
        raise SystemExit(f"only {len(g)} planted wells have an area on both dates: review more wells first")
    g.to_csv(out / "growth_per_well.csv", index=False)

    s = g.groupby("site").rgr_adjusted.agg(["count", "mean", "sem"]).sort_values("mean")
    s["change_pct"] = (np.exp(DAYS * s["mean"]) - 1) * 100
    s["pct_lo"] = (np.exp(DAYS * (s["mean"] - s["sem"])) - 1) * 100
    s["pct_hi"] = (np.exp(DAYS * (s["mean"] + s["sem"])) - 1) * 100
    s.round(4).to_csv(out / "growth_by_site.csv")

    have = {f.name for f in font_manager.fontManager.ttflist}
    plt.rcParams["font.family"] = next(
        (f for f in ("Liberation Serif", "Times New Roman") if f in have), "serif")
    rng = np.random.default_rng(1)
    fig = plt.figure(figsize=(12, 8.6), dpi=200)
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.9], hspace=0.5, wspace=0.3,
                          left=0.07, right=0.985, top=0.9, bottom=0.09)
    lo, hi = 0.25, 3.3
    below = int((g.fold < lo).sum())

    ax = fig.add_subplot(gs[0, 0])
    ax.scatter(g.early_mm2, g.late_mm2, s=9, color=BLUE, alpha=0.4, linewidths=0, zorder=2)
    lim = [0.05, 12]
    ax.plot(lim, lim, color=MUTED, lw=1, zorder=1)
    ax.text(6.5, 5.2, "no change", color=MUTED, fontsize=9, rotation=38, ha="center", va="top")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xticks([0.1, 1, 10]); ax.set_yticks([0.1, 1, 10])
    ax.set_xticklabels(["0.1", "1", "10"]); ax.set_yticklabels(["0.1", "1", "10"])
    ax.minorticks_off()
    ax.set_xlabel(f"Area on {label(EARLY)} (mm²)", color=INK)
    ax.set_ylabel(f"Area on {label(LATE)} (mm²)", color=INK)
    style(ax, "A  Each well, start against end")
    ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)

    ax = fig.add_subplot(gs[0, 1])
    pos = [p for p in POS_ORDER if (g.position == p).any()]
    strip(ax, [g[g.position == p].fold.values for p in pos], pos, rng)
    pct_axis(ax, lo, hi)
    ax.set_ylabel(f"Change in area over {DAYS} days", color=INK)
    style(ax, "B  By position on the plate")

    ax = fig.add_subplot(gs[0, 2])
    plates = sorted(g.plate.unique())
    sexes = {p: "/".join(sorted(str(x)[0].upper() for x in g[g.plate == p].sex.unique())) for p in plates}
    strip(ax, [g[g.plate == p].fold.values for p in plates],
          [f"{p} {sexes[p]}" for p in plates], rng)
    pct_axis(ax, lo, hi)
    ax.set_xlabel("Plate (letter = sex of the cultures)", color=INK)
    style(ax, "C  By plate")

    ax = fig.add_subplot(gs[1, :])
    x = np.arange(len(s))
    ax.vlines(x, s["pct_lo"], s["pct_hi"], color=INK, lw=1.4, zorder=2)
    ax.scatter(x, s["change_pct"], s=52, color=BLUE, edgecolors="white", linewidths=1.2, zorder=3)
    ax.axhline(0, color=MUTED, lw=1, zorder=1)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{i}\n{n}" for i, n in zip(s.index, s["count"])])
    ax.set_xlim(-0.7, len(s) - 0.3)
    ax.set_ylabel(f"Change in area over {DAYS} days (%)", color=INK)
    ax.set_xlabel("Site (number of wells below)", color=INK)
    style(ax, "D  By site, after removing plate and position effects (mean ± SE)")

    med = (g.fold.median() - 1) * 100
    fig.suptitle(f"Gametophyte growth, {label(EARLY)} to {label(LATE)}: median {med:+.0f}% in area "
                 f"({len(g)} wells, manually reviewed)",
                 x=0.07, ha="left", fontsize=13, color=INK)
    note = ("B, C: dots are wells; circle = median, bar = middle half.")
    if below:
        note += f" {below} well(s) below -75% not shown in B and C."
    fig.text(0.07, 0.012, note, fontsize=8.5, color=MUTED)
    fig.savefig(out / "growth_figure.png")
    print(f"{len(g)} wells, median change {med:+.1f}%; saved {out}")


if __name__ == "__main__":
    main()
