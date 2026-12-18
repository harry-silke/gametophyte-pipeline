"""Growth from the manually reviewed areas, on the dates listed in settings.py
(two or more).

    python scripts/figure_growth.py

Reads results/manual/gametophyte_reviewed.csv and the workbook's plate list, and uses
the total area of each outline checked by hand (both sexes). A well is used on every
date where its area is at least MIN_AREA_MM2, and needs at least two such dates; a
missing, unmeasurable or too-small date is skipped, not the whole well.

Growth rate per day = slope of ln(area) against day, fitted through the dates the
well has. With two dates that is exactly ln(last / first) / days.

Writes results/manual/growth/:
    growth_per_well.csv      one row per well: rate, dates used, first and last area
    growth_intervals.csv     one row per well and pair of consecutive dates it has
    growth_by_site.csv       mean rate per site (cultures are the samples)
    growth_figure.png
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
from settings import DATES, DAYS, MIN_AREA_MM2 as MIN_MM2, ROOT, WORKBOOK, day, label  # noqa: E402

BLUE, INK, MUTED, GRID = "#257de0", "#191919", "#666666", "#e4e4e4"
POS_ORDER = ["Inner", "Row A", "Column 1", "Column 12", "Row H"]
if len(DATES) < 2:
    raise SystemExit(f"growth needs photos from two or more dates; found {len(DATES)} "
                     f"({', '.join(DATES) or 'none'}). Check ROOT and DATES in settings.py")
T = {d: (day(d) - day(DATES[0])).days for d in DATES}      # day number of each date


def load(root):
    """Returns (one row per well, one row per well x interval, areas per date)."""
    r = pd.read_csv(root / "results/manual/gametophyte_reviewed.csv", dtype={"date_folder": str})
    r["date_folder"] = r.date_folder.str.zfill(6)
    r = r[(r.status != "cant_measure") & r.date_folder.isin(DATES)].copy()
    w = r.pivot_table(index=["plate", "well"], columns="date_folder", values="total_mm2")
    w = w.reindex(columns=DATES).where(lambda x: x >= MIN_MM2)     # too small = not used
    d = pd.read_excel(WORKBOOK, sheet_name="Plates - list")
    d = d[["Site ID", "Culture ID", "Plate ID", "Well ID", "Culture - sex"]]
    d.columns = ["site", "culture", "plate", "well", "sex"]
    w = w[w.notna().sum(axis=1) >= 2]
    rows, steps = [], []
    for (plate, well), a in w.iterrows():
        a = a.dropna()
        t, y = np.array([T[k] for k in a.index], float), np.log(a.values)
        rows.append(dict(plate=plate, well=well, n_dates=len(a), first_date=a.index[0],
                         last_date=a.index[-1], days=int(t[-1] - t[0]),
                         early_mm2=a.iloc[0], late_mm2=a.iloc[-1],
                         rgr_per_day=np.polyfit(t, y, 1)[0]))
        for i in range(len(a) - 1):
            steps.append(dict(plate=plate, well=well, from_date=a.index[i], to_date=a.index[i + 1],
                              days=int(t[i + 1] - t[i]), from_mm2=a.iloc[i], to_mm2=a.iloc[i + 1],
                              rgr_per_day=(y[i + 1] - y[i]) / (t[i + 1] - t[i])))
    g = pd.DataFrame(rows).merge(d, on=["plate", "well"]) if rows else pd.DataFrame()
    if g.empty:
        return g, pd.DataFrame(), w
    g["fold"] = np.exp(g.rgr_per_day * DAYS)           # change over the whole experiment
    row, col = g.well.str[0], g.well.str[1:].astype(int)
    g["position"] = np.select([row == "H", col == 12, col == 1, row == "A"],
                              ["Row H", "Column 12", "Column 1", "Row A"], "Inner")
    terms = [f"C({c})" for c in ("plate", "position") if g[c].nunique() > 1]
    fit = smf.ols("rgr_per_day ~ " + (" + ".join(terms) or "1"), g).fit()
    g["rgr_adjusted"] = fit.resid + g.rgr_per_day.mean()
    steps = pd.DataFrame(steps).merge(g[["plate", "well", "site", "culture", "sex"]], on=["plate", "well"])
    return g, steps, w.loc[list(zip(g.plate, g.well))]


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


def area_ticks(ax, axis):
    getattr(ax, f"set_{axis}scale")("log")
    getattr(ax, f"set_{axis}lim")(0.05, 12)
    getattr(ax, f"set_{axis}ticks")([0.1, 1, 10])
    getattr(ax, f"set_{axis}ticklabels")(["0.1", "1", "10"])


def panel_start_end(ax, g):
    ax.scatter(g.early_mm2, g.late_mm2, s=9, color=BLUE, alpha=0.4, linewidths=0, zorder=2)
    ax.plot([0.05, 12], [0.05, 12], color=MUTED, lw=1, zorder=1)
    ax.text(6.5, 5.2, "no change", color=MUTED, fontsize=9, rotation=38, ha="center", va="top")
    area_ticks(ax, "x"); area_ticks(ax, "y")
    ax.minorticks_off()
    ax.set_xlabel(f"Area on {label(DATES[0])} (mm²)", color=INK)
    ax.set_ylabel(f"Area on {label(DATES[-1])} (mm²)", color=INK)
    style(ax, "A  Each well, start against end")
    ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)


def panel_over_time(ax, areas):
    t = np.array([T[d] for d in DATES], float)
    for a in areas.values:
        ok = ~np.isnan(a)
        ax.plot(t[ok], a[ok], color=BLUE, lw=0.6, alpha=0.18, zorder=2)
    q1, med, q3 = (areas.quantile(q).values for q in (0.25, 0.5, 0.75))
    ax.vlines(t, q1, q3, color=INK, lw=2, zorder=3)
    ax.plot(t, med, color=INK, lw=1.4, zorder=3)
    ax.scatter(t, med, s=46, color="white", edgecolors=INK, linewidths=1.6, zorder=4)
    area_ticks(ax, "y")
    ax.minorticks_off()
    ax.set_xticks(t)
    ax.set_xticklabels([f"{label(d)}\n(n={int(n)})" for d, n in zip(DATES, areas.notna().sum())])
    ax.set_xlim(t[0] - 0.06 * DAYS, t[-1] + 0.06 * DAYS)
    ax.set_ylabel("Area (mm²)", color=INK)
    style(ax, "A  Each well over time")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    a = ap.parse_args()
    out = a.root / "results/manual/growth"
    out.mkdir(parents=True, exist_ok=True)
    g, steps, areas = load(a.root)
    if len(g) < 3:
        raise SystemExit(f"only {len(g)} planted wells have an area on two or more dates: "
                         "review more wells first")
    g.to_csv(out / "growth_per_well.csv", index=False)
    steps.to_csv(out / "growth_intervals.csv", index=False)

    # cultures are the independent samples: average each culture's wells first
    c = g.groupby(["site", "culture"]).rgr_adjusted.mean()
    s = c.groupby("site").agg(["count", "mean", "sem"]).rename(columns={"count": "cultures"})
    s.insert(0, "wells", g.groupby("site").size())
    s = s.sort_values("mean")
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
    hidden = int(((g.fold < lo) | (g.fold > hi)).sum())

    ax = fig.add_subplot(gs[0, 0])
    if len(DATES) == 2:
        panel_start_end(ax, g)
    else:
        panel_over_time(ax, areas)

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
    ax.set_xticklabels([f"{i}\n{n}" for i, n in zip(s.index, s["cultures"])])
    ax.set_xlim(-0.7, len(s) - 0.3)
    ax.set_ylabel(f"Change in area over {DAYS} days (%)", color=INK)
    ax.set_xlabel("Site (number of cultures below)", color=INK)
    style(ax, "D  By site, after removing plate and position effects (mean ± SE of cultures)")

    med = (g.fold.median() - 1) * 100
    fig.suptitle(f"Gametophyte growth, {label(DATES[0])} to {label(DATES[-1])}: median {med:+.0f}% "
                 f"in area ({len(g)} wells, manually reviewed)",
                 x=0.07, ha="left", fontsize=13, color=INK)
    note = "B, C: dots are wells; circle = median, bar = middle half. D: no bar = one culture."
    if len(DATES) > 2:
        note = ("A: lines are wells; circle = median, bar = middle half. Change = growth rate "
                f"fitted through each well's dates, over {DAYS} days. " + note)
    if hidden:
        note += f" {hidden} well(s) outside the axis range not shown in B and C."
    fig.text(0.07, 0.012, note, fontsize=8.5, color=MUTED)
    fig.savefig(out / "growth_figure.png")
    part = int((g.n_dates < len(DATES)).sum())
    print(f"{len(g)} wells on {len(DATES)} dates, median change {med:+.1f}% over {DAYS} days"
          + (f"; {part} wells used fewer than {len(DATES)} dates" if part else ""))
    if len(DATES) > 2:
        for (f, t), x in steps.groupby(["from_date", "to_date"], sort=False):
            print(f"  {label(f)} to {label(t)}: median {x.rgr_per_day.median():.4f} per day ({len(x)} wells)")
    print(f"saved {out}")


if __name__ == "__main__":
    main()
