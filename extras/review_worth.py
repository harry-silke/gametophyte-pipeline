"""
review_worth.py
---------------
Is manual review worth the time? Compares your reviewed outlines
(results/manual/gametophyte_reviewed.csv) with the automatic ones for the
same wells.

The question it answers: does manual review change the RESULT, or only the
absolute numbers?

  - If you add about the same proportion to every well (e.g. always +20%),
    one correction factor does the same job: growth (a ratio between dates)
    and comparisons between cultures do not change.
  - Manual review matters when the correction differs from well to well:
    that is the scatter left after removing the average correction
    ("well-to-well error" below). Compare it with how much wells differ in
    growth: if the error is small next to that, the automatic numbers are
    good enough for the statistics.

Once wells are reviewed on both dates, it also compares growth (RGR)
manual vs automatic directly.

Writes results/manual/worth/ (summary.txt, per_well.csv, worth.png).

Usage:  python extras/review_worth.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # for settings.py
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import measure_gametophytes as mg  # noqa: E402

BREAK_S = 600      # a gap over 10 min between saves = a break, not review time


def fill_edit_stats(d, root):
    """Wells saved before the tool recorded added/removed area: rebuild them
    from the automatic outline and the saved edit image."""
    need = d.added_mm2.isna() if "added_mm2" in d else pd.Series(True, d.index)
    if not need.any():
        return d
    for c in ("added_mm2", "removed_mm2", "change_pct"):
        if c not in d:
            d[c] = np.nan
    print(f"rebuilding added/removed area for {need.sum()} older wells ...")
    for i in d.index[need]:
        r = d.loc[i]
        img = next((root / "Microscope images" / str(r.date_folder)).glob(f"*/{r.image}"), None)
        if img is None:
            continue
        _, _, auto = mg.segment(img)
        e = root / "results" / "manual" / "edits" / str(r.date_folder) / f"plate_{r.plate}" / f"{r.well}.png"
        edit = np.asarray(Image.open(e)) if e.exists() else np.zeros(auto.shape, np.uint8)
        m = (auto | (edit == 1)) & (edit != 2)
        k = mg.PX_UM2 / 1e6
        add, rem, a = (m & ~auto).sum() * k, (auto & ~m).sum() * k, auto.sum() * k
        d.loc[i, ["added_mm2", "removed_mm2"]] = add, rem
        d.loc[i, "change_pct"] = 100 * (add - rem) / a if a > 0 else np.nan
    return d


def review_time(log):
    """Seconds per well: the recorded time if there is one, otherwise the gap
    between consecutive saves (breaks left out)."""
    log = log.copy()
    log["t"] = pd.to_datetime(log.reviewed_at)
    log = log.sort_values("t")
    gap = log.t.diff().dt.total_seconds()
    sec = pd.to_numeric(log.get("seconds"), errors="coerce") if "seconds" in log else gap * np.nan
    sec = sec.fillna(gap.where(gap < BREAK_S))
    return sec.dropna()


def main():
    root = mg.ROOT
    man = root / "results" / "manual"
    out = man / "worth"
    out.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(man / "gametophyte_reviewed.csv", dtype={"date_folder": str})
    log = pd.read_csv(man / "review_log.csv", dtype={"date_folder": str})
    d = fill_edit_stats(d, root)
    d.to_csv(out / "per_well.csv", index=False)

    ok = d[d.status != "cant_measure"].copy()
    ok = ok[(ok.auto_total_mm2 > mg.MIN_AREA_MM2) & (ok.total_mm2 > mg.MIN_AREA_MM2)]
    lr = np.log(ok.total_mm2 / ok.auto_total_mm2)          # log(manual / auto)
    lines = []
    P = lines.append

    P(f"Wells reviewed: {len(d)} ({(d.status == 'cant_measure').sum()} can't measure), "
      f"{len(ok)} usable for the comparison")
    P(f"Edited: {(ok.edited.astype(str) == 'True').mean() * 100:.0f}% of wells")
    P(f"Area added per well: median {ok.added_mm2.median():.3f} mm2; "
      f"removed: median {ok.removed_mm2.median():.3f} mm2")
    P(f"Manual vs auto total area: median {ok.change_pct.median():+.1f}% "
      f"(middle half {ok.change_pct.quantile(.25):+.1f}% to {ok.change_pct.quantile(.75):+.1f}%)")
    P(f"Wells changed by more than 10%: {(ok.change_pct.abs() > 10).mean() * 100:.0f}%; "
      f"by more than 25%: {(ok.change_pct.abs() > 25).mean() * 100:.0f}%")

    if len(ok) >= 5:
        rho = ok.total_mm2.rank().corr(ok.auto_total_mm2.rank())
        rho_l = ok.largest_mm2.rank().corr(ok.auto_largest_mm2.rank())
        factor = float(np.exp(lr.mean()))
        err = float(lr.std())                               # after the average correction
        P("")
        P(f"Rank agreement manual vs auto (Spearman): total {rho:.2f}, largest fragment {rho_l:.2f}")
        P(f"Average correction: manual = auto x {factor:.2f}")
        P(f"Well-to-well error left after that correction: +/- {100 * (np.exp(err) - 1):.0f}% (1 SD)")

        g = pd.read_csv(root / "results" / "gametophyte_growth.csv")
        g = g[g.rgr_reliable]
        spread = float(np.log(g.area_mm2_late / g.area_mm2_early).std())
        # error on a growth ratio = error on two independent areas
        ratio_err = err * np.sqrt(2)
        P(f"Spread of growth between wells (automatic): "
          f"+/- {100 * (np.exp(spread) - 1):.0f}% (1 SD of log growth)")
        share = (ratio_err / spread) ** 2
        P(f"Share of the between-well growth variation that this error would add: "
          f"about {100 * min(share, 1):.0f}%")
        P("  (under ~10%: automatic numbers are fine for the stats; over ~30%: "
          "manual review is changing results)")

    both = ok.groupby(["plate", "well"]).date_folder.nunique()
    both = both[both > 1].index
    if len(both) >= 5:
        dates = sorted(ok.date_folder.unique(), key=mg.folder_date)
        e, l = (ok[ok.date_folder == x].set_index(["plate", "well"]).loc[both] for x in dates[:2])
        days = (pd.Timestamp(mg.folder_date(dates[1])) - pd.Timestamp(mg.folder_date(dates[0]))).days
        rm = np.log(l.total_mm2 / e.total_mm2) / days
        ra = np.log(l.auto_total_mm2 / e.auto_total_mm2) / days
        P("")
        P(f"Growth on {len(both)} wells reviewed on both dates:")
        P(f"  RGR manual median {rm.median():.4f}/day vs auto {ra.median():.4f}/day")
        P(f"  rank agreement of RGR: {rm.rank().corr(ra.rank()):.2f}")
    else:
        P("")
        P("Growth comparison: needs wells reviewed on both dates "
          f"(so far {len(both)}).")

    sec = review_time(log)
    if len(sec):
        n_all = len(mg.drop_duplicates(sorted(
            p for p in (root / "Microscope images").glob("*/*/*")
            if mg.PLATE_DIR_RE.match(p.parent.name) and mg.IMG_RE.search(p.name)))[0])
        left = n_all - len(d)
        per = sec.median()
        P("")
        P(f"Time: median {per:.0f} s per well; {left} of {n_all} wells left "
          f"= about {left * per / 3600:.1f} h of reviewing")

    txt = "\n".join(lines)
    print(txt)
    (out / "summary.txt").write_text(txt + "\n")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.5))
    lim = max(ok.total_mm2.max(), ok.auto_total_mm2.max()) * 1.05
    ax[0].scatter(ok.auto_total_mm2, ok.total_mm2, s=14, c="#A74371")
    ax[0].plot([0, lim], [0, lim], c="#777777", lw=1, ls="--", label="no change")
    if len(ok) >= 5:
        ax[0].plot([0, lim], [0, lim * factor], c="#111111", lw=1,
                   label=f"average correction x{factor:.2f}")
    ax[0].set(xlabel="automatic area (mm²)", ylabel="manual area (mm²)",
              xlim=(0, lim), ylim=(0, lim), title="(a) manual vs automatic")
    ax[0].legend(frameon=False, fontsize=8)
    ax[1].hist(ok.change_pct, bins=20, color="#333333")
    ax[1].axvline(0, c="#777777", ls="--", lw=1)
    ax[1].set(xlabel="manual − automatic (% of automatic)", ylabel="wells",
              title="(b) change per well")
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / "worth.png", dpi=150)
    print(f"\nsaved {out}")


if __name__ == "__main__":
    main()
