"""
recheck_sheets.py
-----------------
Lists every planted well with no usable area (can't measure, 0, not reviewed or no
photo) on any of the dates in settings.py, and draws the photos of those that have one.

Writes to <root>/results/manual/recheck/:
    blank_wells.xlsx        one row per well, with its area or problem on each date
    plate_<N>_blanks.jpg    every date's photo of each well; red = blank, orange = 0,
                            grey = has an area
Then recheck by hand with:  python scripts/review_gametophytes.py --zeroed
"""
import sys
from pathlib import Path

import cv2
import matplotlib
import pandas as pd
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # for settings.py
import measure_gametophytes as mg  # noqa: E402
from settings import DATES, WORKBOOK, label  # noqa: E402

MAN = mg.ROOT / "results" / "manual"
OUT = MAN / "recheck"
COLOURS = {"can't measure": "#C00000", "not reviewed": "#C00000", "recorded as 0": "#D97700"}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for old in OUT.glob("plate_*_blanks.jpg"):
        old.unlink()
    plan = pd.read_excel(WORKBOOK, sheet_name="Plates - list")
    r = pd.read_csv(MAN / "gametophyte_reviewed.csv", dtype={"date_folder": str})
    r["date_folder"] = r.date_folder.str.zfill(6)
    done = {(x.date_folder, int(x.plate), x.well): x for x in r.itertuples()}
    paths, _ = mg.drop_duplicates(sorted(
        p for p in (mg.ROOT / "Microscope images").glob("*/*/*")
        if mg.PLATE_DIR_RE.match(p.parent.name) and mg.IMG_RE.search(p.name)))
    photo = {}
    for p in paths:
        m = mg.IMG_RE.search(p.name)
        photo[(p.parent.parent.name, int(m.group(1)), mg.well_name(m.group(2)))] = p

    def state(k):
        x = done.get(k)
        if x is None:
            return "not reviewed" if k in photo else "no photo"
        if x.status == "cant_measure":
            return "can't measure"
        return "recorded as 0" if x.total_mm2 == 0 else f"{x.total_mm2:.3f} mm2"

    rows = []
    for x in plan.to_dict("records"):
        p, w = int(x["Plate ID"]), x["Well ID"]
        s = [state((d, p, w)) for d in DATES]
        if any(not v.endswith("mm2") for v in s):
            rows.append([p, w, x["Culture ID"], x["Culture - sex"], *s])
    t = pd.DataFrame(rows, columns=["Plate", "Well", "Culture", "Sex", *map(label, DATES)])
    if t.empty:
        print("every planted well has an area on every date")
        return
    t = t.sort_values(["Plate", "Well"], key=lambda c: c if c.name == "Plate" else
                      c.map(lambda w: mg.ROWS.index(w[0]) * 12 + int(w[1:])))
    with pd.ExcelWriter(OUT / "blank_wells.xlsx", engine="openpyxl") as xw:
        t.to_excel(xw, sheet_name="Blank wells", index=False)
        ws = xw.book["Blank wells"]
        ws.freeze_panes, ws.auto_filter.ref = "A2", ws.dimensions
        for row in ws.iter_rows():
            for c in row:
                c.font = Font(name="Arial", size=10, bold=c.row == 1)
        for k in range(1, 5 + len(DATES)):
            ws.column_dimensions[get_column_letter(k)].width = 16

    for plate, g in t.groupby("Plate"):
        g = [z for z in g.itertuples(index=False)
             if any((d, plate, z.Well) in photo for d in DATES)]
        if not g:
            continue
        nd = len(DATES)
        per = max(1, 6 // nd)                      # wells per row
        nr = -(-len(g) // per)
        row_h = 22 / (per * nd) * 0.84 + 0.5       # photo height plus its title
        fig, axs = plt.subplots(nr, per * nd, figsize=(22, row_h * nr + .6), squeeze=False)
        for a in axs.flat:
            a.axis("off")
        for k, z in enumerate(g):
            for j, d in enumerate(DATES):
                a, s = axs[k // per, (k % per) * nd + j], z[4 + j]
                c = COLOURS.get(s, "#666666")
                a.set_title(f"{z.Well} {z.Culture} {label(d)}: {s}", fontsize=10, color=c, loc="left")
                f = photo.get((d, plate, z.Well))
                if f is None:
                    a.text(.5, .5, "no photo", ha="center", transform=a.transAxes)
                    continue
                im = cv2.cvtColor(cv2.imread(str(f), cv2.IMREAD_REDUCED_COLOR_4), cv2.COLOR_BGR2RGB)
                a.imshow(im)
                a.add_patch(plt.Rectangle((0, 0), im.shape[1] - 1, im.shape[0] - 1, fill=False, ec=c, lw=5))
        fig.suptitle(f"Plate {plate}: red = blank, orange = recorded as 0, grey = has an area",
                     x=.01, ha="left", fontsize=14)
        fig.tight_layout(rect=(0, 0, 1, 1 - .45 / fig.get_figheight()))
        fig.savefig(OUT / f"plate_{plate}_blanks.jpg", dpi=90)
        plt.close(fig)
    print(f"{len(t)} wells without a usable area on at least one date; see {OUT}")


if __name__ == "__main__":
    main()
