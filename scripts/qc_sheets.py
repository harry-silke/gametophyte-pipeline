"""96-well check sheets of the reviewed outlines: one image per plate and date, laid
out like the plate, with the outline that was saved for every well.

    python scripts/qc_sheets.py              (all plates and dates)
    python scripts/qc_sheets.py --plate 5

Writes <root>/results/manual/qc/<date>_plate_<N>.jpg. Label colours: black = measured,
red = can't measure, orange = planted but 0, grey = empty well or not reviewed.
In male wells only the largest clump counts (orange outline, the rest grey) if
MALES_LARGEST_ONLY is True in settings.py.
"""
import argparse
import sys
from multiprocessing import Pool
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
from matplotlib import font_manager
from PIL import Image, ImageDraw, ImageFont

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # for settings.py
import measure_gametophytes as mg  # noqa: E402
from settings import ROOT, WORKBOOK, label  # noqa: E402

TW, TH, PAD, TOP, LEFT = 462, 386, 34, 120, 60     # tile, label strip, margins
MAN = ROOT / "results" / "manual"
FONT = font_manager.findfont("DejaVu Sans")


def tile(job):
    """Photo of one well with its saved outline, at contact-sheet size."""
    path, date, plate, well, draw, male = job
    _, small, auto = mg.segment(path)
    if draw:
        f = MAN / "edits" / date / f"plate_{plate}" / f"{well}.png"
        edit = np.asarray(Image.open(f)) if f.exists() else np.zeros(auto.shape, np.uint8)
        m = ((auto | (edit == 1)) & (edit != 2)).astype(np.uint8)
        counted = mg.largest_piece(m).astype(np.uint8) if male else m
        small = small.copy()
        for part, colour in ((m - counted, (130, 130, 130)), (counted, (255, 115, 0))):
            cs, _ = cv2.findContours(part, cv2.RETR_CCOMP, cv2.CHAIN_APPROX_NONE)
            cv2.drawContours(small, cs, -1, colour, 2)
    return cv2.resize(small, (TW, TH), interpolation=cv2.INTER_AREA)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plate", type=int)
    a = ap.parse_args()
    out = MAN / "qc"
    out.mkdir(parents=True, exist_ok=True)
    r = pd.read_csv(MAN / "gametophyte_reviewed.csv", dtype={"date_folder": str})
    r["date_folder"] = r.date_folder.str.zfill(6)
    done = {(x.date_folder, int(x.plate), x.well): x for x in r.itertuples()}
    t = pd.read_excel(WORKBOOK, sheet_name="Plates - list")
    culture = {(int(p), w): c for p, w, c in zip(t["Plate ID"], t["Well ID"], t["Culture ID"])}

    paths, _ = mg.drop_duplicates(sorted(
        p for p in (ROOT / "Microscope images").glob("*/*/*")
        if mg.PLATE_DIR_RE.match(p.parent.name) and mg.IMG_RE.search(p.name)))
    males = mg.male_wells()
    plates = {}
    for p in paths:
        m = mg.IMG_RE.search(p.name)
        if a.plate in (None, int(m.group(1))):
            plates.setdefault((p.parent.parent.name, int(m.group(1))), {})[int(m.group(2))] = p

    big, mid = ImageFont.truetype(FONT, 46), ImageFont.truetype(FONT, 22)
    with Pool() as pool:
        for (date, plate), wells in sorted(plates.items(), key=lambda k: (k[0][1], mg.folder_date(k[0][0]))):
            jobs = []
            for n, p in wells.items():
                w = mg.well_name(n)
                x = done.get((date, plate, w))
                jobs.append((p, date, plate, w, x is not None and x.status != "cant_measure",
                             (plate, w) in males))
            tiles = dict(zip(wells, pool.map(tile, jobs)))
            sheet = Image.new("RGB", (LEFT + 12 * TW, TOP + 8 * (TH + PAD)), "white")
            d = ImageDraw.Draw(sheet)
            count = {"measured": 0, "blank": 0}
            for n in range(1, 97):
                w = mg.well_name(n)
                x0, y0 = LEFT + (n - 1) % 12 * TW, TOP + (n - 1) // 12 * (TH + PAD)
                c, x = culture.get((plate, w)), done.get((date, plate, w))
                if n not in tiles:
                    text, col = "no photo", "#888888"
                elif x is None:
                    text, col = "not reviewed", "#888888"
                elif x.status == "cant_measure":
                    text, col = "can't measure", "#C00000"
                    count["blank"] += c is not None
                else:
                    area = x.largest_mm2 if (plate, w) in males else x.total_mm2
                    text = f"{area:.2f} mm²"
                    col = "#888888" if c is None else "#D97700" if area == 0 else "#000000"
                    count["measured"] += c is not None and area > 0
                if n in tiles:
                    sheet.paste(Image.fromarray(tiles[n]), (x0, y0 + PAD))
                d.rectangle([x0, y0 + PAD, x0 + TW - 1, y0 + PAD + TH - 1],
                            outline=col if col in ("#C00000", "#D97700") else "#CCCCCC",
                            width=7 if col in ("#C00000", "#D97700") else 1)
                d.text((x0 + 4, y0 + 4), f"{w}  {c or 'empty'}  {text}", fill=col, font=mid)
            for k, row in enumerate(mg.ROWS):
                d.text((10, TOP + PAD + k * (TH + PAD) + TH // 2 - 25), row, fill="black", font=big)
            for k in range(12):
                d.text((LEFT + k * TW + TW // 2 - 20, 66), str(k + 1), fill="black", font=big)
            d.text((LEFT, 6), f"Plate {plate}, {label(date)} ({date}): {count['measured']} planted wells "
                   f"measured, {count['blank']} can't measure", fill="black", font=big)
            sheet.save(out / f"{date}_plate_{plate}.jpg", quality=82)
            print(f"{date} plate {plate}: {count}", flush=True)
    print(f"saved in {out}")


if __name__ == "__main__":
    main()
