"""Makes a small made-up experiment to try the pipeline on: 2 plates, 12 wells each,
photographed on 3 dates, 11 days apart. The clumps are drawn by the computer, not real
data.

    python extras/make_example.py              (writes the folder example/)
    python extras/make_example.py --dates 2    any number of dates from 2 up
"""
import argparse
import shutil
from datetime import date, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFilter

OUT = Path(__file__).resolve().parents[1] / "example"
W, H = 2464, 2056
WELLS = [1, 2, 3, 12, 13, 14, 15, 24, 85, 86, 87, 96]


def photo(rng, seed, size, blue):
    """One brightfield photo: a bushy dark clump on a light, uneven background."""
    yy, xx = np.mgrid[0:H:8, 0:W:8]
    r = np.hypot((xx - W / 2) / W, (yy - H / 2) / H)
    base = (232 - 60 * r ** 2)[..., None] * np.array([0.96, 0.98, 1.0] if blue else [1.0, 0.97, 0.93])
    im = Image.fromarray(base.clip(0, 255).astype(np.uint8)).resize((W, H), Image.BILINEAR)
    d = ImageDraw.Draw(im)
    g = np.random.default_rng(seed)            # same clump shape on both dates
    cx, cy = W * g.uniform(.4, .6), H * g.uniform(.4, .6)
    for _ in range(260):
        a, n = g.uniform(0, 2 * np.pi), g.uniform(.35, 1)
        x, y = cx, cy
        for _ in range(12):
            a += g.normal(0, .3)
            x2, y2 = x + np.cos(a) * size * n / 12, y + np.sin(a) * size * n / 12
            d.line([(x, y), (x2, y2)], fill=(42, 38, 34), width=11)
            x, y = x2, y2
    im = im.filter(ImageFilter.GaussianBlur(2))
    noise = rng.normal(0, 2, (H, W, 1))
    im = Image.fromarray((np.asarray(im) + noise).clip(0, 255).astype(np.uint8))
    ImageDraw.Draw(im).line([(1130, 1965), (1364, 1965)], fill=(220, 30, 40), width=6)
    return im


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dates", type=int, default=3, help="number of imaging dates (2 or more)")
    n_dates = max(2, ap.parse_args().dates)
    days = [date(2026, 11, 12) + timedelta(days=11 * i) for i in range(n_dates)]
    shutil.rmtree(OUT / "Microscope images", ignore_errors=True)    # no dates left from last time
    rng = np.random.default_rng(1)
    rows = []
    for plate in (1, 2):
        for k, n in enumerate(WELLS):
            well = f"{'ABCDEFGH'[(n - 1) // 12]}{(n - 1) % 12 + 1}"
            site = f"SITE{k % 3 + 1}"
            rows.append([plate, well, site, f"{site}_{plate}", "female" if plate == 1 else "male"])
            size = rng.uniform(260, 420)
            rate = rng.uniform(0, 0.02)             # this well's growth in length per day
            for i, d in enumerate(days):
                f = (OUT / "Microscope images" / f"{d:%d%m%y}" / f"plate_{plate}"
                     / f"Plate-{plate}_well-{n:02d}_{d.day}_{d.month}_{d.year}.jpg")
                f.parent.mkdir(parents=True, exist_ok=True)
                grow = np.exp(rate * 11 * i) * rng.uniform(0.98, 1.02)
                photo(rng, plate * 100 + n, size * grow, i == n_dates - 1).save(f, quality=88)
    with pd.ExcelWriter(OUT / "workbook.xlsx") as xw:
        pd.DataFrame(rows, columns=["Plate ID", "Well ID", "Site ID", "Culture ID", "Culture - sex"]
                     ).to_excel(xw, sheet_name="Plates - list", index=False)
    print(f"example written to {OUT}: {n_dates} dates, {', '.join(f'{d:%d%m%y}' for d in days)}")


if __name__ == "__main__":
    main()
