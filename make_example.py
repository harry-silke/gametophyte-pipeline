"""Makes a small made-up experiment to try the pipeline on: 2 plates, 12 wells each,
photographed on 2 dates. The clumps are drawn by the computer, not real data.

    python make_example.py        (writes the folder example/)
"""
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFilter

HERE = Path(__file__).resolve().parent
OUT = HERE / "example"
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
    rng = np.random.default_rng(1)
    rows = []
    for plate in (1, 2):
        for k, n in enumerate(WELLS):
            well = f"{'ABCDEFGH'[(n - 1) // 12]}{(n - 1) % 12 + 1}"
            site = f"SITE{k % 3 + 1}"
            rows.append([plate, well, site, f"{site}_{plate}", "female" if plate == 1 else "male"])
            size = rng.uniform(260, 420)
            for date, (dd, mm), grow in (("121126", (12, 11), 1), ("041226", (4, 12), rng.uniform(1, 1.25))):
                f = OUT / "Microscope images" / date / f"plate_{plate}" / f"Plate-{plate}_well-{n:02d}_{dd}_{mm}_2026.jpg"
                f.parent.mkdir(parents=True, exist_ok=True)
                photo(rng, plate * 100 + n, size * grow, date == "041226").save(f, quality=88)
    with pd.ExcelWriter(OUT / "workbook.xlsx") as xw:
        pd.DataFrame(rows, columns=["Plate ID", "Well ID", "Site ID", "Culture ID", "Culture - sex"]
                     ).to_excel(xw, sheet_name="Plates - list", index=False)
    print(f"example written to {OUT}")


if __name__ == "__main__":
    main()
