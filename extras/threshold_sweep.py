"""
threshold_sweep.py
------------------
Measure every gametophyte image at a range of darkness thresholds (DARK in
measure_gametophytes.py) and score each threshold, so one can be chosen.

Scores per threshold (and date):
  empty_med_mm2   median area in wells that hold no culture (Plates - list):
                  should be ~0; high = background/debris counted
  filled_vs_empty AUC: chance a filled well measures more than an empty one
  rho_chl         Spearman area vs Chl a RFU on the EARLY date (blank if there
                  are no plate-reader files)
  rho_chl_plate   median of the within-plate Spearman values
  rho_dates       Spearman of the same well's area on EARLY vs LATE
  growth_med      median log(area LATE / area EARLY), filled wells >= 0.05 mm2
  growth_cv       how much growth_med moves between neighbouring thresholds

Methods compared (background model / piece rules):
  closing/old      the first version of this pipeline: background = grey
                   closing (101 px); edge pieces bluer than red are vignette.
                   When the white balance is blue, that test drops real
                   clumps, and the closing fills in the middle of large dark
                   objects, so only their rim is counted.
  closing/wb+blob  vignette test relative to the background colour, and
                   defocused round blobs (mean |Laplacian| < BLOB_LAP and
                   circularity > BLOB_CIRC) dropped: the blurred dark disc
                   seen in some unfocused or empty wells
  poly/wb+blob     the same, background = smooth polynomial surface fitted to
                   the bright pixels (does not fill in large objects)
  poly/wbr+blob    what measure_gametophytes.py uses: vignette = edge piece out near the rim of the field
                   (radius > VIG_RAD) and bluer than the background after
                   white balance (b/r > VIG_BR), or centred in a corner.
                   The wb test drops black clumps on beige photos,
                   because black is "bluer" than beige.

Usage:  python extras/threshold_sweep.py           (writes results/threshold_sweep/)
"""
import re
import sys
from multiprocessing import Pool
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # for settings.py
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import measure_gametophytes as mg  # noqa: E402
from settings import EARLY, LATE, ROOT, WORKBOOK  # noqa: E402

THRESH = [0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.60]
VIG_BLUE = 8.0        # grey levels bluer than the background
VIG_RAD = 1.0         # wbr rule: edge piece out beyond this radius
VIG_BR = 1.05         # and bluer (white-balanced b/r) than this = vignette
BLOB_LAP = 3.5        # mean |Laplacian| below this = defocused
BLOB_CIRC = 0.40      # and this round = out-of-focus blob, not a clump


def bg_closing(gray):
    k = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (101, 101))
    return cv2.GaussianBlur(cv2.morphologyEx(gray, cv2.MORPH_CLOSE, k), (0, 0), 25)


def bg_poly(gray, deg=4):
    """Smooth illumination surface: degree-4 polynomial fitted to the bright
    (background) pixels, refitted twice without the dark ones. Unlike the
    closing, it does not fill in the middle of large dark objects."""
    h, w = gray.shape
    g = gray[::4, ::4]
    yy, xx = np.mgrid[0:g.shape[0], 0:g.shape[1]]
    terms = [(i, j) for i in range(deg + 1) for j in range(deg + 1 - i)]
    x, y, v = (xx / g.shape[1] * 2 - 1).ravel(), (yy / g.shape[0] * 2 - 1).ravel(), g.ravel()
    A = np.stack([x ** i * y ** j for i, j in terms], 1)
    ok = v > np.percentile(v, 40)
    for _ in range(3):
        c, *_ = np.linalg.lstsq(A[ok], v[ok], rcond=None)
        fit = A @ c
        ok = v > 0.92 * fit
    Y, X = np.mgrid[0:h, 0:w]
    X, Y = X / w * 2 - 1, Y / h * 2 - 1
    return sum(c[k] * X ** i * Y ** j for k, (i, j) in enumerate(terms)).astype(np.float32)


def pieces(path, bgm="closing"):
    """Per image: relative darkness map and what the piece rules need."""
    rgb = np.asarray(Image.open(path).convert("RGB"))
    h, w = rgb.shape[0] // mg.DS, rgb.shape[1] // mg.DS
    small = cv2.resize(rgb, (w, h), interpolation=cv2.INTER_AREA)
    gray = small.mean(axis=2).astype(np.float32)
    bg = bg_closing(gray) if bgm == "closing" else bg_poly(gray)
    rel = 1 - gray / np.maximum(bg, 1)
    if mg.BAR_BOX:
        x0, y0, x1, y1 = (v // mg.DS for v in mg.BAR_BOX)
        rel[y0:y1, x0:x1] = 0
    yy, xx = np.mgrid[0:h, 0:w]
    rad = np.hypot((xx - w / 2) / (w / 2), (yy - h / 2) / (h / 2))
    bright = gray > np.percentile(gray, 60)
    ref = np.median(small[bright].astype(float), axis=0)     # background colour
    # blue/red after white balance: 1 = background hue, vignette ~1.1,
    # gametophyte (brown/black) ~0.8-0.95. bg_blue is the raw b-r of the
    # background, for the old absolute test
    bg_blue = (ref[2] - ref[0], (small[..., 2] / ref[2]) / np.maximum(small[..., 0] / ref[0], 1e-3))
    lap = np.abs(cv2.Laplacian(gray, cv2.CV_32F))
    return small, rel, rad, bg_blue, lap


def measure_at(small, rel, rad, bg_blue, lap, t, rule):
    """rule: 'old'  = current script (absolute blue vignette test)
             'wb'   = vignette test relative to the background colour
             'wb+blob' = also drop defocused round blobs (blurry + round)"""
    h, w = rel.shape
    m = (rel > t).astype(np.uint8)
    n, lab, st, _ = cv2.connectedComponentsWithStats(m, connectivity=8)
    keep, vig, blob = [], 0, 0
    for i in range(1, n):
        if st[i, 4] * mg.PX_UM2 < mg.MIN_COMP_UM2:
            continue
        sel = lab == i
        touch = (st[i, 0] == 0 or st[i, 1] == 0 or st[i, 0] + st[i, 2] >= w
                 or st[i, 1] + st[i, 3] >= h)
        if touch:
            px = small[sel].astype(float)
            blue = np.median(px[:, 2] - px[:, 0])
            r_med = np.median(rad[sel])
            corner = r_med > mg.CORNER_RAD
            if rule == "old":
                bluer = blue > 0
            elif rule.startswith("wbr"):
                bluer = r_med > VIG_RAD and np.median(bg_blue[1][sel]) > VIG_BR
            else:
                bluer = blue - bg_blue[0] > VIG_BLUE
            if bluer or corner:
                vig += 1
                continue
        if rule.endswith("+blob") and lap[sel].mean() < BLOB_LAP:
            cs, _ = cv2.findContours(sel.astype(np.uint8), cv2.RETR_EXTERNAL,
                                     cv2.CHAIN_APPROX_NONE)
            c = max(cs, key=cv2.contourArea)
            per = cv2.arcLength(c, True)
            if per and 4 * np.pi * cv2.contourArea(c) / per ** 2 > BLOB_CIRC:
                blob += 1
                continue
        keep.append(i)
    mask = np.isin(lab, keep)
    return mask, mask.sum() * mg.PX_UM2 / 1e6, len(keep), vig, blob


METHODS = [("closing", "old"), ("closing", "wb+blob"), ("poly", "wb+blob"), ("poly", "wbr+blob")]


def _one(p):
    m = mg.IMG_RE.search(p.name)
    rows = []
    for bgm in ("closing", "poly"):
        small, rel, rad, bg_blue, lap = pieces(p, bgm)
        for b, rule in METHODS:
            if b != bgm:
                continue
            for t in THRESH:
                _, a, n, v, bl = measure_at(small, rel, rad, bg_blue, lap, t, rule)
                rows.append(dict(date_folder=p.parent.parent.name, plate=int(m.group(1)),
                                 well=mg.well_name(m.group(2)), method=f"{bgm}/{rule}",
                                 thresh=t, area_mm2=a, n_pieces=n, vignette=v, blobs=bl))
    return rows


def auc(pos, neg):
    pos, neg = np.asarray(pos), np.asarray(neg)
    return (np.mean(pos[:, None] > neg[None, :])
            + 0.5 * np.mean(pos[:, None] == neg[None, :]))


def score(df, filled, pr):
    df = df.merge(filled, on=["plate", "well"], how="left")
    df["filled"] = df.culture.notna()
    out = []
    for (rule, t), g in df.groupby(["method", "thresh"]):
        r = dict(method=rule, thresh=t)
        for d, gd in g.groupby("date_folder"):
            r[f"empty_med_mm2_{d}"] = gd[~gd.filled].area_mm2.median()
            r[f"empty_frac_gt0.05_{d}"] = (gd[~gd.filled].area_mm2 > 0.05).mean()
            r[f"filled_vs_empty_{d}"] = auc(gd[gd.filled].area_mm2, gd[~gd.filled].area_mm2)
            r[f"blobs_dropped_{d}"] = gd.blobs.sum()
        a = g[g.date_folder == EARLY].merge(pr, on=["plate", "well"])
        a = a[a.filled]
        r["rho_chl"] = spearmanr(a.area_mm2, a.chl_rfu).statistic if len(a) > 2 else np.nan
        r["rho_chl_plate"] = np.median([spearmanr(x.area_mm2, x.chl_rfu).statistic
                                        for _, x in a.groupby("plate")]) if len(a) > 2 else np.nan
        wide = g[g.filled].pivot_table(index=["plate", "well"], columns="date_folder",
                                       values="area_mm2").dropna()
        if {EARLY, LATE} <= set(wide.columns):
            r["rho_dates"] = spearmanr(wide[EARLY], wide[LATE]).statistic
            ok = wide[(wide[EARLY] >= 0.05) & (wide[LATE] >= 0.05)]
            lr = np.log(ok[LATE] / ok[EARLY])
            r["growth_med"] = lr.median()
            r["frac_grew"] = (lr > 0).mean()
            r["n_growth"] = len(ok)
        out.append(r)
    s = pd.DataFrame(out)
    for rule, g in s.groupby("method"):
        # sensitivity of the growth estimate to the threshold: change per 0.05
        gm = g.sort_values("thresh")
        s.loc[gm.index, "growth_slope"] = (np.gradient(gm.growth_med, gm.thresh) * 0.05)
    return s


def sheets(paths, out, ts, method="poly/wb+blob"):
    """Contact sheet: rows = sample images, columns = thresholds."""
    tw, th = 300, 250
    sheet = Image.new("RGB", ((len(ts) + 1) * tw, len(paths) * (th + 16)), "white")
    d = ImageDraw.Draw(sheet)
    for i, p in enumerate(paths):
        bgm, rule = method.split("/")
        small, rel, rad, bgb, lap = pieces(p, bgm)
        y = i * (th + 16)
        d.text((4, y + 2), f"{p.parent.parent.name} {p.name[:15]} raw", fill=(0, 0, 0))
        sheet.paste(Image.fromarray(cv2.resize(small, (tw, th))), (0, y + 16))
        for j, t in enumerate(ts):
            mask, a, n, v, bl = measure_at(small, rel, rad, bgb, lap, t, rule)
            im = small.copy()
            im[mask] = (0.4 * im[mask] + 0.6 * np.array([255, 90, 0])).astype(np.uint8)
            sheet.paste(Image.fromarray(cv2.resize(im, (tw, th))), ((j + 1) * tw, y + 16))
            d.text(((j + 1) * tw + 4, y + 2), f"DARK {t:.2f}: {a:.3f} mm2", fill=(0, 0, 0))
    sheet.save(out, quality=82)


def main():
    out = ROOT / "results" / "threshold_sweep"
    out.mkdir(parents=True, exist_ok=True)
    paths = sorted(p for p in (ROOT / "Microscope images").glob("*/*/*")
                   if mg.PLATE_DIR_RE.match(p.parent.name) and mg.IMG_RE.search(p.name))
    paths, _ = mg.drop_duplicates(paths)
    raw = out / "sweep_areas.csv"
    if raw.exists():
        df = pd.read_csv(raw, dtype={"date_folder": str})
    else:
        print(f"{len(paths)} images x {len(THRESH)} thresholds x {len(METHODS)} methods")
        with Pool() as pool:
            res = pool.map(_one, paths, chunksize=8)
        df = pd.DataFrame([r for rows in res for r in rows])
        df.to_csv(raw, index=False)

    filled = pd.read_excel(WORKBOOK, sheet_name="Plates - list")
    filled = filled.rename(columns={"Plate ID": "plate", "Well ID": "well",
                                    "Culture ID": "culture"})[["plate", "well", "culture"]]
    pr = pd.read_csv(ROOT / "results" / "plate_reader.csv", dtype={"date_folder": str})
    pr = pr[(pr.date_folder == EARLY) & (pr.blank_plate.astype(str) == "False")][["plate", "well", "chl_rfu"]]
    s = score(df, filled, pr)
    s.to_csv(out / "threshold_scores.csv", index=False)
    pd.set_option("display.width", 250)
    print(s.round(3).to_string(index=False))

    # contact sheets: 8 random filled wells, the same wells on both dates
    f = filled.sample(min(8, len(filled)), random_state=3)
    byname = {(p.parent.parent.name, int(mg.IMG_RE.search(p.name).group(1)),
               mg.well_name(mg.IMG_RE.search(p.name).group(2))): p for p in paths}
    for d in (EARLY, LATE):
        ps = [byname[(d, pl, w)] for pl, w in zip(f.plate, f.well) if (d, pl, w) in byname]
        for meth in ("closing/old", "poly/wbr+blob") if ps else ():
            sheets(ps, out / f"sheet_{d}_{meth.replace('/', '_')}.jpg",
                   [0.15, 0.20, 0.25, 0.30, 0.35, 0.45], meth)
    print(f"written {out}")


if __name__ == "__main__":
    main()
