"""
measure_gametophytes.py
-----------------------
Gametophyte growth experiment: projected area of the gametophyte clump in
every well of the 96-well plates, from the brightfield microscope images,
plus the plate-reader readings (OD600 and chlorophyll fluorescence) for the
same wells.

Expected layout (ROOT in settings.py, or --root):

    <root>/
        Microscope images/<DDMMYY>/plate_<N>/Plate-<N>_well-<NN>_<DD>_<MM>_<YYYY>.jpg
        Plate reader measurements/<DDMMYY>/plate_<N>_<DDMMYY>.txt

Wells are numbered 01-96 row by row (01 = A1, 12 = A12, 13 = B1 ... 96 = H12).

How a clump is found
  The images are brightfield: gametophytes are dark on a light background.
  The background is a smooth degree-4 polynomial surface fitted to the bright
  pixels of each image (at 1/4 size). It follows the vignette but, unlike a
  grey closing, does not fill in the middle of large clumps. A pixel is
  "gametophyte" when it is at least DARK (settings.py) darker than the background
  there. Use extras/threshold_sweep.py to check DARK for your own images.
  Connected pieces smaller than MIN_COMP_UM2 are debris and are ignored; the
  scale bar is masked out.
  Vignette: a piece that touches the image edge is dropped if it is centred
  in a corner (radius > CORNER_RAD), or lies out near the rim (radius >
  VIG_RAD) and is bluer than the background once the white balance is
  removed (b/r > VIG_BR). The white balance can differ between imaging
  rounds, so colour is always judged relative to the image's own background.
  Defocused blobs: empty or unfocused wells can show a large blurred dark
  disc. Pieces that are both blurry (mean |Laplacian| < BLOB_LAP) and round
  (circularity > BLOB_CIRC) are dropped. Other out-of-focus pieces are kept
  but flagged.
  Duplicate images (byte-identical files in two plate folders) are reported
  and the copy in the higher-numbered plate is left out.

  area_mm2     dark-pixel area (loose filaments add little; gaps inside the
               clump are not counted)
  outline_mm2  area inside the outline of each piece (gaps filled)
  largest_mm2  area of the largest connected piece
  counted_mm2  the area used for automatic growth: the largest piece in male wells
               if MALES_LARGEST_ONLY is True (settings.py), otherwise all pieces.
               Sex comes from the workbook's "Plates - list" sheet.

Scale: BAR_UM / BAR_PX in settings.py.

Outputs (in <root>/results/):
  gametophyte_areas.csv     one row per image (all dates)
  plate_reader.csv          one row per plate x well x date
  gametophyte_master.csv    areas joined to plate-reader readings
  gametophyte_growth.csv    RGR between consecutive dates (when >= 2 dates)
  qc/<DDMMYY>_plate_<N>.jpg contact sheet in plate layout, clump overlaid

Usage:
  python scripts/measure_gametophytes.py                # all dates
  python scripts/measure_gametophytes.py --root <dir>   # another experiment folder
"""
import argparse
import re
import sys
from datetime import datetime
from multiprocessing import Pool
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # for settings.py
import settings as cfg  # noqa: E402
from settings import BAR_BOX, DARK, MIN_AREA_MM2, ROOT  # noqa: E402

UM_PER_PX = cfg.BAR_UM / cfg.BAR_PX
DS = 4                         # work at 1/4 size
PX_UM2 = (UM_PER_PX * DS) ** 2
MIN_COMP_UM2 = cfg.MIN_PIECE_MM2 * 1e6   # smaller pieces are debris
BLUR_LAP = 5.0                 # mean |Laplacian| below this = out of focus
CORNER_RAD = 1.15              # edge pieces centred beyond this are vignette
VIG_RAD = 1.0                  # edge pieces beyond this radius ...
VIG_BR = 1.05                  # ... and bluer than the background (b/r) are vignette
BLOB_LAP = 3.5                 # blurry (mean |Laplacian| below this) ...
BLOB_CIRC = 0.40               # ... and round = defocused blob, dropped
EPS = 0.001                    # mm2, added before logs for RGR

ROWS = "ABCDEFGH"
IMG_RE = re.compile(r"Plate-?(\d+)_well-(\d+)_(\d{1,2})_(\d{1,2})_(\d{4})\.jpg$", re.I)
# plate folders are named plate_N or plate_N_image, in any case
PLATE_DIR_RE = re.compile(r"plate_\d+(_image)?$", re.I)


def well_name(n):
    n = int(n) - 1
    return f"{ROWS[n // 12]}{n % 12 + 1}"


def folder_date(name):
    return datetime.strptime(name, "%d%m%y")


def male_wells():
    """(plate, well) of every male culture; empty when the rule is off."""
    if not cfg.MALES_LARGEST_ONLY:
        return set()
    if not cfg.WORKBOOK.exists():
        print(f"NOTE no workbook {cfg.WORKBOOK}: sex unknown, so every piece is counted in every well")
        return set()
    d = pd.read_excel(cfg.WORKBOOK, sheet_name="Plates - list").dropna(subset=["Plate ID", "Well ID"])
    d = d[d["Culture - sex"].astype(str).str.strip().str.lower().isin(["male", "m", "\u2642"])]
    return set(zip(d["Plate ID"].astype(int), d["Well ID"]))


def largest_piece(mask):
    """Only the largest 8-connected piece of a mask."""
    n, lab, st, _ = cv2.connectedComponentsWithStats(mask.astype(np.uint8), connectivity=8)
    return lab == 1 + int(np.argmax(st[1:, 4])) if n > 1 else mask.astype(bool)


# --------------------------------------------------------------- images ----

def background(gray, deg=4):
    """Smooth illumination surface fitted to the bright (background) pixels,
    refitted without pixels more than 8% darker than the fit."""
    h, w = gray.shape
    g = gray[::4, ::4]
    yy, xx = np.mgrid[0:g.shape[0], 0:g.shape[1]]
    terms = [(i, j) for i in range(deg + 1) for j in range(deg + 1 - i)]
    x, y, v = (xx / g.shape[1] * 2 - 1).ravel(), (yy / g.shape[0] * 2 - 1).ravel(), g.ravel()
    A = np.stack([x ** i * y ** j for i, j in terms], 1)
    ok = v > np.percentile(v, 40)
    for _ in range(3):
        c, *_ = np.linalg.lstsq(A[ok], v[ok], rcond=None)
        ok = v > 0.92 * (A @ c)
    Y, X = np.mgrid[0:h, 0:w]
    X, Y = X / w * 2 - 1, Y / h * 2 - 1
    return sum(c[k] * X ** i * Y ** j for k, (i, j) in enumerate(terms)).astype(np.float32)


def segment(path):
    rgb = np.asarray(Image.open(path).convert("RGB"))
    h, w = rgb.shape[0] // DS, rgb.shape[1] // DS
    small = cv2.resize(rgb, (w, h), interpolation=cv2.INTER_AREA)
    gray = small.mean(axis=2).astype(np.float32)
    bg = background(gray)
    rel = 1 - gray / np.maximum(bg, 1)
    m = (rel > DARK).astype(np.uint8)
    if BAR_BOX:
        x0, y0, x1, y1 = (v // DS for v in BAR_BOX)
        m[y0:y1, x0:x1] = 0
    lap = np.abs(cv2.Laplacian(gray, cv2.CV_32F))
    # blue/red relative to the background colour: 1 = background hue
    # >= so a clipped (all-255) background still gives a reference
    ref = np.median(small[gray >= np.percentile(gray, 60)].astype(float), axis=0)
    br = (small[..., 2] / ref[2]) / np.maximum(small[..., 0] / ref[0], 1e-3)

    yy, xx = np.mgrid[0:h, 0:w]
    rad = np.hypot((xx - w / 2) / (w / 2), (yy - h / 2) / (h / 2))

    n, lab, st, _ = cv2.connectedComponentsWithStats(m, connectivity=8)
    keep, flags, blur_mm2, vignette, blobs, edge = [], [], 0.0, 0, 0, False
    for i in range(1, n):
        if st[i, 4] * PX_UM2 < MIN_COMP_UM2:
            continue
        sel = lab == i
        touch = (st[i, 0] == 0 or st[i, 1] == 0 or st[i, 0] + st[i, 2] >= w
                 or st[i, 1] + st[i, 3] >= h)
        if touch:
            r_med = np.median(rad[sel])
            if r_med > CORNER_RAD or (r_med > VIG_RAD and np.median(br[sel]) > VIG_BR):
                vignette += 1
                continue
        sharp = lap[sel].mean()
        if sharp < BLOB_LAP:
            cs, _ = cv2.findContours(sel.astype(np.uint8), cv2.RETR_EXTERNAL,
                                     cv2.CHAIN_APPROX_NONE)
            c = max(cs, key=cv2.contourArea)
            per = cv2.arcLength(c, True)
            if per and 4 * np.pi * cv2.contourArea(c) / per ** 2 > BLOB_CIRC:
                blobs += 1
                continue
        keep.append(i)
        if sharp < BLUR_LAP:
            blur_mm2 += st[i, 4] * PX_UM2 / 1e6
        if touch:
            edge = True
    if edge:
        flags.append("clump runs off the image edge")
    mask = np.isin(lab, keep)
    filled = np.zeros((h, w), np.uint8)
    cs, _ = cv2.findContours(mask.astype(np.uint8), cv2.RETR_EXTERNAL,
                             cv2.CHAIN_APPROX_SIMPLE)
    cv2.drawContours(filled, cs, -1, 1, -1)
    sizes = [st[i, 4] * PX_UM2 / 1e6 for i in keep]
    if blur_mm2 > 0:
        flags.append(f"out-of-focus piece(s) {blur_mm2:.3f} mm2 included")
    if blobs:
        flags.append(f"{blobs} defocused blob(s) ignored")
    if not keep:
        flags.append("no gametophyte found")
    if len(keep) > 5:
        flags.append(f"{len(keep)} separate pieces")
    res = dict(area_mm2=mask.sum() * PX_UM2 / 1e6,
               outline_mm2=filled.sum() * PX_UM2 / 1e6,
               largest_mm2=max(sizes) if sizes else 0.0,
               n_pieces=len(keep),
               darkness=float(rel[mask].mean()) if keep else np.nan,
               background=float(np.median(bg)),
               vignette_dropped=vignette,
               blobs_dropped=blobs,
               flags="; ".join(flags))
    return res, small, mask


def _measure_one(job):
    p, males = job
    m = IMG_RE.search(p.name)
    res, small, mask = segment(p)
    male = (int(m.group(1)), well_name(m.group(2))) in males
    counted = largest_piece(mask) if male else mask
    res["counted_mm2"] = counted.sum() * PX_UM2 / 1e6
    thumb = small.copy()
    for part, colour in ((counted, (255, 110, 0)), (mask & ~counted, (150, 150, 150))):
        thumb[part] = (0.45 * thumb[part] + 0.55 * np.array(colour)).astype(np.uint8)
    thumb = cv2.resize(thumb, (308, 257), interpolation=cv2.INTER_AREA)
    row = dict(date_folder=p.parent.parent.name, plate=int(m.group(1)),
               well_n=int(m.group(2)), well=well_name(m.group(2)),
               image=p.name, **res)
    return row, thumb


def contact_sheet(rows, thumbs, out):
    tw, th = 308, 257
    pad = 18
    sheet = Image.new("RGB", (12 * tw, 8 * (th + pad)), "white")
    d = ImageDraw.Draw(sheet)
    for r, t in zip(rows, thumbs):
        n = r["well_n"] - 1
        x, y = (n % 12) * tw, (n // 12) * (th + pad)
        sheet.paste(Image.fromarray(t), (x, y + pad))
        col = (200, 0, 0) if r["flags"] else (0, 0, 0)
        d.text((x + 4, y + 3), f"{r['well']}  {r['counted_mm2']:.3f} mm2", fill=col)
    sheet.save(out, quality=80)


def drop_duplicates(paths):
    """Byte-identical images in two plate folders of the same date: keep the
    lower-numbered plate, report the rest (a plate folder saved twice)."""
    import hashlib
    from collections import Counter
    size = {p: (p.parent.parent.name, p.stat().st_size) for p in paths}
    clash = Counter(size.values())        # only same-size files can be copies
    seen, keep, dups = {}, [], []
    for p in paths:
        key = size[p] + ((hashlib.md5(p.read_bytes()).hexdigest(),)
                         if clash[size[p]] > 1 else (p.name,))
        if key in seen:
            dups.append((p, seen[key]))
        else:
            seen[key] = p
            keep.append(p)
    if dups:
        by = {}
        for p, q in dups:
            by.setdefault((p.parent.parent.name, p.parent.name, q.parent.name), 0)
            by[(p.parent.parent.name, p.parent.name, q.parent.name)] += 1
        for (d, a, b), n in by.items():
            print(f"WARNING {d}: {n} images in {a} are identical to {b}; {a} left out")
    return keep, dups


def measure_images(root, out):
    paths = sorted(p for p in (root / "Microscope images").glob("*/*/*")
                   if PLATE_DIR_RE.match(p.parent.name) and IMG_RE.search(p.name))
    paths, dups = drop_duplicates(paths)
    print(f"{len(paths)} images")
    males = male_wells()
    with Pool() as pool:
        res = pool.map(_measure_one, [(p, males) for p in paths], chunksize=8)
    rows = [r for r, _ in res]
    qc = out / "qc"
    qc.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows)
    for (dfold, plate), idx in df.groupby(["date_folder", "plate"]).groups.items():
        contact_sheet([rows[i] for i in idx], [res[i][1] for i in idx],
                      qc / f"{dfold}_plate_{plate}.jpg")
    df["date"] = df.date_folder.map(folder_date)
    return df.sort_values(["date", "plate", "well_n"])


# --------------------------------------------------------- plate reader ----

def read_plate_reader(path):
    """Mean OD600 and Mean RFU (Chl a) per well from a Gen5 text export."""
    lines = path.read_text(encoding="latin-1").replace("\r", "").split("\n")
    meta = {}
    for ln in lines:
        parts = ln.split("\t")
        if parts[0] in ("Plate Number", "Date", "Time") and len(parts) > 1:
            meta[parts[0]] = parts[1]
    start = lines.index("Results")
    out = {}
    row = None
    for ln in lines[start + 2:]:
        parts = ln.split("\t")
        if len(parts) < 14:
            continue
        if len(parts[0]) == 1 and parts[0] in ROWS:
            row = parts[0]
        label = parts[13]
        key = "od600" if "OD" in label else "chl_rfu" if "RFU" in label else None
        if key is None or row is None:
            continue
        for c in range(12):
            v = parts[c + 1].strip()
            out.setdefault(f"{row}{c + 1}", {})[key] = float(v) if v not in ("", "OVRFLW") else np.nan
    return meta, out


def measure_plate_reader(root):
    rows = []
    for f in sorted((root / "Plate reader measurements").glob("*/*.txt")):
        m = re.match(r"plate_(\d+)_(\d{6})\.txt$", f.name)
        is_blank = f.name.lower().startswith("blank")
        if not m and not is_blank:
            continue
        meta, wells = read_plate_reader(f)
        for w, v in wells.items():
            rows.append(dict(date_folder=f.parent.name,
                             plate=int(m.group(1)) if m else 0,
                             blank_plate=is_blank, well=w,
                             reader_label=meta.get("Plate Number"),
                             read_time=f"{meta.get('Date')} {meta.get('Time')}",
                             **v))
    # no reader files: keep the columns, so the rest still runs
    return pd.DataFrame(rows) if rows else pd.DataFrame(
        columns=["date_folder", "plate", "blank_plate", "well", "reader_label",
                 "read_time", "od600", "chl_rfu"])


# --------------------------------------------------------------- growth ----

def growth(df):
    dates = sorted(df.date.unique())
    out = []
    for a, b in zip(dates[:-1], dates[1:]):
        e = df[df.date == a].set_index(["plate", "well"])
        l = df[df.date == b].set_index(["plate", "well"])
        cols = ["area_mm2", "counted_mm2", "date_folder"]
        j = e[cols].merge(l[cols], left_index=True, right_index=True,
                          suffixes=("_early", "_late"))
        days = (pd.Timestamp(b) - pd.Timestamp(a)).days
        j["days"] = days
        j["rgr_per_day"] = (np.log(j.counted_mm2_late + EPS)
                            - np.log(j.counted_mm2_early + EPS)) / days
        j["rgr_reliable"] = ((j.counted_mm2_early >= MIN_AREA_MM2)
                             & (j.counted_mm2_late >= MIN_AREA_MM2))
        out.append(j.reset_index())
    return pd.concat(out) if out else pd.DataFrame()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    args = ap.parse_args()
    root = args.root
    if not (root / "Microscope images").exists():
        sys.exit(f"not found: {root / 'Microscope images'}")
    out = root / "results"
    out.mkdir(exist_ok=True)

    areas = measure_images(root, out)
    areas.drop(columns="date").to_csv(out / "gametophyte_areas.csv", index=False)
    pr = measure_plate_reader(root)
    pr.to_csv(out / "plate_reader.csv", index=False)
    master = areas if pr.empty else areas.merge(
        pr[~pr.blank_plate].drop(columns="blank_plate"),
        on=["date_folder", "plate", "well"], how="left")
    master.drop(columns="date").to_csv(out / "gametophyte_master.csv", index=False)
    g = growth(areas)
    if len(g):
        g.to_csv(out / "gametophyte_growth.csv", index=False)

    print(f"dates: {', '.join(sorted(areas.date_folder.unique(), key=folder_date))}")
    print(f"area_mm2: median {areas.area_mm2.median():.3f}, "
          f"empty wells {int((areas.n_pieces == 0).sum())}, "
          f"flagged {int((areas['flags'] != '').sum())}")
    if len(g):
        print(f"growth: {len(g)} wells, median RGR {g.rgr_per_day.median():.4f}/day")
    else:
        print("growth: only one date so far - RGR needs a second round of images")
    print(f"results in {out}")


if __name__ == "__main__":
    main()
