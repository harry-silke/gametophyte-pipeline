"""Checks your settings, photos and workbook before you measure anything.

    python scripts/check_setup.py

Prints OK, NOTE or FIX for each item, and draws results/scale_check.jpg so you can
see whether the scale bar settings match your photos.
"""
import sys
from pathlib import Path

import pandas as pd
from PIL import Image, ImageDraw

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # for settings.py
import measure_gametophytes as mg  # noqa: E402
import settings as cfg  # noqa: E402

NEED = ["Plate ID", "Well ID", "Site ID", "Culture ID", "Culture - sex"]
problems = 0


def say(kind, text):
    global problems
    problems += kind == "FIX"
    print(f"{kind:5} {text}")


def main():
    folder = cfg.ROOT / "Microscope images"
    if not folder.exists():
        say("FIX", f"no folder {folder}: set ROOT in settings.py")
        sys.exit(1)
    say("OK", f"photo folder: {folder}")

    files = [p for p in folder.glob("*/*/*") if p.is_file() and not p.name.startswith(".")]
    good = sorted(p for p in files if mg.PLATE_DIR_RE.match(p.parent.name) and mg.IMG_RE.search(p.name))
    bad = [p for p in files if p not in set(good)]
    say("OK" if good else "FIX", f"{len(good)} photos with a name the pipeline understands")
    if bad:
        say("FIX", f"{len(bad)} files will be ignored, e.g. {bad[0].relative_to(folder)}; "
                   "expected <DDMMYY>/plate_1/Plate-1_well-01_12_11_2026.jpg")
    seen = {}
    for p in good:
        m = mg.IMG_RE.search(p.name)
        seen[(p.parent.parent.name, int(m.group(1)), mg.well_name(m.group(2)))] = p
        n = int("".join(c for c in p.parent.name if c.isdigit()))
        if n != int(m.group(1)):
            say("FIX", f"{p.name} says plate {m.group(1)} but is in folder {p.parent.name}")
    for d in cfg.DATES:
        n = sum(k[0] == d for k in seen)
        say("OK" if n else "FIX", f"date {d} ({cfg.label(d)}): {n} photos")
    if len(cfg.DATES) < 2:
        say("NOTE", f"{len(cfg.DATES)} date so far: you can measure and review, but growth "
                    "needs photos from two or more dates")
    else:
        say("OK", f"{len(cfg.DATES)} dates, {cfg.DAYS} days from the first to the last")
    extra = sorted({k[0] for k in seen} - set(cfg.DATES), key=cfg.day)
    if extra:
        say("NOTE", f"photos from {', '.join(extra)} are not in DATES in settings.py: they are "
                    "measured and can be reviewed, but are left out of the growth results")

    if not cfg.WORKBOOK.exists():
        say("FIX", f"no workbook {cfg.WORKBOOK}: copy workbook_template.xlsx and fill it in")
    else:
        try:
            t = pd.read_excel(cfg.WORKBOOK, sheet_name="Plates - list")
        except ValueError:
            t = None
            say("FIX", 'the workbook has no sheet called "Plates - list"')
        if t is not None and (miss := [c for c in NEED if c not in t]):
            say("FIX", f"missing columns in the plate list: {', '.join(miss)}")
        elif t is not None:
            say("OK", f"{len(t)} planted wells, {t['Culture ID'].nunique()} cultures")
            gaps = [c for c in NEED if t[c].isna().any()]
            if gaps:
                say("FIX", f"empty cells in: {', '.join(gaps)}")
            wells = {mg.well_name(i) for i in range(1, 97)}
            odd = sorted({str(w) for w in t["Well ID"]} - wells)
            if odd:
                say("FIX", f"not a 96-well name (A1 to H12): {', '.join(odd[:5])}")
            if t.duplicated(["Plate ID", "Well ID"]).any():
                say("FIX", "the same plate and well is listed twice")
            for d in cfg.DATES:
                n = sum((d, p, w) not in seen for p, w in zip(t["Plate ID"], t["Well ID"]))
                if n:
                    say("NOTE", f"{n} planted wells have no photo on {cfg.label(d)}")

    if good:
        im = Image.open(good[0]).convert("RGB")
        dr = ImageDraw.Draw(im)
        if cfg.BAR_BOX:
            x0, y0, x1, y1 = cfg.BAR_BOX
            if x1 > im.width or y1 > im.height:
                say("FIX", f"BAR_BOX is outside the photo ({im.width} x {im.height} px)")
            dr.rectangle(cfg.BAR_BOX, outline=(0, 90, 255), width=6)
        else:
            x0, y0 = 60, 140
        dr.line([(x0, y0 - 30), (x0 + cfg.BAR_PX, y0 - 30)], fill=(0, 160, 60), width=10)
        out = cfg.ROOT / "results"
        out.mkdir(exist_ok=True)
        im.save(out / "scale_check.jpg", quality=85)
        say("LOOK", f"open {out / 'scale_check.jpg'}: the green line must be as long as your "
                    f"{cfg.BAR_UM} um scale bar, and the blue box must surround the bar")

    print("\nReady: run python scripts/measure_gametophytes.py" if not problems
          else f"\n{problems} thing(s) to fix first")
    sys.exit(bool(problems))


if __name__ == "__main__":
    main()
