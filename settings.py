"""Everything you need to change for your own experiment is in this file.

The first three can also be set as environment variables (GAMETOPHYTE_ROOT,
GAMETOPHYTE_WORKBOOK, and GAMETOPHYTE_DATES as e.g. "121126,041226" or "all"). Run scripts/check_setup.py after editing.
"""
import os
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent

# ---- where things are -------------------------------------------------------
# folder with "Microscope images/"; results are written to ROOT/results/
ROOT = Path(os.environ.get("GAMETOPHYTE_ROOT", HERE / "data"))
# which culture is in which well (copy workbook_template.xlsx and fill it in)
WORKBOOK = Path(os.environ.get("GAMETOPHYTE_WORKBOOK", HERE / "workbook.xlsx"))
# the imaging dates to compare: two or more. An empty list uses every date folder
# found in "Microscope images". To use only some, list their folder names (DDMMYY),
# in any order, e.g. DATES = ["121126", "041226"]
DATES = []

# ---- your microscope --------------------------------------------------------
BAR_UM = 500                    # length of the scale bar in micrometres
BAR_PX = 234                    # length of the same bar in pixels, full-size photo
# box around the printed scale bar (left, top, right, bottom) in full-size pixels,
# so it is not measured; None if your photos have no scale bar
BAR_BOX = (1120, 1920, 1375, 2000)

# ---- what counts as gametophyte ---------------------------------------------
DARK = 0.35                     # this much darker than the background (0-1)
MIN_PIECE_MM2 = 0.02            # smaller pieces are debris (automatic outline)
MIN_AREA_MM2 = 0.05             # growth is only calculated from areas this big
# True: in wells whose culture is male, the automatic outline is only the largest clump.
# False: every piece in every well. Outlines checked by hand always count in full.
MALES_LARGEST_ONLY = True


def day(folder):
    return datetime.strptime(folder, "%d%m%y")


def label(folder):
    """e.g. 12 Nov"""
    return f"{day(folder).day} {day(folder):%b}"


if os.environ.get("GAMETOPHYTE_DATES") is not None:
    DATES = [d.strip() for d in os.environ["GAMETOPHYTE_DATES"].split(",")
             if d.strip() and d.strip().lower() != "all"]        # "all" = every folder
if not DATES:
    DATES = [p.name for p in (ROOT / "Microscope images").glob("*")
             if p.is_dir() and len(p.name) == 6 and p.name.isdigit()]
DATES = sorted(dict.fromkeys(DATES), key=day)        # earliest first, no repeats
# first and last date, and the days between them (growth needs two dates or more;
# measuring and reviewing work with one)
EARLY, LATE = (DATES[0], DATES[-1]) if DATES else (None, None)
DAYS = (day(LATE) - day(EARLY)).days if DATES else 0
