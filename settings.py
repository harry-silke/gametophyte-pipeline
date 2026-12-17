"""Everything you need to change for your own experiment is in this file.

The first three can also be set as environment variables (GAMETOPHYTE_ROOT,
GAMETOPHYTE_WORKBOOK, GAMETOPHYTE_DATES). Run scripts/check_setup.py after editing.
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
# the two imaging dates to compare, as date folder names (DDMMYY), earliest first
EARLY, LATE = (d.strip() for d in
               os.environ.get("GAMETOPHYTE_DATES", "121126,041226").split(","))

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


DAYS = (day(LATE) - day(EARLY)).days
