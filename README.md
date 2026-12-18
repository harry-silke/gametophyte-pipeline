# Gametophyte growth rates measurement pipeline

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25364450.svg)](https://doi.org/10.5281/zenodo.25364450)

Measures how much kelp gametophytes grow in 96-well plates, from brightfield
microscope photos. It outlines the gametophyte in every well, lets you check and
fix each outline by hand with the dates side by side, and plots growth. It works with
two or more imaging dates.

## What's in here

```
settings.py                   the only file you need to edit
workbook_template.xlsx        copy this and list your cultures
requirements.txt              Python packages to install
scripts/                      the pipeline, in the order you run it
  check_setup.py                1. check settings, photos and workbook
  measure_gametophytes.py       2. outline and measure every well automatically
  review_gametophytes.py        3. check and fix the outlines by hand
  qc_sheets.py                  4. draw each plate with the saved outlines
  recheck_sheets.py             5. list and draw wells with no usable area
  figure_growth.py              6. growth per well, per site and as a figure
extras/                       optional
  make_example.py               made-up photos to practise on
  threshold_sweep.py            test different darkness settings
  review_worth.py               compare your outlines with the automatic ones
```

Run every command from the main folder, the one with `settings.py` in it.

## How to use

### 1. Install

You need Python 3.10 or newer. Download this repo, open a terminal in its folder and run:

```bash
python3 -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Next time, you only need the `activate` line.

### 2. Try it on the made-up example

This takes a few minutes and shows you what to expect before you use your own photos.

```bash
python extras/make_example.py              # 2 plates on 3 dates; --dates 2 for two
export GAMETOPHYTE_ROOT=example GAMETOPHYTE_WORKBOOK=example/workbook.xlsx
python scripts/check_setup.py
python scripts/measure_gametophytes.py
python scripts/review_gametophytes.py      # press Enter to accept a well, q to quit
python scripts/figure_growth.py
```

In Windows PowerShell, replace the `export` line with
`$env:GAMETOPHYTE_ROOT="example"; $env:GAMETOPHYTE_WORKBOOK="example/workbook.xlsx"`.
Open a new terminal (and activate again) before using your own data.

### 3. Arrange your photos

One photo per well, in folders named by date (`DDMMYY`) and plate. Put them in a folder
called `data` next to `settings.py`, or anywhere else and set `ROOT` in step 5.

```
data/
  Microscope images/
    121126/                                    date folder: 12 Nov 2026
      plate_1/
        Plate-1_well-01_12_11_2026.jpg         plate, well, day, month, year
        Plate-1_well-02_12_11_2026.jpg
    041226/
      plate_1/
        Plate-1_well-01_4_12_2026.jpg
  Plate reader measurements/                   optional: Gen5 text exports
    121126/
      plate_1_121126.txt
```

Wells are numbered row by row: 01 = A1, 12 = A12, 13 = B1, 96 = H12.

### 4. List your cultures

Copy `workbook_template.xlsx` to `workbook.xlsx`, delete the example rows, and add one row
per planted well. The second sheet explains each column.

### 5. Edit `settings.py`

This is the only file you need to change:

| Setting | What to put |
|---|---|
| `ROOT` | your data folder |
| `WORKBOOK` | your workbook |
| `DATES` | leave as `[]` to use every date folder, or list the ones to compare, e.g. `["121126", "041226"]` |
| `BAR_UM`, `BAR_PX` | length of your scale bar in µm and in pixels |
| `BAR_BOX` | where the scale bar is printed, or `None` if there isn't one |
| `DARK` | how much darker than the background counts as gametophyte |
| `MIN_PIECE_MM2` | smaller pieces are ignored as debris |
| `MIN_AREA_MM2` | smallest area used for growth rates |
| `MALES_LARGEST_ONLY` | `True`: the automatic outline in male wells is only the largest clump. `False`: every piece in every well. Outlines checked by hand always count in full |

**`BAR_PX` matters most: if it is wrong, every area is wrong.** Measure your scale bar in
ImageJ or any image editor, on a full-size photo.

### 6. Check your setup

```bash
python scripts/check_setup.py
```

Fix anything marked `FIX`. Then open `results/scale_check.jpg` in your data folder: the
green line should be exactly as long as your scale bar, and the blue box should surround it.

### 7. Measure every well automatically

```bash
python scripts/measure_gametophytes.py
```

Look through `results/qc/`: one sheet per plate, with the gametophyte in orange and a red
label on wells that need a closer look.

### 8. Check the outlines by hand

```bash
python scripts/review_gametophytes.py
```

Each well opens with every date side by side (four or more dates go on two rows). Put the
mouse over the photo you want to edit:

| Key or mouse | What it does |
|---|---|
| left click | add the clump under the mouse |
| scroll | make the selection looser or stricter |
| right click | remove a piece |
| `a`, then drag | add the dark pixels inside the loop |
| `x`, then drag | keep only what is inside the loop |
| `e`, then drag | leave out what is inside the loop |
| `u` / `r` | undo / go back to the automatic outline |
| `c` | mark as "can't measure" (asks for a reason in the terminal) |
| space | hide or show the outline |
| Enter | save and go to the next well |
| `j` | jump to a well (type it in the terminal, e.g. `2 B5`) |
| `q` | quit; it carries on from there next time |

Useful options: `--plate 2`, `--start "2 B5"`, `--name "Your name"`. Keep only one review
window open at a time.

### 9. Look over whole plates

```bash
python scripts/qc_sheets.py                # or: --plate 5
python scripts/recheck_sheets.py           # only the wells with no usable area
python scripts/review_gametophytes.py --zeroed     # go through those wells again
python scripts/review_gametophytes.py --wells "7 C9, 1 H9"   # only these wells, in this order
```

`qc_sheets.py` draws each 96-well plate with your saved outlines. Excluded wells get a
thick red box and their reason: those marked "can't measure", and any row marked
`Yes (reason)` in an `Excluded` column of a `Data` sheet, if your workbook has one. Add
`--also-exclude list.csv --also-label "Name"` to box a second person's exclusions too
(columns `date_folder`, `plate`, `well`, `reason`). In the recheck, use `a` to
bring back a "can't measure" photo; `e` can only take area away.

### 10. Plot growth

```bash
python scripts/figure_growth.py
```

## What you get

Everything is written to `results/` in your data folder. Your photos are never changed.

| File | Contents |
|---|---|
| `manual/gametophyte_reviewed.csv` | **your checked areas: the ones to use** |
| `manual/growth/` | growth figure, growth per well, per interval between dates, and per site |
| `manual/qc/` | 96-well sheets with your saved outlines |
| `manual/recheck/` | wells with no usable area, as a list and photos |
| `manual/review_log.csv` | every save, with who and when |
| `manual/edits/` | your corrections, so any outline can be redrawn |
| `gametophyte_areas.csv` | automatic area for every photo |
| `gametophyte_growth.csv` | automatic growth rate per well |
| `gametophyte_master.csv` | automatic areas joined to plate-reader values |
| `qc/` | 96-well sheets with the automatic outlines |

Growth rate per day in `manual/growth/` is the slope of `ln(area)` against day, fitted
through the dates a well has. With two dates that is exactly
`ln(area on date 2 / area on date 1) / days`.

- **Which dates count for a well:** every date where its checked area is at least
  `MIN_AREA_MM2`. A date that is missing, marked "can't measure" or too small is skipped,
  and the well is still used if it has two or more dates left.
- **`growth_per_well.csv`:** one row per well, with the rate, how many dates it used
  (`n_dates`), and its first and last area.
- **`growth_intervals.csv`:** the rate between each pair of consecutive dates a well has,
  so you can see whether growth speeds up or slows down.
- **`growth_by_site.csv` and the figure:** each culture's wells are averaged first, so the
  site mean and its error bar are over cultures, not wells. "Change over N days" is the
  well's rate applied to the whole period from the first date to the last.

### Manual checking comes first

Once you have checked a well by hand, **your whole saved outline counts**, for males and
females alike. The growth figure and the reviewed plate sheets use that area (`total_mm2`).

The automatic outline is only a starting point. Male gametophytes often grow as one compact
clump, so in wells listed as `male` (or `m`, `♂`) in the workbook, an unchecked photo opens
with only the largest clump selected; other wells open with every piece. Left click to add
any other clump that should count. To start from every piece in every well, set
`MALES_LARGEST_ONLY = False`.

If separate clumps on one date have merged by a later date, select all of them on the
earlier date. Otherwise the merging looks like growth.

Wells you have not checked only appear in the automatic results (`gametophyte_growth.csv`),
where male wells use the largest clump and other wells use every piece.

## If something goes wrong

| Problem | Try |
|---|---|
| "no images", or photos are missing | run `scripts/check_setup.py`; a file name or folder name is probably different |
| every area is too big or too small | check `BAR_UM` and `BAR_PX`, then measure and review again |
| faint filaments are missed | lower `DARK` a little, e.g. 0.30 |
| shadows or background are outlined | raise `DARK` a little, e.g. 0.40 |
| the scale bar is outlined | fix `BAR_BOX`, or remove it with `e` in the review |
| keys do nothing in the review window | click the photo first, and switch off the toolbar's zoom or pan button |
| you changed `DARK`, `BAR_PX` or `MIN_PIECE_MM2` after reviewing | start the review again: saved outlines were made with the old settings |

## Limits

- Made for 96-well plates with one dark object type on a light background. Other plate
  sizes need changes to `well_name` and the sheet layouts.
- It measures a flat, top-down area, not volume or biomass.
- With three or more dates, the growth rate assumes steady exponential growth between
  the first and last date. Check `growth_intervals.csv` if you expect growth to slow.

## Getting reliable growth rates

- **Watch for out-of-focus dark circles.** They can be outlined as gametophyte. If they
  appear on only one date, they create false growth.
- **Treat every date the same way.** If you include loose pieces on one date, include
  them on the others, or keep only the main clump on all of them.
- **Compare replicates.** If one well grows much faster than the others of the same
  culture, look at its photos first.
- **"Can't measure" is not zero.** Use `c`, so the well isn't read as empty.
- Faint single filaments are often missed by the automatic outline, and clumps that run
  off the edge of the photo can't give a true growth rate.

## How the automatic outline works

A smooth surface is fitted to the bright background of each photo. Pixels at least 35%
darker than that surface count as gametophyte (`DARK`). Pieces under 0.02 mm²,
dark corners, and blurry round blobs are dropped. Photos that are exact copies in two
plate folders are reported, and one copy is left out.

Two optional scripts help you judge the method on your own photos:

- `extras/threshold_sweep.py` scores a range of `DARK` values.
- `extras/review_worth.py` compares your checked areas with the automatic ones (needs two dates).

## How to cite

If you use this in your work, please cite it. GitHub's "Cite this repository" button
(top right of the repository page) gives the reference, taken from `CITATION.cff`:

> Silke, H., & Scharfenstein, H. (2026). gametophyte-pipeline: measuring kelp
> gametophyte growth in 96-well plates from brightfield images [Computer software].
> Zenodo. https://doi.org/10.5281/zenodo.25364450

That DOI always points to the newest release. Each release also has its own DOI, listed
on the Zenodo page: cite that one, with its version number, for the exact code you used.
Version 1.0.0 (two dates only) is https://doi.org/10.5281/zenodo.25364451.

## Versions

- **1.1.0:** any number of imaging dates. Growth is fitted through every date a well has;
  new `growth_intervals.csv`; site means are over cultures; `DATES` replaces `EARLY` and
  `LATE` in `settings.py`; the example has three dates. Two-date results per well are
  unchanged. Plate sheets box every excluded well in red, with its reason.
- **1.0.0:** first release, two dates.

## Licence

MIT: free to use, change and share, as long as the copyright notice stays with it. See `LICENSE`.
