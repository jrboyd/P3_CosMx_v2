"""Step 50: inventory of the brightfield scans (H&E, IHC, EBER ISH) uploaded 2026-12-07.

One row per .ndpi in SCANS: accession, block, level, stain, kind, its role in this project, and the
scan header (pixels, um/px, magnification, size, scan time). Also writes a tissue-only thumbnail per
scan and one contact sheet per accession.

PHI: every .ndpi carries a photo of the whole slide (its "macro" page, magnification tag -1) that shows
the patient's full name on the label. This script never reads that page. Do not add it, and never put a
macro/label image in a report, the review apps or git. The thumbnails come from the tissue pyramid only.

The case roles (alias table, see ALIASES) were set by eye on 2026-12-13 from the slide labels and tissue
outlines; see docs/claude/images_and_coords.md ("H&E and IHC scans") for the evidence and what is open.

    <cellpose env python> -I scripts/50_he_inventory.py <OUT>
    OUT = $P3_ROOT/output/50_he_inventory
Header and low-resolution reads only: ~1 min, ~1.1 GB RSS, one core (fits the login-node limit).
"""
import csv
import glob
import os
import re
import sys

import tifffile
from PIL import Image, ImageDraw

SCANS = "/netfiles/volaric_research/DLBCL_EBV_detection/image_files/HE_and_other_scans"
OUT = sys.argv[1]
MAG_TAG, SRC_TAG = 65421, 65427  # Hamamatsu NDPI: magnification (-1 macro, -2 map), source lens text

# Case accessions are patient identifiers and stay OUT of git: the alias table lives in the data folder
# (accession, alias, timepoint, cosmx_sample, match, source_block). Roles were read from the slide labels.
ALIASES = os.path.join(os.environ.get("P3_ROOT", "/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2"), "input/he_case_aliases.csv")
ACCESSIONS = {r["accession"]: r for r in csv.DictReader(open(ALIASES))}
ACCESSIONS["CosMx"] = dict(alias="cosmx_HE", timepoint="sections cut 2025-12-12 for the CosMx run (UW Mantis lab)",
                           cosmx_sample="", match="the CosMx slides' H&E (same section or serial: not yet known)",
                           source_block="")

STAIN_NORM = {"bob-1": "BOB1", "oct-2": "OCT2", "pax-5": "PAX5", "mum-1": "MUM1", "bcl-2": "BCL2",
              "bcl-6": "BCL6", "pd-l1": "PD-L1", "control pd-l1": "PD-L1 (control slide)"}


def parse(name):
    """'<accession> A1-21_HE - 2026-12-07 13.32.35.ndpi' -> fields. Unknown patterns fail loudly."""
    stem, scan_time = re.match(r"^(.*) - (\d{4}-\d\d-\d\d \d\d\.\d\d\.\d\d)\.ndpi$", name).groups()
    if stem.endswith("_RB1"):  # CosMx RB1 H&E; its prefix is a handwritten lab number on both CosMx slides
        return dict(accession="CosMx", block="", level="", stain="H&E", kind="H&E (CosMx section)",
                    cosmx_slide="RB1", scan_time=scan_time)
    acc, rest = stem.split(" ", 1)
    if rest.endswith("_IB1"):  # CosMx IB1 H&E; the accession in this name was added at scanning, not on the label
        return dict(accession="CosMx", block="", level="", stain="H&E", kind="H&E (CosMx section)",
                    cosmx_slide="IB1", scan_time=scan_time)
    m = re.match(r"^SPA1?(_\d+)?$", rest)
    if m:
        return dict(accession=acc, block="", level="", stain="", kind="smear (label 'SPA'; meaning unconfirmed)",
                    cosmx_slide="", scan_time=scan_time)
    blk, stain = rest.split("_", 1)
    block, _, level = blk.partition("-")
    if stain == "HE":
        kind, stain = "H&E", "H&E"
    elif stain == "IP Recut":
        kind, stain = "H&E (IP recut)", "H&E"
    elif stain == "EBER":
        kind = "ISH"
    else:
        kind = "IHC"
        stain = STAIN_NORM.get(stain.lower(), stain)
    return dict(accession=acc, block=block, level=level, stain=stain, kind=kind, cosmx_slide="",
                scan_time=scan_time)


def header(tf):
    p = tf.pages[0]
    n, d = p.tags["XResolution"].value
    assert p.tags["ResolutionUnit"].value == 3, "expected centimetre resolution units"
    return dict(height_px=p.shape[0], width_px=p.shape[1], um_per_px=round(1e4 * d / n, 4),
                magnification=p.tags[MAG_TAG].value, n_pages=len(tf.pages))


def tissue_thumb(tf, size=900):
    pages = sorted((p for p in tf.pages if p.tags.get(MAG_TAG) and p.tags[MAG_TAG].value > 0),
                   key=lambda p: p.shape[1])
    pg = next((p for p in pages if p.shape[1] >= size), pages[-1])
    im = Image.fromarray(pg.asarray())
    im.thumbnail((size, size))
    return im


def sheet(items, path, w=420, cols=6):
    ch = max(im.size[1] * w // im.size[0] for _, im in items) + 18
    S = Image.new("RGB", (cols * w, ((len(items) + cols - 1) // cols) * ch), "white")
    d = ImageDraw.Draw(S)
    for k, (lab, im) in enumerate(items):
        t = im.copy(); t.thumbnail((w - 6, w - 6))
        x, y = (k % cols) * w, (k // cols) * ch
        S.paste(t, (x + 3, y + 16)); d.text((x + 3, y + 2), lab, fill="black")
    S.save(path)


os.makedirs(os.path.join(OUT, "thumbs"), exist_ok=True)
rows, by_acc = [], {}
for f in sorted(glob.glob(os.path.join(SCANS, "*.ndpi"))):
    name = os.path.basename(f)
    r = parse(name)
    with tifffile.TiffFile(f) as tf:
        r.update(header(tf))
        im = tissue_thumb(tf)
    acc = ACCESSIONS[r["accession"]]
    r.update(timepoint=acc["timepoint"],
             cosmx_sample=r["cosmx_slide"] or acc["cosmx_sample"],
             role=("CosMx %s section H&E" % r["cosmx_slide"]) if r["cosmx_slide"]
             else ("%s source block" % acc["cosmx_sample"]) if r["block"] and r["block"] == acc["source_block"]
             else "",
             alias=acc["alias"],
             size_gb=round(os.path.getsize(f) / 1e9, 2), file=name)
    # thumbnail name keeps the scan time: the two excision_IB1 'SPA' scans share every other token
    thumb = re.sub(r"[^A-Za-z0-9.-]+", "_", name[:-5]) + ".png"
    im.save(os.path.join(OUT, "thumbs", thumb)); r["thumb"] = "thumbs/" + thumb
    lab = "%s %s%s %s" % (r["block"], r["level"] and "L" + r["level"] + " ", r["stain"] or r["kind"][:5],
                          r["cosmx_slide"])
    by_acc.setdefault(r["alias"], []).append((lab.strip(), im))
    rows.append(r)

COLS = ["file", "alias", "accession", "block", "level", "kind", "stain", "cosmx_sample", "role", "timepoint",
        "width_px", "height_px", "um_per_px", "magnification", "n_pages", "size_gb", "scan_time", "thumb"]
rows.sort(key=lambda r: (r["accession"], r["block"], r["kind"] != "H&E", r["stain"], r["scan_time"]))
with open(os.path.join(OUT, "he_scan_inventory.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, COLS, extrasaction="ignore"); w.writeheader(); w.writerows(rows)
for acc, items in by_acc.items():
    sheet(items, os.path.join(OUT, "sheet_%s.png" % acc))  # acc is the alias here
assert len(rows) == len({r["thumb"] for r in rows}), "thumbnail names collide"
print("%d scans, %.1f GB" % (len(rows), sum(r["size_gb"] for r in rows)))
for acc in ACCESSIONS.values():
    sub = [r for r in rows if r["alias"] == acc["alias"]]
    print(acc["alias"], len(sub), sorted({r["kind"] for r in sub}))
