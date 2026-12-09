"""Step 49 nucleus sheet (INTERNAL; never to the reviewer): do IB1's defect (cluster `i`) nuclei look like
lymphocytes? Rows per slide: confident T, confident B, myeloid, stromal/FDC (RNA-confident, clean tier), then
two rows of RANDOM defect nuclei. DNA channel, 24 um window, display range fixed per slide (1-99.5th
percentile over that slide's tiles, so tiles within a slide compare); cyan = the Cellpose nucleus; corner dot
= the v2 classifier's call (green lymphocyte-like, red not); label = area um^2 and p_lymph. 5 um bar.
    python scripts/49_nuclei_sheet.py <OUT>        (sample from <OUT>/sheet_sample.csv; run from the data folder)
"""
import csv
import os
import sys

import numpy as np
import tifffile
import zarr
from PIL import Image, ImageDraw
from scipy import ndimage

OUT = sys.argv[1]
TIFF = "/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/{}.ome.tiff"
FOV_PX, DNA, UM = 4256, 4, 0.120280945
H = int(round(12 / UM)); T = 2 * H + 1; COLS = 12
ROWS = ["confident T", "confident B", "myeloid", "stromal/FDC", "defect (random)"]
rows = list(csv.DictReader(open(os.path.join(OUT, "sheet_sample.csv"))))
fl = {(r["samp"], int(r["fov"])): r for r in csv.DictReader(open(os.path.join(OUT, "fov_list.csv")))}
masks = {}
tiles = {}
for samp in ["IB1", "RB1"]:
    with tifffile.TiffFile(TIFF.format(samp)) as tf:
        z0 = zarr.open(tf.series[0].aszarr(), mode="r")["0"]
        _, HH, WW = z0.shape
        raw = []
        for r in [r for r in rows if r["samp"] == samp]:
            fov = int(r["fov"]); key = (samp, fov)
            if key not in masks:
                masks.clear(); masks[key] = np.load(os.path.join(OUT, "masks", "%s_%d.npz" % key))["labels"]
            L = masks[key]
            cx, cy = int(round(FOV_PX - 1 - float(r["x_local"]))), int(round(float(r["y_local"])))
            X0, Y0 = int(float(fl[key]["x0"])), int(float(fl[key]["y0"]))
            img = np.zeros((T, T), np.float32); m = np.zeros((T, T), bool)
            ys, xs = cy - H, cx - H
            gy0, gy1, gx0, gx1 = max(Y0 + ys, 0), min(Y0 + ys + T, HH), max(X0 + xs, 0), min(X0 + xs + T, WW)
            if gy1 > gy0 and gx1 > gx0:
                img[gy0 - Y0 - ys:gy1 - Y0 - ys, gx0 - X0 - xs:gx1 - X0 - xs] = np.asarray(z0[DNA, gy0:gy1, gx0:gx1])
            ly0, ly1, lx0, lx1 = max(ys, 0), min(ys + T, FOV_PX), max(xs, 0), min(xs + T, FOV_PX)
            m[ly0 - ys:ly1 - ys, lx0 - xs:lx1 - xs] = L[ly0:ly1, lx0:lx1] == int(r["nuc"])
            raw.append((r, img, m))
    vals = np.concatenate([im[im > 0].ravel()[::7] for _, im, _ in raw])
    lo, hi = np.percentile(vals, [1, 99.5])
    for r, img, m in raw:
        g = (np.clip((img - lo) / (hi - lo), 0, 1) * 255).astype(np.uint8)
        rgb = np.stack([g] * 3, -1)
        rgb[m & ~ndimage.binary_erosion(m, iterations=2)] = (0, 230, 230)
        im = Image.fromarray(rgb); d = ImageDraw.Draw(im)
        d.ellipse((T - 16, 4, T - 6, 14), fill=(0, 200, 0) if r["call"] == "TRUE" else (230, 40, 40))
        d.text((3, T - 13), "%.0f  p%.2f" % (float(r["area_um2"]), float(r["p_lymph"])), fill=(255, 255, 0))
        d.line((3, 6, 3 + 5 / UM, 6), fill=(255, 255, 255), width=2)
        tiles.setdefault((samp, r["grp"]), []).append(im)
    print("%s: %d tiles, display %.0f-%.0f" % (samp, len(raw), lo, hi), flush=True)
LAB = 150
lines = []
for samp in ["IB1", "RB1"]:
    for g in ROWS:
        ts = tiles.get((samp, g), [])
        for i in range(0, max(len(ts), 1), COLS):
            lines.append(("%s  %s" % (samp, g), ts[i:i + COLS]))
sheet = Image.new("RGB", (LAB + COLS * (T + 2), len(lines) * (T + 2) + 30), (255, 255, 255))
d = ImageDraw.Draw(sheet)
d.text((4, 8), "Step 49 (internal): DNA channel, 24 um windows, cyan = Cellpose nucleus, dot = classifier call (green lymphocyte-like). Defect rows are random draws.", fill=(0, 0, 0))
for j, (lab, ts) in enumerate(lines):
    y = 30 + j * (T + 2)
    d.text((4, y + T // 2 - 6), lab, fill=(0, 0, 0))
    for i, t in enumerate(ts):
        sheet.paste(t, (LAB + i * (T + 2), y))
p = os.path.join(OUT, "nuclei_sheet.png"); sheet.save(p); print("->", p, sheet.size)
