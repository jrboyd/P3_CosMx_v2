"""Step 48 outline check (internal; never shown to the reviewer): one tile per unit dumped by
48_pixel_units.py with QA48=<n>. Membrane channel (grey), own Cellpose nucleus (cyan), other nuclei
(blue), M watershed unit (yellow), N isotropic same-area disc (magenta), P vendor polygon (red),
MC chemokine-dense part of M (green, seeds), CCL17/CCL22 molecules (orange dots).
    python scripts/48_qa_sheet.py <OUT>        -> <OUT>/qa_sheet.png
"""
import glob
import os
import sys

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage

OUT = sys.argv[1]
COLS = {"other": (60, 90, 255), "own": (0, 230, 230), "P": (255, 40, 40), "N": (255, 0, 255), "M": (255, 230, 0), "MC": (0, 220, 0)}
fs = sorted(glob.glob(os.path.join(OUT, "qa", "*.npz")))
tiles = []
for f in fs:
    z = np.load(f)
    g = (z["img"] / 257).astype(np.uint8)
    rgb = np.stack([g] * 3, -1)
    for k, col in COLS.items():
        if k in z.files and z[k].any():
            e = z[k] & ~ndimage.binary_erosion(z[k])
            rgb[e] = col
    im = Image.fromarray(rgb); d = ImageDraw.Draw(im)
    for x, y in z["chem"].T:
        d.point((int(x), int(y)), fill=(255, 140, 0))
    d.text((4, 4), os.path.basename(f)[:-4], fill=(255, 255, 255))
    tiles.append(im)
if not tiles:
    sys.exit("no qa tiles in %s/qa" % OUT)
w, h = max(t.size[0] for t in tiles), max(t.size[1] for t in tiles); nc = 6; nr = -(-len(tiles) // nc)
sheet = Image.new("RGB", (nc * w, nr * h))
for i, t in enumerate(tiles):
    sheet.paste(t, ((i % nc) * w, (i // nc) * h))
sheet.save(os.path.join(OUT, "qa_sheet.png"))
print("%d tiles -> %s" % (len(tiles), os.path.join(OUT, "qa_sheet.png")))
