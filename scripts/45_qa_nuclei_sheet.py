"""Step 45, look at it: Cellpose nuclei and merged units on the bright seeds, by eye.

Rows of 40 um DNA windows (reader's IB1 range 940-7776, 2x), centred on seed polygons:
    yellow  the seed polygon            magenta  the rule-B unit outline (merged members)
    cyan    Cellpose nuclear outlines   label    seed chemo, B members, capture (poly -> B), main nucleus um^2
Picks: every reviewed candidate in the run's FOVs, then random >= 50 seeds, up to N panels.
INTERNAL ONLY.   python scripts/45_qa_nuclei_sheet.py <OUT> [N]     (Cellpose env: numpy + pillow)
"""
import csv
import gzip
import os
import random
import sys
from collections import defaultdict

import numpy as np
import tifffile
import zarr
from PIL import Image, ImageDraw

OUT = sys.argv[1]; NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 27
FOV_PX, UM, DNA, LO, HI, SC, PER_ROW = 4256, 0.120280945, 4, 940.0, 7776.0, 2, 9
R = int(round(20 / UM))
POLY = "output/35_giant_cells/polygons"


def rd(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt", newline="") as fh:
        return list(csv.DictReader(fh))


def boundary(m):
    p = np.pad(m, 1)
    return m & ~(p[1:-1, 1:-1] & p[:-2, 1:-1] & p[2:, 1:-1] & p[1:-1, :-2] & p[1:-1, 2:])


def rasterise(shape, px, py):
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
    inside = np.zeros(shape, bool); n = len(px)
    for i in range(n):
        xa, ya, xb, yb = px[i], py[i], px[(i + 1) % n], py[(i + 1) % n]
        if ya == yb:
            continue
        inside ^= ((yy >= min(ya, yb)) & (yy < max(ya, yb))) & (xx < xa + (yy - ya) * (xb - xa) / (yb - ya))
    return inside


def main():
    fl = {int(r["fov"]): r for r in rd(os.path.join(OUT, "fov_list.csv"))}
    seeds = [s for s in rd(os.path.join(OUT, "seeds.csv")) if int(s["fov"]) in fl and os.path.exists(os.path.join(OUT, "masks", "IB1_%s.npz" % s["fov"]))]
    units = {r["unit"]: r for r in rd(os.path.join(OUT, "units.csv.gz"))}
    mem = defaultdict(list)
    for r in rd(os.path.join(OUT, "unit_members.csv.gz")):
        if r["rule"] == "B":
            mem[r["seed"]].append(int(r["cell_ID"]))
    rnd = random.Random(45)
    pick = [s for s in seeds if s["reviewed"] == "TRUE"]
    rest = [s for s in seeds if s["reviewed"] != "TRUE" and float(s["seed_chemo"]) >= 50]
    pick += rnd.sample(rest, max(0, min(NMAX - len(pick), len(rest))))
    pick = pick[:NMAX]
    tiles = []
    cache = {}
    with tifffile.TiffFile("/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/IB1.ome.tiff") as tf:
        z0 = zarr.open(tf.series[0].aszarr(), mode="r")["0"]
        for s in pick:
            fov = int(s["fov"]); f = fl[fov]; X0, Y0 = int(float(f["x0"])), int(float(f["y0"]))
            if fov not in cache:
                poly = defaultdict(list)
                with open(os.path.join(POLY, "IB1_%d.csv" % fov), newline="") as fh:
                    for r in csv.reader(fh):
                        poly[int(r[1])].append((FOV_PX - 1 - float(r[2]), float(r[3])))
                cache = {fov: (poly, np.load(os.path.join(OUT, "masks", "IB1_%d.npz" % fov))["labels"])}
            poly, L = cache[fov]
            cid = int(s["seed"].split(":")[1]); P = np.array(poly[cid])
            cx, cy = int(P[:, 0].mean()), int(P[:, 1].mean())
            x0, y0 = max(cx - R, 0), max(cy - R, 0); x1, y1 = min(cx + R, FOV_PX), min(cy + R, FOV_PX)
            a = np.asarray(z0[DNA, Y0 + y0:Y0 + y1, X0 + x0:X0 + x1]).astype(np.float32)
            g = (np.clip((a - LO) / (HI - LO), 0, 1) * 255).astype(np.uint8)
            rgb = np.repeat(g[:, :, None], 3, 2)
            Lw = L[y0:y1, x0:x1]
            nb = np.zeros_like(Lw, bool)
            nb[:, 1:] |= Lw[:, 1:] != Lw[:, :-1]; nb[1:, :] |= Lw[1:, :] != Lw[:-1, :]
            rgb[nb & (Lw > 0)] = (0, 220, 255)
            un = np.zeros(Lw.shape, bool)
            for m in mem[s["seed"]]:
                Q = np.array(poly[m]); un |= rasterise(Lw.shape, Q[:, 0] - x0, Q[:, 1] - y0)
            rgb[boundary(un)] = (255, 0, 220)
            rgb[boundary(rasterise(Lw.shape, P[:, 0] - x0, P[:, 1] - y0))] = (255, 220, 0)
            im = Image.fromarray(rgb).resize((rgb.shape[1] * SC, rgb.shape[0] * SC), Image.NEAREST)
            up = units.get("poly|" + s["seed"], {}); ub = units.get("B|" + s["seed"], {})
            lab = "%schemo %s  B members %s\ncapture %s -> %s  nuc %s um2" % ("REVIEWED  " if s["reviewed"] == "TRUE" else "", s["seed_chemo"],
                  ub.get("n_members", "?"), up.get("capture_main", "NA"), ub.get("capture_main", "NA"), up.get("main_um2", "NA"))
            canvas = Image.new("RGB", (2 * R * SC, 2 * R * SC + 44), "white")
            canvas.paste(im, (0, 44)); ImageDraw.Draw(canvas).multiline_text((4, 2), lab, fill="black")
            tiles.append(canvas)
    w, h = tiles[0].size
    rows = (len(tiles) + PER_ROW - 1) // PER_ROW
    sheet = Image.new("RGB", (PER_ROW * (w + 8), rows * (h + 8)), "white")
    for i, t in enumerate(tiles):
        sheet.paste(t, ((i % PER_ROW) * (w + 8), (i // PER_ROW) * (h + 8)))
    path = os.path.join(OUT, "qa_nuclei_sheet.png"); sheet.save(path)
    print("wrote %s (%d panels)" % (path, len(tiles)))


if __name__ == "__main__":
    main()
