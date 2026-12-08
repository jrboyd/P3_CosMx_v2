"""Step 44, look at it: adequate IB1 candidates by lobe count, with what the measurement saw.

Rows: 9 random candidates with 0 lobes, 9 random with 1, and every candidate with >= 2.
Panel: 40 um of full-resolution DNA through the READER's display range (IB1 940-7776, the per-slide
range of pathology_review_app/build/02_render_tiles.py), scaled 2x. Overlays, recomputed with the
exact functions of 34_nuclear_in_polygon.py (imported, not copied):
    yellow  the vendor polygon (step-35 vertices, output/44_nuclear_mediator/polygons_canvas.csv)
    cyan    the dense-nucleus mask boundary (Otsu of the window, inside the polygon)
    red     the counted DNA maxima (sigma 1.5 um, strict local maxima inside the mask) = "lobes"
Label: lobes, reader score, depth0, nuclear area (um^2).

INTERNAL ONLY -- never show to the reviewer (it carries scores and selection).

    cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
    sbatch ~/repos/.../scripts/sbatch/run_python.sh ~/repos/.../scripts/44_lobe_sheet.py
"""
import csv
import importlib.util
import os
import random
from collections import defaultdict

import numpy as np
import pyvips
import tifffile
import zarr

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("m34", os.path.join(HERE, "34_nuclear_in_polygon.py"))
m34 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m34)

OUT = "output/44_nuclear_mediator"
TIFF = "/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/IB1.ome.tiff"
LO, HI = 940.0, 7776.0          # reader's IB1 DNA display range
UM, DNA, SCALE, PER_ROW = m34.UM, 4, 2, 9
R = int(round(m34.WIN_UM / 2 / UM)); N = 2 * R + 1


def rd(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh))


def boundary(mask):
    p = np.pad(mask, 1)
    inner = p[1:-1, 1:-1] & p[:-2, 1:-1] & p[2:, 1:-1] & p[1:-1, :-2] & p[1:-1, 2:]
    return mask & ~inner


def maxima_mask(a, mask):
    p = np.pad(a, 1, mode="edge")
    best = np.ones_like(a, dtype=bool)
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            if dy or dx:
                best &= a > p[1 + dy:1 + dy + a.shape[0], 1 + dx:1 + dx + a.shape[1]]
    return best & mask


def label_img(text, width):
    t = pyvips.Image.text(text, dpi=150, width=width)
    a = np.ndarray(buffer=t.write_to_memory(), dtype=np.uint8, shape=(t.height, t.width))
    out = np.full((64, width, 3), 255, np.uint8)
    h, w = min(a.shape[0], 64), min(a.shape[1], width)
    out[:h, :w] = (255 - a[:h, :w, None]).repeat(3, axis=2)
    return out


def panel(z0, cell, poly, row):
    cx, cy = int(round(float(cell["X_px"]))), int(round(float(cell["Y_px"])))
    x0, y0 = cx - R, cy - R
    a = np.asarray(z0[DNA, y0:y0 + N, x0:x0 + N]).astype(np.float32)
    s = m34.blur(a, m34.SIG_UM / UM)
    thr = m34.otsu(s[s > 0])
    P = np.array(poly)
    inside = m34.rasterise(P[:, 0] - x0, P[:, 1] - y0, s.shape)
    nuc = inside & (s >= thr)
    mx = maxima_mask(m34.blur(a, m34.LOBE_SIG_UM / UM), nuc) if nuc.sum() * UM * UM >= m34.MIN_NUC_UM2 else np.zeros_like(nuc)
    g = (np.clip((a - LO) / (HI - LO), 0, 1) * 255).astype(np.uint8)
    rgb = np.repeat(g[:, :, None], 3, axis=2)
    rgb[boundary(nuc)] = (0, 220, 255)
    rgb[boundary(inside)] = (255, 220, 0)
    for y, x in zip(*np.nonzero(mx)):
        rgb[max(y - 2, 0):y + 3, max(x - 2, 0):x + 3] = (255, 30, 30)
    rgb = rgb.repeat(SCALE, axis=0).repeat(SCALE, axis=1)
    lab = "lobes %s  score %s\ndepth %s  nuc %s um2" % (row["n_maxima"] or "NA", row["hrs_confidence"],
                                                     row["depth0_rv"], row["nuc_area"])
    return np.vstack([label_img(lab, rgb.shape[1]), rgb]), int(mx.sum())


def main():
    rows = [r for r in rd(os.path.join(OUT, "reviewed_nuclear.csv"))
            if r["samp"] == "IB1" and r["adequate"] == "yes" and r["kind"] == "candidate" and r["n_maxima"] != ""]
    cells = {c["cell_id"]: c for c in rd(os.path.join(OUT, "cells.csv"))}
    poly = defaultdict(list)
    for r in rd(os.path.join(OUT, "polygons_canvas.csv")):
        poly[r["cell_id"]].append((float(r["X_px"]), float(r["Y_px"])))
    rnd = random.Random(44)
    groups = [("0 lobes (9 random of %d)", [r for r in rows if int(r["n_maxima"]) == 0], True),
              ("1 lobe (9 random of %d)", [r for r in rows if int(r["n_maxima"]) == 1], True),
              (">= 2 lobes (all %d)", sorted([r for r in rows if int(r["n_maxima"]) >= 2], key=lambda r: -int(r["n_maxima"])), False)]
    out_rows, index = [], []
    with tifffile.TiffFile(TIFF) as tf:
        store = tf.series[0].aszarr()
        z0 = zarr.open(store, mode="r")["0"]
        for title, grp, sample in groups:
            pick = rnd.sample(grp, min(PER_ROW, len(grp))) if sample else grp[:PER_ROW]
            pick.sort(key=lambda r: (-float(r["hrs_confidence"]), r["cell_id"]))
            tiles = []
            for r in pick:
                t, nmx = panel(z0, cells[r["cell_id"]], poly[r["cell_id"]], r)
                if nmx != int(r["n_maxima"]):
                    print("WARNING %s: redrawn maxima %d != measured %s" % (r["cell_id"], nmx, r["n_maxima"]))
                tiles.append(t)
                index.append({"row": title % len(grp), "cell_id": r["cell_id"], "lobes": r["n_maxima"],
                              "score": r["hrs_confidence"], "depth0": r["depth0_rv"], "nuc_area": r["nuc_area"]})
            h, w = tiles[0].shape[:2]
            while len(tiles) < PER_ROW:
                tiles.append(np.full((h, w, 3), 255, np.uint8))
            sep = np.full((h, 8, 3), 255, np.uint8)
            line = np.hstack(sum([[t, sep] for t in tiles], [])[:-1])
            out_rows += [label_img(title % len(grp), line.shape[1]), line, np.full((14, line.shape[1], 3), 255, np.uint8)]
        store.close()
    sheet = np.ascontiguousarray(np.vstack(out_rows))
    path = os.path.join(OUT, "lobe_sheet.png")
    pyvips.Image.new_from_memory(sheet.tobytes(), sheet.shape[1], sheet.shape[0], 3, "uchar").pngsave(path)
    with open(os.path.join(OUT, "lobe_sheet_index.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, list(index[0]))
        wr.writeheader(); wr.writerows(index)
    print("wrote %s (%d x %d)" % (path, sheet.shape[1], sheet.shape[0]))


if __name__ == "__main__":
    main()
