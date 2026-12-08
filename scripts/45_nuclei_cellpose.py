"""Step 45, stage 1 (Cellpose, GPU): segment every nucleus in each step-35 IB1 FOV and record which
vendor polygon each nucleus falls in. Everything nucleus-related downstream is computed from these tables.

Why Cellpose: at the FOV Otsu, packed nuclei fuse into blobs up to ~33,000 um^2 and neither erosion nor a
higher cut separates them, and step 35's dense threshold misses pale nuclei -- so rule B, which joins only
"nucleus-free" polygons, was merging neighbours that hold a whole pale nucleus (smoke QA sheet,
2026-12-08). Runs in the Cellpose env (scripts/setup_cellpose_env.sh).

Per FOV: DNA channel downsampled 2x (0.24 um/px: lymphocyte nuclei ~25 px, HRS-sized ~75 px, inside
Cellpose's working range), default model (cpsam), labels upsampled (nearest) to full resolution.
Vendor polygons rasterised as in step 35 (even-odd, first polygon wins on overlap, x mirrored), so a
polygon's pixels are the same pixels step 35 counted as poly_px.
Writes (to <OUT>):
  masks/IB1_<fov>.npz            full-resolution nucleus labels
  overlap_<task>.csv             fov, cell_ID, nuc, px      pixels of nucleus `nuc` inside polygon cell_ID
  nuclei_<task>.csv              fov, nuc, px, solidity     nucleus size and area / convex-hull area

    python scripts/45_nuclei_cellpose.py <OUT> <task> <ntask>      (FOVs from <OUT>/fov_list.csv)
"""
import csv
import os
import sys
import time
from collections import defaultdict

import numpy as np
import tifffile
import zarr
from scipy import ndimage

OUT, TASK, NTASK = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
POLY = "output/35_giant_cells/polygons"
TIFF = "/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/{}.ome.tiff"
FOV_PX, DNA, DS = 4256, 4, 2


def rasterise_into(lab, px, py, value):
    """Even-odd rasteriser of scripts/35_fov_adjacency.py (copied: that module needs pyvips, absent here)."""
    x0, x1 = max(int(np.floor(px.min())), 0), min(int(np.ceil(px.max())) + 1, FOV_PX)
    y0, y1 = max(int(np.floor(py.min())), 0), min(int(np.ceil(py.max())) + 1, FOV_PX)
    if x1 <= x0 or y1 <= y0:
        return
    yy, xx = np.mgrid[y0:y1, x0:x1]
    inside = np.zeros(yy.shape, bool)
    n = len(px)
    for i in range(n):
        xa, ya, xb, yb = px[i], py[i], px[(i + 1) % n], py[(i + 1) % n]
        if ya == yb:
            continue
        inside ^= ((yy >= min(ya, yb)) & (yy < max(ya, yb))) & (xx < xa + (yy - ya) * (xb - xa) / (yb - ya))
    sub = lab[y0:y1, x0:x1]
    sub[inside & (sub == 0)] = value


def hull_area(pts):
    pts = np.unique(pts.astype(float), axis=0)
    if len(pts) < 3:
        return float(len(pts))
    pts = pts[np.lexsort((pts[:, 1], pts[:, 0]))]

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    def half(P):
        h = []
        for p in P:
            while len(h) >= 2 and cross(h[-2], h[-1], p) <= 0:
                h.pop()
            h.append(p)
        return h
    H = np.array(half(pts)[:-1] + half(pts[::-1])[:-1])
    x, y = H[:, 0], H[:, 1]
    a = 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
    return a + np.sum(np.hypot(np.diff(np.append(x, x[0])), np.diff(np.append(y, y[0])))) / 2 + 1


def main():
    with open(os.path.join(OUT, "fov_list.csv"), newline="") as fh:
        fovs = [r for r in csv.DictReader(fh) if int(r["task"]) % NTASK == TASK]
    from cellpose import models
    from importlib.metadata import version
    import torch
    model = models.CellposeModel(gpu=torch.cuda.is_available())
    print("cellpose %s, gpu %s, %d FOVs" % (version("cellpose"), torch.cuda.is_available(), len(fovs)), flush=True)
    os.makedirs(os.path.join(OUT, "masks"), exist_ok=True)
    fo = open(os.path.join(OUT, "overlap_%03d.csv" % TASK), "w", newline=""); wo = csv.writer(fo); wo.writerow(["fov", "cell_ID", "nuc", "px"])
    fn = open(os.path.join(OUT, "nuclei_%03d.csv" % TASK), "w", newline=""); wn = csv.writer(fn); wn.writerow(["fov", "nuc", "px", "solidity"])
    t0 = time.time()
    for f in fovs:
        samp, fov, X0, Y0 = f["samp"], int(f["fov"]), int(float(f["x0"])), int(float(f["y0"]))
        with tifffile.TiffFile(TIFF.format(samp)) as tf:
            z0 = zarr.open(tf.series[0].aszarr(), mode="r")["0"]
            _, H, W = z0.shape
            ys, ye, xs, xe = max(Y0, 0), min(Y0 + FOV_PX, H), max(X0, 0), min(X0 + FOV_PX, W)
            dna = np.zeros((FOV_PX, FOV_PX), np.float32)
            dna[ys - Y0:ye - Y0, xs - X0:xe - X0] = np.asarray(z0[DNA, ys:ye, xs:xe]).astype(np.float32)
        if (dna == 0).mean() > 0.5:
            print("%s %d blank -- skipped" % (samp, fov), flush=True); continue
        small = dna.reshape(FOV_PX // DS, DS, FOV_PX // DS, DS).mean(axis=(1, 3))
        L = np.asarray(model.eval(small)[0]).astype(np.uint32).repeat(DS, 0).repeat(DS, 1)
        np.savez_compressed(os.path.join(OUT, "masks", "%s_%d.npz" % (samp, fov)), labels=L)
        poly = defaultdict(list)
        with open(os.path.join(POLY, "%s_%d.csv" % (samp, fov)), newline="") as fh:
            for r in csv.reader(fh):
                poly[int(r[1])].append((FOV_PX - 1 - float(r[2]), float(r[3])))
        lab = np.zeros((FOV_PX, FOV_PX), np.uint32)
        for cid, pts in poly.items():
            P = np.array(pts); rasterise_into(lab, P[:, 0], P[:, 1], cid)
        k = (lab > 0) & (L > 0)
        key, cnt = np.unique(lab[k].astype(np.uint64) * np.uint64(1 << 32) + L[k].astype(np.uint64), return_counts=True)
        for kk, cc in zip(key, cnt):
            wo.writerow([fov, int(kk >> np.uint64(32)), int(kk & np.uint64(0xFFFFFFFF)), int(cc)])
        size = np.bincount(L.ravel())
        for i, sl in enumerate(ndimage.find_objects(L), start=1):
            if sl is None:
                continue
            yy, xx = np.nonzero(L[sl] == i)
            wn.writerow([fov, i, int(size[i]), round(float(size[i] / hull_area(np.stack([xx, yy], 1))), 4)])
        fo.flush(); fn.flush()
        print("%s FOV %d: %d nuclei, %d polygons [%.0f s]" % (samp, fov, len(size) - 1, len(poly), time.time() - t0), flush=True)
    fo.close(); fn.close()


if __name__ == "__main__":
    main()
