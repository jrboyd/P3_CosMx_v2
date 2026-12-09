"""Step 49, census stage (Cellpose, GPU): segment every nucleus in EVERY FOV of both slides from the DNA
channel, measure it, and record which vendor polygon it falls in. RNA-independent: the lymphocyte rule is
calibrated and applied in 49_script_t_census.R (census mode). Same Cellpose settings as step 45 (DNA 2x
downsampled to 0.24 um/px, default cpsam model, labels upsampled nearest), so step-45 masks and these agree.

Per nucleus: px, area_um2, solidity (area / convex hull), elong (major / minor axis from second moments),
dna_rel (mean DNA / median of the FOV's nuclei), centroid in FOV-local px (x_local = 4255 - image x).
Writes (to <OUT>):
  masks/<samp>_<fov>.npz     full-resolution nucleus labels (kept for H&E registration later)
  overlap_<task>.csv         samp, fov, cell_ID, nuc, px
  nuclei_<task>.csv          samp, fov, nuc, px, area_um2, solidity, elong, dna_rel, x_local, y_local

    python scripts/49_nuclei_census.py <OUT> <task> <ntask>     (FOVs from <OUT>/fov_list.csv; run from the
                                                                 data folder; polygons from <OUT>/polygons)
"""
import csv
import importlib.util
import os
import sys
import time
from collections import defaultdict

import numpy as np
import tifffile
import zarr
from scipy import ndimage

OUT, TASK, NTASK = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
TIFF = "/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/{}.ome.tiff"
FOV_PX, DNA, DS, UM = 4256, 4, 2, 0.120280945
_spec = importlib.util.spec_from_file_location("s45", os.path.join(os.path.dirname(os.path.abspath(__file__)), "45_nuclei_cellpose.py"))
s45 = importlib.util.module_from_spec(_spec)
sys.argv, _argv = [sys.argv[0], OUT, "0", "1"], sys.argv   # 45's module reads argv at import
_spec.loader.exec_module(s45)
sys.argv = _argv


def main():
    with open(os.path.join(OUT, "fov_list.csv"), newline="") as fh:
        fovs = [r for r in csv.DictReader(fh) if int(r["task"]) % NTASK == TASK]
    from cellpose import models
    import torch
    model = models.CellposeModel(gpu=torch.cuda.is_available())
    print("gpu %s, %d FOVs" % (torch.cuda.is_available(), len(fovs)), flush=True)
    os.makedirs(os.path.join(OUT, "masks"), exist_ok=True)
    fo = open(os.path.join(OUT, "overlap_%03d.csv" % TASK), "w", newline=""); wo = csv.writer(fo)
    wo.writerow(["samp", "fov", "cell_ID", "nuc", "px"])
    fn = open(os.path.join(OUT, "nuclei_%03d.csv" % TASK), "w", newline=""); wn = csv.writer(fn)
    wn.writerow(["samp", "fov", "nuc", "px", "area_um2", "solidity", "elong", "dna_rel", "x_local", "y_local"])
    t0 = time.time()
    for f in fovs:
        samp, fov, X0, Y0 = f["samp"], int(f["fov"]), int(float(f["x0"])), int(float(f["y0"]))
        with tifffile.TiffFile(TIFF.format(samp)) as tf:
            z0 = zarr.open(tf.series[0].aszarr(), mode="r")["0"]
            _, H, W = z0.shape
            ys, ye, xs, xe = max(Y0, 0), min(Y0 + FOV_PX, H), max(X0, 0), min(X0 + FOV_PX, W)
            dna = np.zeros((FOV_PX, FOV_PX), np.float32)
            if ye > ys and xe > xs:
                dna[ys - Y0:ye - Y0, xs - X0:xe - X0] = np.asarray(z0[DNA, ys:ye, xs:xe]).astype(np.float32)
        if (dna == 0).mean() > 0.5:
            print("%s %d blank -- skipped" % (samp, fov), flush=True); continue
        small = dna.reshape(FOV_PX // DS, DS, FOV_PX // DS, DS).mean(axis=(1, 3))
        L = np.asarray(model.eval(small)[0]).astype(np.uint32).repeat(DS, 0).repeat(DS, 1)
        np.savez_compressed(os.path.join(OUT, "masks", "%s_%d.npz" % (samp, fov)), labels=L)
        lab = np.zeros((FOV_PX, FOV_PX), np.uint32)
        pp = os.path.join(OUT, "polygons", "%s_%d.csv" % (samp, fov))
        if os.path.exists(pp):
            poly = defaultdict(list)
            with open(pp, newline="") as fh:
                for r in csv.reader(fh):
                    poly[int(r[1])].append((FOV_PX - 1 - float(r[2]), float(r[3])))
            for cid, pts in poly.items():
                P = np.array(pts); s45.rasterise_into(lab, P[:, 0], P[:, 1], cid)
        else:
            print("%s %d: no polygon file" % (samp, fov), flush=True)
        k = (lab > 0) & (L > 0)
        key, cnt = np.unique(lab[k].astype(np.uint64) * np.uint64(1 << 32) + L[k].astype(np.uint64), return_counts=True)
        for kk, cc in zip(key, cnt):
            wo.writerow([samp, fov, int(kk >> np.uint64(32)), int(kk & np.uint64(0xFFFFFFFF)), int(cc)])
        n = int(L.max())
        if n == 0:
            continue
        idx = np.arange(1, n + 1)
        size = np.bincount(L.ravel(), minlength=n + 1)
        dmean = ndimage.mean(dna, L, idx)
        med = np.median(dmean[size[1:] > 0])
        for i, sl in enumerate(ndimage.find_objects(L), start=1):
            if sl is None:
                continue
            yy, xx = np.nonzero(L[sl] == i)
            pts = np.stack([xx, yy], 1)
            sol = size[i] / s45.hull_area(pts)
            if len(xx) > 2:
                ev = np.sort(np.linalg.eigvalsh(np.cov(pts.T.astype(float))))
                el = float(np.sqrt(ev[1] / ev[0])) if ev[0] > 0 else 99.0
            else:
                el = 99.0
            cy, cx = yy.mean() + sl[0].start, xx.mean() + sl[1].start
            wn.writerow([samp, fov, i, int(size[i]), round(size[i] * UM * UM, 2), round(float(sol), 4), round(el, 3),
                         round(float(dmean[i - 1] / med), 4), round(FOV_PX - 1 - cx, 1), round(cy, 1)])
        fo.flush(); fn.flush()
        print("%s FOV %d: %d nuclei [%.0f s]" % (samp, fov, n, time.time() - t0), flush=True)
    fo.close(); fn.close()


if __name__ == "__main__":
    main()
