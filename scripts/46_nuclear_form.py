"""Step 46, stage 1: nuclear FORM of every Cellpose nucleus in the step-45 IB1 FOVs.

Step 44 measured lobation as DNA maxima inside a threshold mask, and its contact sheet showed those
"lobes" were texture inside one nucleus, plus slivers between neighbours. Step 45 gave field-independent
nuclei (Cellpose) and whole-cell units. This stage measures every nucleus once; the R stage joins them to
units (46_script_nuclear_form.R).

Per nucleus (mask from output/45_hrs_units/masks, made at 0.24 um/px and upsampled, so outlines are blocky
at ~0.25 um; every shape threshold below is >= 0.5 um):
  area_um2, perim_um (contour simplified at 1.5 px), form = 4 pi A / P^2, solidity (A / convex hull), major_um, minor_um
  n_indent   convexity defects deeper than 1.0 um (a kidney has 1, a bilobed waist 2)
  n_lobes    max over levels t >= 1.0 um of the number of components of {distance transform >= t}
             whose own peak is >= t + 0.5 um and area >= 2 um^2 (a body separated by a waist; a bump
             or a texture maximum does not count). 0 if the nucleus is thinner than 1.5 um.
  chromatin, on the DNA channel (full resolution):
  dna_mean   mean DNA in the mask; dna_rel = dna_mean / median dna_mean of all nuclei in the FOV
  dna_cv     SD / mean in the mask interior (mask eroded 0.5 um)
  clear_frac share of interior pixels below 0.5 x the nucleus median (vesicular chromatin / nucleoli)
  n_dark     dark interior holes (below 0.5 x median, >= 0.5 um^2): nucleoli-like
Writes <OUT>/form_<task>.csv.   python scripts/46_nuclear_form.py <OUT> <task> <ntask>
"""
import csv
import os
import sys
import time

import cv2
import numpy as np
import tifffile
import zarr
from scipy import ndimage

OUT, TASK, NTASK = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
S45 = "output/45_hrs_units"
TIFF = "/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/{}.ome.tiff"
FOV_PX, DNA, UM = 4256, 4, 0.120280945
PAD = 4


def lobes(m):
    dt = ndimage.distance_transform_edt(m) * UM
    if dt.max() < 1.5:
        return 0
    best = 1
    for t in np.arange(1.0, dt.max() - 0.5 + 1e-9, 0.25):
        lab, n = ndimage.label(dt >= t)
        if n < 2:
            continue
        idx = np.arange(1, n + 1)
        pk = ndimage.maximum(dt, lab, idx)
        ar = ndimage.sum(m, lab, idx) * UM * UM
        best = max(best, int(np.sum((pk >= t + 0.5) & (ar >= 2.0))))
    return best


def shape(m):
    cs, _ = cv2.findContours(m.astype(np.uint8), cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    c = max(cs, key=cv2.contourArea)
    A = float(m.sum()) * UM * UM
    P = cv2.arcLength(cv2.approxPolyDP(c, 1.5, True), True) * UM   # 1.5 px: undoes the 2x-upsample staircase (disk form 0.76 -> ~1.0)
    hull = cv2.convexHull(c)
    ha = cv2.contourArea(hull) * UM * UM
    n_indent = 0
    if len(c) >= 5:
        hi = cv2.convexHull(c, returnPoints=False)
        try:
            d = cv2.convexityDefects(c, np.sort(hi, axis=0))
        except cv2.error:
            d = None
        if d is not None:
            n_indent = int(np.sum(d.reshape(-1, 4)[:, 3] / 256.0 * UM >= 1.0))
    mo = cv2.moments(m.astype(np.uint8), binaryImage=True)
    cov = np.array([[mo["mu20"], mo["mu11"]], [mo["mu11"], mo["mu02"]]]) / max(mo["m00"], 1)
    ev = np.sort(np.linalg.eigvalsh(cov))[::-1].clip(min=0)
    return dict(area_um2=A, perim_um=P, form=4 * np.pi * A / P ** 2 if P > 0 else np.nan,
                solidity=A / ha if ha > 0 else np.nan, major_um=4 * np.sqrt(ev[0]) * UM,
                minor_um=4 * np.sqrt(ev[1]) * UM, n_indent=n_indent)


def chromatin(m, img):
    v = img[m]
    er = ndimage.binary_erosion(m, iterations=4)
    iv = img[er] if er.sum() >= 20 else v
    med = np.median(v)
    dark = er & (img < 0.5 * med)
    lab, n = ndimage.label(dark)
    n_dark = int(np.sum(np.bincount(lab.ravel())[1:] * UM * UM >= 0.5)) if n else 0
    return dict(dna_mean=float(v.mean()), dna_cv=float(iv.std() / iv.mean()) if iv.mean() > 0 else np.nan,
                clear_frac=float(np.mean(iv < 0.5 * med)), n_dark=n_dark)


def main():
    with open(os.path.join(S45, "fov_list.csv"), newline="") as fh:
        fovs = [r for r in csv.DictReader(fh) if int(r["task"]) % NTASK == TASK]
    cols = ["fov", "nuc", "area_um2", "perim_um", "form", "solidity", "major_um", "minor_um", "n_indent",
            "n_lobes", "dna_mean", "dna_rel", "dna_cv", "clear_frac", "n_dark"]
    fo = open(os.path.join(OUT, "form_%03d.csv" % TASK), "w", newline="")
    w = csv.DictWriter(fo, fieldnames=cols); w.writeheader()
    t0 = time.time()
    for f in fovs:
        samp, fov, X0, Y0 = f["samp"], int(f["fov"]), int(float(f["x0"])), int(float(f["y0"]))
        mp = os.path.join(S45, "masks", "%s_%d.npz" % (samp, fov))
        if not os.path.exists(mp):
            continue
        L = np.load(mp)["labels"]
        with tifffile.TiffFile(TIFF.format(samp)) as tf:
            z0 = zarr.open(tf.series[0].aszarr(), mode="r")["0"]
            _, H, W = z0.shape
            ys, ye, xs, xe = max(Y0, 0), min(Y0 + FOV_PX, H), max(X0, 0), min(X0 + FOV_PX, W)
            img = np.zeros((FOV_PX, FOV_PX), np.float32)
            img[ys - Y0:ye - Y0, xs - X0:xe - X0] = np.asarray(z0[DNA, ys:ye, xs:xe]).astype(np.float32)
        rows = []
        for i, sl in enumerate(ndimage.find_objects(L), start=1):
            if sl is None:
                continue
            y0, y1 = max(sl[0].start - PAD, 0), min(sl[0].stop + PAD, FOV_PX)
            x0, x1 = max(sl[1].start - PAD, 0), min(sl[1].stop + PAD, FOV_PX)
            m = L[y0:y1, x0:x1] == i
            if m.sum() < 20:
                continue
            r = dict(fov=fov, nuc=i, n_lobes=lobes(m))
            r.update(shape(m)); r.update(chromatin(m, img[y0:y1, x0:x1]))
            rows.append(r)
        med = np.median([r["dna_mean"] for r in rows]) if rows else np.nan
        for r in rows:
            r["dna_rel"] = r["dna_mean"] / med
            w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
        fo.flush()
        print("%s FOV %d: %d nuclei [%.0f s]" % (samp, fov, len(rows), time.time() - t0), flush=True)
    fo.close()


if __name__ == "__main__":
    main()
