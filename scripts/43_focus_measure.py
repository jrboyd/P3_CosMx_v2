"""Step 43, measure stage: image focus around every cell, from the full-resolution OME-TIFF.

    python scripts/43_focus_measure.py <OUT> fovs <task> <ntask>    # one array task
    python scripts/43_focus_measure.py <OUT> calib                   # gate-1 calibration

Reads <OUT>/cells.csv.gz (cell_id, samp, fov, X_px, Y_px; written by 43_script_focus.R select)
and <OUT>/fovs.csv (samp, fov, x0, x1, y0, y1: each FOV's cell bounding box in canvas px plus a
15 um margin). Each FOV is read ONCE per channel as one block, and the band images are computed
for the whole block, so every cell costs only an integral-image lookup.

THE MEASURE (numpy only; no scipy in the cosmx-img env). With box(I, r) a (2r+1)^2 mean filter:
    S0 = box(I, 1)   S1 = box(I, 4)   S2 = box(I, 12)        (0.12 um / px)
    N  = I  - S0     pixel-scale: mostly shot noise (the image is oversampled)
    F  = S0 - S1     fine band, ~0.1-0.5 um: chromatin texture, edges
    C  = S1 - S2     coarse band, ~0.5-1.5 um: nuclear-scale structure
Per window we write the mean of N^2, F^2, C^2 and of I. The analysis uses R = F2 / C2: defocus
removes fine structure before coarse, so R falls with blur, and any brightness scale or offset
cancels exactly. Under white noise of variance s2, E[N^2] = 8 s2 / 9, the noise in F2 is 8 s2 / 81
and in C2 s2 (1/81 - 1/625), which the analysis uses for a noise-corrected sensitivity version.

OUTPUT per task: cells_<task>.csv.gz (one row per cell: 20 um box centred on the centroid) and
tiles_<task>.csv.gz (25 um tiles on a global grid whose centre falls inside the FOV's cell box;
a tile near a seam is written by both FOVs with identical pixels -- the analysis de-duplicates).
calib: calib.csv -- 400 random cell windows (DNA), R at extra blur 0-3 and with doubled noise.
"""
import csv
import gzip
import os
import sys
import time

import numpy as np
import tifffile
import zarr

TIFF = "/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/{}.ome.tiff"
UM_PER_PX = 0.120280945
CH = {"Membrane": 2, "CD45": 3, "DNA": 4}      # positional: PanCK G Membrane CD45 DNA
HALF = int(round(10 / UM_PER_PX))               # cell window: 20 um box
TILE = int(round(25 / UM_PER_PX))               # tile grid: 25 um
MAX_BLANK = 0.05


def box(a, r):
    """(2r+1)^2 mean filter, reflect padding, via cumulative sums (separable)."""
    k = 2 * r + 1
    p = np.pad(a, r, mode="reflect").astype(np.float64)
    c = np.cumsum(p, axis=0)
    c = np.vstack([np.zeros((1, c.shape[1])), c])
    p = (c[k:] - c[:-k]) / k
    c = np.cumsum(p, axis=1)
    c = np.hstack([np.zeros((c.shape[0], 1)), c])
    return ((c[:, k:] - c[:, :-k]) / k).astype(np.float32)


def bands(img):
    s0 = box(img, 1)
    s1 = box(img, 4)
    n2 = (img - s0) ** 2
    f2 = (s0 - s1) ** 2
    del s0
    c2 = (s1 - box(img, 12)) ** 2
    return n2, f2, c2


def integral(a):
    ii = np.zeros((a.shape[0] + 1, a.shape[1] + 1), np.float64)
    np.cumsum(np.cumsum(a, axis=0, dtype=np.float64), axis=1, out=ii[1:, 1:])
    return ii


def win_mean(ii, y0, y1, x0, x1):
    s = ii[y1, x1] - ii[y0, x1] - ii[y1, x0] + ii[y0, x0]
    return s / ((y1 - y0) * (x1 - x0))


def read_csv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        return list(csv.DictReader(fh))


def run_fovs(out, task, ntask):
    fovs = [f for i, f in enumerate(read_csv(os.path.join(out, "fovs.csv"))) if i % ntask == task]
    keep = {(f["samp"], f["fov"]) for f in fovs}
    cells = {}
    for c in read_csv(os.path.join(out, "cells.csv.gz")):
        k = (c["samp"], c["fov"])
        if k in keep:
            cells.setdefault(k, []).append(c)
    cfields = ["cell_id", "blank"] + ["%s_%s" % (ch, m) for ch in CH for m in ("mean", "n2", "f2", "c2")]
    tfields = ["samp", "tx", "ty", "fov_read", "blank"] + ["%s_%s" % (ch, m) for ch in CH for m in ("mean", "n2", "f2", "c2")]
    fc = gzip.open(os.path.join(out, "cells_%03d.csv.gz" % task), "wt", newline="")
    ft = gzip.open(os.path.join(out, "tiles_%03d.csv.gz" % task), "wt", newline="")
    wc, wt = csv.DictWriter(fc, cfields), csv.DictWriter(ft, tfields)
    wc.writeheader()
    wt.writeheader()
    stores, t0 = {}, time.time()
    for j, f in enumerate(fovs):
        s = f["samp"]
        if s not in stores:
            tf = tifffile.TiffFile(TIFF.format(s))
            st = tf.series[0].aszarr()
            stores[s] = (tf, st, zarr.open(st, mode="r")["0"])
        z0 = stores[s][2]
        x0, x1, y0, y1 = (int(f[k]) for k in ("x0", "x1", "y0", "y1"))
        blk = np.asarray(z0[2:5, y0:y1, x0:x1])                       # Membrane, CD45, DNA
        blank = np.all(blk == 0, axis=0).astype(np.float32)
        ii_blank = integral(blank)
        H, W = blank.shape
        # cell windows
        cs = cells.get((s, f["fov"]), [])
        cx = np.array([int(round(float(c["X_px"]))) - x0 for c in cs], dtype=np.int64)
        cy = np.array([int(round(float(c["Y_px"]))) - y0 for c in cs], dtype=np.int64)
        ok = (cx - HALF >= 0) & (cy - HALF >= 0) & (cx + HALF < W) & (cy + HALF < H)
        cxa, cya = np.clip(cx, HALF, W - HALF - 1), np.clip(cy, HALF, H - HALF - 1)
        cw = (cya - HALF, cya + HALF + 1, cxa - HALF, cxa + HALF + 1)
        # tiles: global grid, centre inside the FOV's cell box (block minus the margin)
        m = int(f["margin"])
        gx = np.arange((x0 + m) // TILE, (x1 - m) // TILE + 1) * TILE
        gy = np.arange((y0 + m) // TILE, (y1 - m) // TILE + 1) * TILE
        GX, GY = np.meshgrid(gx, gy)
        GX, GY = GX.ravel() - x0, GY.ravel() - y0
        tin = (GX >= 0) & (GY >= 0) & (GX + TILE <= W) & (GY + TILE <= H)
        GX, GY = GX[tin], GY[tin]
        tw = (GY, GY + TILE, GX, GX + TILE)
        cres = {"blank": win_mean(ii_blank, *cw)}
        tres = {"blank": win_mean(ii_blank, *tw)}
        for ci, ch in enumerate(CH):
            img = blk[ci].astype(np.float32)
            for nm, arr in zip(("mean", "n2", "f2", "c2"), (img,) + bands(img)):
                ii = integral(arr)
                cres["%s_%s" % (ch, nm)] = win_mean(ii, *cw)
                tres["%s_%s" % (ch, nm)] = win_mean(ii, *tw)
                del ii
        for i, c in enumerate(cs):
            if not ok[i]:
                continue
            row = {"cell_id": c["cell_id"]}
            row.update({k: "%.5g" % v[i] for k, v in cres.items()})
            wc.writerow(row)
        for i in range(len(GX)):
            row = {"samp": s, "tx": int(GX[i] + x0), "ty": int(GY[i] + y0), "fov_read": f["fov"]}
            row.update({k: "%.5g" % v[i] for k, v in tres.items()})
            wt.writerow(row)
        print("  %s fov %s: %d cells (%d off-block), %d tiles  [%d/%d, %.0f s]"
              % (s, f["fov"], len(cs), int((~ok).sum()), len(GX), j + 1, len(fovs), time.time() - t0), flush=True)
    for tf, st, _ in stores.values():
        st.close()
        tf.close()
    fc.close()
    ft.close()


def run_calib(out, n=400, seed=43):
    """Gate 1: R must fall with added blur; doubling the noise must move it less than blur does."""
    rng = np.random.default_rng(seed)
    cells = read_csv(os.path.join(out, "cells.csv.gz"))
    pick = [cells[i] for i in rng.choice(len(cells), size=min(n, len(cells)), replace=False)]
    P = HALF + 40                                                   # room for the filters
    rows = []
    for s in sorted({c["samp"] for c in pick}):
        with tifffile.TiffFile(TIFF.format(s)) as tf:
            st = tf.series[0].aszarr()
            z0 = zarr.open(st, mode="r")["0"]
            _, H, W = z0.shape
            for c in (c for c in pick if c["samp"] == s):
                x, y = int(round(float(c["X_px"]))), int(round(float(c["Y_px"])))
                if x - P < 0 or y - P < 0 or x + P >= W or y + P >= H:
                    continue
                img = np.asarray(z0[CH["DNA"], y - P:y + P + 1, x - P:x + P + 1]).astype(np.float32)
                if (img == 0).mean() > MAX_BLANK:
                    continue
                inner = (slice(40, -40), slice(40, -40))
                n2, f2, c2 = (a[inner].mean() for a in bands(img))
                sig = np.sqrt(9 / 8 * n2)
                row = {"cell_id": c["cell_id"], "samp": s, "mean": img[inner].mean(), "sigma": sig}
                b = img
                for lev in range(4):                                # extra blur: lev passes of box r=1
                    if lev:
                        b = box(b, 1)
                    _, f, cc = (a[inner].mean() for a in bands(b))
                    row["R_blur%d" % lev] = f / cc
                noisy = img + rng.normal(0, sig, img.shape).astype(np.float32)
                _, f, cc = (a[inner].mean() for a in bands(noisy))
                row["R_noise2x"] = f / cc
                rows.append(row)
            st.close()
    keys = list(rows[0].keys())
    with open(os.path.join(out, "calib.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, keys)
        wr.writeheader()
        wr.writerows({k: ("%.6g" % v if isinstance(v, (float, np.floating)) else v) for k, v in r.items()} for r in rows)
    print("calib: %d windows -> %s/calib.csv" % (len(rows), out), flush=True)


if __name__ == "__main__":
    out, mode = sys.argv[1], sys.argv[2]
    if mode == "calib":
        run_calib(out)
    else:
        run_fovs(out, int(sys.argv[3]), int(sys.argv[4]))
