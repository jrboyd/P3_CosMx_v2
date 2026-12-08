"""Step 48 (tier 2), segmentation stage: regrow each unit at the pixel level and count every transcript
inside it. Design and tests: 48_script_pixel_units.R header. Cellpose env (numpy, scipy, tifffile, zarr).

Per unit (window +-22 um around its main Cellpose nucleus, image px = 4255 - x_local, y_local):
  P   vendor polygon (step-35 vertices, rasterised even-odd)      B  tier-1 rule-B members (seeds)
  M   watershed (scipy watershed_ift) on the Membrane channel (index 2, gaussian sigma 0.5 um),
      markers = every Cellpose nucleus in the window; the unit's nucleus may claim pixels <= CAP_SEED um
      from itself, others <= CAP_OTHER um; pixels beyond both caps are a background marker. Then opened by a
      0.5 um disk (watershed_ift spurs) and reduced to the component(s) touching the nucleus.
  MC  M where the CCL17+CCL22 molecule density (sigma 1.5 um) >= 25% of its maximum inside M, plus
      1.5 um around the nucleus (seeds).
  N   the nucleus grown isotropically (distance order, other nuclei excluded) to M's area.
Counted: all transcripts in the mask -- vendor-assigned to the unit, to another cell, or unassigned
(cell_ID 0); negative probes counted separately (background); SystemControl probes dropped.
Ring: 0-3 um annulus outside the mask.
Writes <OUT>/counts_<task>.csv.gz (unit, variant, gene, count) and <OUT>/stats_<task>.csv.
    python scripts/48_pixel_units.py <OUT> <task> <ntask>       (tx from output/48_pixel_units/tx)
"""
import csv
import gzip
import os
import sys
import time
from collections import defaultdict

import numpy as np
import tifffile
import zarr
from scipy import ndimage

OUT, TASK, NTASK = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
TXD = "output/48_pixel_units/tx"
S45, POLY = "output/45_hrs_units", "output/35_giant_cells/polygons"
TIFF = "/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/IB1.ome.tiff"
FOV_PX, MEMB, UM = 4256, 2, 0.120280945
HALF = int(round(22 / UM)); CAP_SEED, CAP_OTHER, RING, NUC_PAD = 10.0, 4.0, 3.0, 1.5
_r = int(round(0.5 / UM)); _g = np.mgrid[-_r:_r + 1, -_r:_r + 1]; DISK = (_g ** 2).sum(0) <= _r * _r
QA = int(os.environ.get("QA48", "0"))  # >0: also save window + masks of the first QA units to <OUT>/qa/ (outline check)
HRS_G = {"IL13", "BATF3", "TNFRSF8", "IRF4", "LTA"}; CHEMO = {"CCL17", "CCL22"}


def rasterise(shape, px, py):
    x0, x1 = max(int(np.floor(px.min())), 0), min(int(np.ceil(px.max())) + 1, shape[1])
    y0, y1 = max(int(np.floor(py.min())), 0), min(int(np.ceil(py.max())) + 1, shape[0])
    out = np.zeros(shape, bool)
    if x1 <= x0 or y1 <= y0:
        return out
    yy, xx = np.mgrid[y0:y1, x0:x1]
    ins = np.zeros(yy.shape, bool); n = len(px)
    for i in range(n):
        xa, ya, xb, yb = px[i], py[i], px[(i + 1) % n], py[(i + 1) % n]
        if ya == yb:
            continue
        ins ^= ((yy >= min(ya, yb)) & (yy < max(ya, yb))) & (xx < xa + (yy - ya) * (xb - xa) / (yb - ya))
    out[y0:y1, x0:x1] = ins
    return out


def read_rows(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt", newline="") as fh:
        return list(csv.DictReader(fh))


def main():
    units = [u for u in read_rows(os.path.join(OUT, "units.csv")) if int(u["task"]) % NTASK == TASK]
    fl = {int(r["fov"]): r for r in read_rows(os.path.join(S45, "fov_list.csv"))}
    byf = defaultdict(list)
    for u in units:
        byf[int(u["fov"])].append(u)
    fc = gzip.open(os.path.join(OUT, "counts_%03d.csv.gz" % TASK), "wt", newline=""); wc = csv.writer(fc)
    wc.writerow(["unit", "variant", "gene", "count"])
    fs = open(os.path.join(OUT, "stats_%03d.csv" % TASK), "w", newline=""); ws_ = csv.writer(fs)
    ws_.writerow(["unit", "variant", "area_um2", "n_tx", "n_neg", "n_unassigned", "n_other", "n_nuc_tx", "ring_n", "ring_hrs", "clipped"])
    t0 = time.time(); nqa = 0
    if QA:
        os.makedirs(os.path.join(OUT, "qa"), exist_ok=True)
    with tifffile.TiffFile(TIFF) as tf:
        z0 = zarr.open(tf.series[0].aszarr(), mode="r")["0"]
        _, H, W = z0.shape
        for fov, us in sorted(byf.items()):
            L = np.load(os.path.join(S45, "masks", "IB1_%d.npz" % fov))["labels"]
            X0, Y0 = int(float(fl[fov]["x0"])), int(float(fl[fov]["y0"]))
            ys, ye, xs, xe = max(Y0, 0), min(Y0 + FOV_PX, H), max(X0, 0), min(X0 + FOV_PX, W)
            mem = np.zeros((FOV_PX, FOV_PX), np.float32)
            mem[ys - Y0:ye - Y0, xs - X0:xe - X0] = np.asarray(z0[MEMB, ys:ye, xs:xe]).astype(np.float32)
            tp = os.path.join(TXD, "fov_%d.csv" % fov)
            if not os.path.exists(tp):
                print("FOV %d: no transcripts extracted -- skipped" % fov, flush=True); continue
            cid, tx, ty, gene = [], [], [], []
            with open(tp, newline="") as fh:
                for r in csv.reader(fh):
                    cid.append(int(r[0])); tx.append(FOV_PX - 1 - float(r[1])); ty.append(float(r[2])); gene.append(r[3])
            cid = np.array(cid); txi = np.rint(np.array(tx)).astype(int); tyi = np.rint(np.array(ty)).astype(int); gene = np.array(gene)
            isneg = np.char.startswith(gene, "Negative"); issys = np.char.startswith(gene, "SystemControl")
            ischemo = np.isin(gene, list(CHEMO)); ishrs = np.isin(gene, list(HRS_G))
            poly = defaultdict(list)
            with open(os.path.join(POLY, "IB1_%d.csv" % fov), newline="") as fh:
                for r in csv.reader(fh):
                    poly[int(r[1])].append((FOV_PX - 1 - float(r[2]), float(r[3])))
            for u in us:
                nuc = int(float(u["nuc"]))
                yy, xx = np.nonzero(L == nuc)
                if not len(yy):
                    continue
                cx, cy = int(xx.mean()), int(yy.mean())
                x0, y0 = max(cx - HALF, 0), max(cy - HALF, 0); x1, y1 = min(cx + HALF + 1, FOV_PX), min(cy + HALF + 1, FOV_PX)
                Lw = L[y0:y1, x0:x1]; shp = Lw.shape
                own = Lw == nuc; other = (Lw > 0) & ~own
                d_seed = ndimage.distance_transform_edt(~own) * UM
                d_oth = ndimage.distance_transform_edt(~other) * UM if other.any() else np.full(shp, np.inf)
                m = ndimage.gaussian_filter(mem[y0:y1, x0:x1], 0.5 / UM)
                lo, hi = np.percentile(m, [1, 99])
                img = (np.clip((m - lo) / max(hi - lo, 1e-6), 0, 1) * 65535).astype(np.uint16)
                mk = np.zeros(shp, np.int32)
                lab_o, n_o = ndimage.label(other)
                mk[other] = lab_o[other] + 1
                mk[own] = 1
                bgm = (d_seed > CAP_SEED) & (d_oth > CAP_OTHER)
                mk[bgm & (mk == 0)] = n_o + 2
                wsh = ndimage.watershed_ift(img, mk)
                M = (wsh == 1) & (d_seed <= CAP_SEED)
                # watershed_ift leaves 1-5 px spurs along plateaus and cap edges: open by 0.5 um, keep what touches the nucleus
                M = ndimage.binary_opening(M, structure=DISK) | own
                lab_m, _ = ndimage.label(M)
                M = np.isin(lab_m, np.unique(lab_m[own]))
                sel = (txi >= x0) & (txi < x1) & (tyi >= y0) & (tyi < y1) & ~issys
                wx, wy = txi[sel] - x0, tyi[sel] - y0
                wg, wc_, wneg, wchem, whrs = gene[sel], cid[sel], isneg[sel], ischemo[sel], ishrs[sel]
                masks = {"M": M}
                members = {int(c) for c in u["members"].split(";")}
                focal = int(u["focal"])
                masks["P"] = rasterise(shp, np.array([p[0] for p in poly[focal]]) - x0, np.array([p[1] for p in poly[focal]]) - y0) if focal in poly else np.zeros(shp, bool)
                if u["kind"] == "seed":
                    B = np.zeros(shp, bool)
                    for c in members:
                        if c in poly:
                            B |= rasterise(shp, np.array([p[0] for p in poly[c]]) - x0, np.array([p[1] for p in poly[c]]) - y0)
                    masks["B"] = B
                    K = np.zeros(shp, np.float32)
                    if wchem.any():
                        np.add.at(K, (wy[wchem], wx[wchem]), 1.0)
                        K = ndimage.gaussian_filter(K, 1.5 / UM)
                    kmax = K[M].max() if M.any() else 0
                    core = d_seed <= NUC_PAD
                    masks["MC"] = M & ((K >= 0.25 * kmax) | core) if kmax > 0 else M & core
                cand = ~other
                order = np.argsort(np.where(cand, d_seed, np.inf), axis=None, kind="stable")
                N = np.zeros(shp, bool); N.flat[order[:int(M.sum())]] = True
                masks["N"] = N & cand
                if u["kind"] != "seed":
                    members = {focal}
                if nqa < QA:
                    np.savez_compressed(os.path.join(OUT, "qa", "%s.npz" % u["unit"].replace("|", "_").replace(":", "_")), img=img, own=own, other=other,
                                        chem=np.stack([wx[wchem], wy[wchem]]), **{k: v for k, v in masks.items()})
                    nqa += 1
                for v, mk_ in masks.items():
                    inm = mk_[wy, wx]
                    real = inm & ~wneg
                    g, c = np.unique(wg[real], return_counts=True)
                    for gg, cc in zip(g, c):
                        wc.writerow([u["unit"], v, gg, int(cc)])
                    ring = (ndimage.distance_transform_edt(~mk_) * UM <= RING) & ~mk_
                    inr = ring[wy, wx] & ~wneg & ~wchem
                    edge = mk_[0, :].any() or mk_[-1, :].any() or mk_[:, 0].any() or mk_[:, -1].any()
                    ws_.writerow([u["unit"], v, round(float(mk_.sum()) * UM * UM, 2), int(real.sum()), int((inm & wneg).sum()),
                                  int((real & (wc_ == 0)).sum()), int((real & (wc_ != 0) & ~np.isin(wc_, list(members))).sum()),
                                  int((real & own[wy, wx]).sum()), int(inr.sum()), int((inr & whrs).sum()), int(edge)])
            fc.flush(); fs.flush()
            print("FOV %d: %d units [%.0f s]" % (fov, len(us), time.time() - t0), flush=True)
    fc.close(); fs.close()


if __name__ == "__main__":
    main()
