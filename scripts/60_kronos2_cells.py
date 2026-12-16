"""Step 60: KRONOS2 (marker-aware DINOv2 ViT-B/16, MahmoodLab) cell embeddings from the CosMx section's OWN
morphology images (IB1) -- the same section as the RNA, so no serial-section gap and no registration error (the
limit that sank step 58). Cellpose env, CPU.

    python 60_kronos2_cells.py crops   <OUT> <SCRATCH60>     (~8 GB; then 60_kronos2_embed.py on a GPU)
    python 60_kronos2_cells.py analyse <OUT> <SCRATCH60>

Channels -> KRONOS2 pretraining markers (all four are "pretraining = yes" in its marker_metadata.csv):
  DNA -> DAPI, CD45 -> CD45, PanCK -> CYTOKERATIN, Membrane (CD298/B2M; CD298 = ATP1B3, a Na/K-ATPase subunit)
  -> NAKATP_B2M. Channel G (stain unknown) is not used.
Geometry: stitched OME-TIFF pyramid level 1 (0.2406 um/px); a 98 px crop centred on the cell, resized to 64 px
(0.368 um/px, KRONOS2's 0.37), i.e. a 23.6 um box -- CORAL's cell mode (`--mode cell --patch-size 64`).
Cell centres: step-16 slide mm -> canvas px by the affine fitted on step-29 sources (as step 58).

crops: S60_N non-defect cells per lineage (step-16 `lineage`; default 1000). Per cell: the centred crop, and four
  CONTEXT crops centred 50 um away (+-x, +-y; each covers ~38-62 um from the cell). Crops are cut from blocks read
  once (2048 px at level 1). Channel tissue statistics (on the 0-1 dtype scale, pyramid level 3, DNA > its 60th
  percentile) go to channel_stats.json for the embed stage's "matched" scaling.
analyse: positive control before anything else. Can the embedding tell a CosMx cell's RNA lineage (vs B)?
  Block-CV (1 mm) ridge logistic on 32 PCs, for: the cell embedding; the context embedding (mean of the four);
  and a trivial baseline, the four stain means in the centre 8 um disc and over the crop. The cell embedding must
  beat BOTH the context and the stain means for anything cell-scale to be claimed; CD45 and PanCK read lineage
  directly, so lymphoid-vs-stroma contrasts are partly circular -- T vs B, PC vs B and myeloid vs B are the
  informative ones. Two scalings (embed stage): "native" (dtype max, KRONOS2's own) and "matched" (each channel
  z-scored by our tissue mean/SD, i.e. mapped onto the pretraining marker's mean/SD).
Writes cells.csv.gz, crop index, channel_stats.json, lineage_control.csv, qa/mean_crops.png, verdict.txt.
"""
import csv
import gzip
import json
import os
import sys
import time

import numpy as np
from PIL import Image
from scipy import stats

MODE, OUT, S60 = sys.argv[1], sys.argv[2], sys.argv[3]
DATA = "/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2"
TIFF = "/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/{}.ome.tiff"
SAMP = "IB1"
UM = 0.120280945                       # canvas L0 um / px
LEVEL, UM_L = 1, 2 * 0.120280945       # pyramid level used
CROP_L, PX = 98, 64                    # level-1 crop -> resized px
CH_IDX = [4, 3, 0, 2]                  # DNA, CD45, PanCK, Membrane in the OME-TIFF (C order: PanCK, G, Membrane, CD45, DNA)
CH_NAMES = ["DAPI", "CD45", "CYTOKERATIN", "NAKATP_B2M"]
CH_LABEL = ["DNA", "CD45", "PanCK", "Membrane"]
OFF_UM = 50.0
OFFSETS = [(0, 0), (OFF_UM, 0), (-OFF_UM, 0), (0, OFF_UM), (0, -OFF_UM)]
LINEAGES = ["B", "T", "myeloid", "fibro", "endo", "PC", "NK"]
N_PER = int(os.environ.get("S60_N", "1000"))
SEED, BLOCK_UM, NPC = 60, 1000.0, 32
BLK = 2048
LOG = []
os.makedirs(os.path.join(OUT, "qa"), exist_ok=True); os.makedirs(S60, exist_ok=True)


def say(s):
    s = time.strftime("%H:%M:%S ") + s; print(s, flush=True); LOG.append(s)


def write(path, rows):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)


# ------------------------------------------------------------------------------------------------ crops
def cells():
    src = {}
    for r in csv.DictReader(gzip.open(DATA + "/output/29_bright_cells/source_cells.csv.gz", "rt")):
        if r["samp"] == SAMP:
            src[r["cell_id"]] = (float(r["X_px"]), float(r["Y_px"]))
    cid, cmm, clin, cdef, J = [], [], [], [], []
    for r in csv.DictReader(gzip.open(DATA + "/output/16_regions/cells_meta_all.csv.gz", "rt")):
        if r["samp"] != SAMP:
            continue
        xm, ym = float(r["x_slide_mm"]), float(r["y_slide_mm"])
        cid.append(r["cell_id"]); cmm.append((xm, ym)); clin.append(r["lineage"]); cdef.append(r["is_defect"] == "TRUE")
        if r["cell_id"] in src:
            J.append((xm, ym, *src[r["cell_id"]]))
    J = np.array(J); cmm = np.array(cmm)
    A = np.linalg.lstsq(np.c_[J[:, :2], np.ones(len(J))], J[:, 2:], rcond=None)[0]
    res = float(np.median(np.hypot(*(np.c_[J[:, :2], np.ones(len(J))] @ A - J[:, 2:]).T)))
    assert res < 1, res
    return np.array(cid), np.c_[cmm, np.ones(len(cmm))] @ A, np.array(clin), np.array(cdef), res


def do_crops():
    import tifffile
    import zarr
    rng = np.random.default_rng(SEED)
    cid, cxy, clin, cdef, res = cells()
    say("IB1 cells %d; mm -> canvas affine residual %.3f px" % (len(cid), res))
    sel = np.concatenate([rng.choice(np.where((clin == L) & ~cdef)[0], min(N_PER, ((clin == L) & ~cdef).sum()), replace=False)
                          for L in LINEAGES])
    say("cells: %s" % ", ".join("%s %d" % (L, (clin[sel] == L).sum()) for L in LINEAGES))
    tf = tifffile.TiffFile(TIFF.format(SAMP))
    z = zarr.open(tf.series[0].aszarr(), mode="r")
    # channel tissue stats on level 3
    a = np.asarray(z["3"]).astype(np.float32) / 65535
    t = a[4] > np.percentile(a[4], 60)
    cs = {n: dict(mean=float(a[c][t].mean()), sd=float(a[c][t].std())) for n, c in zip(CH_NAMES, CH_IDX)}
    json.dump(cs, open(os.path.join(OUT, "channel_stats.json"), "w"), indent=1)
    for n, l in zip(CH_NAMES, CH_LABEL):
        say("channel %-9s (%-11s) tissue mean %.4f sd %.4f" % (l, n, cs[n]["mean"], cs[n]["sd"]))
    del a, t
    zl = z[str(LEVEL)]; H, W = zl.shape[1:]
    # crop centres at level 1 (x = col, y = row)
    P = []
    for j, i in enumerate(sel):
        for o, (dx, dy) in enumerate(OFFSETS):
            P.append((j, o, cxy[i, 0] / 2 + dx / UM_L, cxy[i, 1] / 2 + dy / UM_L))
    P = np.array(P)
    n = len(P)
    mm = np.lib.format.open_memmap(os.path.join(S60, "crops.npy"), mode="w+", dtype=np.uint16, shape=(n, 4, PX, PX))
    valid = np.zeros(n, bool)
    h = CROP_L // 2
    bx, by = (P[:, 2] // BLK).astype(int), (P[:, 3] // BLK).astype(int)
    keys = np.unique(bx * 100000 + by)
    say("crops %d in %d blocks" % (n, len(keys)))
    t0 = time.time()
    for kk, key in enumerate(keys):
        m = np.where(bx * 100000 + by == key)[0]
        X0, Y0 = int(key // 100000) * BLK - h - 2, int(key % 100000) * BLK - h - 2
        x0, y0, x1, y1 = max(X0, 0), max(Y0, 0), min(X0 + BLK + CROP_L + 4, W), min(Y0 + BLK + CROP_L + 4, H)
        blk = np.stack([np.asarray(zl[c, y0:y1, x0:x1]) for c in CH_IDX])
        for r in m:
            cx, cy = int(round(P[r, 2])) - h - x0, int(round(P[r, 3])) - h - y0
            if cx < 0 or cy < 0 or cx + CROP_L > blk.shape[2] or cy + CROP_L > blk.shape[1]:
                continue
            c = blk[:, cy:cy + CROP_L, cx:cx + CROP_L].astype(np.float32)
            mm[r] = np.stack([np.asarray(Image.fromarray(ch).resize((PX, PX), Image.BILINEAR)) for ch in c]).round().clip(0, 65535)
            valid[r] = True
        if kk % 100 == 0:
            say("  block %d / %d (%.0f s)" % (kk, len(keys), time.time() - t0))
    mm.flush()
    rows = [dict(row=r, cell=int(P[r, 0]), offset=int(P[r, 1]), valid=int(valid[r])) for r in range(n)]
    write(os.path.join(S60, "crops_index.csv"), rows)
    write(os.path.join(OUT, "cells.csv.gz"), [dict(cell=j, cell_id=cid[i], lineage=clin[i], x_px=round(cxy[i, 0], 1),
                                                   y_px=round(cxy[i, 1], 1)) for j, i in enumerate(sel)])
    say("crops written; valid %d / %d" % (valid.sum(), n))
    # QA: mean centred crop per lineage, per channel (centre should show one nucleus, CD45 should track lineage)
    ci = np.where((P[:, 1] == 0) & valid)[0]; lin = clin[sel][P[ci, 0].astype(int)]
    tiles = []
    for L in LINEAGES:
        mL = np.asarray(mm[ci[lin == L]]).astype(np.float32).mean(0)
        row = []
        for c in range(4):
            v = mL[c]; v = (v - v.min()) / max(v.max() - v.min(), 1e-9)
            row.append(np.pad((v * 255).astype(np.uint8), 2, constant_values=255))
        tiles.append(np.concatenate(row, 1))
        say("QA mean crop %-8s centre/edge ratio DNA %.2f CD45 %.2f PanCK %.2f Membrane %.2f" % ((L,) + tuple(
            mL[c, 24:40, 24:40].mean() / max(np.r_[mL[c, :8].ravel(), mL[c, -8:].ravel()].mean(), 1e-9) for c in range(4))))
    Image.fromarray(np.concatenate(tiles, 0)).resize((4 * 68 * 3, 7 * 68 * 3), Image.NEAREST).save(
        os.path.join(OUT, "qa", "mean_crops.png"))


# ------------------------------------------------------------------------------------------------ stats
def logit_fit(X, y, lam=1.0, it=50):
    b = np.zeros(X.shape[1]); Pn = lam * np.eye(X.shape[1]); Pn[0, 0] = 0
    for _ in range(it):
        p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30))); Wt = p * (1 - p)
        b = b + np.linalg.solve(X.T @ (X * Wt[:, None]) + Pn, X.T @ (y - p) - Pn @ b)
    return b


def auc(score, y):
    r = stats.rankdata(score); n1 = y.sum(); n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def cv_auc(F, y, groups, rng, folds=5):
    ug = np.unique(groups); fold = dict(zip(ug, rng.permutation(len(ug)) % folds))
    f = np.array([fold[g] for g in groups]); pr = np.full(len(y), np.nan)
    Z = (F - F.mean(0)) / (F.std(0) + 1e-9); X = np.c_[np.ones(len(y)), Z]
    for k in range(folds):
        te = f == k
        if te.sum() == 0 or len(np.unique(y[~te])) < 2:
            continue
        pr[te] = X[te] @ logit_fit(X[~te], y[~te])
    ok = np.isfinite(pr)
    return auc(pr[ok], y[ok]) if len(np.unique(y[ok])) == 2 else np.nan


def pcs(E, k=NPC):
    Z = E - E.mean(0); U, S, Vt = np.linalg.svd(Z, full_matrices=False)
    return Z @ Vt[:k].T, float((S[:k] ** 2).sum() / (S ** 2).sum())


def do_analyse():
    C = list(csv.DictReader(gzip.open(os.path.join(OUT, "cells.csv.gz"), "rt")))
    lin = np.array([r["lineage"] for r in C]); xy = np.array([(float(r["x_px"]), float(r["y_px"])) for r in C])
    blocks = (np.floor(xy[:, 0] * UM / BLOCK_UM).astype(int) * 10000 + np.floor(xy[:, 1] * UM / BLOCK_UM).astype(int))
    I = list(csv.DictReader(open(os.path.join(S60, "crops_index.csv"))))
    cell = np.array([int(r["cell"]) for r in I]); off = np.array([int(r["offset"]) for r in I]); val = np.array([r["valid"] == "1" for r in I])
    nc = len(C)
    ok_cell = np.zeros(nc, bool); ok_cell[cell[(off == 0) & val]] = True
    nctx = np.bincount(cell[(off > 0) & val], minlength=nc)
    ok = ok_cell & (nctx >= 2)
    say("cells %d; centred crop valid %d; with >= 2 context crops %d" % (nc, ok_cell.sum(), ok.sum()))
    # stain-mean baseline
    crops = np.load(os.path.join(S60, "crops.npy"), mmap_mode="r")
    yy, xx = np.mgrid[:64, :64]; disc = np.hypot(yy - 31.5, xx - 31.5) * (CROP_L * UM_L / 64) <= 4.0
    rc = np.full(nc, -1); rc[cell[off == 0]] = np.where(off == 0)[0]
    Fb = np.zeros((nc, 8))
    for j in np.where(ok)[0]:
        c = np.asarray(crops[rc[j]]).astype(np.float32)
        Fb[j] = np.r_[c[:, disc].mean(1), c.reshape(4, -1).mean(1)]
    rows = []
    for scl in ["native", "matched"]:
        E = np.load(os.path.join(S60, "emb_%s.npy" % scl)).astype(np.float64)
        Ec = np.full((nc, E.shape[1]), np.nan); Ec[cell[(off == 0) & val]] = E[(off == 0) & val]
        Ex = np.zeros((nc, E.shape[1])); np.add.at(Ex, cell[(off > 0) & val], E[(off > 0) & val]); Ex /= np.maximum(nctx, 1)[:, None]
        Pc, vc = pcs(Ec[ok]); Px, vx = pcs(Ex[ok])
        say("%s: 32 PCs carry %.1f%% (cell) / %.1f%% (context) of embedding variance" % (scl, 100 * vc, 100 * vx))
        feats = {"cell": Pc, "context": Px, "cell+context": np.c_[Pc, Px]}
        if scl == "native":
            feats["stain means"] = Fb[ok]
        lo, bo = lin[ok], blocks[ok]
        for L in LINEAGES[1:]:
            m = np.isin(lo, [L, "B"]); y = (lo[m] == L).astype(float)
            for nm, F in feats.items():
                a = cv_auc(F[m], y, bo[m], np.random.default_rng(SEED))
                rows.append(dict(scaling=scl if nm != "stain means" else "-", features=nm, contrast="%s vs B" % L,
                                 n=int(m.sum()), cv_auc=round(a, 3)))
    write(os.path.join(OUT, "lineage_control.csv"), rows)
    for r in rows:
        say("lineage control %-8s %-13s %-12s AUC %.3f (n %d)" % (r["scaling"], r["features"], r["contrast"], r["cv_auc"], r["n"]))


def do_fov():
    """Sensitivity: the lineage control restricted to cells in FOVs with a low over-fixation (cluster i) share.
    FOV i share from every IB1 cell (step-16 is_defect); cut-offs at fixed shares and the vendor-style
    qc_spatial_i_fraction flag (too aggressive for main analyses -- CLAUDE.md -- used here only as a check)."""
    C = list(csv.DictReader(gzip.open(os.path.join(OUT, "cells.csv.gz"), "rt")))
    want = {r["cell_id"] for r in C}
    nf, nd, flag = {}, {}, {}
    for r in csv.DictReader(gzip.open(DATA + "/output/16_regions/cells_meta_all.csv.gz", "rt")):
        if r["samp"] != SAMP:
            continue
        f = r["fov_id"]; nf[f] = nf.get(f, 0) + 1; nd[f] = nd.get(f, 0) + (r["is_defect"] == "TRUE")
        if r["cell_id"] in want:
            flag[r["cell_id"]] = (f, r["qc_spatial_i_fraction"])
    fi = {f: nd[f] / nf[f] for f in nf}
    v = np.array(list(fi.values()))
    say("IB1 FOVs %d; cluster-i share per FOV: median %.2f, quartiles %.2f / %.2f, range %.2f-%.2f" % (
        len(v), np.median(v), *np.percentile(v, (25, 75)), v.min(), v.max()))
    lin = np.array([r["lineage"] for r in C]); xy = np.array([(float(r["x_px"]), float(r["y_px"])) for r in C])
    share = np.array([fi[flag[r["cell_id"]][0]] for r in C]); vflag = np.array([flag[r["cell_id"]][1] for r in C])
    say("vendor qc_spatial_i_fraction values among sampled cells: %s" % ", ".join(
        "%s %d" % (u, (vflag == u).sum()) for u in np.unique(vflag)))
    blocks = (np.floor(xy[:, 0] * UM / BLOCK_UM).astype(int) * 10000 + np.floor(xy[:, 1] * UM / BLOCK_UM).astype(int))
    I = list(csv.DictReader(open(os.path.join(S60, "crops_index.csv"))))
    cell = np.array([int(r["cell"]) for r in I]); off = np.array([int(r["offset"]) for r in I]); val = np.array([r["valid"] == "1" for r in I])
    nc = len(C)
    E = np.load(os.path.join(S60, "emb_matched.npy")).astype(np.float64)
    Ec = np.full((nc, E.shape[1]), np.nan); Ec[cell[(off == 0) & val]] = E[(off == 0) & val]
    nctx = np.bincount(cell[(off > 0) & val], minlength=nc)
    Ex = np.zeros((nc, E.shape[1])); np.add.at(Ex, cell[(off > 0) & val], E[(off > 0) & val]); Ex /= np.maximum(nctx, 1)[:, None]
    ok0 = np.isfinite(Ec[:, 0]) & (nctx >= 2)
    subsets = {"all FOVs": np.ones(nc, bool)}
    for t in (0.50, 0.30, 0.20, 0.10):
        subsets["FOV i share <= %.2f" % t] = share <= t
    subsets["vendor flag ok"] = vflag != "i_too_high"
    rows = []
    for nm, m0 in subsets.items():
        ok = ok0 & m0
        say("%-20s cells %d (%s)" % (nm, ok.sum(), ", ".join("%s %d" % (L, (ok & (lin == L)).sum()) for L in LINEAGES)))
        Pc, _ = pcs(Ec[ok]); Px, _ = pcs(Ex[ok])
        lo, bo = lin[ok], blocks[ok]
        for L in LINEAGES[1:]:
            m = np.isin(lo, [L, "B"]); y = (lo[m] == L).astype(float)
            if min(y.sum(), len(y) - y.sum()) < 50:
                continue
            r = dict(subset=nm, contrast="%s vs B" % L, n_lineage=int(y.sum()), n_B=int(len(y) - y.sum()))
            for fn, F in {"cell": Pc, "context": Px}.items():
                r[fn] = round(cv_auc(F[m], y, bo[m], np.random.default_rng(SEED)), 3)
            r["cell_minus_context"] = round(r["cell"] - r["context"], 3)
            rows.append(r)
    write(os.path.join(OUT, "lineage_control_fov.csv"), rows)
    for r in rows:
        say("%-20s %-12s cell %.3f context %.3f diff %+.3f (n %d + %d B)" % (
            r["subset"], r["contrast"], r["cell"], r["context"], r["cell_minus_context"], r["n_lineage"], r["n_B"]))


if __name__ == "__main__":
    {"crops": do_crops, "analyse": do_analyse, "fov": do_fov}[MODE]()
    open(os.path.join(OUT, "verdict_%s.txt" % MODE), "w").write("\n".join(LOG) + "\n")
