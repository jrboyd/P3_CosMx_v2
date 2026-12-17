"""Step 60: KRONOS2 (marker-aware DINOv2 ViT-B/16, MahmoodLab) cell embeddings from the CosMx section's OWN
morphology images (IB1) -- the same section as the RNA, so no serial-section gap and no registration error (the
limit that sank step 58). Cellpose env, CPU.

    python 60_kronos2_cells.py crops   <OUT> <SCRATCH60>     (~8 GB; then 60_kronos2_embed.py on a GPU)
    python 60_kronos2_cells.py analyse <OUT> <SCRATCH60>
    python 60_kronos2_cells.py {hrs,drivers,dose} <OUT> <SCRATCH60> hrs   (HRS cell set; S60_SAMP=RB1 for the control)

Channels -> KRONOS2 pretraining markers (all four are "pretraining = yes" in its marker_metadata.csv):
  DNA -> DAPI, CD45 -> CD45, PanCK -> CYTOKERATIN, Membrane (CD298/B2M; CD298 = ATP1B3, a Na/K-ATPase subunit)
  -> NAKATP_B2M. Channel G (stain unknown) is not used.
Geometry: stitched OME-TIFF pyramid level 1 (0.2406 um/px); a 98 px crop centred on the cell, resized to 64 px
(0.368 um/px, KRONOS2's 0.37), i.e. a 23.6 um box -- CORAL's cell mode (`--mode cell --patch-size 64`).
S60_BOX=12: a 50 px crop resized to 32 px (0.376 um/px), a 12.0 um box (2 x 2 ViT patches): the cell with less of
its neighbours. Run it in its own OUT / SCRATCH60 (60_submit.sh does).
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
SET = sys.argv[4] if len(sys.argv) > 4 else "lineage"     # cell set: lineage (default) or hrs
SFX = ("" if SET == "lineage" else "_" + SET) + ("" if os.environ.get("S60_SAMP", "IB1") == "IB1" else "_" + os.environ["S60_SAMP"])
STATS = "channel_stats%s.json" % ("" if os.environ.get("S60_SAMP", "IB1") == "IB1" else "_" + os.environ["S60_SAMP"])
DATA = os.environ.get("P3_ROOT", "/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2")
TIFF = "/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/{}.ome.tiff"
SAMP = os.environ.get("S60_SAMP", "IB1")          # RB1: the negative control (same pipeline, its own stats)
UM = 0.120280945                       # canvas L0 um / px
LEVEL, UM_L = 1, 2 * 0.120280945       # pyramid level used
BOX = os.environ.get("S60_BOX", "24")  # box edge in um: 24 (default) or 12; both resampled to ~0.37 um/px (KRONOS2's scale)
CROP_L, PX = {"24": (98, 64), "12": (50, 32)}[BOX]   # level-1 crop -> resized px (12 um: 32 px = 2 x 2 ViT patches)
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
    if SET == "lineage":
        sel = np.concatenate([rng.choice(np.where((clin == L) & ~cdef)[0], min(N_PER, ((clin == L) & ~cdef).sum()), replace=False)
                              for L in LINEAGES])
        say("cells: %s" % ", ".join("%s %d" % (L, (clin[sel] == L).sum()) for L in LINEAGES))
    else:   # hrs: every IB1 step-39 source/control cell and every IB1 round-1 review cell
        pos = {c: i for i, c in enumerate(cid)}
        want = {r["cell_id"] for r in csv.DictReader(gzip.open(DATA + "/output/39_source_clusters/cells.csv.gz", "rt"))
                if r["samp"] == SAMP and r["role"] in ("source", "control")}
        want |= {r["cell_id"] for r in csv.DictReader(open(DATA + "/output/38_pathology_review/review_cells.csv")) if r["samp"] == SAMP}
        miss = [c for c in want if c not in pos]
        sel = np.array(sorted(pos[c] for c in want if c in pos))
        say("hrs cell set: %d cells (%d not in the step-16 table, dropped)" % (len(sel), len(miss)))
    tf = tifffile.TiffFile(TIFF.format(SAMP))
    z = zarr.open(tf.series[0].aszarr(), mode="r")
    # channel tissue stats on level 3
    a = np.asarray(z["3"]).astype(np.float32) / 65535
    t = a[4] > np.percentile(a[4], 60)
    cs = {n: dict(mean=float(a[c][t].mean()), sd=float(a[c][t].std())) for n, c in zip(CH_NAMES, CH_IDX)}
    json.dump(cs, open(os.path.join(OUT, STATS), "w"), indent=1)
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
    mm = np.lib.format.open_memmap(os.path.join(S60, "crops%s.npy" % SFX), mode="w+", dtype=np.uint16, shape=(n, 4, PX, PX))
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
    write(os.path.join(S60, "crops_index%s.csv" % SFX), rows)
    write(os.path.join(OUT, "cells%s.csv.gz" % SFX), [dict(cell=j, cell_id=cid[i], lineage=clin[i], x_px=round(cxy[i, 0], 1),
                                                   y_px=round(cxy[i, 1], 1)) for j, i in enumerate(sel)])
    say("crops written; valid %d / %d" % (valid.sum(), n))
    if SET != "lineage":
        return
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
            mL[c, 3 * PX // 8:5 * PX // 8, 3 * PX // 8:5 * PX // 8].mean() / max(np.r_[mL[c, :PX // 8].ravel(), mL[c, -PX // 8:].ravel()].mean(), 1e-9) for c in range(4))))
    Image.fromarray(np.concatenate(tiles, 0)).resize((4 * (PX + 4) * 3, 7 * (PX + 4) * 3), Image.NEAREST).save(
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
    I = list(csv.DictReader(open(os.path.join(S60, "crops_index%s.csv" % SFX))))
    cell = np.array([int(r["cell"]) for r in I]); off = np.array([int(r["offset"]) for r in I]); val = np.array([r["valid"] == "1" for r in I])
    nc = len(C)
    ok_cell = np.zeros(nc, bool); ok_cell[cell[(off == 0) & val]] = True
    nctx = np.bincount(cell[(off > 0) & val], minlength=nc)
    ok = ok_cell & (nctx >= 2)
    say("cells %d; centred crop valid %d; with >= 2 context crops %d" % (nc, ok_cell.sum(), ok.sum()))
    # stain-mean baseline
    crops = np.load(os.path.join(S60, "crops%s.npy" % SFX), mmap_mode="r")
    yy, xx = np.mgrid[:PX, :PX]; disc = np.hypot(yy - (PX - 1) / 2, xx - (PX - 1) / 2) * (CROP_L * UM_L / PX) <= 4.0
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
    I = list(csv.DictReader(open(os.path.join(S60, "crops_index%s.csv" % SFX))))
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


def cv_pred(F, y, groups, rng, folds=5, lam=1.0):
    """Out-of-fold linear predictor of a ridge logistic (folds = 1 mm blocks; pairs share a block)."""
    ug = np.unique(groups); fold = dict(zip(ug, rng.permutation(len(ug)) % folds))
    f = np.array([fold[g] for g in groups]); pr = np.full(len(y), np.nan)
    Z = (F - F.mean(0)) / (F.std(0) + 1e-9); X = np.c_[np.ones(len(y)), Z]
    for k in range(folds):
        te = f == k
        if te.sum() == 0 or len(np.unique(y[~te])) < 2:
            continue
        pr[te] = X[te] @ logit_fit(X[~te], y[~te], lam)
    return pr


def auc_ci(pr, y, groups, rng, nboot=1000):
    """AUC of out-of-fold predictions with a 1 mm block-bootstrap 95% interval."""
    ok = np.isfinite(pr); pr, y, groups = pr[ok], y[ok], groups[ok]
    a = auc(pr, y)
    ub, bi = np.unique(groups, return_inverse=True); members = [np.where(bi == j)[0] for j in range(len(ub))]
    B = []
    for _ in range(nboot):
        ii = np.concatenate([members[j] for j in rng.integers(len(ub), size=len(ub))])
        if 0 < y[ii].sum() < len(ii):
            B.append(auc(pr[ii], y[ii]))
    lo, hi = np.percentile(B, (2.5, 97.5))
    return a, lo, hi


def do_hrs():
    """HRS tests on the same-section embeddings (cell crop vs 50 um context crops vs stain means), all FOVs and FOVs
    with a low cluster-i share. PCs are fitted on the lineage set (7,000 general cells) and applied to these cells.
    1. counts of sources / review cells by FOV quality.  2. step-39 sources vs their paired controls (same 100 um bin,
    matched depth): >= 20, >= 50, 20-49, InSituType d, not d.  3. round-1 review (IB1): candidates vs matched controls
    (both adequate); among adequate candidates score >= 4 vs < 4 beyond log depth; adequacy among candidates beyond
    log depth. Fewer PCs (8) for the review sets, which are small."""
    rng0 = np.random.default_rng(SEED)
    # FOV cluster-i share and per-cell meta
    nf, nd, meta = {}, {}, {}
    for r in csv.DictReader(gzip.open(DATA + "/output/16_regions/cells_meta_all.csv.gz", "rt")):
        if r["samp"] != SAMP:
            continue
        f = r["fov_id"]; nf[f] = nf.get(f, 0) + 1; nd[f] = nd.get(f, 0) + (r["is_defect"] == "TRUE")
        meta[r["cell_id"]] = f
    fi = {f: nd[f] / nf[f] for f in nf}
    # embeddings: PCA basis from the lineage set
    def load(sfx):
        C = list(csv.DictReader(gzip.open(os.path.join(OUT, "cells%s.csv.gz" % sfx), "rt")))
        I = list(csv.DictReader(open(os.path.join(S60, "crops_index%s.csv" % sfx))))
        cell = np.array([int(r["cell"]) for r in I]); off = np.array([int(r["offset"]) for r in I])
        val = np.array([r["valid"] == "1" for r in I]); nc = len(C)
        E = np.load(os.path.join(S60, "emb_matched%s.npy" % sfx)).astype(np.float64)
        Ec = np.full((nc, E.shape[1]), np.nan); Ec[cell[(off == 0) & val]] = E[(off == 0) & val]
        nctx = np.bincount(cell[(off > 0) & val], minlength=nc)
        Ex = np.zeros((nc, E.shape[1])); np.add.at(Ex, cell[(off > 0) & val], E[(off > 0) & val]); Ex /= np.maximum(nctx, 1)[:, None]
        Ex[nctx < 2] = np.nan
        rc = np.full(nc, -1); rc[cell[(off == 0) & val]] = np.where((off == 0) & val)[0]
        return C, Ec, Ex, rc
    _, Lc, Lx, _ = load("")
    def basis(E):
        E = E[np.isfinite(E[:, 0])]; mu = E.mean(0); _, _, Vt = np.linalg.svd(E - mu, full_matrices=False); return mu, Vt
    bc, bx = basis(Lc), basis(Lx)
    C, Ec, Ex, rc = load(SFX)
    cid = np.array([r["cell_id"] for r in C]); xy = np.array([(float(r["x_px"]), float(r["y_px"])) for r in C])
    pos = {c: i for i, c in enumerate(cid)}
    Pc = (Ec - bc[0]) @ bc[1][:NPC].T; Px = (Ex - bx[0]) @ bx[1][:NPC].T
    crops = np.load(os.path.join(S60, "crops%s.npy" % SFX), mmap_mode="r")
    yy, xx = np.mgrid[:PX, :PX]; disc = np.hypot(yy - (PX - 1) / 2, xx - (PX - 1) / 2) * (CROP_L * UM_L / PX) <= 4.0
    Fb = np.full((len(C), 8), np.nan)
    for j in np.where(rc >= 0)[0]:
        c = np.asarray(crops[rc[j]]).astype(np.float32); Fb[j] = np.r_[c[:, disc].mean(1), c.reshape(4, -1).mean(1)]
    share = np.array([fi[meta[c]] for c in cid])
    blocks = (np.floor(xy[:, 0] * UM / BLOCK_UM).astype(int) * 10000 + np.floor(xy[:, 1] * UM / BLOCK_UM).astype(int))
    ok_all = np.isfinite(Pc[:, 0]) & np.isfinite(Px[:, 0])
    FOVSETS = {"all FOVs": 1.01, "FOV i <= 0.50": 0.50, "FOV i <= 0.30": 0.30}
    # --- pairs
    pairs = {}
    for r in csv.DictReader(gzip.open(DATA + "/output/39_source_clusters/cells.csv.gz", "rt")):
        if r["samp"] == SAMP and r["pair_id"] and r["role"] in ("source", "control"):
            pairs.setdefault(r["pair_id"], {})[r["role"]] = (r["cell_id"], float(r["chemo_ct"] or 0))
    ist = {r["cell_id"]: r["ist"] for r in csv.DictReader(gzip.open(DATA + "/output/39_source_clusters/insitutype/cells_ist.csv.gz", "rt"))
           if r["samp"] == SAMP}
    P = [(pos[v["source"][0]], pos[v["control"][0]], v["source"][1]) for v in pairs.values()
         if "source" in v and "control" in v and v["source"][0] in pos and v["control"][0] in pos]
    si = np.array([a for a, _, _ in P]); ci = np.array([b for _, b, _ in P]); sch = np.array([c for _, _, c in P])
    sd = np.array([ist.get(cid[a], "") == "d" for a in si])
    okp = ok_all[si] & ok_all[ci]
    # --- review
    rv = [r for r in csv.DictReader(open(DATA + "/output/38_pathology_review/review_cells.csv"))
          if r["samp"] == SAMP and not r.get("repeat_of") and r["cell_id"] in pos]
    ri = np.array([pos[r["cell_id"]] for r in rv]); kind = np.array([r["kind"] for r in rv])
    ade = np.array([r["adequate"] == "yes" for r in rv])
    score = np.array([float(r["hrs_confidence"]) if r["hrs_confidence"] not in ("", "NA") else np.nan for r in rv])
    dep = np.array([float(r["depth0"]) for r in rv])
    mp = [r for r in csv.DictReader(open(DATA + "/output/38_pathology_review/matched_pairs.csv")) if r["samp"] == SAMP]
    ridx = {r["cell_id"]: j for j, r in enumerate(rv)}
    MP = np.array([(ridx[r["cand"]], ridx[r["ctl"]]) for r in mp if r["cand"] in ridx and r["ctl"] in ridx
                   and ade[ridx[r["cand"]]] and ade[ridx[r["ctl"]]]] or np.zeros((0, 2), int))
    # 1. counts
    cnt = []
    for nm, t in FOVSETS.items():
        fp = share[si] <= t
        cand = kind == "candidate"; fr = share[ri] <= t
        cnt.append(dict(fov_set=nm, pairs_ge20=int((fp & okp).sum()), pairs_ge50=int((fp & okp & (sch >= 50)).sum()),
                        pairs_d=int((fp & okp & sd).sum()), review_candidates=int((fr & cand).sum()),
                        candidates_adequate=int((fr & cand & ade).sum()),
                        candidates_score_ge4=int((fr & cand & ade & (score >= 4)).sum()),
                        review_controls=int((fr & (kind == "control")).sum()),
                        matched_pairs_both_adequate=int((share[ri[MP[:, 0]]] <= t).sum()) if len(MP) else 0))
    write(os.path.join(OUT, "hrs_counts.csv"), cnt)
    for r in cnt:
        say("counts %-14s pairs >=20 %d, >=50 %d, d %d | candidates %d (adequate %d, score>=4 %d), controls %d, matched pairs %d" % (
            r["fov_set"], r["pairs_ge20"], r["pairs_ge50"], r["pairs_d"], r["review_candidates"], r["candidates_adequate"],
            r["candidates_score_ge4"], r["review_controls"], r["matched_pairs_both_adequate"]))
    v = np.array(list(fi.values()))
    say("for scale: %.0f%% of IB1 FOVs have i share <= 0.50, %.0f%% <= 0.30" % (100 * (v <= .5).mean(), 100 * (v <= .3).mean()))
    rows = []

    def test(label, fov, sub, a_idx, b_idx, blk, npc, extra=None, min_n=20):
        """a_idx = positives, b_idx = negatives (cell indices); AUC of each feature set, block CV + block bootstrap."""
        if min(len(a_idx), len(b_idx)) < min_n:
            rows.append(dict(test=label, fov_set=fov, subset=sub, n_pos=len(a_idx), n_neg=len(b_idx), features="(too few)"))
            return
        idx = np.r_[a_idx, b_idx]; y = np.r_[np.ones(len(a_idx)), np.zeros(len(b_idx))]; g = np.r_[blk, blk] if len(blk) == len(a_idx) else blk
        fs = {"cell": Pc[idx, :npc], "context": Px[idx, :npc], "stain means": Fb[idx]}
        if extra is not None:
            fs = {k + " + log depth": np.c_[v_, extra] for k, v_ in fs.items()}
            fs["log depth only"] = extra[:, None]
        for fn, F in fs.items():
            pr = cv_pred(F, y, g, np.random.default_rng(SEED))
            a, lo, hi = auc_ci(pr, y, g, np.random.default_rng(SEED + 1))
            rows.append(dict(test=label, fov_set=fov, subset=sub, n_pos=len(a_idx), n_neg=len(b_idx), features=fn,
                             cv_auc=round(a, 3), lo=round(lo, 3), hi=round(hi, 3)))

    for fov, t in FOVSETS.items():
        fp = okp & (share[si] <= t)
        for sub, m in {">= 20": fp, ">= 50": fp & (sch >= 50), "20-49": fp & (sch < 50), "d": fp & sd, "not d": fp & ~sd}.items():
            test("source vs paired control", fov, sub, si[m], ci[m], blocks[si[m]], NPC)
        fr = (share[ri] <= t) & ok_all[ri]
        if len(MP):
            mm = fr[MP[:, 0]] & fr[MP[:, 1]]
            test("review candidate vs matched control (both adequate)", fov, "IB1", ri[MP[mm, 0]], ri[MP[mm, 1]], blocks[ri[MP[mm, 0]]], 8, min_n=10)
        c = fr & (kind == "candidate") & ade & np.isfinite(score)
        hi_, lo_ = np.where(c & (score >= 4))[0], np.where(c & (score < 4))[0]
        jj = np.r_[hi_, lo_]
        test("adequate candidate score >= 4 vs < 4", fov, "IB1", ri[hi_], ri[lo_], blocks[ri[jj]], 8, extra=np.log(dep[jj]), min_n=10)
        c = fr & (kind == "candidate")
        a_, b_ = np.where(c & ade)[0], np.where(c & ~ade)[0]; jj = np.r_[a_, b_]
        test("candidate adequate vs not", fov, "IB1", ri[a_], ri[b_], blocks[ri[jj]], 8, extra=np.log(dep[jj]), min_n=10)
    write(os.path.join(OUT, "hrs_tests.csv"), rows)
    for r in rows:
        if r["features"] == "(too few)":
            say("%-52s %-14s %-6s too few (%d vs %d)" % (r["test"], r["fov_set"], r["subset"], r["n_pos"], r["n_neg"]))
        else:
            say("%-52s %-14s %-6s %-26s AUC %.3f [%.3f, %.3f] (%d vs %d)" % (
                r["test"], r["fov_set"], r["subset"], r["features"], r["cv_auc"], r["lo"], r["hi"], r["n_pos"], r["n_neg"]))


def do_drivers():
    """What separates sources from their paired controls in the image: per-channel paired ratios (centre 8 um disc,
    whole 24 um crop), the vendor cell area as a size baseline, and whether the embedding adds to stain means + area."""
    C = list(csv.DictReader(gzip.open(os.path.join(OUT, "cells%s.csv.gz" % SFX), "rt")))
    cid = np.array([r["cell_id"] for r in C]); pos = {c: i for i, c in enumerate(cid)}
    xy = np.array([(float(r["x_px"]), float(r["y_px"])) for r in C])
    blocks = (np.floor(xy[:, 0] * UM / BLOCK_UM).astype(int) * 10000 + np.floor(xy[:, 1] * UM / BLOCK_UM).astype(int))
    I = list(csv.DictReader(open(os.path.join(S60, "crops_index%s.csv" % SFX))))
    cell = np.array([int(r["cell"]) for r in I]); off = np.array([int(r["offset"]) for r in I]); val = np.array([r["valid"] == "1" for r in I])
    rc = np.full(len(C), -1); rc[cell[(off == 0) & val]] = np.where((off == 0) & val)[0]
    crops = np.load(os.path.join(S60, "crops%s.npy" % SFX), mmap_mode="r")
    E = np.load(os.path.join(S60, "emb_matched%s.npy" % SFX)).astype(np.float64)
    Lc = np.load(os.path.join(S60, "emb_matched.npy")).astype(np.float64)
    LI = list(csv.DictReader(open(os.path.join(S60, "crops_index.csv"))))
    Lc = Lc[np.array([r["offset"] == "0" and r["valid"] == "1" for r in LI])]
    mu = Lc.mean(0); _, _, Vt = np.linalg.svd(Lc - mu, full_matrices=False)
    Pc = np.full((len(C), NPC), np.nan); Pc[rc >= 0] = (E[rc[rc >= 0]] - mu) @ Vt[:NPC].T
    yy, xx = np.mgrid[:PX, :PX]; rr = np.hypot(yy - (PX - 1) / 2, xx - (PX - 1) / 2) * (CROP_L * UM_L / PX)
    disc = rr <= 4.0
    Fb = np.full((len(C), 8), np.nan)
    for j in np.where(rc >= 0)[0]:
        c = np.asarray(crops[rc[j]]).astype(np.float32); Fb[j] = np.r_[c[:, disc].mean(1), c.reshape(4, -1).mean(1)]
    area = {}; pairs = {}; lin39 = {}
    for r in csv.DictReader(gzip.open(DATA + "/output/39_source_clusters/cells.csv.gz", "rt")):
        if r["samp"] == SAMP and r["role"] in ("source", "control"):
            area[r["cell_id"]] = float(r["Area.um2"]); lin39[r["cell_id"]] = r["lineage"]
            if r["pair_id"]:
                pairs.setdefault(r["pair_id"], {})[r["role"]] = (r["cell_id"], float(r["chemo_ct"] or 0))
    P = [(pos[v["source"][0]], pos[v["control"][0]], v["source"][1]) for v in pairs.values()
         if "source" in v and "control" in v and v["source"][0] in pos and v["control"][0] in pos]
    si = np.array([a for a, _, _ in P]); ci = np.array([b for _, b, _ in P]); sch = np.array([c for _, _, c in P])
    ok = (rc[si] >= 0) & (rc[ci] >= 0); si, ci, sch = si[ok], ci[ok], sch[ok]
    A = np.array([area[c] for c in cid[si]]), np.array([area[c] for c in cid[ci]])
    dfc = {}
    for r in csv.DictReader(gzip.open(DATA + "/output/16_regions/cells_meta_all.csv.gz", "rt")):
        if r["samp"] == SAMP and r["cell_id"] in pos:
            dfc[r["cell_id"]] = r["is_defect"] == "TRUE"
    ds = np.array([dfc.get(c, False) for c in cid[si]]); dc = np.array([dfc.get(c, False) for c in cid[ci]])
    say("%s pairs %d (>= 50: %d); cluster-i (defect) share: sources %.3f, controls %.3f; neither defect %d pairs" % (
        SAMP, len(si), (sch >= 50).sum(), ds.mean(), dc.mean(), (~ds & ~dc).sum()))
    rows = []
    ls = np.array([lin39[c] for c in cid[si]]); lc = np.array([lin39[c] for c in cid[ci]])
    for nm, l in (("sources", ls), ("controls", lc)):
        u, n = np.unique(l, return_counts=True); o = np.argsort(-n)
        say("%s lineage (step 16): %s" % (nm, ", ".join("%s %.0f%%" % (u[i], 100 * n[i] / len(l)) for i in o[:8])))
    same = ls == lc
    say("pairs with source and control of the same lineage: %d (%.0f%%)" % (same.sum(), 100 * same.mean()))
    # step-39 sources start at 10 counts in RB1 (20 in IB1): "all pairs" is not ">= 20" there; 20-49 is the band both have
    subsets = {"all pairs": np.ones(len(si), bool), "10-19": sch < 20, "20-49": (sch >= 20) & (sch < 50), ">= 50": sch >= 50,
               "all, same lineage": same, "20-49, same lineage": same & (sch >= 20) & (sch < 50), ">= 50, same lineage": (sch >= 50) & same}
    for L in ("B", "T", "myeloid", "PC", "fibro", "endo", "NK"):
        subsets["all, both %s" % L] = same & (ls == L)
    for sub, m in subsets.items():
        if m.sum() < 30:
            say("%-24s only %d pairs, skipped" % (sub, m.sum())); continue
        s_, c_ = si[m], ci[m]
        for k, nm in enumerate(["%s centre" % l for l in CH_LABEL] + ["%s crop" % l for l in CH_LABEL]):
            lr = np.log(Fb[s_, k] + 1) - np.log(Fb[c_, k] + 1)
            rows.append(dict(subset=sub, feature=nm, pairs=int(m.sum()), median_ratio_source_over_control=round(float(np.exp(np.median(lr))), 3),
                             frac_source_higher=round(float((lr > 0).mean()), 3)))
        lr = np.log(A[0][m]) - np.log(A[1][m])
        rows.append(dict(subset=sub, feature="vendor cell area", pairs=int(m.sum()), median_ratio_source_over_control=round(float(np.exp(np.median(lr))), 3),
                         frac_source_higher=round(float((lr > 0).mean()), 3)))
        idx = np.r_[s_, c_]; y = np.r_[np.ones(len(s_)), np.zeros(len(c_))]; g = np.r_[blocks[s_], blocks[s_]]
        ar = np.log(np.r_[A[0][m], A[1][m]])[:, None]
        for fn, F in {"area": ar, "stain means": Fb[idx], "stain means + area": np.c_[Fb[idx], ar], "cell embedding": Pc[idx],
                      "cell embedding + area": np.c_[Pc[idx], ar], "cell embedding + stain means + area": np.c_[Pc[idx], Fb[idx], ar]}.items():
            a, lo, hi = auc_ci(cv_pred(F, y, g, np.random.default_rng(SEED)), y, g, np.random.default_rng(SEED + 1))
            rows.append(dict(subset=sub, feature="AUC: " + fn, pairs=int(m.sum()), median_ratio_source_over_control=round(a, 3),
                             frac_source_higher="[%.3f, %.3f]" % (lo, hi)))
    write(os.path.join(OUT, "hrs_drivers%s.csv" % SFX), rows)
    for r in rows:
        say("%-24s %-40s %s  %s (pairs %d)" % (r["subset"], r["feature"], r["median_ratio_source_over_control"], r["frac_source_higher"], r["pairs"]))


def do_dose():
    """Dose response inside one slide: does the source/control image difference (paired log ratio of the centre 8 um
    stain means; CD45 is the question) grow with the source's own CCL17+CCL22 count? A within-slide trend cannot come
    from the between-slide stain offset. Bands 20-29 / 30-49 / 50-99 / >= 100; trend = OLS slope of the paired log
    ratio on log2(count), 1 mm block bootstrap (95% interval, two-sided p with the (1 + count)/(1 + n) correction),
    raw and adjusted for the pair's log area ratio (and, for CD45, its DNA-centre log ratio). The 20-49 slope is
    reported separately because RB1 has almost nothing >= 50 (and its step-39 sources start at 10 counts, not 20): it is the slope the two slides can be compared on."""
    C = list(csv.DictReader(gzip.open(os.path.join(OUT, "cells%s.csv.gz" % SFX), "rt")))
    cid = np.array([r["cell_id"] for r in C]); pos = {c: i for i, c in enumerate(cid)}
    xy = np.array([(float(r["x_px"]), float(r["y_px"])) for r in C])
    blocks = (np.floor(xy[:, 0] * UM / BLOCK_UM).astype(int) * 10000 + np.floor(xy[:, 1] * UM / BLOCK_UM).astype(int))
    I = list(csv.DictReader(open(os.path.join(S60, "crops_index%s.csv" % SFX))))
    cell = np.array([int(r["cell"]) for r in I]); off = np.array([int(r["offset"]) for r in I]); val = np.array([r["valid"] == "1" for r in I])
    rc = np.full(len(C), -1); rc[cell[(off == 0) & val]] = np.where((off == 0) & val)[0]
    crops = np.load(os.path.join(S60, "crops%s.npy" % SFX), mmap_mode="r")
    yy, xx = np.mgrid[:PX, :PX]; disc = np.hypot(yy - (PX - 1) / 2, xx - (PX - 1) / 2) * (CROP_L * UM_L / PX) <= 4.0
    area, pairs, lin39 = {}, {}, {}
    for r in csv.DictReader(gzip.open(DATA + "/output/39_source_clusters/cells.csv.gz", "rt")):
        if r["samp"] == SAMP and r["role"] in ("source", "control"):
            area[r["cell_id"]] = float(r["Area.um2"]); lin39[r["cell_id"]] = r["lineage"]
            if r["pair_id"]:
                pairs.setdefault(r["pair_id"], {})[r["role"]] = (r["cell_id"], float(r["chemo_ct"] or 0))
    P = [(pos[v["source"][0]], pos[v["control"][0]], v["source"][1]) for v in pairs.values()
         if "source" in v and "control" in v and v["source"][0] in pos and v["control"][0] in pos]
    si = np.array([a for a, _, _ in P]); ci = np.array([b for _, b, _ in P]); sch = np.array([c for _, _, c in P])
    ok = (rc[si] >= 0) & (rc[ci] >= 0); si, ci, sch = si[ok], ci[ok], sch[ok]
    need = np.unique(np.r_[si, ci]); Fb = np.full((len(C), 8), np.nan)
    for j in need:
        c = np.asarray(crops[rc[j]]).astype(np.float32); Fb[j] = np.r_[c[:, disc].mean(1), c.reshape(4, -1).mean(1)]
    LR = np.log(Fb[si] + 1) - np.log(Fb[ci] + 1)                       # pairs x 8 (centre x4, crop x4)
    la = np.log(np.array([area[c] for c in cid[si]])) - np.log(np.array([area[c] for c in cid[ci]]))
    same = np.array([lin39[a] == lin39[b] for a, b in zip(cid[si], cid[ci])])
    g = blocks[si]; x = np.log2(sch)
    say("%s (box %s um) pairs %d; chemokine count: 10-19 %d, 20-29 %d, 30-49 %d, 50-99 %d, >= 100 %d; same lineage %d" % (
        SAMP, BOX, len(si), (sch < 20).sum(), ((sch >= 20) & (sch < 30)).sum(), ((sch >= 30) & (sch < 50)).sum(),
        ((sch >= 50) & (sch < 100)).sum(), (sch >= 100).sum(), same.sum()))
    FEAT = ["%s centre" % l for l in CH_LABEL] + ["%s crop" % l for l in CH_LABEL]
    BANDS = [("10-19", 10, 20), ("20-29", 20, 30), ("30-49", 30, 50), ("50-99", 50, 100), (">= 100", 100, 1e9)]
    rows = []
    rng = np.random.default_rng(SEED)
    ub, bi = np.unique(g, return_inverse=True); members = [np.where(bi == j)[0] for j in range(len(ub))]
    boot = [np.concatenate([members[j] for j in rng.integers(len(ub), size=len(ub))]) for _ in range(1000)]

    def slope(m, yv, covs):
        X = np.c_[np.ones(m.sum()), x[m], *[c_[m] for c_ in covs]]
        return np.linalg.lstsq(X, yv[m], rcond=None)[0][1]

    for sub, m0 in {"all pairs": np.ones(len(si), bool), "same lineage": same}.items():
        for k, fn in enumerate(FEAT):
            for bn, lo_, hi_ in BANDS:
                m = m0 & (sch >= lo_) & (sch < hi_)
                if m.sum() < 15:
                    continue
                rows.append(dict(subset=sub, feature=fn, stat="band " + bn, n=int(m.sum()),
                                 value=round(float(np.exp(np.median(LR[m, k]))), 3), lo="", hi="", p="",
                                 note="median ratio source/control; source higher in %.0f%%" % (100 * (LR[m, k] > 0).mean())))
            for rng_nm, rm in {"all counts": np.ones(len(si), bool), "20-49 only": (sch >= 20) & (sch < 50)}.items():
                covsets = {"raw": []}
                covsets["+ area"] = [la]
                if fn == "CD45 centre":
                    covsets["+ area + DNA centre"] = [la, LR[:, 0]]
                for cn, cov in covsets.items():
                    m = m0 & rm
                    if m.sum() < 30 or np.ptp(x[m]) == 0:
                        continue
                    b0 = slope(m, LR[:, k], cov)
                    B = []
                    for ii in boot:
                        cnt = np.bincount(ii, minlength=len(si)) * m
                        if (cnt > 0).sum() < 10:
                            continue
                        sel = np.repeat(np.arange(len(si)), cnt)
                        X = np.c_[np.ones(len(sel)), x[sel], *[c_[sel] for c_ in cov]]
                        B.append(np.linalg.lstsq(X, LR[sel, k], rcond=None)[0][1])
                    B = np.array(B)
                    pv = min(1.0, 2 * (1 + min((B <= 0).sum(), (B >= 0).sum())) / (1 + len(B)))
                    rows.append(dict(subset=sub, feature=fn, stat="slope per doubling, %s, %s" % (rng_nm, cn), n=int(m.sum()),
                                     value=round(float(np.exp(b0)), 3), lo=round(float(np.exp(np.percentile(B, 2.5))), 3),
                                     hi=round(float(np.exp(np.percentile(B, 97.5))), 3), p=round(pv, 4),
                                     note="ratio change per doubling of chemokine count"))
    # size and lineage mix by band: do brighter sources differ in kind, not just in degree?
    for bn, lo_, hi_ in BANDS:
        m = (sch >= lo_) & (sch < hi_)
        if m.sum() < 15:
            continue
        u, n = np.unique([lin39[c] for c in cid[si[m]]], return_counts=True); o = np.argsort(-n)
        rows.append(dict(subset="all pairs", feature="vendor cell area", stat="band " + bn, n=int(m.sum()),
                         value=round(float(np.exp(np.median(la[m]))), 3), lo="", hi="", p="",
                         note="source lineage: " + ", ".join("%s %.0f%%" % (u[i], 100 * n[i] / m.sum()) for i in o[:5])))
    write(os.path.join(OUT, "hrs_dose%s.csv" % SFX), rows)
    for r in rows:
        say("%-13s %-15s %-46s n %5d  %s %s %s %s  %s" % (r["subset"], r["feature"], r["stat"], r["n"], r["value"],
            "[%s, %s]" % (r["lo"], r["hi"]) if r["lo"] != "" else "", "p %s" % r["p"] if r["p"] != "" else "", "", r["note"]))


if __name__ == "__main__":
    {"crops": do_crops, "analyse": do_analyse, "fov": do_fov, "hrs": do_hrs, "drivers": do_drivers, "dose": do_dose}[MODE]()
    open(os.path.join(OUT, "verdict_%s%s.txt" % (MODE, SFX)), "w").write("\n".join(LOG) + "\n")
