"""Step 53: IHC pilot -- cell-type fractions and positional trends from the 2024 clinical IHC, compared with CosMx
at region level. Pilot: IB1 only (source block excision_IB1 A1), CD3 (T cells) and CD30 (HRS cells), with the two
A1 H&E levels and the CosMx-section H&E as registration / depth calibration.

Why region level: every glass slide is its own section. The CosMx-section H&Es are serial sections (step 52), and
the 2024 slides are other levels of the block, cut a year earlier, at unknown depth. No cell can be matched; only
regions can, and the calibration below says how small a region can be.

STAGES (argv[2]); run from the data folder, OUT = output/53_ihc_pilot[_smoke]:
  register (CPU; always writes output/53_ihc_pilot/reg, which smoke runs read too) per slide: step-51 coarse fit (mirror from the CosMx-section H&E, scale searched 0.75-1.10 for
           the 2024 slides), step-51 per-piece fits, then step 52's per-piece ECC affine and two-pass displacement
           field (hematoxylin / counterstain vs CosMx DNA). -> reg/<slide>_{pieces,field_nodes,field_fit}.csv, QA
  cells    (GPU) per slide, per CosMx FOV inside a registered piece: the FOV's footprint (+20 um) read from the scan,
           Cellpose (cpsam) nuclei, per nucleus: area, hematoxylin and DAB optical density in the nucleus and in a
           2-um ring around it; centroid mapped onto the canvas through the field; kept if inside the FOV (so no
           nucleus is counted twice). -> cells/<slide>.npz
  bins     (CPU) per-nucleus positivity (DAB threshold per slide: Otsu on the log ring/nucleus DAB, with x0.75 and
           x1.25 sensitivity), then canvas bins of 100/200/400/800 um: IHC counts and positive fractions, CosMx DNA
           nuclei (step 49), CosMx cells, defect fraction and label-free T-marker rate (lr_cells + step 49),
           CCL17+CCL22 molecules and bright sources (step 29). Spearman correlations with a shift null (one map
           moved 1.5-4 mm; p = (1 + #|null| >= |obs|) / (1 + n)). -> bins_<um>.csv, cor.csv, thresholds.csv,
           slide_summary.csv, QA sheets
  The report is R: scripts/53_summary_report.Rmd -> output/53_ihc_pilot/step53_ihc_pilot.html.

PHI: tissue pyramid pages only (step 51's loader). Slides are named by alias/block/stain, never by file name
(file names carry the case accession).

    cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
    bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/53_submit.sh [smoke]
"""
import csv
import gzip
import importlib.util
import json
import os
import sys
import time

import cv2
import numpy as np
import tifffile
import zarr
from PIL import Image, ImageDraw
from scipy import ndimage

cv2.setNumThreads(1)
HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name, fn):
    sp = importlib.util.spec_from_file_location(name, os.path.join(HERE, fn))
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    return m


s51 = _load("s51", "51_he_coarse_register.py")
s52 = _load("s52", "52_he_fine_register.py")

OUT, STAGE = sys.argv[1], sys.argv[2]
SMOKE = len(sys.argv) > 3 and sys.argv[3] == "smoke"
DATA = s52.DATA
UM, FOV_PX = s52.UM, s52.FOV_PX
SAMP = "IB1"
REG = DATA + "/output/53_ihc_pilot/reg"        # registration is the same for smoke and full runs: one copy
QA_REG = DATA + "/output/53_ihc_pilot/qa"
# (slide id, inventory alias, block, stain, level); the cosmx_HE row is the depth-calibration ceiling
SLIDES = [("cosmx_HE_IB1", "cosmx_HE", "", "H&E", ""),
          ("A1_HE_L1", "excision_IB1", "A1", "H&E", "1"),
          ("A1_HE_L21", "excision_IB1", "A1", "H&E", "21"),
          ("A1_CD3", "excision_IB1", "A1", "CD3", ""),
          ("A1_CD30", "excision_IB1", "A1", "CD30", "")]
MARKER = {"A1_CD3": "membrane", "A1_CD30": "membrane"}     # where the DAB is read
SMOKE_FOVS = 6
BINS_UM = (100, 200, 400, 800)
THR_MULT = (1, 2, 3)            # positivity threshold = multiple of the per-slide Otsu (CD30's Otsu sits in background)
POS_MULT = {"A1_CD3": 1, "A1_CD30": 2}     # the multiple used for the maps (from the smoke galleries)
RING_UM = 2.0
CELLPOSE_LEVEL = 0                                          # NDPI level the nuclei are segmented at (0.23 um/px)
LARGE_UM2 = (50.0, 80.0)                                    # "large nucleus" cut-offs for CD30+ (HRS-like)


# ------------------------------------------------------------------------------------------------ helpers
def inv_row(sid):
    _, alias, block, stain, level = [s for s in SLIDES if s[0] == sid][0]
    rows = [r for r in csv.DictReader(open(s51.INV))]
    if alias == "cosmx_HE":
        m = [r for r in rows if r["accession"] == "CosMx" and r["cosmx_sample"] == SAMP]
    else:
        m = [r for r in rows if r["alias"] == alias and r["block"] == block and r["stain"] == stain
             and (r["level"] == level or not level) and r["kind"] in ("H&E", "IHC", "ISH")]
        if stain == "H&E":
            m = [r for r in m if r["level"] == level]
    assert len(m) == 1, (sid, len(m))
    return m[0]


def open_scan(sid):
    tf = tifffile.TiffFile(os.path.join(s51.SCANS, inv_row(sid)["file"]))
    n, d = tf.pages[0].tags["XResolution"].value
    return tf, zarr.open(tf.series[0].aszarr(), mode="r"), 1e4 * d / n      # series 0 = tissue pyramid only


def load_reg(sid):
    """{piece: (C 3x3 H&E L0 -> canvas L0, field or None)} from the register stage."""
    out = {}
    pr = list(csv.DictReader(open(os.path.join(REG, sid + "_pieces.csv"))))
    ff = {int(r["piece"]): r for r in csv.DictReader(open(os.path.join(REG, sid + "_field_fit.csv")))}
    nodes = list(csv.DictReader(open(os.path.join(REG, sid + "_field_nodes.csv"))))
    for r in pr:
        k = int(r["piece"])
        C = s52.mat_load(r["C"])
        field = None
        f = ff.get(k)
        if f and f["use_field"] == "True":
            sub = [n for n in nodes if int(n["piece"]) == k and n["accepted"] == "True" and n["pass"] == f["final_pass"]]
            xy = np.array([[float(n["x"]), float(n["y"])] for n in sub]) * UM / 1000
            d = np.array([[float(n["dx_um"]), float(n["dy_um"])] for n in sub])
            field = s52.fit_field(xy, d, float(f["smoothing_" + f["final_pass"]]))
        out[k] = (C, field)
    return out


def canvas_to_scan(P, C, field):
    """canvas L0 px (n x 2) -> scan L0 px: h = C^-1 (p + d(p))."""
    Q = P + (field(P * UM / 1000) / UM if field is not None else 0)
    return (np.linalg.inv(C) @ np.c_[Q, np.ones(len(Q))].T)[:2].T


def scan_to_canvas(Hh, C, field, iters=4):
    """scan L0 px -> canvas L0 px: solve p = C h - d(p) by fixed point (d is smooth, tens of um)."""
    P0 = (C @ np.c_[Hh, np.ones(len(Hh))].T)[:2].T
    if field is None or not len(Hh):
        return P0
    P = P0.copy()
    for _ in range(iters):
        P = P0 - field(P * UM / 1000) / UM
    return P


def fov_table():
    return [(int(r["fov"]), int(float(r["x0"])), int(float(r["y0"])))
            for r in csv.DictReader(open(s52.FOV_LIST)) if r["samp"] == SAMP]


def fov_piece(lab_c, x0, y0):
    blk = lab_c[y0 // 64:(y0 + FOV_PX) // 64, x0 // 64:(x0 + FOV_PX) // 64]
    v, c = np.unique(blk[blk > 0], return_counts=True)
    return int(v[np.argmax(c)]) if len(v) else 0


def smoke_fovs(fovs, lab_c):
    """A compact 2 x 3 block of FOVs near the middle of the largest piece (a window, so bins have neighbours)."""
    big = np.bincount(lab_c[lab_c > 0]).argmax()
    ins = [f for f in fovs if fov_piece(lab_c, f[1], f[2]) == big]
    cx, cy = np.median([f[1] for f in ins]), np.median([f[2] for f in ins])
    ins.sort(key=lambda f: np.hypot(f[1] - cx, f[2] - cy))
    return ins[:SMOKE_FOVS]


# ------------------------------------------------------------------------------------------------ register
def register_one(sid):
    t0 = time.time()
    r = inv_row(sid)
    t = s51.load_cosmx(SAMP)
    rgb6, um0 = s51.load_scan(os.path.join(s51.SCANS, r["file"]))
    T, M = t["mask"], s51.scan_mask(rgb6)
    mir = True          # the H&E scans are the mirror of slide-mm orientation (step 51, all 36 slides)
    scales = (1.0,) if r["accession"] == "CosMx" else s51.CLIN_SCALES
    dsc0, _, scale, A0 = s51.coarse_fit(T, M, (mir,), scales)
    if scale != 1.0:
        rgb6 = cv2.resize(rgb6, (round(rgb6.shape[1] * scale), round(rgb6.shape[0] * scale)), interpolation=cv2.INTER_AREA)
        M = s51.scan_mask(rgb6)
        um0 = um0 * scale
    Mm = np.fliplr(M) if mir else M
    Md = s51.scan_density(np.fliplr(rgb6) if mir else rgb6, Mm)
    A = s51.ecc(T, Mm, A0)
    if A is None or s51.dice(T, s51.warp_mask(Mm, A, T.shape)) < dsc0 - 0.02:
        A = A0
    pf = s51.fit_pieces(T, t["dens"], Mm, Md, A)
    lab_c = np.fliplr(pf["lab"])
    tfc, zc = s52.open_cosmx(SAMP)
    tfh, zh, um0h = open_scan(sid)
    prow, frows, nrows = [], [], []
    for k, Ak in sorted(pf["fits"].items()):
        C = s51.to_canvas_l0(Ak, mir, rgb6.shape[1], um0, T.shape[1], t["full_w"])
        row = dict(slide=sid, piece=k, scale=scale, dice_coarse=round(dsc0, 3),
                   dice_piece=pf["dice_pp"].get(k, "") if isinstance(pf["dice_pp"], dict) else "",
                   C_coarse=s52.mat_json(C))
        C, info = s52.refine_piece(zc, zh, um0h, C, lab_c, k, os.path.join(QA_REG, "piece_%s_%d.png" % (sid, k)), sid)
        row.update(info)
        row["C"] = s52.mat_json(C)
        fr, n1, n2, field = s52.field_piece(zc, zh, um0h, C, lab_c, k, sid, os.path.join(QA_REG, "field_%s_%d" % (sid, k)))
        for n in n1:
            n["pass"] = "p1"
        for n in n2:
            n["pass"] = "p2"
        fr["slide"] = sid
        prow.append(row); frows.append(fr); nrows += n1 + n2
        print("%s piece %d: scale %.2f | %s" % (sid, k, scale, {c: v for c, v in fr.items()
              if c in ("n_accepted_p1", "n_accepted_p2", "cv_err_tps_um_p1", "cv_err_tps_um_p2", "rho_bp_L4_piece_fit",
                       "rho_bp_L4_final", "final_pass", "median_disp_um_p2")}), flush=True)
    tfc.close(); tfh.close()
    def write(name, rows, first):
        cols = list(dict.fromkeys(first + [c for r in rows for c in r]))
        with open(os.path.join(REG, "%s_%s.csv" % (sid, name)), "w", newline="") as fh:
            w = csv.DictWriter(fh, cols, restval=""); w.writeheader(); w.writerows(rows)
    write("pieces", prow, ["slide", "piece"])
    write("field_fit", frows, ["slide", "piece"])
    write("field_nodes", nrows, ["samp", "piece", "pass", "x", "y", "dx_um", "dy_um", "accepted", "reason"])
    np.save(os.path.join(REG, sid + "_lab_c.npy"), lab_c)
    print("%s registered in %.0f s" % (sid, time.time() - t0), flush=True)
    return sid


def stage_register():
    os.makedirs(REG, exist_ok=True)
    os.makedirs(QA_REG, exist_ok=True)
    sids = [s[0] for s in SLIDES]
    n = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    if n > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(min(n, len(sids))) as pool:
            for sid in pool.imap_unordered(register_one, sids):
                print("done", sid, flush=True)
    else:
        for sid in sids:
            register_one(sid)


# ------------------------------------------------------------------------------------------------ cells
BLOCK_UM = 16.0                 # segmentation-free DAB map: block size
PIX_DAB = (0.05, 0.10)          # pixel DAB OD thresholds for the area fraction (rgb2hed units)


def nucleus_table(lab, hed, um_px):
    """Per Cellpose object (a nucleus, or the whole cell where DAB outlines it): centroid (px), area um^2, mean H
    and DAB OD in the object, mean DAB in a ring of RING_UM around it (the ring excludes every object)."""
    H, D = hed[..., 0], hed[..., 2]
    n = int(lab.max())
    if n == 0:
        return np.zeros((0, 7), np.float32)
    idx = np.arange(1, n + 1)
    ones = np.ones_like(lab, np.float32)
    area = ndimage.sum(ones, lab, idx)
    cy, cx = np.array(ndimage.center_of_mass(ones, lab, idx)).T
    h_nuc = ndimage.mean(H, lab, idx)
    d_nuc = ndimage.mean(D, lab, idx)
    r = max(1, int(round(RING_UM / um_px)))
    grown = ndimage.grey_dilation(lab, footprint=cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (2 * r + 1, 2 * r + 1)) > 0)
    ring = np.where(lab == 0, grown, 0)
    d_ring = ndimage.mean(D, ring, idx)
    d_ring = np.where(np.isfinite(d_ring), d_ring, d_nuc)
    return np.c_[cx, cy, area * um_px ** 2, h_nuc, d_nuc, d_ring, np.zeros(n)].astype(np.float32)


def dab_blocks(hed, rgb, um_px, bx0, by0, f, C, field, x0, y0, fov):
    """BLOCK_UM blocks of the crop: tissue fraction (not glass: summed RGB optical density > 0.15), mean DAB OD over
    tissue pixels, fraction of tissue pixels with DAB above each PIX_DAB; block centres onto the canvas, kept if
    inside the FOV."""
    od = -np.log(np.clip(rgb.astype(np.float32), 1, 255) / 255).sum(axis=2)
    tissue = (od > 0.15).astype(np.float32)
    D = hed[..., 2]
    b = max(1, int(round(BLOCK_UM / um_px)))
    nh, nw = D.shape[0] // b, D.shape[1] // b
    if nh == 0 or nw == 0:
        return np.zeros((0, 7), np.float32)
    def blk(a):
        return a[:nh * b, :nw * b].reshape(nh, b, nw, b).mean(axis=(1, 3))
    tf = blk(tissue)
    with np.errstate(invalid="ignore", divide="ignore"):
        dm = blk(D * tissue) / tf
        fr = [blk(((D > t) * tissue).astype(np.float32)) / tf for t in PIX_DAB]
    jj, ii = np.meshgrid(np.arange(nw), np.arange(nh))
    hs = (np.c_[jj.ravel(), ii.ravel()] * b + b / 2 + [bx0, by0]) * f
    P = scan_to_canvas(hs, C, field)
    ins = (P[:, 0] >= x0) & (P[:, 0] < x0 + FOV_PX) & (P[:, 1] >= y0) & (P[:, 1] < y0 + FOV_PX) & (tf.ravel() > 0.05)
    out = np.c_[P, tf.ravel(), dm.ravel(), fr[0].ravel(), fr[1].ravel(), np.full(len(P), fov)][ins]
    return np.nan_to_num(out).astype(np.float32)


def stage_cells():
    from cellpose import models
    import torch
    os.makedirs(os.path.join(OUT, "cells"), exist_ok=True)
    model = models.CellposeModel(gpu=torch.cuda.is_available())
    print("gpu", torch.cuda.is_available(), flush=True)
    fovs = fov_table()
    only = os.environ.get("S53_SLIDES")
    for sid, *_ in SLIDES:
        if only and sid not in only.split(","):
            continue
        reg = load_reg(sid)
        lab_c = np.load(os.path.join(REG, sid + "_lab_c.npy"))
        todo = smoke_fovs(fovs, lab_c) if SMOKE else fovs
        tf, zh, um0 = open_scan(sid)
        zp = zh[str(CELLPOSE_LEVEL)]
        f = 2 ** CELLPOSE_LEVEL
        um_px = um0 * f
        HH, WW = zp.shape[:2]
        rows, blocks, t0, n_fov = [], [], time.time(), 0
        for fov, x0, y0 in todo:
            k = fov_piece(lab_c, x0, y0)
            if k not in reg:
                continue
            C, field = reg[k]
            m = 20 / UM
            cor = np.array([[x0 - m, y0 - m], [x0 + FOV_PX + m, y0 - m], [x0 - m, y0 + FOV_PX + m], [x0 + FOV_PX + m, y0 + FOV_PX + m]])
            hc = canvas_to_scan(cor, C, field) / f
            bx0, by0 = int(max(np.floor(hc[:, 0].min()), 0)), int(max(np.floor(hc[:, 1].min()), 0))
            bx1, by1 = int(min(np.ceil(hc[:, 0].max()), WW)), int(min(np.ceil(hc[:, 1].max()), HH))
            if bx1 - bx0 < 50 or by1 - by0 < 50:
                continue
            rgb = np.asarray(zp[by0:by1, bx0:bx1])
            from skimage.color import rgb2hed
            hed = rgb2hed(rgb).astype(np.float32)
            blocks.append(dab_blocks(hed, rgb, um_px, bx0, by0, f, C, field, x0, y0, fov))
            lab = np.asarray(model.eval(rgb, channel_axis=2)[0]).astype(np.int32)
            tab = nucleus_table(lab, hed, um_px)
            if not len(tab):
                continue
            hs = (tab[:, :2] + [bx0, by0]) * f + (f - 1) / 2                  # scan L0 px
            P = scan_to_canvas(hs, C, field)
            ins = (P[:, 0] >= x0) & (P[:, 0] < x0 + FOV_PX) & (P[:, 1] >= y0) & (P[:, 1] < y0 + FOV_PX)
            tab = tab[ins]
            tab[:, 0:2] = P[ins]
            tab[:, 6] = fov
            Paff = scan_to_canvas(hs[ins], C, None)                         # the piece affine alone, no field
            rows.append(np.c_[tab, hs[ins], Paff])
            n_fov += 1
            if n_fov % 25 == 0 or SMOKE:
                print("%s: %d FOVs, %d nuclei, %.1f s/FOV" % (sid, n_fov, sum(len(r) for r in rows), (time.time() - t0) / n_fov), flush=True)
        tf.close()
        A = np.concatenate(rows) if rows else np.zeros((0, 11), np.float32)
        np.savez_compressed(os.path.join(OUT, "cells", sid + ".npz"), nuclei=A.astype(np.float32),
                            cols=np.array(["x", "y", "area_um2", "h_nuc", "dab_nuc", "dab_ring", "fov", "scan_x", "scan_y", "x_affine", "y_affine"]),
                            um_px=um_px, n_fov=n_fov,
                            blocks=np.concatenate(blocks).astype(np.float32) if blocks else np.zeros((0, 7), np.float32),
                            block_cols=np.array(["x", "y", "tissue_frac", "dab_mean", "dab_frac_0.05", "dab_frac_0.10", "fov"]))
        print("%s: %d nuclei in %d FOVs, %.0f s" % (sid, len(A), n_fov, time.time() - t0), flush=True)


# ------------------------------------------------------------------------------------------------ bins
def otsu_1d(v):
    v = v[np.isfinite(v)]
    h, e = np.histogram(v, 256)
    c = (e[:-1] + e[1:]) / 2
    w = np.cumsum(h); w2 = w[-1] - w
    m = np.cumsum(h * c); mt = m[-1]
    with np.errstate(divide="ignore", invalid="ignore"):
        between = (mt * w / w[-1] - m) ** 2 / (w * w2)
    return float(c[np.nanargmax(between[:-1])])


def cosmx_layers():
    """Canvas-px point sets for the CosMx side (IB1)."""
    fx = {f: (x0, y0) for f, x0, y0 in fov_table()}
    nuc = []
    for p in sorted(os.listdir(DATA + "/output/49_t_census")):
        if p.startswith("nuclei_") and p.endswith(".csv"):
            for r in csv.DictReader(open(DATA + "/output/49_t_census/" + p)):
                if r["samp"] == SAMP:
                    x0, y0 = fx[int(r["fov"])]
                    nuc.append((x0 + float(r["x_local"]), y0 + float(r["y_local"]), float(r["area_um2"])))
    nuc = np.array(nuc, np.float32)
    # cells: lr_cells (slide mm, defect flag) joined to step 49 (label-free T markers, depth); mm -> canvas by the
    # exact affine fitted on step 29's cells (residual 0.02 px)
    c49 = {}
    for r in csv.DictReader(gzip.open(DATA + "/output/49_t_census/cells.csv.gz", "rt")):
        if r["samp"] == SAMP:
            c49[r["cell_id"]] = (float(r["depth"] or 0), float(r["t4"] or 0), float(r["b4"] or 0))
    src = {r["cell_id"]: (float(r["X_px"]), float(r["Y_px"]), float(r["chemo"] or 0))
           for r in csv.DictReader(gzip.open(DATA + "/output/29_bright_cells/source_cells.csv.gz", "rt")) if r["samp"] == SAMP}
    cells, J = [], []
    for r in csv.DictReader(gzip.open(DATA + "/output/22_lr/lr_cells.csv.gz", "rt")):
        if r["samp"] != SAMP:
            continue
        xm, ym = float(r["x_slide_mm"]), float(r["y_slide_mm"])
        d = c49.get(r["cell_id"], (np.nan, np.nan, np.nan))
        cells.append((xm, ym, r["is_defect"] == "TRUE", *d))
        if r["cell_id"] in src:
            J.append((xm, ym, src[r["cell_id"]][0], src[r["cell_id"]][1]))
    J = np.array(J)
    B = np.linalg.lstsq(np.c_[J[:, :2], np.ones(len(J))], J[:, 2:], rcond=None)[0]
    res = float(np.median(np.hypot(*(np.c_[J[:, :2], np.ones(len(J))] @ B - J[:, 2:]).T)))
    assert res < 1, res
    cells = np.array(cells, np.float64)
    xy = np.c_[cells[:, :2], np.ones(len(cells))] @ B
    cells = np.c_[xy, cells[:, 2:]]                               # x, y, defect, depth, t4, b4
    tx = []
    for r in csv.DictReader(gzip.open(DATA + "/output/29_bright_cells/ib1_chemokine_tx.csv.gz", "rt")):
        tx.append((float(r["X_px"]), float(r["Y_px"])))
    tx = np.array(tx, np.float32)
    bright = np.array([(v[0], v[1]) for v in src.values() if v[2] >= 50], np.float32)
    return dict(nuc=nuc, cells=cells, tx=tx, bright=bright, mm_affine=B, mm_resid_px=res)


def shift_null(a, b, ok, n=200, lo_um=1500, hi_um=4000, bin_um=400, seed=53):
    """Spearman of map a vs map b over bins ok; null: b moved by a random 1.5-4 mm shift (bins that fall off
    the tissue are dropped; a shift keeping < 30% of the bins is redrawn)."""
    from scipy.stats import spearmanr
    rho = spearmanr(a[ok], b[ok]).correlation if ok.sum() > 5 else np.nan
    rng = np.random.default_rng(seed)
    null, tries = [], 0
    while len(null) < n and tries < 20 * n:
        tries += 1
        r_, th = rng.uniform(lo_um, hi_um) / bin_um, rng.uniform(0, 2 * np.pi)
        dy, dx = int(round(r_ * np.sin(th))), int(round(r_ * np.cos(th)))
        bs = np.full_like(b, np.nan); oks = np.zeros_like(ok)
        H, W = b.shape
        ys, xs = slice(max(dy, 0), H + min(dy, 0)), slice(max(dx, 0), W + min(dx, 0))
        yd, xd = slice(max(-dy, 0), H + min(-dy, 0)), slice(max(-dx, 0), W + min(-dx, 0))
        bs[ys, xs] = b[yd, xd]; oks[ys, xs] = ok[yd, xd]
        m = ok & oks
        if m.sum() < 0.3 * ok.sum() or m.sum() < 6:
            continue
        null.append(spearmanr(a[m], bs[m]).correlation)
    null = np.array(null)
    p = (1 + np.sum(np.abs(null) >= abs(rho))) / (1 + len(null)) if len(null) else np.nan
    return rho, p, len(null), float(np.nanpercentile(np.abs(null), 95)) if len(null) else np.nan


def stage_bins():
    L = cosmx_layers()
    ihc = {}
    thr_rows = []
    for sid, *_ in SLIDES:
        p = os.path.join(OUT, "cells", sid + ".npz")
        if not os.path.exists(p):
            continue
        z = np.load(p)
        A = z["nuclei"]
        ihc[sid] = A
        if sid in MARKER:
            dab = np.maximum(A[:, 5], A[:, 4])                  # membrane markers: the stronger of ring and nucleus
            v = np.log(np.clip(dab, 1e-4, None))
            t = otsu_1d(v)
            row = dict(slide=sid, read="max(ring, object) DAB OD", log_otsu=round(t, 3),
                       otsu_od=round(float(np.exp(t)), 4), n=len(A))
            for mlt in THR_MULT:
                row["frac_pos_x%g" % mlt] = round(float(np.mean(dab > mlt * np.exp(t))), 4)
                row["n_pos_large80_x%g" % mlt] = int(((dab > mlt * np.exp(t)) & (A[:, 2] >= 80)).sum())
            thr_rows.append(row)
    with open(os.path.join(OUT, "thresholds.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(thr_rows[0])); w.writeheader(); w.writerows(thr_rows)
    thr = {r["slide"]: r["otsu_od"] * POS_MULT[r["slide"]] for r in thr_rows}
    blocks = {sid: np.load(os.path.join(OUT, "cells", sid + ".npz"))["blocks"] for sid in ihc}
    # whole-tissue numbers
    summ = []
    for sid, A in ihc.items():
        r = dict(slide=sid, n_nuclei=len(A), median_area_um2=round(float(np.median(A[:, 2])), 1),
                 p95_area_um2=round(float(np.percentile(A[:, 2], 95)), 1))
        if sid in thr:
            pos = np.maximum(A[:, 5], A[:, 4]) > thr[sid]
            r.update(threshold_x_otsu=POS_MULT[sid], frac_pos=round(float(pos.mean()), 4), n_pos=int(pos.sum()))
            Bk = blocks[sid]
            if len(Bk):
                tmm = float((Bk[:, 2] * (BLOCK_UM / 1000) ** 2).sum())
                r.update(tissue_mm2=round(tmm, 2), dab_area_frac_0_05=round(float((Bk[:, 2] * Bk[:, 4]).sum() / Bk[:, 2].sum()), 4),
                         dab_area_frac_0_10=round(float((Bk[:, 2] * Bk[:, 5]).sum() / Bk[:, 2].sum()), 4),
                         objects_per_mm2=round(len(A) / tmm, 0), large80_pos_per_mm2=round(float((pos & (A[:, 2] >= 80)).sum()) / tmm, 2))
            for c in LARGE_UM2:
                r["n_pos_area_ge_%d" % c] = int((pos & (A[:, 2] >= c)).sum())
                r["frac_pos_among_area_ge_%d" % c] = round(float(pos[A[:, 2] >= c].mean()), 4) if (A[:, 2] >= c).any() else ""
        summ.append(r)
    cm = L["cells"]
    summ.append(dict(slide="CosMx_DNA_nuclei", n_nuclei=len(L["nuc"]), median_area_um2=round(float(np.median(L["nuc"][:, 2])), 1),
                     p95_area_um2=round(float(np.percentile(L["nuc"][:, 2], 95)), 1)))
    with open(os.path.join(OUT, "slide_summary.csv"), "w", newline="") as fh:
        cols = list(dict.fromkeys(c for r in summ for c in r))
        w = csv.DictWriter(fh, cols, restval=""); w.writeheader(); w.writerows(summ)
    # bins
    allx = np.concatenate([L["nuc"][:, 0]] + [A[:, 0] for A in ihc.values()])
    ally = np.concatenate([L["nuc"][:, 1]] + [A[:, 1] for A in ihc.values()])
    X0, Y0 = float(allx.min()), float(ally.min())
    cor_rows = []
    for bu in BINS_UM:
        b = bu / UM
        W, H = int((allx.max() - X0) // b) + 1, int((ally.max() - Y0) // b) + 1
        def grid(x, y, w=None):
            g = np.zeros((H, W))
            ix = np.clip(((x - X0) // b).astype(int), 0, W - 1); iy = np.clip(((y - Y0) // b).astype(int), 0, H - 1)
            np.add.at(g, (iy, ix), 1 if w is None else w)
            return g
        G = {}
        G["cosmx_nuclei"] = grid(L["nuc"][:, 0], L["nuc"][:, 1])
        G["cosmx_nuclei_large"] = grid(L["nuc"][:, 0], L["nuc"][:, 1], (L["nuc"][:, 2] >= LARGE_UM2[0]).astype(float))
        okc = np.isfinite(cm[:, 3])
        G["cosmx_cells"] = grid(cm[:, 0], cm[:, 1])
        G["cosmx_defect"] = grid(cm[:, 0], cm[:, 1], cm[:, 2])
        G["cosmx_depth"] = grid(cm[okc, 0], cm[okc, 1], cm[okc, 3])
        G["cosmx_t4"] = grid(cm[okc, 0], cm[okc, 1], cm[okc, 4])
        G["cosmx_b4"] = grid(cm[okc, 0], cm[okc, 1], cm[okc, 5])
        G["chemokine_tx"] = grid(L["tx"][:, 0], L["tx"][:, 1])
        G["bright_sources"] = grid(L["bright"][:, 0], L["bright"][:, 1]) if len(L["bright"]) else np.zeros((H, W))
        for sid, A in ihc.items():
            G[sid + "_nuclei"] = grid(A[:, 0], A[:, 1])
            G[sid + "_nuclei_affine"] = grid(A[:, 9], A[:, 10])
            Bk = blocks[sid]
            if len(Bk):
                a_blk = (BLOCK_UM / 1000) ** 2                                    # mm^2 per block (scan um)
                G[sid + "_tissue_mm2"] = grid(Bk[:, 0], Bk[:, 1], Bk[:, 2] * a_blk)
                G[sid + "_dab_sum"] = grid(Bk[:, 0], Bk[:, 1], Bk[:, 2] * Bk[:, 3])
                G[sid + "_dabfrac_sum"] = grid(Bk[:, 0], Bk[:, 1], Bk[:, 2] * Bk[:, 4])
                G[sid + "_tissue_w"] = grid(Bk[:, 0], Bk[:, 1], Bk[:, 2])
            if sid in thr:
                pos = (np.maximum(A[:, 5], A[:, 4]) > thr[sid]).astype(float)
                G[sid + "_pos"] = grid(A[:, 0], A[:, 1], pos)
                for c in LARGE_UM2:
                    G[sid + "_pos_large%d" % c] = grid(A[:, 0], A[:, 1], pos * (A[:, 2] >= c))
        # coverage: a bin is used if CosMx imaged >= 50% of it (nucleus density vs the tissue median) -- set per pair below
        dens_c = G["cosmx_nuclei"]
        full = np.median(dens_c[dens_c > 0]) if (dens_c > 0).any() else 1
        cov_c = dens_c >= 0.5 * full
        with np.errstate(divide="ignore", invalid="ignore"):
            D = dict(G)
            D["cosmx_defect_frac"] = G["cosmx_defect"] / G["cosmx_cells"]
            D["cosmx_T_rate"] = 1000 * G["cosmx_t4"] / G["cosmx_depth"]
            D["cosmx_B_rate"] = 1000 * G["cosmx_b4"] / G["cosmx_depth"]
            D["cosmx_large_frac"] = G["cosmx_nuclei_large"] / G["cosmx_nuclei"]
            for sid in ihc:
                if sid in thr:
                    D[sid + "_frac_pos"] = G[sid + "_pos"] / G[sid + "_nuclei"]
                    for c in LARGE_UM2:
                        D[sid + "_large%d_per_1000" % c] = 1000 * G[sid + "_pos_large%d" % c] / G[sid + "_nuclei"]
                        if sid + "_tissue_mm2" in G:
                            D[sid + "_large%d_per_mm2" % c] = G[sid + "_pos_large%d" % c] / G[sid + "_tissue_mm2"]
                if sid + "_tissue_w" in G:
                    D[sid + "_dab_mean"] = G[sid + "_dab_sum"] / G[sid + "_tissue_w"]
                    D[sid + "_dab_area_frac"] = G[sid + "_dabfrac_sum"] / G[sid + "_tissue_w"]
        iy, ix = np.nonzero(np.ones((H, W)))
        with open(os.path.join(OUT, "bins_%d.csv" % bu), "w", newline="") as fh:
            keys = sorted(D)
            w = csv.writer(fh); w.writerow(["bin_um", "ix", "iy", "x_canvas", "y_canvas", "cosmx_covered"] + keys)
            for a, c in zip(iy, ix):
                w.writerow([bu, c, a, round(X0 + (c + 0.5) * b, 1), round(Y0 + (a + 0.5) * b, 1), bool(cov_c[a, c])] +
                           [("" if not np.isfinite(D[k][a, c]) else round(float(D[k][a, c]), 5)) for k in keys])
        # correlations (descriptive; the shift null is the p-value)
        def ok_for(sid):
            d = G[sid + "_nuclei"]
            fullh = np.median(d[d > 0]) if (d > 0).any() else 1
            return cov_c & (d >= 0.5 * fullh)
        pairs = []
        for sid in ihc:
            pairs.append((sid + "_nuclei", "cosmx_nuclei", sid, "nucleus density, field (calibration)"))
            pairs.append((sid + "_nuclei_affine", "cosmx_nuclei", sid, "nucleus density, piece affine only (calibration)"))
        if "A1_CD3" in ihc:
            for tgt, what in [("cosmx_T_rate", "RNA T-marker rate (label-free, per 1000 tx)"),
                              ("cosmx_defect_frac", "defect (cluster i) fraction"),
                              ("cosmx_B_rate", "RNA B-marker rate (per 1000 tx)"),
                              ("cosmx_nuclei", "CosMx DNA nucleus density")]:
                pairs.append(("A1_CD3_frac_pos", tgt, "A1_CD3", "CD3+ cell fraction vs " + what))
                pairs.append(("A1_CD3_dab_area_frac", tgt, "A1_CD3", "CD3 DAB area fraction vs " + what))
        if "A1_CD30" in ihc:
            for src_ in ("A1_CD30_large80_per_mm2", "A1_CD30_large50_per_mm2", "A1_CD30_dab_area_frac"):
                for tgt, what in [("chemokine_tx", "CCL17+CCL22 molecules"), ("bright_sources", "bright chemokine sources (>= 50)"),
                                  ("cosmx_large_frac", "CosMx large-nucleus fraction")]:
                    pairs.append((src_, tgt, "A1_CD30", src_.replace("A1_CD30_", "CD30 ") + " vs " + what))
        for a_k, b_k, sid, label in pairs:
            ok = ok_for(sid) & np.isfinite(D[a_k]) & np.isfinite(D[b_k])
            rho, p, nn, n95 = shift_null(D[a_k], D[b_k], ok, bin_um=bu, n=100 if SMOKE else 200)
            cor_rows.append(dict(bin_um=bu, x=a_k, y=b_k, label=label, n_bins=int(ok.sum()), rho=round(float(rho), 3),
                                 p_shift=round(float(p), 4) if np.isfinite(p) else "", n_null=nn,
                                 null_abs95=round(n95, 3) if np.isfinite(n95) else ""))
            print(cor_rows[-1], flush=True)
    with open(os.path.join(OUT, "cor.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(cor_rows[0])); w.writeheader(); w.writerows(cor_rows)
    gallery()


def gallery(n=24, crop_um=60):
    """QA: the CD30+ nuclei with the largest area, cropped from the scan (DAB brown, counterstain blue), and a
    random sample of CD3+ and CD3- calls, so the thresholds can be checked by eye."""
    thr = {r["slide"]: float(r["otsu_od"]) * POS_MULT[r["slide"]] for r in csv.DictReader(open(os.path.join(OUT, "thresholds.csv")))}
    for sid in thr:
        A = np.load(os.path.join(OUT, "cells", sid + ".npz"))["nuclei"]
        pos = np.maximum(A[:, 5], A[:, 4]) > thr[sid]
        rng = np.random.default_rng(1)
        if sid == "A1_CD30":
            sets = [("largest CD30+", np.argsort(-(A[:, 2] * pos))[:n]), ("random CD30-", rng.choice(np.nonzero(~pos)[0], n // 2, replace=False))]
        else:
            sets = [("random %s+" % sid[3:], rng.choice(np.nonzero(pos)[0], n // 2, replace=False)),
                    ("random %s-" % sid[3:], rng.choice(np.nonzero(~pos)[0], n // 2, replace=False))]
        tf, zh, um0 = open_scan(sid)
        z0 = zh["0"]
        c = int(crop_um / um0)
        tiles = []
        for name, ids in sets:
            for i in ids:
                x, y = int(A[i, 7]), int(A[i, 8])
                im = np.asarray(z0[max(y - c // 2, 0):y + c // 2, max(x - c // 2, 0):x + c // 2])
                im = Image.fromarray(im).resize((160, 160))
                ImageDraw.Draw(im).text((3, 3), "%s %.0f" % (name.split()[1], A[i, 2]), fill="black")
                tiles.append(im)
        tf.close()
        cols = 8
        S = Image.new("RGB", (cols * 164, ((len(tiles) + cols - 1) // cols) * 164), "white")
        for j, im in enumerate(tiles):
            S.paste(im, ((j % cols) * 164, (j // cols) * 164))
        S.save(os.path.join(OUT, "qa", "gallery_%s.png" % sid))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(os.path.join(OUT, "qa"), exist_ok=True)
    dict(register=stage_register, cells=stage_cells, bins=stage_bins)[STAGE]()
