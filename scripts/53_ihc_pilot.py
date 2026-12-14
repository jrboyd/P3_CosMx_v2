"""Step 53: IHC pilot -- cell-type fractions and positional trends from the 2024 clinical IHC, compared with CosMx
at region level. Pilot: IB1 only (source block excision_IB1 A1), CD3 (T cells) and CD30 (HRS cells), with the two
A1 H&E levels and the CosMx-section H&E as registration / depth calibration.

Why region level: every glass slide is its own section. The CosMx-section H&Es are serial sections (step 52), and
the 2024 slides are other levels of the block, cut a year earlier, at unknown depth. No cell can be matched; only
regions can, and the calibration below says how small a region can be.

STAGES (argv[2]); run from the data folder, OUT = output/53_ihc_pilot[_smoke]:
  chain    (CPU, tried and failed -- see the RESULT note above chain_one) 2024 slides -> A1 H&E L21 -> CosMx.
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
# CD30: a fixed OD, because the whole-slide Otsu splits the background mode (OD 0.0012 -> 95% "positive"); 0.038 is
# 2 x the smoke window's Otsu, the threshold the smoke galleries were checked at. CD3 keeps 1 x Otsu (stable: 0.079
# smoke, 0.086 full).
FIXED_THR = {"A1_CD30": 0.038}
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


# ------------------------------------------------------------------------------------------------ chain
# The 2024 slides fitted directly to CosMx by outline (register) fail: IB1's tissue is nearly round, so the outline
# hardly constrains rotation (A1 H&E level 1 came out 34 deg from level 21), and these levels share too little
# 25-200 um structure with the CosMx section for the band-passed refinement to correct it. Level 21 is the one
# 2024 slide whose direct fit calibrates (nucleus density vs CosMx rho 0.67 at 800 um). The 2024 slides are sister
# levels of one block, so the chain stage registers each to level 21 by internal structure, then composes with
# level 21's fit: canvas p <-> L21 h21 = C21^-1 (p + d(p)), h21 = A h  =>  C = C21 A, same field d.
# RESULT (2026-12-14): NOT USABLE. Per piece (pen ink and control tissue removed, pieces paired by size; areas match
# within 0-7%), the rotation x mirror sweep of band-passed hematoxylin has no distinct peak in any band tried
# (25-200, 50-400, 100-800, 200-1500 um): best scores 0.05-0.30 with runners-up within 0.01-0.03 at unrelated angles,
# and the best angle changes with the band. The sister levels share no structure that fixes rotation. The stage is
# kept as the record; its outputs are not used (reg/ holds the register stage's fits).
CHAIN_REF = "A1_HE_L21"
CHAIN_SIDS = ("A1_HE_L1", "A1_CD3", "A1_CD30")


def slide_rgb(sid, L):
    """Whole slide RGB at NDPI level L (the pyramids stop at level 5: coarser levels by area resize), um/px."""
    tf, zh, um0 = open_scan(sid)
    nlev = len([k for k in zh.keys() if k.isdigit()])
    Lr = min(L, nlev - 1)
    rgb = np.asarray(zh[str(Lr)])
    tf.close()
    if Lr < L:
        f = 2 ** (L - Lr)
        rgb = cv2.resize(rgb[:rgb.shape[0] // f * f, :rgb.shape[1] // f * f], (rgb.shape[1] // f, rgb.shape[0] // f),
                         interpolation=cv2.INTER_AREA)
    return rgb, um0 * 2 ** L


def case_pieces(rgb, um, n=2):
    """Label image of the n largest tissue pieces (1 = largest). Pen ink (dark, or blue / green marker) is removed
    first; the control tissue, the pen line and the '+' on the 2024 IHC slides are then smaller than the case's
    two pieces and drop out."""
    x = rgb.astype(np.int16)
    od = -np.log(np.clip(rgb.astype(np.float32) / 255.0, 1e-3, 1)).sum(2)
    ink = (x.min(2) < 50) | (x[..., 2] - x[..., 0] > 100) | (x[..., 1] - x[..., 0] > 40)
    ink = ndimage.binary_dilation(ink, iterations=max(1, int(30 / um)))
    odb = cv2.GaussianBlur(od, (0, 0), 2)
    bg = float(np.percentile(odb, 5))      # glass: the faintest 5% (scans differ in background; tissue can fill most of the frame)
    m = (odb > bg + 0.15) & ~ink
    m = ndimage.binary_fill_holes(ndimage.binary_closing(ndimage.binary_opening(m, iterations=2), iterations=3))
    lab, k = ndimage.label(m)
    sz = np.bincount(lab.ravel()); sz[0] = 0
    keep = np.argsort(-sz)[:n]
    out = np.zeros(lab.shape, np.uint8)
    for j, c in enumerate(keep):
        if sz[c] > 0:
            out[lab == c] = j + 1
    return out, [int(sz[c]) for c in keep]


def hem_crop(rgb, box):
    from skimage.color import rgb2hed
    y0, y1, x0, x1 = box
    return rgb2hed(rgb[y0:y1, x0:x1])[..., 0].astype(np.float32)


def lvl_S(L):
    """3x3: level-L px -> L0 px (pixel centres)."""
    f = 2.0 ** L
    return np.array([[f, 0, (f - 1) / 2], [0, f, (f - 1) / 2], [0, 0, 1]])


def rot_about(a_deg, cin, cout, mirror):
    """3x3: (optionally x-mirrored about cin) rotation by a about cin, cin -> cout."""
    t = np.deg2rad(a_deg)
    R = np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])
    Fm = np.diag([-1.0, 1, 1]) if mirror else np.eye(3)
    T1 = np.array([[1, 0, -cin[0]], [0, 1, -cin[1]], [0, 0, 1]])
    T2 = np.array([[1, 0, cout[0]], [0, 1, cout[1]], [0, 0, 1]])
    return T2 @ R @ Fm @ T1


def xcorr_peak(t, w):
    """Circular FFT cross-correlation on zero-padded arrays; returns (score, dx, dy) moving w onto t."""
    H, W = t.shape
    P = (2 * H, 2 * W)
    F = np.fft.rfft2(t, P) * np.conj(np.fft.rfft2(w, P))
    c = np.fft.irfft2(F, P)
    iy, ix = np.unravel_index(np.argmax(c), c.shape)
    dy = iy if iy < H else iy - P[0]
    dx = ix if ix < W else ix - P[1]
    return float(c[iy, ix] / (np.linalg.norm(t) * np.linalg.norm(w) + 1e-9)), dx, dy


def sweep(t, w, wm, angles, mirrors):
    """Best (score, angle, mirror, 3x3 level px w -> t) over rotations about w's tissue centroid."""
    cy, cx = [float(v.mean()) for v in np.nonzero(wm)]
    cout = (t.shape[1] / 2, t.shape[0] / 2)
    best = (-1, None, None, None)
    for mir in mirrors:
        for a in angles:
            M = rot_about(a, (cx, cy), cout, mir)
            r = cv2.warpAffine(w, M[:2].astype(np.float32), (t.shape[1], t.shape[0]))
            sc, dx, dy = xcorr_peak(t, r)
            if sc > best[0]:
                Tm = np.array([[1, 0, dx], [0, 1, dy], [0, 0, 1]], float)
                best = (sc, a, mir, Tm @ M)
    return best


def ecc_refine(t, tm, w, wm, A):
    """ECC affine (w -> t, 3x3 level px) from A; returns (A, rho_before, rho_after, accepted)."""
    Winv = np.linalg.inv(A)[:2].astype(np.float32)          # ECC warp: t coords -> w coords
    def rho(Wi):
        r = cv2.warpAffine(w, Wi, (t.shape[1], t.shape[0]), flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP)
        rm = cv2.warpAffine(wm.astype(np.uint8), Wi, (t.shape[1], t.shape[0]), flags=cv2.INTER_NEAREST | cv2.WARP_INVERSE_MAP) > 0
        m = tm & rm
        return float(np.corrcoef(t[m], r[m])[0, 1]) if m.sum() > 100 else float("nan")
    r0 = rho(Winv)
    crit = (cv2.TERM_CRITERIA_EPS | cv2.TERM_CRITERIA_COUNT, 200, 1e-6)
    try:
        _, W = cv2.findTransformECCWithMask(t, w, tm.astype(np.uint8), wm.astype(np.uint8), Winv.copy(),
                                            cv2.MOTION_AFFINE, crit, 5)
    except cv2.error:
        return A, r0, float("nan"), False
    r1 = rho(W)
    D = H3f(W) @ A                                           # residual (w -> w); should be near identity
    ok, *_ = s52.affine_ok(D[:2], 1e9)
    if not (np.isfinite(r1) and r1 > r0 and ok):
        return A, r0, r1, False
    return np.linalg.inv(H3f(W)), r0, r1, True


def H3f(W):
    return np.vstack([np.asarray(W, float), [0, 0, 1]])


def piece_box(m, pad):
    ys, xs = np.nonzero(m)
    return (max(ys.min() - pad, 0), min(ys.max() + 1 + pad, m.shape[0]), max(xs.min() - pad, 0), min(xs.max() + 1 + pad, m.shape[1]))


def Tr(x, y):
    return np.array([[1, 0, x], [0, 1, y], [0, 0, 1]], float)


def chain_one(sid):
    """Per case piece: rotation x mirror sweep (level 6), then ECC affine at levels 5 and 4, on band-passed
    hematoxylin, moving piece -> reference piece; composed with the reference's fit onto CosMx."""
    t0 = time.time()
    LV = (6, 5, 4)
    R = {L: slide_rgb(CHAIN_REF, L) for L in LV}
    Mv = {L: slide_rgb(sid, L) for L in LV}
    um = {L: R[L][1] for L in LV}
    assert abs(R[6][1] - Mv[6][1]) / R[6][1] < 0.01, "pixel sizes differ"
    labR, szR = case_pieces(R[6][0], um[6])
    labM, szM = case_pieces(Mv[6][0], um[6])
    def lab_at(lab, L, shape):
        return cv2.resize(lab, (shape[1], shape[0]), interpolation=cv2.INTER_NEAREST)
    # reference piece -> CosMx piece, through the reference's own fits
    reg21 = load_reg(CHAIN_REF)
    lab_c = np.load(os.path.join(REG, CHAIN_REF + "_lab_c.npy"))
    S6 = lvl_S(6)
    ref2cosmx = {}
    for i in (1, 2):
        ys, xs = np.nonzero(labR == i)
        h0 = S6 @ np.c_[xs, ys, np.ones(len(xs))].T
        best = (0, None)
        for k, (C21, _) in reg21.items():
            p = (C21 @ h0)[:2] / 64
            ok = (p[0] >= 0) & (p[0] < lab_c.shape[1]) & (p[1] >= 0) & (p[1] < lab_c.shape[0])
            hit = int((lab_c[p[1][ok].astype(int), p[0][ok].astype(int)] == k).sum())
            if hit > best[0]:
                best = (hit, k)
        ref2cosmx[i] = (best[1], best[0] / max(len(xs), 1))
    prow = []
    for i in (1, 2):                                   # pieces paired by size rank
        j = i
        info = dict(slide=sid, chain_ref=CHAIN_REF, ref_piece=i, mov_piece=j, area_ratio=round(szM[j - 1] / szR[i - 1], 3),
                    cosmx_piece=ref2cosmx[i][0], cosmx_overlap=round(ref2cosmx[i][1], 3))
        # level 6 sweep on crops
        mR, mM = labR == i, labM == j
        bR, bM = piece_box(mR, int(300 / um[6])), piece_box(mM, int(300 / um[6]))
        t = s52.bandpass(hem_crop(R[6][0], bR), mR[bR[0]:bR[1], bR[2]:bR[3]], um[6], s52.BAND[5])
        wm = mM[bM[0]:bM[1], bM[2]:bM[3]]
        w = s52.bandpass(hem_crop(Mv[6][0], bM), wm, um[6], s52.BAND[5])
        sc, a, mir, Ac = sweep(t, w, wm, np.arange(0, 360, 2.0), (False, True))
        sc2, a2, _, Ac2 = sweep(t, w, wm, np.arange(a - 2, a + 2.01, 0.5), (mir,))
        if sc2 > sc:
            sc, a, Ac = sc2, a2, Ac2
        alt = [sweep(t, w, wm, [b], (m_,))[0] for m_ in (False, True) for b in np.arange(0, 360, 6.0)
               if m_ != mir or min(abs(b - a) % 360, 360 - abs(b - a) % 360) > 20]
        info.update(sweep_angle=round(float(a), 1), sweep_mirror=mir, sweep_score=round(sc, 3), sweep_runner_up=round(max(alt), 3))
        A = Tr(bR[2], bR[0]) @ Ac @ np.linalg.inv(Tr(bM[2], bM[0]))      # moving L6 px -> reference L6 px
        A0 = S6 @ A @ np.linalg.inv(S6)                                      # L0 -> L0
        for L in (5, 4):
            S = lvl_S(L)
            AL = np.linalg.inv(S) @ A0 @ S
            lR, lM = lab_at(labR, L, R[L][0].shape) == i, lab_at(labM, L, Mv[L][0].shape) == j
            bR, bM = piece_box(lR, int(200 / um[L])), piece_box(lM, int(200 / um[L]))
            tm = lR[bR[0]:bR[1], bR[2]:bR[3]]
            t = s52.bandpass(hem_crop(R[L][0], bR), tm, um[L], s52.BAND[L])
            wcm = lM[bM[0]:bM[1], bM[2]:bM[3]]
            wc = s52.bandpass(hem_crop(Mv[L][0], bM), wcm, um[L], s52.BAND[L])
            O, Ow = Tr(bR[2], bR[0]), Tr(bM[2], bM[0])
            Minv = (np.linalg.inv(Ow) @ np.linalg.inv(AL) @ O)[:2].astype(np.float32)   # ref crop px -> moving crop px
            fl = cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP
            wr = cv2.warpAffine(wc, Minv, (t.shape[1], t.shape[0]), flags=fl)
            wrm = cv2.warpAffine(wcm.astype(np.uint8), Minv, (t.shape[1], t.shape[0]), flags=cv2.INTER_NEAREST | cv2.WARP_INVERSE_MAP) > 0
            W, r0, r1 = s52.ecc_affine(t, wr, tm, wrm, iters=200)
            ok = W is not None and np.isfinite(r1) and r1 > r0 and s52.affine_ok(W, 300 / um[L])[0]
            if ok:
                AL = O @ np.linalg.inv(H3f(W)) @ np.linalg.inv(O) @ AL
                wr = cv2.warpAffine(wc, (np.linalg.inv(Ow) @ np.linalg.inv(AL) @ O)[:2].astype(np.float32), (t.shape[1], t.shape[0]), flags=fl)
            info.update({"rho_L%d_before" % L: round(r0, 3), "rho_L%d_after" % L: round(r1, 3) if np.isfinite(r1) else "",
                         "accepted_L%d" % L: bool(ok)})
            A0 = S @ AL @ np.linalg.inv(S)
        # QA at level 4: reference (magenta) vs moving warped onto it (green)
        def u8(x, m):
            lo, hi = np.percentile(x[m], (2, 98)) if m.any() else (0, 1)
            return np.clip(255 * (x - lo) / (hi - lo + 1e-9), 0, 255).astype(np.uint8)
        im = np.dstack([u8(t, tm), u8(wr, tm), u8(t, tm)])
        f = 1400 / max(im.shape[:2])
        cv2.imwrite(os.path.join(QA_REG, "chain_%s_%d.png" % (sid, i)), cv2.resize(im, None, fx=f, fy=f, interpolation=cv2.INTER_AREA)[..., ::-1])
        k = info["cosmx_piece"]
        info.update(piece=k, A_to_ref=s52.mat_json(A0), C=s52.mat_json(reg21[k][0] @ A0))
        prow.append(info)
        print(sid, {c: v for c, v in info.items() if c not in ("A_to_ref", "C")}, flush=True)
    assert len({r["piece"] for r in prow}) == len(prow), "two reference pieces map to one CosMx piece"
    os.makedirs(os.path.join(REG, "outline"), exist_ok=True)
    for suf in ("_pieces.csv", "_field_fit.csv", "_field_nodes.csv", "_lab_c.npy"):
        src = os.path.join(REG, sid + suf)
        if os.path.exists(src) and not os.path.exists(os.path.join(REG, "outline", sid + suf)):
            os.replace(src, os.path.join(REG, "outline", sid + suf))
    cols = list(dict.fromkeys(["slide", "piece"] + [c for r in prow for c in r]))
    with open(os.path.join(REG, sid + "_pieces.csv"), "w", newline="") as fh:
        w_ = csv.DictWriter(fh, cols, restval=""); w_.writeheader(); w_.writerows(prow)
    for suf in ("_field_fit.csv", "_field_nodes.csv"):
        rows = list(csv.DictReader(open(os.path.join(REG, CHAIN_REF + suf))))
        for r in rows:
            if "slide" in r:
                r["slide"] = sid
        with open(os.path.join(REG, sid + suf), "w", newline="") as fh:
            w_ = csv.DictWriter(fh, list(rows[0])); w_.writeheader(); w_.writerows(rows)
    np.save(os.path.join(REG, sid + "_lab_c.npy"), lab_c)
    print("%s chained in %.0f s" % (sid, time.time() - t0), flush=True)
    return sid


def stage_chain():
    n = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    if n > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(min(n, len(CHAIN_SIDS))) as pool:
            for sid in pool.imap_unordered(chain_one, CHAIN_SIDS):
                print("done", sid, flush=True)
    else:
        for sid in CHAIN_SIDS:
            chain_one(sid)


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
    # cells: step 16's cells_meta_all (every cell, defect cells included; lr_cells has them removed) joined to step 49 (label-free T markers, depth); mm -> canvas by the
    # exact affine fitted on step 29's cells (residual 0.02 px)
    c49 = {}
    for r in csv.DictReader(gzip.open(DATA + "/output/49_t_census/cells.csv.gz", "rt")):
        if r["samp"] == SAMP:
            c49[r["cell_id"]] = (float(r["depth"] or 0), float(r["t4"] or 0), float(r["b4"] or 0))
    src = {r["cell_id"]: (float(r["X_px"]), float(r["Y_px"]), float(r["chemo"] or 0))
           for r in csv.DictReader(gzip.open(DATA + "/output/29_bright_cells/source_cells.csv.gz", "rt")) if r["samp"] == SAMP}
    cells, J = [], []
    for r in csv.DictReader(gzip.open(DATA + "/output/16_regions/cells_meta_all.csv.gz", "rt")):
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
    thr = {r["slide"]: FIXED_THR.get(r["slide"], r["otsu_od"] * POS_MULT[r["slide"]]) for r in thr_rows}
    for r in thr_rows:
        r["threshold_used_od"] = round(thr[r["slide"]], 4)
        r["threshold_rule"] = "fixed OD" if r["slide"] in FIXED_THR else "%g x Otsu" % POS_MULT[r["slide"]]
        A = ihc[r["slide"]]
        r["frac_pos_used"] = round(float(np.mean(np.maximum(A[:, 5], A[:, 4]) > thr[r["slide"]])), 4)
    blocks = {sid: np.load(os.path.join(OUT, "cells", sid + ".npz"))["blocks"] for sid in ihc}
    # whole-tissue numbers
    summ = []
    for sid, A in ihc.items():
        r = dict(slide=sid, n_nuclei=len(A), median_area_um2=round(float(np.median(A[:, 2])), 1),
                 p95_area_um2=round(float(np.percentile(A[:, 2], 95)), 1))
        if sid in thr:
            pos = np.maximum(A[:, 5], A[:, 4]) > thr[sid]
            r.update(threshold_od=round(thr[sid], 4), frac_pos=round(float(pos.mean()), 4), n_pos=int(pos.sum()))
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
            if sid in CHAIN_SIDS and CHAIN_REF in ihc:
                pairs.append((sid + "_nuclei", CHAIN_REF + "_nuclei", sid, "nucleus density vs the chain reference (2024 sister level)"))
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
    dict(register=stage_register, chain=stage_chain, cells=stage_cells, bins=stage_bins)[STAGE]()
