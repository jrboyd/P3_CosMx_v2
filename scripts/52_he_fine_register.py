"""Step 52: H&E -> CosMx registration, stages 2 and 3 of docs/claude/he_registration_plan.md, and the
same-section test: is each CosMx-section H&E the CosMx section itself, or a serial one?

WORK IN PROGRESS (2026-12-13): only smoke-tested. The piece affine leaves 40-130 um local error and the fovs
stage's un-band-passed NCC cannot recover it; see "Status" in the plan before running or extending this.

STAGES (argv[2]); run from the data folder, OUT = output/52_he_fine_registration[_smoke]:
  pieces  (CPU) per slide: step-51 coarse fit of the CosMx-section H&E, then per CosMx piece an intensity
          fit: CosMx DNA vs H&E hematoxylin (skimage rgb2hed), ECC MOTION_AFFINE with masks on both
          images, CosMx pyramid level 5 (3.85 um/px) then level 4 (1.92 um/px). Both signals are bright on
          nuclei, so correlation (ECC) is the right criterion. An update is refused if its scale leaves
          0.9-1.1, its shear exceeds 3%, or the correlation does not rise.
          -> piece_transforms.csv, pieces_canvas_l6.npz, qa_piece_<samp>_<k>.png
  fovs    (CPU) 20 FOVs per slide (3 in smoke), wholly inside tissue, spread by farthest-point sampling
          (seeded), each fitted at two scales from the piece fit: (1) structure: exhaustive NCC of the FOV's
          DNA against the H&E, coarse to fine: 2 mm window at level 5 (+-300 um), 1 mm at level 4 (+-60 um), the
          FOV at level 3 (+-20 um), then ECC affine at level 3 (<= 15 um); (2) nucleus: level 1 (0.2406 um/px, step 49's grid) vs H&E level 0,
          ECC affine (<= 8 um). The piece fit leaves 40-120 um local error (smoke run), which phase correlation
          and ECC do not capture: one affine cannot follow a whole piece.
          -> fov_transforms.csv, fovs/<samp>_<fov>.npz (DNA, H&E RGB and validity on the level-1 grid)
  nuclei  (GPU) Cellpose (default cpsam, as steps 45/49) on each warped H&E FOV -> labels into the npz.
  match   (CPU) the same-section test, per FOV: step-49 DNA nuclei (output/49_t_census/masks, taken onto
          the level-1 grid) vs H&E nuclei, mutual nearest neighbours within 1.5 / 2.5 / 4 um, each against
          chance (the H&E nuclei shifted 25-40 um: ~0.55-0.6 at 4 um, since lymph-node nuclei sit ~8 um apart),
          plus the best 2-um rate over shifts within +-6 um and the size correlation of the matched pairs.
          Same section: tight-radius rate far above chance and matched sizes correlate. Serial: near chance,
          sizes uncorrelated.
          -> match_fov.csv, match_summary.csv, qa_match_<samp>.png

TRANSFORMS are 2x3 matrices H&E LEVEL-0 px (as scanned: x right, y down) -> CosMx CANVAS LEVEL-0 px (the
true canvas). The H&E and the canvas ARRAY are each the mirror of slide-mm orientation (step 51), so between
the two there is no mirror: det > 0 (a rotation, a scale of ~0.23/0.120 and a shift).
PHI: only tissue pyramid pages are read (step 51's loader; never the macro page).

    cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
    bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/52_submit.sh [smoke]
"""
import csv
import importlib.util
import json
import os
import sys

import cv2
import numpy as np
import tifffile
import zarr
from PIL import Image, ImageDraw
from scipy import ndimage

cv2.setNumThreads(1)
HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("s51", os.path.join(HERE, "51_he_coarse_register.py"))
s51 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s51)

OUT, STAGE = sys.argv[1], sys.argv[2]
SMOKE = len(sys.argv) > 3 and sys.argv[3] == "smoke"
DATA = "/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2"
TIFF = s51.TIFF
UM, DNA_CH, FOV_PX = s51.COSMX_UM, s51.DNA_CH, 4256
FOV_LIST = DATA + "/output/49_t_census/fov_list.csv"
MASKS49 = DATA + "/output/49_t_census/masks/{}_{}.npz"
SAMPLES = ["IB1"] if SMOKE else ["IB1", "RB1"]
N_FOV = 3 if SMOKE else 20
MATCH_UM = 4.0
SEED = 52


# ------------------------------------------------------------------------------------------------ helpers
def H3(m):
    return np.vstack([np.asarray(m, float)[:2], [0, 0, 1]])


def mat_json(C):
    return json.dumps([[round(float(v), 6) for v in C[0]], [round(float(v), 6) for v in C[1]]])


def mat_load(s):
    return H3(np.array(json.loads(s)))


def he_row(samp):
    inv = list(csv.DictReader(open(s51.INV)))
    r = [r for r in inv if r["accession"] == "CosMx" and r["cosmx_sample"] == samp]
    assert len(r) == 1, samp
    return r[0]


def open_he(samp):
    tf = tifffile.TiffFile(os.path.join(s51.SCANS, he_row(samp)["file"]))
    p0 = tf.pages[0]
    n, d = p0.tags["XResolution"].value
    z = zarr.open(tf.series[0].aszarr(), mode="r")     # series 0 = the tissue pyramid (never the macro)
    return tf, z, 1e4 * d / n


def open_cosmx(samp):
    tf = tifffile.TiffFile(TIFF.format(samp))
    return tf, zarr.open(tf.series[0].aszarr(), mode="r")


def he_to_crop(zhe, um0, C, x0, y0, step, shape):
    """H&E RGB sampled on a CosMx crop grid: crop px (i, j) <-> canvas L0 (x0 + step*j + (step-1)/2, ...).
    Reads only the needed region from the NDPI level just finer than the crop. Returns rgb, valid, G (3x3,
    crop px -> H&E L0 px)."""
    h, w = shape
    Sc = np.array([[step, 0, x0 + (step - 1) / 2], [0, step, y0 + (step - 1) / 2], [0, 0, 1]], float)
    G = np.linalg.inv(C) @ Sc
    cor = G @ np.array([[0, w, 0, w], [0, 0, h, h], [1, 1, 1, 1]], float)
    tgt_um = UM * step
    nlev = len([k for k in zhe.keys() if k.isdigit()])
    p = max([k for k in range(nlev) if um0 * 2 ** k <= tgt_um * 1.0001] or [0])
    zp = zhe[str(p)]
    f = 2.0 ** p
    bx0 = int(np.floor(cor[0].min() / f)) - 4; bx1 = int(np.ceil(cor[0].max() / f)) + 4
    by0 = int(np.floor(cor[1].min() / f)) - 4; by1 = int(np.ceil(cor[1].max() / f)) + 4
    HH, WW = zp.shape[:2]
    cx0, cx1, cy0, cy1 = max(bx0, 0), min(bx1, WW), max(by0, 0), min(by1, HH)
    if cx1 <= cx0 or cy1 <= cy0:
        return np.zeros((h, w, 3), np.uint8), np.zeros((h, w), bool), G
    reg = np.asarray(zp[cy0:cy1, cx0:cx1])
    R = np.array([[1 / f, 0, -cx0 + (1 / f - 1) / 2], [0, 1 / f, -cy0 + (1 / f - 1) / 2], [0, 0, 1]])
    Mp = (R @ G)[:2].astype(np.float32)
    flags = cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP
    rgb = cv2.warpAffine(reg, Mp, (w, h), flags=flags, borderMode=cv2.BORDER_CONSTANT, borderValue=(0, 0, 0))
    valid = cv2.warpAffine(np.ones(reg.shape[:2], np.uint8), Mp, (w, h), flags=cv2.INTER_NEAREST | cv2.WARP_INVERSE_MAP) > 0
    return rgb, valid, G


def hematoxylin(rgb, valid):
    from skimage.color import rgb2hed
    hh = rgb2hed(rgb)[..., 0].astype(np.float32)
    hh[~valid] = 0
    return hh


def zs(x, m):
    v = x[m]
    return np.where(m, (x - v.mean()) / (v.std() + 1e-6), 0).astype(np.float32)


def ecc_affine(tpl, inp, tmask, imask, iters=150):
    """W (2x3) with inp(W x) ~ tpl(x); rho at identity and after. None if ECC fails."""
    eye = np.eye(2, 3, dtype=np.float32)
    m = (tmask & imask).astype(np.uint8)
    try:
        rho0 = cv2.computeECC(tpl, inp, m)
    except cv2.error:
        rho0 = float("nan")
    crit = (cv2.TERM_CRITERIA_EPS | cv2.TERM_CRITERIA_COUNT, iters, 1e-6)
    try:
        rho, W = cv2.findTransformECCWithMask(tpl, inp, tmask.astype(np.uint8), imask.astype(np.uint8), eye,
                                             cv2.MOTION_AFFINE, crit, 5)
    except cv2.error:
        return None, rho0, float("nan")
    return W.astype(float), rho0, rho


def affine_ok(W, max_shift_px):
    A = W[:, :2]
    sx, sy = np.linalg.norm(A[:, 0]), np.linalg.norm(A[:, 1])
    shear = abs(float(A[:, 0] @ A[:, 1]) / (sx * sy))
    ok = 0.9 < sx < 1.1 and 0.9 < sy < 1.1 and shear < 0.03 and np.hypot(*W[:, 2]) < max_shift_px
    return ok, sx, sy, shear


def update_C(C, G, W, Sc_inv):
    """New H&E L0 -> canvas L0 after a crop-grid residual W (inp(W x) ~ tpl(x))."""
    return np.linalg.inv(G @ H3(W) @ Sc_inv)


def crop_scale(x0, y0, step):
    return np.array([[step, 0, x0 + (step - 1) / 2], [0, step, y0 + (step - 1) / 2], [0, 0, 1]], float)


def overlay_png(dna, hema, m, path, size=1400):
    """magenta = CosMx DNA, green = hematoxylin; aligned nuclei come out white/grey."""
    def u8(x):
        v = x[m]
        lo, hi = (np.percentile(v, 1), np.percentile(v, 99.5)) if v.size else (0, 1)
        return (np.clip((x - lo) / (hi - lo + 1e-6), 0, 1) * 255).astype(np.uint8)
    a, b = u8(dna), u8(hema)
    a[~m] = 0; b[~m] = 0
    im = Image.fromarray(np.dstack([a, b, a]))
    im.thumbnail((size, size)); im.save(path)


# ------------------------------------------------------------------------------------------------ stage 2
def stage_pieces():
    rows, pieces_npz = [], {}
    for samp in SAMPLES:
        t = s51.load_cosmx(samp)
        r = he_row(samp)
        rgb6, um0 = s51.load_scan(os.path.join(s51.SCANS, r["file"]))
        T, M = t["mask"], s51.scan_mask(rgb6)
        _, mir, _, A0 = s51.coarse_fit(T, M)
        Mm = np.fliplr(M) if mir else M
        Md = s51.scan_density(np.fliplr(rgb6) if mir else rgb6, Mm)
        A = s51.ecc(T, Mm, A0)
        A = A0 if A is None else A
        pf = s51.fit_pieces(T, t["dens"], Mm, Md, A)
        lab_c = np.fliplr(pf["lab"])                                  # piece labels on the CANVAS level-6 grid
        pieces_npz[samp] = lab_c
        tfc, zc = open_cosmx(samp)
        tfh, zh, um0h = open_he(samp)
        for k, Ak in pf["fits"].items():
            if SMOKE and k != max(pf["fits"], key=lambda q: (lab_c == q).sum()):
                continue
            C = s51.to_canvas_l0(Ak, mir, rgb6.shape[1], um0, T.shape[1], t["full_w"])
            row = dict(samp=samp, piece=k, mirrored=mir, C_coarse=mat_json(C))
            ys, xs = np.nonzero(lab_c == k)
            pad = 300 / (UM * 64)                                      # 300 um, in level-6 px
            for L in (5, 4):
                step = 2 ** L
                f6 = 64 / step
                x0c, x1c = int((xs.min() - pad) * f6), int((xs.max() + 1 + pad) * f6)
                y0c, y1c = int((ys.min() - pad) * f6), int((ys.max() + 1 + pad) * f6)
                zL = zc[str(L)]
                _, HL, WL = zL.shape
                x0c, y0c, x1c, y1c = max(x0c, 0), max(y0c, 0), min(x1c, WL), min(y1c, HL)
                dna = np.asarray(zL[DNA_CH, y0c:y1c, x0c:x1c]).astype(np.float32)
                X0, Y0 = x0c * step, y0c * step
                # piece region on this grid (dilated 100 um), from the level-6 labels
                reg6 = ndimage.binary_dilation(lab_c == k, iterations=int(np.ceil(100 / (UM * 64)))).astype(np.uint8)
                M6 = np.array([[f6, 0, -x0c + (f6 - 1) / 2], [0, f6, -y0c + (f6 - 1) / 2]], np.float32)
                regL = cv2.warpAffine(reg6, M6, (dna.shape[1], dna.shape[0]), flags=cv2.INTER_NEAREST) > 0
                tmask = regL & (dna > 0)
                tpl = zs(np.log1p(dna), tmask)
                rgb, valid, G = he_to_crop(zh, um0h, C, X0, Y0, step, dna.shape)
                hem = hematoxylin(rgb, valid)
                inp = zs(hem, valid)
                W, rho0, rho = ecc_affine(tpl, inp, tmask, valid)
                ok = False
                if W is not None:
                    ok, sx, sy, shear = affine_ok(W, max_shift_px=150 / (UM * step))
                    ok = ok and rho > rho0
                if ok:
                    C = update_C(C, G, W, np.linalg.inv(crop_scale(X0, Y0, step)))
                row.update({"rho_L%d_before" % L: round(rho0, 3), "rho_L%d_after" % L: round(rho, 3),
                            "accepted_L%d" % L: ok})
                if W is not None:
                    row.update({"scale_x_L%d" % L: round(sx, 4), "scale_y_L%d" % L: round(sy, 4),
                                "shear_L%d" % L: round(shear, 4),
                                "shift_um_L%d" % L: round(float(np.hypot(*W[:, 2])) * UM * step, 1)})
                if L == 4:
                    rgb2, valid2, _ = he_to_crop(zh, um0h, C, X0, Y0, step, dna.shape)
                    overlay_png(tpl, zs(hematoxylin(rgb2, valid2), valid2), tmask & valid2,
                                os.path.join(OUT, "qa_piece_%s_%d.png" % (samp, k)))
                print("%s piece %d L%d: rho %.3f -> %.3f accepted=%s" % (samp, k, L, rho0, rho, ok), flush=True)
            row["C"] = mat_json(C)
            rows.append(row)
        tfc.close(); tfh.close()
    cols = sorted({c for r in rows for c in r}, key=lambda c: (c not in ("samp", "piece", "mirrored"), c))
    with open(os.path.join(OUT, "piece_transforms.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols); w.writeheader(); w.writerows(rows)
    np.savez_compressed(os.path.join(OUT, "pieces_canvas_l6.npz"), **pieces_npz)


# ------------------------------------------------------------------------------------------------ stage 3a
def pick_fovs(samp, lab_c, Tc):
    fl = [r for r in csv.DictReader(open(FOV_LIST)) if r["samp"] == samp]
    cand = []
    for r in fl:
        x0, y0 = int(float(r["x0"])), int(float(r["y0"]))
        a, b = x0 // 64, y0 // 64
        blk_l = lab_c[b:b + FOV_PX // 64, a:a + FOV_PX // 64]
        blk_t = Tc[b:b + FOV_PX // 64, a:a + FOV_PX // 64]
        if blk_l.size == 0 or not os.path.exists(MASKS49.format(samp, r["fov"])):
            continue
        vals, cnt = np.unique(blk_l[blk_l > 0], return_counts=True)
        if not len(vals) or blk_t.mean() < 0.97:
            continue
        cand.append((int(r["fov"]), x0, y0, int(vals[np.argmax(cnt)])))
    rng = np.random.default_rng(SEED)
    P = np.array([(c[1], c[2]) for c in cand], float)
    chosen = [int(rng.integers(len(cand)))]
    d = np.hypot(*(P - P[chosen[0]]).T)
    while len(chosen) < min(N_FOV, len(cand)):
        j = int(np.argmax(d)); chosen.append(j)
        d = np.minimum(d, np.hypot(*(P - P[j]).T))
    return [cand[j] for j in chosen], len(cand)


def read_dna(zc, L, X0, Y0, n):
    """n x n DNA crop at level L whose first pixel covers canvas L0 (X0, Y0); zero outside the canvas."""
    step = 2 ** L
    a, b = X0 // step, Y0 // step
    zL = zc[str(L)]
    _, HL, WL = zL.shape
    out = np.zeros((n, n), np.float32)
    ya, yb, xa, xb = max(b, 0), min(b + n, HL), max(a, 0), min(a + n, WL)
    if yb > ya and xb > xa:
        out[ya - b:yb - b, xa - a:xb - a] = np.asarray(zL[DNA_CH, ya:yb, xa:xb]).astype(np.float32)
    return out


def fit_crop(zc, zh, um0h, C, x0, y0, size_l0, L, blur, max_pc_um, max_ecc_um):
    """Phase correlation then ECC affine on one crop at level L. Returns the updated C and a dict of
    diagnostics. Each update is accepted only within its limits (and, for ECC, if the correlation rises)."""
    step = 2 ** L
    X0, Y0 = (x0 // step) * step, (y0 // step) * step
    n = size_l0 // step
    dna = read_dna(zc, L, X0, Y0, n)
    tmask = dna > 0
    Sinv = np.linalg.inv(crop_scale(X0, Y0, step))

    def prep(C):
        rgb, valid, G = he_to_crop(zh, um0h, C, X0, Y0, step, dna.shape)
        t, h = np.log1p(dna), hematoxylin(rgb, valid)
        if blur:
            t, h = cv2.GaussianBlur(t, (0, 0), blur), cv2.GaussianBlur(h, (0, 0), blur)
        return zs(t, tmask), zs(h, valid), valid, G
    tpl, inp, valid, G = prep(C)
    m = tmask & valid
    if max_pc_um > 0:
        win = cv2.createHanningWindow((n, n), cv2.CV_32F)
        (dx, dy), resp = cv2.phaseCorrelate(np.where(m, tpl, 0) * win, np.where(m, inp, 0) * win)
    else:
        (dx, dy), resp = (0.0, 0.0), float("nan")
    pc_um = float(np.hypot(dx, dy)) * UM * step
    pc_ok = max_pc_um > 0 and pc_um <= max_pc_um
    if pc_ok:
        C = update_C(C, G, np.array([[1, 0, dx], [0, 1, dy]], float), Sinv)
        tpl, inp, valid, G = prep(C)
    W, rho0, rho = ecc_affine(tpl, inp, tmask, valid, iters=200)
    ok, sx, sy, shear = (False, np.nan, np.nan, np.nan) if W is None else affine_ok(W, max_ecc_um / (UM * step))
    ok = bool(ok and rho > rho0)
    if ok:
        C = update_C(C, G, W, Sinv)
    return C, dict(pc_shift_um=round(pc_um, 2), pc_response=round(resp, 3), pc_accepted=pc_ok,
                   rho_before=round(rho0, 3), rho_after=round(rho, 3) if ok else round(rho0, 3), accepted=ok,
                   scale_x=round(sx, 4), scale_y=round(sy, 4), shear=round(shear, 4),
                   ecc_shift_um=round(float(np.hypot(*W[:, 2])) * UM * step, 2) if W is not None else "")


def template_shift(zc, zh, um0h, C, x0, y0, L, margin_um, blur_px, win_um, around=(0.0, 0.0), excl_um=15):
    """Exhaustive NCC search: a `win_um` window of DNA centred on the FOV (level L, blurred) as template over
    the H&E hematoxylin on a grid `margin_um` larger on every side, offset `around` (um, from a coarser
    search) from the current fit. Returns the updated C, the shift (um, total incl. `around`) and the peak /
    runner-up correlation. Runner-up = best value more than `excl_um` from the peak (set it wider than the
    peak itself, ~8x the blur, or the runner-up is just the shoulder of the same peak)."""
    step = 2 ** L
    um = UM * step
    n = int(round(win_um / um))
    cx, cy = x0 + FOV_PX // 2, y0 + FOV_PX // 2
    X0, Y0 = ((cx - n * step // 2) // step) * step, ((cy - n * step // 2) // step) * step
    mg = int(round(margin_um / um))
    ox, oy = int(round(around[0] / um)), int(round(around[1] / um))
    dna = read_dna(zc, L, X0, Y0, n)
    tmask = dna > 0
    t = cv2.GaussianBlur(np.log1p(dna), (0, 0), blur_px)
    t[~tmask] = float(np.median(t[tmask])) if tmask.any() else 0
    bx0, by0 = X0 + (ox - mg) * step, Y0 + (oy - mg) * step
    rgb, valid, _ = he_to_crop(zh, um0h, C, bx0, by0, step, (n + 2 * mg, n + 2 * mg))
    h = cv2.GaussianBlur(hematoxylin(rgb, valid), (0, 0), blur_px)
    res = cv2.matchTemplate(h, t, cv2.TM_CCOEFF_NORMED)
    iy, ix = np.unravel_index(np.argmax(res), res.shape)
    peak = float(res[iy, ix])
    r2 = res.copy()
    k = int(np.ceil(excl_um / um))
    r2[max(iy - k, 0):iy + k + 1, max(ix - k, 0):ix + k + 1] = -1
    second = float(r2.max())
    dx, dy = ix - mg + ox, iy - mg + oy                      # in level-L px, on the FOV's own grid
    _, _, G = he_to_crop(zh, um0h, C, X0, Y0, step, (n, n))
    C2 = update_C(C, G, np.array([[1, 0, dx], [0, 1, dy]], float), np.linalg.inv(crop_scale(X0, Y0, step)))
    return C2, (dx * um, dy * um), peak, second


def stage_fovs():
    os.makedirs(os.path.join(OUT, "fovs"), exist_ok=True)
    pt = {(r["samp"], int(r["piece"])): mat_load(r["C"]) for r in csv.DictReader(open(os.path.join(OUT, "piece_transforms.csv")))}
    labs = np.load(os.path.join(OUT, "pieces_canvas_l6.npz"))
    rows = []
    for samp in SAMPLES:
        lab_c = labs[samp]
        Tc = np.fliplr(s51.load_cosmx(samp)["mask"])
        fovs, ncand = pick_fovs(samp, lab_c, Tc)
        fovs = [f for f in fovs if (samp, f[3]) in pt]
        print("%s: %d candidate FOVs inside tissue, %d chosen" % (samp, ncand, len(fovs)), flush=True)
        tfc, zc = open_cosmx(samp)
        tfh, zh, um0h = open_he(samp)
        for fov, x0, y0, piece in fovs:
            C = pt[(samp, piece)]
            row = dict(samp=samp, fov=fov, piece=piece)
            # (1) structure scale. The piece fit leaves 40-120 um local error (smoke run), beyond what phase
            #     correlation or ECC capture, and a 512-um patch of lymph node is too self-similar for one NCC
            #     search (peaks barely beat their runners-up). Coarse to fine with shrinking windows: 2 mm DNA
            #     window at level 5 (3.85 um/px, blur 8 um) searched +-300 um; 1 mm at level 4 +-60 um around
            #     it; the FOV at level 3 +-20 um; then ECC affine at level 3. Accepted only if the level-5 peak
            #     clears its runner-up by 0.03 and level 4 lands within 30 um of it.
            C5, sh5, pk5, sec5 = template_shift(zc, zh, um0h, C, x0, y0, 5, 300, 2, 2000, excl_um=60)
            C4, sh4, pk4, sec4 = template_shift(zc, zh, um0h, C, x0, y0, 4, 60, 2, 1000, around=sh5)
            C3, sh3, pk3, sec3 = template_shift(zc, zh, um0h, C, x0, y0, 3, 20, 1, FOV_PX * UM, around=sh4)
            agree = float(np.hypot(sh4[0] - sh5[0], sh4[1] - sh5[1]))
            tm_ok = pk5 - sec5 >= 0.03 and agree <= 30
            row.update(tm_shift_um=round(float(np.hypot(*sh3)), 1), tm_peak_L5=round(pk5, 3),
                       tm_second_L5=round(sec5, 3), tm_peak_L4=round(pk4, 3), tm_peak_L3=round(pk3, 3),
                       tm_L4_vs_L5_um=round(agree, 1), tm_L3_vs_L4_um=round(float(np.hypot(sh3[0] - sh4[0], sh3[1] - sh4[1])), 1),
                       tm_accepted=tm_ok)
            pk4, sec4 = pk5, sec5          # for the log line
            if tm_ok:
                C = C3
            C, info = fit_crop(zc, zh, um0h, C, x0, y0, FOV_PX, 3, blur=1, max_pc_um=0, max_ecc_um=15)
            row.update({k + "_struct": v for k, v in info.items()})
            # (2) nucleus scale: level 1 (0.24 um/px, step 49's grid), the FOV itself, small corrections only.
            #     Its correlation is itself a same-section signal: serial sections share structures, not nuclei.
            C, info = fit_crop(zc, zh, um0h, C, x0, y0, FOV_PX, 1, blur=0, max_pc_um=0, max_ecc_um=8)
            row.update({k + "_nuc": v for k, v in info.items()})
            n = FOV_PX // 2
            X0, Y0 = (x0 // 2) * 2, (y0 // 2) * 2
            dna = read_dna(zc, 1, X0, Y0, n)
            rgb, valid, _ = he_to_crop(zh, um0h, C, X0, Y0, 2, dna.shape)
            np.savez_compressed(os.path.join(OUT, "fovs", "%s_%d.npz" % (samp, fov)), dna=dna.astype(np.uint16),
                                rgb=rgb, valid=valid, x0=X0, y0=Y0)
            row.update(x0=X0, y0=Y0, C=mat_json(C))
            rows.append(row)
            print("%s FOV %d (piece %d): NCC shift %.1f um peak %.3f vs %.3f, L3 agrees %.1f um (%s) | "
                  "struct rho %s -> %s (%s) | nucleus rho %s -> %s (%s)" % (
                      samp, fov, piece, row["tm_shift_um"], pk4, sec4, agree, tm_ok, row["rho_before_struct"],
                      row["rho_after_struct"], row["accepted_struct"], row["rho_before_nuc"], row["rho_after_nuc"],
                      row["accepted_nuc"]), flush=True)
        tfc.close(); tfh.close()
    with open(os.path.join(OUT, "fov_transforms.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)


# ------------------------------------------------------------------------------------------------ stage 3b
def stage_nuclei():
    from cellpose import models
    import torch
    model = models.CellposeModel(gpu=torch.cuda.is_available())
    print("gpu", torch.cuda.is_available(), flush=True)
    for r in csv.DictReader(open(os.path.join(OUT, "fov_transforms.csv"))):
        p = os.path.join(OUT, "fovs", "%s_%s.npz" % (r["samp"], r["fov"]))
        d = dict(np.load(p))
        rgb = d["rgb"].copy()
        rgb[~d["valid"]] = 255                       # outside the H&E: white glass, not black
        Lh = np.asarray(model.eval(rgb, channel_axis=2)[0]).astype(np.uint32)
        d["he_labels"] = Lh
        np.savez_compressed(p, **d)
        print("%s FOV %s: %d H&E nuclei" % (r["samp"], r["fov"], int(Lh.max())), flush=True)


# ------------------------------------------------------------------------------------------------ stage 3c
def centroids(L, keep):
    idx = np.arange(1, int(L.max()) + 1)
    if not len(idx):
        return np.zeros((0, 2)), np.zeros(0)
    area = ndimage.sum(np.ones_like(L), L, idx)
    cy, cx = np.array(ndimage.center_of_mass(np.ones_like(L), L, idx)).T
    ok = (area > 0) & keep[np.clip(cy.astype(int), 0, L.shape[0] - 1), np.clip(cx.astype(int), 0, L.shape[1] - 1)]
    return np.c_[cx[ok], cy[ok]], area[ok]


def mutual_nn(A, B, r):
    from scipy.spatial import cKDTree
    if not len(A) or not len(B):
        return np.zeros((0, 2), int), np.zeros(0)
    ta, tb = cKDTree(A), cKDTree(B)
    dab, iab = tb.query(A, distance_upper_bound=r)
    dba, iba = ta.query(B, distance_upper_bound=r)
    pairs = [(i, j) for i, j in enumerate(iab) if j < len(B) and iba[j] == i]
    pairs = np.array(pairs, int).reshape(-1, 2)
    return pairs, dab[pairs[:, 0]] if len(pairs) else np.zeros(0)


def stage_match():
    from skimage.segmentation import find_boundaries
    px = UM * 2
    R = MATCH_UM / px
    rows = []
    qa = {}
    for r in csv.DictReader(open(os.path.join(OUT, "fov_transforms.csv"))):
        samp, fov = r["samp"], int(r["fov"])
        d = np.load(os.path.join(OUT, "fovs", "%s_%d.npz" % (samp, fov)))
        Ld = np.load(MASKS49.format(samp, fov))["labels"][::2, ::2]   # step 49 segmented at this grid
        Lh = d["he_labels"]
        common = ndimage.binary_erosion((d["dna"] > 0) & d["valid"], iterations=int(10 / px))  # 10 um from edges
        A, aa = centroids(Ld, common)
        B, ab = centroids(Lh, common)
        def rate_at(Bx, rad_um):
            return len(mutual_nn(A, Bx, rad_um / px)[0]) / max(len(A), 1)

        def null_at(rad_um):
            # chance: the H&E nuclei moved 25-40 um (only those that stay inside `common`)
            out = []
            for rr in (25, 40):
                for th in np.arange(0, 2 * np.pi, np.pi / 4):
                    Bs = B + np.array([np.cos(th), np.sin(th)]) * rr / px
                    ins = common[np.clip(Bs[:, 1].astype(int), 0, common.shape[0] - 1),
                                 np.clip(Bs[:, 0].astype(int), 0, common.shape[1] - 1)]
                    out.append(rate_at(Bs[ins], rad_um))
            return float(np.mean(out))
        # residual misregistration: best rate at 2 um over shifts within +-6 um (0.5 um steps)
        best = (rate_at(B, 2.0), 0.0, 0.0)
        for sx in np.arange(-6, 6.01, 0.5):
            for sy in np.arange(-6, 6.01, 0.5):
                q = rate_at(B + np.array([sx, sy]) / px, 2.0)
                if q > best[0]:
                    best = (q, sx, sy)
        Bb = B + np.array([best[1], best[2]]) / px
        pairs, dist = mutual_nn(A, Bb, 2.0 / px)
        area_r = float(np.corrcoef(np.log(aa[pairs[:, 0]]), np.log(ab[pairs[:, 1]]))[0, 1]) if len(pairs) > 10 else float("nan")
        row = dict(samp=samp, fov=fov, n_dna=len(A), n_he=len(B))
        for rad in (1.5, 2.5, 4.0):
            row["rate_%gum" % rad] = round(rate_at(B, rad), 3)
            row["null_%gum" % rad] = round(null_at(rad), 3)
        row.update(best_rate_2um=round(best[0], 3), best_shift_um=round(float(np.hypot(best[1], best[2])), 2),
                   null_best_2um=round(null_at(2.0), 3),
                   median_offset_um=round(float(np.median(dist)) * px, 2) if len(dist) else "",
                   area_r=round(area_r, 3), rho_struct=r["rho_after_struct"], rho_nuc=r["rho_after_nuc"],
                   accepted_nuc=r["accepted_nuc"])
        rows.append(row)
        print(rows[-1], flush=True)
        if len(qa.setdefault(samp, [])) < 4:
            qa[samp].append((fov, d, Ld, Lh, common))
    with open(os.path.join(OUT, "match_fov.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
    summ = []
    for samp in sorted({r["samp"] for r in rows}):
        sub = [r for r in rows if r["samp"] == samp]
        f = lambda k: float(np.nanmedian([float(r[k]) for r in sub if r[k] != ""]))
        summ.append(dict(samp=samp, n_fov=len(sub),
                         **{"median_%s" % k: round(f(k), 3) for k in
                            ("rate_1.5um", "null_1.5um", "rate_2.5um", "null_2.5um", "rate_4um", "null_4um",
                             "best_rate_2um", "null_best_2um", "best_shift_um", "median_offset_um", "area_r",
                             "rho_struct", "rho_nuc")},
                         fovs_best2um_over_2x_null=sum(float(r["best_rate_2um"]) > 2 * float(r["null_best_2um"]) for r in sub)))
        print(summ[-1], flush=True)
    with open(os.path.join(OUT, "match_summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(summ[0])); w.writeheader(); w.writerows(summ)
    # QA: per slide, 4 FOVs x 80 um windows at the FOV centre: DNA | H&E | H&E with both outlines
    win = int(80 / px)
    for samp, items in qa.items():
        tiles = []
        for fov, d, Ld, Lh, common in items:
            n = d["dna"].shape[0]; c0 = n // 2 - win // 2
            sl = (slice(c0, c0 + win), slice(c0, c0 + win))
            dn = d["dna"][sl].astype(np.float32)
            v = dn[dn > 0]
            g = (255 - np.clip((dn - np.percentile(v, 1)) / (np.percentile(v, 99.5) - np.percentile(v, 1) + 1e-6), 0, 1) * 255).astype(np.uint8) if v.size else np.full(dn.shape, 255, np.uint8)
            he = d["rgb"][sl].copy()
            ov = he.copy()
            ov[find_boundaries(Ld[sl], mode="outer")] = (0, 200, 255)
            ov[find_boundaries(Lh[sl], mode="outer")] = (255, 0, 160)
            tiles.append((fov, [np.dstack([g, g, g]), he, ov]))
        S = Image.new("RGB", (3 * (win + 6), len(tiles) * (win + 22)), "white")
        dr = ImageDraw.Draw(S)
        for i, (fov, ims) in enumerate(tiles):
            dr.text((3, i * (win + 22) + 4), "%s FOV %d: CosMx DNA | H&E | outlines (cyan = DNA nuclei, magenta = H&E nuclei)" % (samp, fov), fill="black")
            for j, im in enumerate(ims):
                S.paste(Image.fromarray(im), (j * (win + 6), i * (win + 22) + 20))
        S.save(os.path.join(OUT, "qa_match_%s.png" % samp))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    dict(pieces=stage_pieces, fovs=stage_fovs, nuclei=stage_nuclei, match=stage_match)[STAGE]()
