"""Step 51: coarse rigid registration of the brightfield scans (step 50) onto the CosMx DNA overview, and an
HTML viewer that shows each scan next to / over the CosMx tissue in ONE orientation.

ORIENTATION. Everything is drawn in slide-mm orientation, the one every project figure uses (plain x right,
y up in x_slide_mm / y_slide_mm). For the CosMx canvas that is the canvas array MIRRORED LEFT-RIGHT (both
mm->px slopes are negative and array rows run with Y_px; checked 2026-12-13 by plotting every cell of
22_lr/lr_cells.csv.gz in plain mm against the mirrored DNA overview: missing-FOV holes and piece outlines
match on both slides). Each scan is rotated, and mirrored if the fit asks for it, onto that.

METHOD (per scan, at CosMx pyramid level 6 = 7.698 um/px). Only possible source blocks are registered
(REGISTER_BLOCKS); the rest are shown as scanned. The CosMx-section H&Es are fitted rigidly (mirror + rotation
+ translation; both images carry a physical scale). The 2024 clinical sections come from higher in the block
and their tissue can be larger, so their global search also tries scale 0.75-1.10; the chosen scale is applied
to the scan once and everything after it is rigid.
  1. tissue masks: CosMx = Otsu on log DNA (channel 5), holes filled; scan = optical density above the
     glass level (histogram mode; the glass is grey, OD ~0.27), pen removed, holes filled. Specks < 1% of the largest piece are dropped.
  2. exhaustive search at 4x coarser: mirror {no, yes} x angle 0..357 step 3; translation by FFT
     cross-correlation; score = Dice of the masks. Best angle then refined +-3 deg in 0.5 steps.
  3. OpenCV ECC (MOTION_EUCLIDEAN) on blurred masks from that start.
     The MIRROR is taken from the slide's CosMx-section H&E (fitted first; both need one) and applied to
     every scan of that slide: it is set by how glass is scanned, and round pieces make a free choice
     unreliable. The free choice is kept in the transforms table as a diagnostic.
  4. per piece of the CosMx tissue (components >= 3% of its area): candidates = the global fit, ECC inside
     the piece from it, and the piece's own 6 best rotation placements (+ ECC). The global fit (or its in-piece
     ECC) is kept unless another placement wins by > 0.03 Dice, or by > 0.15 in cell-density correlation
     (blurred log DNA vs blurred red-channel optical density) without losing > 0.03 Dice. The viewer's "per piece" image pastes each piece's fit into the target
     pixels nearest that piece. A piece's rotation / shift against the global fit says whether the pieces kept their
     layout (same section, or a carefully mounted serial one) or floated independently (serial section).
Masks carry the shape only; this is the coarse stage. The fine stage (hematoxylin <-> DNA, per FOV) is
planned in docs/claude/he_registration_plan.md.

OUTPUTS in <OUT>:
  he_cosmx_transforms.csv  one row per registered scan: mirror, angle, Dice, and the 2x3 matrix taking
                           H&E LEVEL-0 px (x right, y down, as scanned) to CosMx CANVAS level-0 px (the
                           true canvas, not mirrored). Coarse: ~1 level-6 px (8 um) at best.
  he_cosmx_pieces.csv      per scan x CosMx piece: Dice, rotation and shift of the piece-only fit.
  he_cosmx_viewer.html     self-contained viewer (no network). Labels use aliases, never accessions.
PHI: never read the NDPI macro page (magnification tag -1; it shows the patient's name).

    cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
    sbatch --cpus-per-task=8 --mem=24G --time=2:00:00 --output=logs/51_reg_%j.out --error=logs/51_reg_%j.err \
      --wrap="/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python -I \
      ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/51_he_coarse_register.py output/51_he_registration [smoke]"
"""
import base64
import csv
import io
import json
import math
import os
import sys

import cv2
import numpy as np
import tifffile
from PIL import Image
from scipy import ndimage
from scipy.signal import fftconvolve

cv2.setNumThreads(1)
OUT, SMOKE = None, False   # set by main(); the module is also imported by step 52 for its fitting functions
DATA = "/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2"
INV = DATA + "/output/50_he_inventory/he_scan_inventory.csv"
SCANS = "/netfiles/volaric_research/DLBCL_EBV_detection/image_files/HE_and_other_scans"
TIFF = "/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/{}.ome.tiff"
COSMX_UM, LEVEL, DNA_CH = 0.120280945, 6, 4
T_UM = COSMX_UM * 2 ** LEVEL
DS = 4            # search downsampling
MAG_TAG = 65421   # NDPI magnification tag; -1 = macro photo (PHI), -2 = map
DISPLAY_H = 900   # viewer image height, px
# Only blocks the CosMx tissue may have come from are registered (docs/claude/images_and_coords.md): IB1 is
# the excision's A1; RB1 is the recurrence's A2 or A3 (unconfirmed: their fits are the test). Other blocks
# are shown as scanned. Aliases only here; accessions stay in the data folder.
REGISTER_BLOCKS = {"excision_IB1": {"A1"}, "recurrence_RB1": {"A2", "A3"}}
# 2024 clinical sections come from higher in the block and need not match in size: search scale for them.
# The CosMx-section H&Es stay at 1.0 (their physical scale is the check).
CLIN_SCALES = tuple(np.round(np.arange(0.75, 1.101, 0.05), 2))


def H(m):
    """2x3 -> 3x3."""
    return np.vstack([m, [0, 0, 1]])


def clean_mask(m, min_frac=0.01):
    m = cv2.morphologyEx(m.astype(np.uint8), cv2.MORPH_CLOSE, np.ones((5, 5), np.uint8))
    m = ndimage.binary_fill_holes(m)
    lab, n = ndimage.label(m)
    if n == 0:
        return m
    area = ndimage.sum(m, lab, range(1, n + 1))
    keep = np.flatnonzero(area >= min_frac * area.max()) + 1
    return np.isin(lab, keep)


def otsu(v):
    v8 = cv2.normalize(v.astype(np.float32), None, 0, 255, cv2.NORM_MINMAX).astype(np.uint8)
    t, _ = cv2.threshold(v8, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    return v.min() + t / 255.0 * (v.max() - v.min())


def load_cosmx(samp):
    with tifffile.TiffFile(TIFF.format(samp)) as tf:
        lv = tf.series[0].levels[LEVEL]
        a = lv.asarray()[DNA_CH].astype(np.float32)
        full_w = tf.series[0].levels[0].shape[2]
    a_mm = np.fliplr(a).copy()                       # slide-mm orientation
    nz = a_mm[a_mm > 0]
    lg = np.log1p(a_mm)
    mask = clean_mask(lg > otsu(np.log1p(nz)))
    hi = np.percentile(nz, 99.5)
    disp = (np.clip(a_mm / hi, 0, 1) ** 0.7 * 255).astype(np.uint8)
    return dict(mask=mask, disp=disp, shape=a_mm.shape, full_w=full_w, dens=density(lg, mask))


def load_scan(path):
    """RGB resampled to exactly T_UM per px, plus its level-0 um/px and the scale factor."""
    with tifffile.TiffFile(path) as tf:
        p0 = tf.pages[0]
        n, d = p0.tags["XResolution"].value
        um0 = 1e4 * d / n
        cand = []
        for p in tf.pages:
            mt = p.tags.get(MAG_TAG)
            if mt is None or mt.value <= 0:          # never the macro (-1) or map (-2) page
                continue
            um = um0 * p0.shape[1] / p.shape[1]
            if um <= T_UM:
                cand.append((um, p))
        um, pg = max(cand, key=lambda t: t[0])
        rgb = pg.asarray()
    f = um / T_UM
    rgb = cv2.resize(rgb, (round(rgb.shape[1] * f), round(rgb.shape[0] * f)), interpolation=cv2.INTER_AREA)
    return rgb, um0


def density(v, mask, sigma=4):
    """Cell-density proxy: blurred (sigma 4 px = 31 um), z-scored inside the tissue mask, 0 outside."""
    b = cv2.GaussianBlur(v.astype(np.float32), (0, 0), sigma)
    m = b[mask]
    return np.where(mask, (b - m.mean()) / (m.std() + 1e-6), 0).astype(np.float32)


def scan_density(rgb, mask):
    """Red-channel optical density: high for hematoxylin (and DAB), low for eosin and glass. Tracks nuclear
    density in H&E and in counterstained IHC alike, as log DNA does on the CosMx side."""
    return density(-np.log((rgb[..., 0].astype(np.float32) + 1) / 256.0), mask)


def ncc(T, Td, Md, A, region):
    """Correlation of the two density proxies over `region` (target grid) where both have tissue."""
    w = cv2.warpAffine(Md, A[:2], (T.shape[1], T.shape[0]))
    wm = cv2.warpAffine((Md != 0).astype(np.float32), A[:2], (T.shape[1], T.shape[0])) > 0.5
    sel = region & T & wm
    if sel.sum() < 200:
        return -1.0
    return float(np.corrcoef(Td[sel], w[sel])[0, 1])


def scan_mask(rgb):
    """Tissue = optical density above the glass. The glass is NOT white in these scans (OD ~0.27, grey) and
    marker pen saturates a plain Otsu (threshold ~4), which missed all pale IHC tissue in the first full run.
    So: glass level = the histogram mode; Otsu on [glass, glass + 1.5] without pen; at least glass + 0.08."""
    x = rgb.astype(np.float32)
    od = -np.log((x + 1) / 256.0).sum(2)
    mx, mn = x.max(2), x.min(2)
    pen = (mx - mn < 30) & (mx < 110)                # dark, colourless: marker pen, not tissue
    h, e = np.histogram(od[~pen], bins=200, range=(0, 2))
    bg = e[np.argmax(h)] + 0.005
    lo = od[~pen & (od < bg + 1.5)]
    t = max(otsu(np.clip(lo, bg, bg + 1.5)), bg + 0.08)
    return clean_mask((od > t) & ~pen)


def dice_shift(T, r):
    """Best translation of r over T by FFT cross-correlation; returns (dice, dx, dy) at that scale."""
    c = fftconvolve(T, r[::-1, ::-1], mode="full")
    iy, ix = np.unravel_index(np.argmax(c), c.shape)
    return 2 * c[iy, ix] / (T.sum() + r.sum()), ix - (r.shape[1] - 1), iy - (r.shape[0] - 1)


def rot_canvas(m, ang):
    """Rotate m about the centre of a square canvas big enough for any angle. Returns image, 3x3 map."""
    h, w = m.shape
    D = int(math.ceil(math.hypot(h, w))) + 2
    P = np.array([[1, 0, (D - w) / 2], [0, 1, (D - h) / 2], [0, 0, 1]])
    R = H(cv2.getRotationMatrix2D((D / 2, D / 2), ang, 1.0))
    A = R @ P
    return cv2.warpAffine(m.astype(np.float32), A[:2], (D, D), flags=cv2.INTER_LINEAR), A


def coarse_fit(T, M, mirrors=(False, True), scales=(1.0,)):
    """Mirror x scale x rotation x translation search. Returns (dice, mirrored, scale, A 3x3 on the full-res
    grid, applied AFTER the mirror and the scale have been applied to M)."""
    Ts = cv2.resize(T.astype(np.float32), None, fx=1 / DS, fy=1 / DS, interpolation=cv2.INTER_AREA)
    best = None
    for mir, sc in [(m, x) for m in mirrors for x in scales]:
        Mm = np.fliplr(M) if mir else M
        Ms = cv2.resize(Mm.astype(np.float32), None, fx=sc / DS, fy=sc / DS, interpolation=cv2.INTER_AREA)
        angs = list(range(0, 360, 3))
        res = []
        for a in angs:
            r, A = rot_canvas(Ms, a)
            dsc, dx, dy = dice_shift(Ts, r)
            res.append((dsc, a, dx, dy, A))
        b = max(res, key=lambda t: t[0])
        for a in np.arange(b[1] - 3, b[1] + 3.01, 0.5):
            r, A = rot_canvas(Ms, a)
            dsc, dx, dy = dice_shift(Ts, r)
            if dsc > b[0]:
                b = (dsc, a, dx, dy, A)
        if best is None or b[0] > best[0]:
            best = (b[0], mir, sc) + b[1:]
    dsc, mir, sc, a, dx, dy, A = best
    S = np.array([[1, 0, dx], [0, 1, dy], [0, 0, 1]], float)
    Sc = np.diag([DS, DS, 1.0])
    A_full = Sc @ S @ A @ np.linalg.inv(Sc)
    return dsc, mir, sc, A_full


def ecc(T, M, A, region=None):
    """Refine A (moving -> target, 3x3, rigid) with ECC on blurred masks. None if ECC fails.
    region: optional TARGET-grid boolean; the template is cut to it, and since OpenCV's mask is the INPUT
    (moving) image's mask, the region is carried onto the moving grid with the starting transform."""
    tpl = cv2.GaussianBlur((T & region if region is not None else T).astype(np.float32), (0, 0), 3)
    inp = cv2.GaussianBlur(M.astype(np.float32), (0, 0), 3)
    warp = np.linalg.inv(A)[:2].astype(np.float32)   # ECC warp maps template coords -> input coords
    mask = None
    if region is not None:
        mask = (cv2.warpAffine(region.astype(np.uint8), np.linalg.inv(A)[:2], (M.shape[1], M.shape[0])) > 0)
        mask = mask.astype(np.uint8)
    crit = (cv2.TERM_CRITERIA_EPS | cv2.TERM_CRITERIA_COUNT, 200, 1e-6)
    try:
        _, warp = cv2.findTransformECC(tpl, inp, warp, cv2.MOTION_EUCLIDEAN, crit, mask, 5)
    except cv2.error:
        return None
    return np.linalg.inv(H(warp.astype(float)))


def piece_search(T, piece, Mm, n_cand=6):
    """Place the (already mirrored) scan mask on ONE CosMx piece: rotation 0..357 step 3 (+-3 at 0.5), shift by
    FFT. Returns the best n_cand placements at well-separated angles. Score = scan tissue inside the piece minus scan tissue in an empty ring around it (other CosMx
    tissue is neutral), so a large scan piece cannot win by smothering a small CosMx piece."""
    ring = ndimage.binary_dilation(piece, iterations=60) & ~T
    tm = piece.astype(np.float32) - ring.astype(np.float32)
    ts = cv2.resize(tm, None, fx=1 / DS, fy=1 / DS, interpolation=cv2.INTER_AREA)
    ms = cv2.resize(Mm.astype(np.float32), None, fx=1 / DS, fy=1 / DS, interpolation=cv2.INTER_AREA)

    def one(a):
        r, A = rot_canvas(ms, a)
        c = fftconvolve(ts, r[::-1, ::-1], mode="full")
        iy, ix = np.unravel_index(np.argmax(c), c.shape)
        return c[iy, ix], a, ix - (r.shape[1] - 1), iy - (r.shape[0] - 1), A
    allr = sorted((one(a) for a in range(0, 360, 3)), key=lambda t: -t[0])
    picked = []
    for c in allr:                                   # the best few placements, >= 20 deg apart
        if all(abs((c[1] - q[1] + 180) % 360 - 180) >= 20 for q in picked):
            picked.append(c)
        if len(picked) == n_cand:
            break
    Sc = np.diag([DS, DS, 1.0])
    out = []
    for b in picked:
        b = max([b] + [one(a) for a in np.arange(b[1] - 3, b[1] + 3.01, 0.5)], key=lambda t: t[0])
        _, a, dx, dy, A = b
        S = np.array([[1, 0, dx], [0, 1, dy], [0, 0, 1]], float)
        out.append(Sc @ S @ A @ np.linalg.inv(Sc))
    return out


def warp_mask(M, A, shape):
    return cv2.warpAffine(M.astype(np.float32), A[:2], (shape[1], shape[0])) > 0.5


def dice(a, b, region=None):
    if region is not None:
        a, b = a & region, b & region
    s = a.sum() + b.sum()
    return 2 * (a & b).sum() / s if s else float("nan")


def angle_of(A):
    return math.degrees(math.atan2(A[1, 0], A[0, 0]))


def to_canvas_l0(A, mir, scan_w_thumb, um0, tgt_w, full_w):
    """H&E level-0 px -> CosMx canvas level-0 px, composed from the thumbnail-grid fit."""
    s = um0 / T_UM
    Sc_in = np.diag([s, s, 1.0])                                       # H&E L0 -> thumb
    F = np.array([[-1, 0, scan_w_thumb - 1], [0, 1, 0], [0, 0, 1]]) if mir else np.eye(3)
    Mm = np.array([[-1, 0, tgt_w - 1], [0, 1, 0], [0, 0, 1]])          # mm-oriented L6 -> canvas L6
    up = 2.0 ** LEVEL                                                  # pyramid levels halve exactly (floor)
    Up = np.array([[up, 0, (up - 1) / 2], [0, up, (up - 1) / 2], [0, 0, 1]])  # canvas L6 px centre -> L0
    return Up @ Mm @ A @ F @ Sc_in


def fit_pieces(T, Tdens, Mm, Md, A):
    """Per CosMx piece (components >= 3% of the tissue): the best of {global fit A, ECC from it inside the
    piece, the piece's own rotation placements + ECC}; see the selection rule below. Returns dict(fits
    {piece: 3x3 on the level-6 mm-oriented grid, applied to the mirrored scan}, zone_lab (target pixels
    labelled by nearest piece), dice_pp (Dice of the per-piece composite), rows)."""
    lab, n = ndimage.label(T)
    areas = ndimage.sum(T, lab, range(1, n + 1))
    keep = np.flatnonzero(areas >= 0.03 * areas.sum()) + 1
    big = np.where(np.isin(lab, keep), lab, 0)
    _, (iy, ix) = ndimage.distance_transform_edt(big == 0, return_indices=True)
    zone_lab = big[iy, ix]
    rows, fits = [], {}
    for k in keep:
        piece = lab == k
        reg = ndimage.binary_dilation(piece, iterations=15)
        cands = [("global", A)]
        Ae = ecc(T, Mm, A, reg)
        if Ae is not None:
            cands.append(("ecc_from_global", Ae))
        for j, As in enumerate(piece_search(T, piece, Mm)):
            Ase = ecc(T, Mm, As, reg)
            cands.append(("piece_search%d" % j, As if Ase is None else Ase))
        scored = [(dice(piece, warp_mask(Mm, Ac, T.shape), reg), ncc(T, Tdens, Md, Ac, reg), nm, Ac)
                  for nm, Ac in cands]
        # Stay with the global fit (or its in-piece ECC) unless another placement clearly wins: on outline by
        # > 0.03 Dice, or on internal structure (density r) by > 0.15 without losing > 0.03 Dice. The density
        # r is weak (~0.1-0.4 even when right), so it may break a tie, never overrule a good outline.
        base = max(scored[:2] if len(cands) > 1 and cands[1][0] == "ecc_from_global" else scored[:1],
                   key=lambda x: x[0])
        better = [x for x in scored if x[0] > base[0] + 0.03]
        if not better:
            better = [x for x in scored if x[0] >= base[0] - 0.03 and x[1] > base[1] + 0.15]
        dk, ck, how_k, Ak = max(better, key=lambda x: (x[0], x[1])) if better else base
        fits[int(k)] = Ak
        cy, cx = ndimage.center_of_mass(piece)
        p_g = np.linalg.inv(A) @ [cx, cy, 1]             # the scan point that the global fit puts at the centroid
        p_k = Ak @ p_g
        rows.append(dict(piece=int(k), piece_area_mm2=round(areas[k - 1] * T_UM ** 2 / 1e6, 2),
                         dice_global=round(scored[0][0], 3), dice_piece=round(dk, 3),
                         ncc_global=round(scored[0][1], 3), ncc_piece=round(ck, 3), piece_fit=how_k,
                         rot_vs_global_deg=round((angle_of(Ak) - angle_of(A) + 180) % 360 - 180, 2),
                         shift_vs_global_um=round(float(np.hypot(p_k[0] - cx, p_k[1] - cy)) * T_UM, 1)))
    Wp = np.zeros(T.shape, bool)
    for k, Ak in fits.items():
        Wp |= warp_mask(Mm, Ak, T.shape) & (zone_lab == k)
    return dict(fits=fits, zone_lab=zone_lab, dice_pp=dice(T, Wp), rows=rows, lab=lab)


def jpg_uri(img, h=DISPLAY_H, q=82):
    im = Image.fromarray(img)
    im = im.resize((max(1, round(im.width * h / im.height)), h), Image.LANCZOS)
    b = io.BytesIO(); im.convert("RGB").save(b, "JPEG", quality=q)
    return "data:image/jpeg;base64," + base64.b64encode(b.getvalue()).decode()


def process(r):
    """One scan -> dict(trow, prows, key, item, log). Runs in a worker; reads PARITY, never writes it
    except for the CosMx-section H&Es, which run first in the parent."""
    out = dict(trow=None, prows=[], key=None, item=None, log="")
    label = " ".join(x for x in [r["alias"], r["block"], r["level"] and "L" + r["level"], r["stain"]] if x)
    rgb, um0 = load_scan(os.path.join(SCANS, r["file"]))
    small = Image.fromarray(rgb); small.thumbnail((260, 260))
    thumb = jpg_uri(np.asarray(small), h=small.height, q=75)
    samp = r["cosmx_sample"]
    if r["accession"] != "CosMx" and r["block"] not in REGISTER_BLOCKS.get(r["alias"], ()):
        samp = ""
    if not samp:                                   # not a possible CosMx source block: as scanned
        out.update(key="core", log="gallery " + label,
                   item=dict(id=label + " " + r["scan_time"], label=label, kind=r["kind"], img=jpg_uri(rgb), thumb=thumb,
                             um_per_px=T_UM * rgb.shape[0] / DISPLAY_H))
        return out
    t = targets[samp]
    T, M = t["mask"], scan_mask(rgb)
    if r["accession"] == "CosMx":
        dsc0, mir, scale, A0 = coarse_fit(T, M)
        PARITY[samp] = mir
        dsc_free, mir_free = dsc0, mir
    else:
        # Mirroring is fixed by how glass is scanned, not by the section: take it from this slide's
        # CosMx-section H&E (an unambiguous fit); the other mirror, at the chosen scale, is a diagnostic.
        mir = PARITY[samp]
        dsc0, _, scale, A0 = coarse_fit(T, M, (mir,), CLIN_SCALES)
        d_other = coarse_fit(T, M, (not mir,), (scale,))[0]
        dsc_free, mir_free = (dsc0, mir) if dsc0 >= d_other else (d_other, not mir)
    if scale != 1.0:                               # apply the scale to the scan once; all below is rigid
        rgb = cv2.resize(rgb, (round(rgb.shape[1] * scale), round(rgb.shape[0] * scale)), interpolation=cv2.INTER_AREA)
        M = scan_mask(rgb)
        um0 = um0 * scale                          # level-0 px -> this grid now carries the scale
    Mm = np.fliplr(M) if mir else M
    Md = scan_density(np.fliplr(rgb) if mir else rgb, Mm)
    A = ecc(T, Mm, A0)
    if A is None or dice(T, warp_mask(Mm, A, T.shape)) < dsc0 - 0.02:
        A, how = A0, "search"
    else:
        how = "ecc"
    W = warp_mask(Mm, A, T.shape)
    dsc = dice(T, W)
    pf = fit_pieces(T, t["dens"], Mm, Md, A)
    fits, zone_lab, dsc_pp = pf["fits"], pf["zone_lab"], pf["dice_pp"]
    pieces = []
    for row in pf["rows"]:
        Ck = to_canvas_l0(fits[row["piece"]], mir, rgb.shape[1], um0, T.shape[1], t["full_w"])
        pieces.append(dict(file=r["file"], alias=r["alias"], target=samp, **row,
                           he_l0_to_canvas_l0=json.dumps([[round(v, 6) for v in Ck[0]], [round(v, 6) for v in Ck[1]]])))
    C = to_canvas_l0(A, mir, rgb.shape[1], um0, T.shape[1], t["full_w"])
    out["prows"] = pieces
    out["trow"] = (dict(file=r["file"], alias=r["alias"], block=r["block"], level=r["level"], kind=r["kind"],
                      stain=r["stain"], target=samp, mirrored=mir, scale=scale, mirror_free_search=mir_free,
                      dice_free_search=round(dsc_free, 3), angle_deg=round(angle_of(A), 2),
                      ncc_global=round(ncc(T, t["dens"], Md, A, T), 3),
                      dice=round(dsc, 3), dice_search=round(dsc0, 3), refine=how, dice_per_piece=round(dsc_pp, 3),
                      he_l0_to_canvas_l0=json.dumps([[round(v, 6) for v in C[0]], [round(v, 6) for v in C[1]]])))
    rgbm = np.fliplr(rgb) if mir else rgb
    reg_rgb = cv2.warpAffine(rgbm, A[:2], (T.shape[1], T.shape[0]), flags=cv2.INTER_AREA,
                             borderMode=cv2.BORDER_CONSTANT, borderValue=(255, 255, 255))
    pp_rgb = np.full_like(reg_rgb, 255)
    for k, Ak in fits.items():
        wk = cv2.warpAffine(rgbm, Ak[:2], (T.shape[1], T.shape[0]), flags=cv2.INTER_AREA,
                            borderMode=cv2.BORDER_CONSTANT, borderValue=(255, 255, 255))
        z = zone_lab == k
        pp_rgb[z] = wk[z]
    out.update(key=samp, item=dict(id=label + " " + r["scan_time"], label=label, kind=r["kind"], img=jpg_uri(reg_rgb), img_pp=jpg_uri(pp_rgb),
                           thumb=thumb, dice=round(dsc, 3), dice_pp=round(dsc_pp, 3), mirrored=bool(mir), scale=scale,
                           angle=round(angle_of(A), 1),
                           pieces=[(p["piece"], p["dice_global"], p["dice_piece"], p["rot_vs_global_deg"],
                                    p["shift_vs_global_um"], p["piece_fit"], p["ncc_global"], p["ncc_piece"])
                                   for p in pieces]))
    out["log"] = ("%-40s %s mirror=%s scale=%.2f angle=%7.1f dice=%.3f (%s) per-piece=%.3f | %s" % (
        label, samp, mir, scale, angle_of(A), dsc, how, dsc_pp,
        "; ".join("p%d %+.1fdeg %.0fum dice %.2f->%.2f ncc %.2f->%.2f" % (
            p["piece"], p["rot_vs_global_deg"], p["shift_vs_global_um"], p["dice_global"], p["dice_piece"],
            p["ncc_global"], p["ncc_piece"]) for p in pieces)))
    return out


def collect(o):
    print(o["log"], flush=True)
    if o["trow"]:
        trows.append(o["trow"]); prows.extend(o["prows"])
    view[o["key"]].append(o["item"])


# ------------------------------------------------------------------------------------------------ run
def main():
    global OUT, SMOKE, targets, PARITY, trows, prows, view
    OUT = sys.argv[1]
    SMOKE = len(sys.argv) > 2 and sys.argv[2] == "smoke"
    os.makedirs(OUT, exist_ok=True)
    inv = list(csv.DictReader(open(INV)))
    targets = {s: load_cosmx(s) for s in ("IB1", "RB1")}
    trows, prows, view = [], [], {"IB1": [], "RB1": [], "core": []}
    PARITY = {}
    for s, t in targets.items():
        view[s].append(dict(id=s + "_cosmx", label="CosMx %s DNA" % s, kind="CosMx", img=jpg_uri(t["disp"]),
                             um_per_px=T_UM * t["shape"][0] / DISPLAY_H))

    todo = [r for r in inv if not r["kind"].startswith("smear")]
    todo.sort(key=lambda r: r["accession"] != "CosMx")   # CosMx-section H&Es first: they fix each slide's mirror
    if SMOKE:
        todo = [r for r in todo if r["accession"] == "CosMx"] + \
               [r for r in todo if r["kind"] == "H&E" and r["block"] in REGISTER_BLOCKS.get(r["alias"], ())][:2] + \
               [r for r in todo if not r["cosmx_sample"]][:1]
    # CosMx-section H&Es first, in this process: they set PARITY. Then the rest in a fork pool (one scan per
    # worker, ~1.3 GB each); SLURM_CPUS_PER_TASK sets the pool size.
    for r in [r for r in todo if r["accession"] == "CosMx"]:
        collect(process(r))
    rest = [r for r in todo if r["accession"] != "CosMx"]
    NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    if NCPU > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(NCPU) as pool:
            for o in pool.imap_unordered(process, rest):
                collect(o)
    else:
        for r in rest:
            collect(process(r))
    trows.sort(key=lambda d: (d["target"], d["file"])); prows.sort(key=lambda d: (d["target"], d["file"], d["piece"]))
    view["core"].sort(key=lambda v: v["label"])

    with open(os.path.join(OUT, "he_cosmx_transforms.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(trows[0])); w.writeheader(); w.writerows(trows)
    with open(os.path.join(OUT, "he_cosmx_pieces.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(prows[0])); w.writeheader(); w.writerows(prows)

    # ------------------------------------------------------------------------------------------------ viewer
    for s in ("IB1", "RB1"):   # CosMx-section H&E first, then H&E, then the rest by stain
        view[s][1:] = sorted(view[s][1:], key=lambda v: (v["kind"] != "H&E (CosMx section)", not v["kind"].startswith("H&E"),
                                                         v["label"]))
    tpl = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib", "he_viewer_template.html")).read()
    html = tpl.replace("/*DATA*/null", json.dumps(view)).replace("{{T_UM}}", "%.3f" % T_UM)
    open(os.path.join(OUT, "he_cosmx_viewer.html"), "w").write(html)
    print("wrote", len(trows), "registered,", len(view["core"]), "gallery-only")


if __name__ == "__main__":
    main()
