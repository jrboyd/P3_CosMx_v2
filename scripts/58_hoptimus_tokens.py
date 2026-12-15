"""Step 58, analysis: H-optimus-0 TOKEN classes (7 um) on IB1's CosMx-section H&E, and whether the most likely HRS cells
(by RNA, and by the round-1 reader) sit within registration error of a particular class more than their controls.
Cellpose env, CPU (~16 GB).

    python 58_hoptimus_tokens.py <OUT> <SCRATCH58>          (OUT = output/58_hoptimus_tokens)

The H&E is a SERIAL section (step 52): no H&E cell is the CosMx cell. The question is local: is the H&E within
R um of where the cell maps (R = 15 um main, IB1's step-52 registration error ~15 um; also 8 and 30 um) richer in a
token class? A 40-80 um ring around the same point is the neighbourhood reference: a difference at R that is not
in the ring is cell-scale; one in both is regional (step 57 already found regional ones).

1. Token classes: tokens of every dense IB1 patch (16 x 16 per patch; 64 PCs from 58_hoptimus_tokens_embed.py).
   Tokens under 50% tissue are "glass". k-means (k = S58_K, default 12) on 300k tissue tokens, all assigned.
   Stability: ARI of 3 refits on fresh samples. Profile: share, hematoxylin / eosin OD, example gallery.
2. Cells -> H&E: canvas px (step-16 slide mm through the step-53 affine) -> step-52 per-piece field and transform.
   Composition = share of each class among tissue tokens with centre within R.
3. Positive control: can token composition at R tell a CosMx cell's lineage (non-defect cells, 3,000 per
   lineage; step-16 `lineage`)? Block-CV logistic AUC, one lineage vs B, at R and in the ring. If R does no better
   than the ring, nothing cell-scale crosses the serial section and the HRS tests below can only be regional.
4. Sources vs their step-39 controls (same 100 um bin, matched depth): >= 20, >= 50, InSituType `d`, non-`d`.
   Per class: mean paired difference, 1 mm block bootstrap CI and p ((1 + count)/(1 + n)), BH over classes.
   Plus block-CV AUC of source vs control from the composition.
5. Review (IB1, round 1): adequate candidates, score ~ log depth + class share (per class, BH); candidates vs their
   matched controls (both adequate), paired.
6. Galleries (INTERNAL -- never to the reviewer): class examples; H&E at the mapped location of every IB1 candidate
   scored 5 and a matched number of controls, with the R circle.
Writes token_classes.csv, class_stability.csv, lineage_control.csv, sources_vs_controls.csv, source_auc.csv,
review_models.csv, review_pairs.csv, cells_composition.csv.gz, qa/*.png, verdict.txt.
"""
import csv
import gzip
import importlib.util
import os
import sys
import time

import numpy as np
from PIL import Image, ImageDraw
from scipy import stats
from scipy.spatial import cKDTree

REPO = os.environ.get("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
OUT, S58 = sys.argv[1], sys.argv[2]
_argv = sys.argv[:]
sys.argv = [sys.argv[0], OUT, "none"]
_sp = importlib.util.spec_from_file_location("s54", os.path.join(REPO, "scripts", "54_ihc_sample_levels.py"))
s54 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(s54)
sys.argv = _argv
s52 = s54.s53.s52
DATA = s52.DATA
s52.OUT = DATA + "/output/52_he_fine_registration"
O56 = DATA + "/output/56_hoptimus"
S56 = "/gpfs2/scratch/jrboyd/P3_CosMx_v2/56_patches"
KEY = os.path.join(REPO, "pathology_review_app", "keys", "P3HRS-full217-20261106-1244_key.csv")
SAMP, PX, G, NPC, PATCH_UM = "IB1", 224, 16, 64, 112.0
K = int(os.environ.get("S58_K", "12"))
R_MAIN, R_ALT, RING = 15.0, (8.0, 30.0), (40.0, 80.0)
NBOOT, SEED, BLOCK_UM = 2000, 58, 1000.0
LINEAGES = ["B", "T", "myeloid", "fibro", "endo", "PC", "NK"]
RUIF = np.array([[0.650, 0.704, 0.286], [0.072, 0.990, 0.105], [0.268, 0.570, 0.776]])
RUIF_INV = np.linalg.inv(RUIF / np.linalg.norm(RUIF, axis=1, keepdims=True))
PAL = np.array([(31, 119, 180), (255, 127, 14), (44, 160, 44), (214, 39, 40), (148, 103, 189), (140, 86, 75),
                (227, 119, 194), (127, 127, 127), (188, 189, 34), (23, 190, 207), (0, 0, 0), (250, 200, 0),
                (100, 200, 120), (200, 60, 160), (60, 60, 200), (160, 160, 60), (90, 40, 20), (0, 120, 120),
                (230, 230, 120), (120, 0, 60)], np.uint8)
LOG = []


def say(s):
    print(s, flush=True); LOG.append(s)


def write(path, rows):
    if not rows:
        return
    cols = list(rows[0].keys())
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "wt", newline="") as fh:
        w = csv.DictWriter(fh, cols, extrasaction="ignore"); w.writeheader(); w.writerows(rows)


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


# ------------------------------------------------------------------------------------------------ k-means
def kmeans(X, k, rng, n_init=3, it=60):
    X = X.astype(np.float32); x2 = (X ** 2).sum(1)
    best = None
    for _ in range(n_init):
        C = [X[rng.integers(len(X))]]; d = ((X - C[0]) ** 2).sum(1)
        for _ in range(k - 1):
            C.append(X[rng.choice(len(X), p=d / d.sum())]); d = np.minimum(d, ((X - C[-1]) ** 2).sum(1))
        C = np.array(C)
        for _ in range(it):
            lab = np.argmin(x2[:, None] - 2 * X @ C.T + (C ** 2).sum(1)[None], 1)
            Cn = np.zeros_like(C); np.add.at(Cn, lab, X); cnt = np.bincount(lab, minlength=k)
            Cn = np.where(cnt[:, None] > 0, Cn / np.maximum(cnt, 1)[:, None], C)
            if np.abs(Cn - C).max() < 1e-4:
                C = Cn; break
            C = Cn
        inertia = (x2 - 2 * (X * C[lab]).sum(1) + (C[lab] ** 2).sum(1)).sum()
        if best is None or inertia < best[0]:
            best = (inertia, C)
    return best[1]


def assign(X, C, chunk=500000):
    out = np.empty(len(X), np.int16); c2 = (C ** 2).sum(1)
    for i in range(0, len(X), chunk):
        x = X[i:i + chunk].astype(np.float32)
        out[i:i + chunk] = np.argmin(-2 * x @ C.T + c2[None], 1)
    return out


def ari(a, b):
    ua, ia = np.unique(a, return_inverse=True); ub, ib = np.unique(b, return_inverse=True)
    M = np.zeros((len(ua), len(ub))); np.add.at(M, (ia, ib), 1)
    c2 = lambda x: x * (x - 1) / 2
    s, sa, sb, n = c2(M).sum(), c2(M.sum(1)).sum(), c2(M.sum(0)).sum(), c2(len(a))
    e = sa * sb / n
    return (s - e) / (0.5 * (sa + sb) - e)


# ------------------------------------------------------------------------------------------------ stats
def ols(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b; df = len(y) - X.shape[1]; s2 = r @ r / df
    se = np.sqrt(np.diag(s2 * np.linalg.pinv(X.T @ X)))
    return b, se, 2 * stats.t.sf(np.abs(b / se), df)


def logit_fit(X, y, lam=1.0, it=50):
    b = np.zeros(X.shape[1]); P = lam * np.eye(X.shape[1]); P[0, 0] = 0
    for _ in range(it):
        p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30))); W = p * (1 - p)
        b = b + np.linalg.solve(X.T @ (X * W[:, None]) + P, X.T @ (y - p) - P @ b)
    return b


def auc(score, y):
    r = stats.rankdata(score); n1 = y.sum(); n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def cv_auc(F, y, groups, rng, folds=5):
    """Block-CV AUC of a ridge logistic on composition F (groups = 1 mm blocks; pairs share a block)."""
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


def bh(p):
    p = np.asarray(p, float); q = np.full(len(p), np.nan); ok = np.isfinite(p)
    if ok.any():
        pp = p[ok]; o = np.argsort(pp); r = pp[o] * len(pp) / (np.arange(len(pp)) + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]; qq = np.empty(len(pp)); qq[o] = np.minimum(r, 1); q[ok] = qq
    return q


def block_boot(D, blocks, rng, nboot=NBOOT):
    """Mean of rows of D (units x classes) and its 1 mm block bootstrap: est, lo, hi, p (corrected)."""
    ub, bi = np.unique(blocks, return_inverse=True)
    S = np.zeros((len(ub), D.shape[1])); np.add.at(S, bi, np.nan_to_num(D)); N = np.bincount(bi, minlength=len(ub))
    est = S.sum(0) / N.sum()
    B = np.empty((nboot, D.shape[1]))
    for i in range(nboot):
        pick = rng.integers(len(ub), size=len(ub))
        B[i] = S[pick].sum(0) / max(N[pick].sum(), 1)
    lo, hi = np.percentile(B, (2.5, 97.5), 0)
    p = np.minimum(1, 2 * np.minimum((1 + (B <= 0).sum(0)) / (1 + nboot), (1 + (B >= 0).sum(0)) / (1 + nboot)))
    return est, lo, hi, p


# ------------------------------------------------------------------------------------------------ main
def main():
    t0 = time.time()
    os.makedirs(os.path.join(OUT, "qa"), exist_ok=True)
    rng = np.random.default_rng(SEED)

    # --- patches and tokens
    prow = list(csv.DictReader(open(os.path.join(O56, "patches", "dense_IB1.csv"))))
    n = len(prow)
    Tk = np.memmap(os.path.join(S58, "dense_IB1_tokens_pc64.f16"), np.float16, "r", shape=(n, G * G, NPC))
    U8 = np.memmap(os.path.join(S56, "dense_IB1.u8"), np.uint8, "r", shape=(n, PX, PX, 3))
    tf, _, um0 = s52.open_he(SAMP); tf.close()
    side = int(round(PATCH_UM / um0)); tpx = side / G                     # H&E level-0 px per token
    hx = np.array([float(r["hx"]) for r in prow]); hy = np.array([float(r["hy"]) for r in prow])
    cc, rr = np.meshgrid(np.arange(G), np.arange(G))
    txy = np.c_[(hx[:, None] - side / 2 + (cc.ravel()[None] + 0.5) * tpx).ravel(),
                (hy[:, None] - side / 2 + (rr.ravel()[None] + 0.5) * tpx).ravel()]
    say("tokens: %d patches x %d = %d; %.2f um per token (H&E %.4f um/px)" % (n, G * G, n * G * G, tpx * um0, um0))

    # token tissue fraction and H / E OD from the patch pixels (14 x 14 px per token)
    tis = np.empty((n, G * G), np.float32); hod = np.empty((n, G * G), np.float32); eod = np.empty((n, G * G), np.float32)
    for i in range(0, n, 256):
        x = U8[i:i + 256].astype(np.float32)
        od = -np.log10(np.clip(x, 1, 255) / 255)
        he = od @ RUIF_INV.astype(np.float32)
        b = x.shape[0]
        blk = lambda a: a.reshape(b, G, 14, G, 14).mean((2, 4)).reshape(b, G * G)
        tis[i:i + b] = blk((od.sum(3) * np.log(10) > 0.25).astype(np.float32))
        hod[i:i + b] = blk(he[..., 0]); eod[i:i + b] = blk(he[..., 1])
    tis, hod, eod = tis.ravel(), hod.ravel(), eod.ravel()
    tissue = tis >= 0.5
    say("tissue tokens (>= 50%% stained px): %d of %d" % (tissue.sum(), len(tissue)))

    # --- k-means on tissue tokens
    X = Tk.reshape(-1, NPC)
    tidx = np.where(tissue)[0]
    fit = np.sort(rng.choice(tidx, min(300000, len(tidx)), replace=False))
    C = kmeans(np.asarray(X[fit], np.float32), K, rng)
    lab = np.full(len(tissue), -1, np.int16)
    lab[tidx] = assign(np.asarray(X[tidx]), C)
    # order classes by hematoxylin OD (low -> high)
    order = np.argsort([hod[lab == k].mean() for k in range(K)])
    remap = np.empty(K, np.int16); remap[order] = np.arange(K)
    lab[tidx] = remap[lab[tidx]]; C = C[order]
    stab = []
    for s in range(3):
        r2 = np.random.default_rng(200 + s)
        f2 = np.sort(r2.choice(tidx, 200000, replace=False))
        C2 = kmeans(np.asarray(X[f2], np.float32), K, r2, n_init=2)
        ev = np.sort(r2.choice(tidx, 200000, replace=False))
        stab.append(dict(refit=s + 1, ari=round(ari(lab[ev], assign(np.asarray(X[ev]), C2)), 3)))
    write(os.path.join(OUT, "class_stability.csv"), stab)
    say("k = %d token classes; ARI of 3 refits: %s" % (K, ", ".join(str(r["ari"]) for r in stab)))
    cls_names = ["T%02d" % (k + 1) for k in range(K)]

    # --- cells -> canvas -> H&E
    src = {}
    for r in csv.DictReader(gzip.open(DATA + "/output/29_bright_cells/source_cells.csv.gz", "rt")):
        if r["samp"] == SAMP:
            src[r["cell_id"]] = (float(r["X_px"]), float(r["Y_px"]), float(r["chemo"] or 0))
    cid, cmm, clin, cdef, J = [], [], [], [], []
    for r in csv.DictReader(gzip.open(DATA + "/output/16_regions/cells_meta_all.csv.gz", "rt")):
        if r["samp"] != SAMP:
            continue
        xm, ym = float(r["x_slide_mm"]), float(r["y_slide_mm"])
        cid.append(r["cell_id"]); cmm.append((xm, ym)); clin.append(r["lineage"]); cdef.append(r["is_defect"] == "TRUE")
        if r["cell_id"] in src:
            J.append((xm, ym, *src[r["cell_id"]][:2]))
    J = np.array(J); cmm = np.array(cmm)
    A = np.linalg.lstsq(np.c_[J[:, :2], np.ones(len(J))], J[:, 2:], rcond=None)[0]
    res = float(np.median(np.hypot(*(np.c_[J[:, :2], np.ones(len(J))] @ A - J[:, 2:]).T)))
    assert res < 1, res
    cxy = np.c_[cmm, np.ones(len(cmm))] @ A
    cid = np.array(cid); clin = np.array(clin); cdef = np.array(cdef)
    pos = {c: i for i, c in enumerate(cid)}
    say("IB1 cells %d; mm -> canvas affine residual %.3f px" % (len(cid), res))

    pt = {int(r["piece"]): s52.mat_load(r["C"]) for r in csv.DictReader(open(os.path.join(s52.OUT, "piece_transforms.csv"))) if r["samp"] == SAMP}
    fields, _ = s52.load_fields()
    plab = np.load(os.path.join(s52.OUT, "pieces_canvas_l6.npz"))[SAMP]

    def to_he(P):
        k = plab[np.clip(P[:, 1].astype(int) // 64, 0, plab.shape[0] - 1), np.clip(P[:, 0].astype(int) // 64, 0, plab.shape[1] - 1)]
        H = np.full((len(P), 2), np.nan)
        for piece in np.unique(k):
            if int(piece) not in pt:
                continue
            m = k == piece; q = P[m].astype(np.float64)
            f = fields.get((SAMP, int(piece)))
            if f is not None:
                q = q + f(q * s52.UM / 1000) / s52.UM
            H[m] = (np.c_[q, np.ones(len(q))] @ np.linalg.inv(pt[int(piece)]).T)[:, :2]
        return H

    tree = cKDTree(txy)

    def comp(H, r_in, r_out=None):
        """Class shares among tissue tokens within r_out um (and beyond r_in um if r_out given); plus n tokens, glass share."""
        Fm = np.full((len(H), K), np.nan); nt = np.zeros(len(H)); gl = np.full(len(H), np.nan)
        ok = np.isfinite(H[:, 0])
        rr_ = (r_out if r_out else r_in) / um0
        lists = tree.query_ball_point(H[ok], rr_)
        for j, (i, L) in enumerate(zip(np.where(ok)[0], lists)):
            L = np.array(L, int)
            if r_out:
                d = np.hypot(*(txy[L] - H[i]).T) * um0; L = L[d >= r_in]
            if not len(L):
                continue
            l = lab[L]; t = l[l >= 0]
            gl[i] = 1 - len(t) / len(l); nt[i] = len(t)
            if len(t):
                Fm[i] = np.bincount(t, minlength=K) / len(t)
        return Fm, nt, gl

    blocks_of = lambda P: (np.floor(P[:, 0] * s52.UM / BLOCK_UM).astype(int) * 10000 + np.floor(P[:, 1] * s52.UM / BLOCK_UM).astype(int))

    # --- class profile (+ lineage of nearby CosMx cells)
    prof = []
    for k in range(K):
        m = lab == k
        prof.append(dict(cls=cls_names[k], tokens=int(m.sum()), share=round(m.sum() / len(tidx), 4),
                         H_od=round(float(hod[m].mean()), 4), E_od=round(float(eod[m].mean()), 4)))

    # --- 3. lineage positive control
    rows_l, Fl = [], {}
    sel_l = []
    for L in LINEAGES:
        ii = np.where((clin == L) & ~cdef)[0]
        sel_l.append(rng.choice(ii, min(3000, len(ii)), replace=False))
    sel_l = np.concatenate(sel_l)
    Hl = to_he(cxy[sel_l]); bl = blocks_of(cxy[sel_l]); yl = clin[sel_l]
    for nm, (ri, ro) in {"R15": (R_MAIN, None), "ring40_80": RING}.items():
        F, nt, _ = comp(Hl, ri, ro); Fl[nm] = F
        okc = np.isfinite(F).all(1) & (nt >= 5)
        for L in LINEAGES:
            if L == "B":
                continue
            m = okc & np.isin(yl, [L, "B"])
            a = cv_auc(F[m], (yl[m] == L).astype(float), bl[m], np.random.default_rng(SEED))
            rows_l.append(dict(contrast="%s vs B" % L, scale=nm, n=int(m.sum()), cv_auc=round(a, 3)))
    for k in range(K):
        for L in LINEAGES:
            m = (yl == L) & np.isfinite(Fl["R15"][:, k])
            prof[k]["near_" + L] = round(float(Fl["R15"][m, k].mean()) / max(float(np.nanmean(Fl["R15"][:, k])), 1e-9), 3)
    write(os.path.join(OUT, "lineage_control.csv"), rows_l)
    write(os.path.join(OUT, "token_classes.csv"), prof)
    for r in rows_l:
        say("lineage control %-14s %-10s AUC %.3f (n %d)" % (r["contrast"], r["scale"], r["cv_auc"], r["n"]))

    # --- 4. sources vs paired controls
    pairs = {}
    for r in csv.DictReader(gzip.open(DATA + "/output/39_source_clusters/cells.csv.gz", "rt")):
        if r["samp"] == SAMP and r["pair_id"]:
            pairs.setdefault(r["pair_id"], {})[r["role"]] = (r["cell_id"], fnum(r["chemo_ct"]))
    ist = {r["cell_id"]: r["ist"] for r in csv.DictReader(gzip.open(DATA + "/output/39_source_clusters/insitutype/cells_ist.csv.gz", "rt")) if r["samp"] == SAMP}
    P = [(v["source"][0], v["control"][0], v["source"][1]) for v in pairs.values() if "source" in v and "control" in v
         and v["source"][0] in pos and v["control"][0] in pos]
    si = np.array([pos[a] for a, _, _ in P]); ci = np.array([pos[b] for _, b, _ in P]); sch = np.array([c for _, _, c in P])
    sd = np.array([ist.get(a, "") == "d" for a, _, _ in P])
    Hs, Hc = to_he(cxy[si]), to_he(cxy[ci]); bs = blocks_of(cxy[si])
    say("source / control pairs: %d (>= 50: %d; d: %d)" % (len(P), (sch >= 50).sum(), sd.sum()))
    scales = {"R8": (R_ALT[0], None), "R15": (R_MAIN, None), "R30": (R_ALT[1], None), "ring40_80": RING}
    CS, CC = {}, {}
    for nm, (ri, ro) in scales.items():
        CS[nm] = comp(Hs, ri, ro); CC[nm] = comp(Hc, ri, ro)
    rows_s, rows_a = [], []
    subsets = {"all >= 20": np.ones(len(P), bool), ">= 50": sch >= 50, "20-49": sch < 50, "d": sd, "not d": ~sd}
    for sub, m0 in subsets.items():
        for nm in scales:
            Fs, ns, gs = CS[nm]; Fc, nc, gc = CC[nm]
            m = m0 & (ns >= 3) & (nc >= 3)
            D = Fs[m] - Fc[m]
            est, lo, hi, p = block_boot(D, bs[m], np.random.default_rng(SEED + 1))
            q = bh(p)
            for k in range(K):
                rows_s.append(dict(subset=sub, scale=nm, cls=cls_names[k], pairs=int(m.sum()),
                                   share_sources=round(float(np.nanmean(Fs[m, k])), 4), share_controls=round(float(np.nanmean(Fc[m, k])), 4),
                                   diff=round(est[k], 4), lo=round(lo[k], 4), hi=round(hi[k], 4), p=round(p[k], 4), q=round(q[k], 4)))
            F2 = np.r_[Fs[m], Fc[m]]; y2 = np.r_[np.ones(m.sum()), np.zeros(m.sum())]; b2 = np.r_[bs[m], bs[m]]
            rows_a.append(dict(subset=sub, scale=nm, pairs=int(m.sum()), cv_auc=round(cv_auc(F2, y2, b2, np.random.default_rng(SEED)), 3),
                               glass_sources=round(float(np.nanmean(gs[m])), 3), glass_controls=round(float(np.nanmean(gc[m])), 3)))
    write(os.path.join(OUT, "sources_vs_controls.csv"), rows_s)
    write(os.path.join(OUT, "source_auc.csv"), rows_a)
    for r in rows_a:
        say("sources vs controls %-10s %-10s AUC %.3f (pairs %d)" % (r["subset"], r["scale"], r["cv_auc"], r["pairs"]))
    for r in rows_s:
        if r["scale"] == "R15" and r["q"] < 0.05:
            say("  R15 %-10s %s: sources %.3f vs controls %.3f, diff %+.4f [%+.4f, %+.4f] q %.3g" % (
                r["subset"], r["cls"], r["share_sources"], r["share_controls"], r["diff"], r["lo"], r["hi"], r["q"]))

    # --- 5. review
    key = {r["cell_id"]: r for r in csv.DictReader(open(KEY)) if r["samp"] == SAMP}
    rv = [r for r in csv.DictReader(open(DATA + "/output/38_pathology_review/review_cells.csv"))
          if r["samp"] == SAMP and not r.get("repeat_of") and r["cell_id"] in pos]
    ri_ = np.array([pos[r["cell_id"]] for r in rv]); Hr = to_he(cxy[ri_]); br = blocks_of(cxy[ri_])
    CR = {nm: comp(Hr, a, b) for nm, (a, b) in scales.items()}
    kind = np.array([r["kind"] for r in rv]); ade = np.array([r["adequate"] == "yes" for r in rv])
    score = np.array([fnum(r["hrs_confidence"]) for r in rv]); dep = np.array([fnum(r["depth0"]) for r in rv])
    rc = []
    for j, r in enumerate(rv):
        d = dict(cell_id=r["cell_id"], kind=r["kind"], stratum=r["stratum"], adequate=r["adequate"], score=score[j],
                 depth0=dep[j], hx=round(Hr[j, 0], 1), hy=round(Hr[j, 1], 1), tokens_R15=CR["R15"][1][j], glass_R15=CR["R15"][2][j])
        for k in range(K):
            d["R15_" + cls_names[k]] = round(CR["R15"][0][j, k], 4) if np.isfinite(CR["R15"][0][j, k]) else ""
        rc.append(d)
    mods = []
    for nm in scales:
        F, nt, _ = CR[nm]
        m = (kind == "candidate") & ade & np.isfinite(score) & (nt >= 3)
        y = score[m]; X0 = np.c_[np.ones(m.sum()), np.log(dep[m])]
        ps, rows_tmp = [], []
        for k in range(K):
            v = F[m, k]
            if v.std() == 0:
                continue
            z = (v - v.mean()) / v.std()
            b, se, p = ols(y, np.c_[X0, z])
            rows_tmp.append(dict(scale=nm, cls=cls_names[k], n=int(m.sum()), estimate_per_sd=round(b[2], 3), se=round(se[2], 3),
                                 p=round(p[2], 4), depth_coef=round(b[1], 3), mean_share=round(float(v.mean()), 4))); ps.append(p[2])
        for r, q in zip(rows_tmp, bh(ps)):
            r["q"] = round(q, 4); mods.append(r)
        Fz = F[m]
        a = cv_auc(Fz, (y >= 4).astype(float), br[m], np.random.default_rng(SEED))
        mods.append(dict(scale=nm, cls="CV AUC score >= 4 vs < 4 from composition", n=int(m.sum()), estimate_per_sd=round(a, 3)))
    write(os.path.join(OUT, "review_models.csv"), mods)
    for r in mods:
        if r["scale"] == "R15" and (r.get("q", 1) < 0.1 or "AUC" in r["cls"]):
            say("review R15 %s: %s (p %s, q %s)" % (r["cls"], r["estimate_per_sd"], r.get("p", ""), r.get("q", "")))
    # candidates vs matched controls (both adequate)
    mp = [r for r in csv.DictReader(open(DATA + "/output/38_pathology_review/matched_pairs.csv")) if r["samp"] == SAMP]
    idx = {r["cell_id"]: j for j, r in enumerate(rv)}
    pr_rows = []
    for nm in scales:
        F = CR[nm][0]
        jj = [(idx[r["cand"]], idx[r["ctl"]]) for r in mp if r["cand"] in idx and r["ctl"] in idx
              and ade[idx[r["cand"]]] and ade[idx[r["ctl"]]]]
        jj = [(a, b) for a, b in jj if np.isfinite(F[a]).all() and np.isfinite(F[b]).all()]
        if len(jj) < 5:
            continue
        a_, b_ = np.array(jj).T
        D = F[a_] - F[b_]
        est, lo, hi, p = block_boot(D, br[a_], np.random.default_rng(SEED + 3))
        q = bh(p)
        for k in range(K):
            pr_rows.append(dict(scale=nm, cls=cls_names[k], pairs=len(jj), cand=round(float(F[a_, k].mean()), 4),
                                ctl=round(float(F[b_, k].mean()), 4), diff=round(est[k], 4), lo=round(lo[k], 4), hi=round(hi[k], 4),
                                p=round(p[k], 4), q=round(q[k], 4)))
    write(os.path.join(OUT, "review_pairs.csv"), pr_rows)
    write(os.path.join(OUT, "cells_composition.csv.gz"), rc)

    # --- 6. galleries
    # (a) class examples: 12 tokens per class, 48 px (24 um) crops, token box drawn
    th, cw = 96, 48
    M = Image.new("RGB", (70 + 12 * th, K * (th + 4)), "white"); dr = ImageDraw.Draw(M)
    for k in range(K):
        cand = np.where(lab == k)[0]
        pr_, tk = np.divmod(cand, G * G); r_, c_ = np.divmod(tk, G)
        inner = (r_ >= 2) & (r_ < G - 2) & (c_ >= 2) & (c_ < G - 2)
        pick = np.random.default_rng(SEED + k).choice(cand[inner], min(12, inner.sum()), replace=False)
        dr.rectangle([0, k * (th + 4), 64, k * (th + 4) + th], fill=tuple(int(v) for v in PAL[k % len(PAL)]))
        dr.text((6, k * (th + 4) + 6), "%s\n%.1f%%" % (cls_names[k], 100 * prof[k]["share"]), fill="white")
        for j, t in enumerate(pick):
            p_, tk = divmod(int(t), G * G); r0, c0 = divmod(tk, G)
            y0 = int(r0 * 14 + 7 - cw / 2); x0 = int(c0 * 14 + 7 - cw / 2)
            im = Image.fromarray(np.asarray(U8[p_, y0:y0 + cw, x0:x0 + cw])).resize((th, th), Image.BILINEAR)
            d2 = ImageDraw.Draw(im); o = (cw / 2 - 7) * th / cw; d2.rectangle([o, o, th - o, th - o], outline=(0, 0, 0))
            M.paste(im, (70 + j * th, k * (th + 4)))
    M.save(os.path.join(OUT, "qa", "class_gallery.png"))

    # (b) overlay: 4 patches (highest >= 50 source count, random tissue), H&E | classes
    s57 = os.path.join(DATA, "output", "57_hoptimus_hrs", "patch_groups.csv")
    ex = []
    if os.path.exists(s57):
        pg = sorted(csv.DictReader(open(s57)), key=lambda r: -int(r["sources50"]))
        ex = [int(pg[0]["idx"]), int(pg[1]["idx"])]
    ex += list(np.random.default_rng(SEED).choice(np.where(tis.reshape(n, -1).mean(1) > 0.8)[0], 4 - len(ex), replace=False))
    O = Image.new("RGB", (2 * PX + 10, 4 * (PX + 6)), "white")
    for j, p_ in enumerate(ex):
        O.paste(Image.fromarray(np.asarray(U8[p_])), (0, j * (PX + 6)))
        l = lab.reshape(n, -1)[p_].reshape(G, G)
        im = np.where(l[..., None] >= 0, PAL[np.clip(l, 0, None) % len(PAL)], 235).astype(np.uint8)
        O.paste(Image.fromarray(im).resize((PX, PX), Image.NEAREST), (PX + 10, j * (PX + 6)))
    O.save(os.path.join(OUT, "qa", "class_overlay.png"))

    # (c) H&E at mapped locations: IB1 candidates scored 5 (adequate) and as many adequate controls (INTERNAL)
    tfh, zh, _ = s52.open_he(SAMP); z0 = zh["0"]

    def crop_at(h, w_um=60.0):
        hw = int(round(w_um / 2 / um0))
        x0, y0 = int(h[0]) - hw, int(h[1]) - hw
        if x0 < 0 or y0 < 0 or y0 + 2 * hw > z0.shape[0] or x0 + 2 * hw > z0.shape[1]:
            return None
        im = Image.fromarray(np.asarray(z0[y0:y0 + 2 * hw, x0:x0 + 2 * hw])[..., :3]).resize((160, 160), Image.BILINEAR)
        rad = R_MAIN / w_um * 160
        ImageDraw.Draw(im).ellipse([80 - rad, 80 - rad, 80 + rad, 80 + rad], outline=(0, 200, 0), width=2)
        return im

    sets = [("candidates scored 5", [j for j in range(len(rv)) if kind[j] == "candidate" and ade[j] and score[j] == 5]),
            ("adequate controls", [j for j in range(len(rv)) if kind[j] == "control" and ade[j]])]
    tiles = []
    for nm, js in sets:
        ims = [im for im in (crop_at(Hr[j]) for j in js if np.isfinite(Hr[j, 0])) if im is not None][:24]
        tiles.append((nm, ims))
    W = 8; Hh = sum(24 + ((len(ims) + W - 1) // W) * 164 for _, ims in tiles)
    Gm = Image.new("RGB", (W * 164, Hh), "white"); dr = ImageDraw.Draw(Gm); y = 0
    for nm, ims in tiles:
        dr.text((4, y + 6), "%s (%d shown; green circle = %d um, the registration error)" % (nm, len(ims), R_MAIN), fill="black"); y += 24
        for j, im in enumerate(ims):
            Gm.paste(im, ((j % W) * 164, y + (j // W) * 164))
        y += ((len(ims) + W - 1) // W) * 164
    Gm.save(os.path.join(OUT, "qa", "review_cells_on_he.png"))
    tfh.close()

    say("done in %.0f s" % (time.time() - t0))
    open(os.path.join(OUT, "verdict.txt"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
