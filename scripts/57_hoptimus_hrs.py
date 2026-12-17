"""Step 57: H-optimus-0 H&E groups in IB1, tied to HRS candidates and to the pathology review (round 1).
Cellpose env, CPU, small (< 4 GB; run through sbatch anyway).

    python 57_hoptimus_hrs.py <OUT>          (OUT = output/57_hoptimus_hrs)

Unit: step 56's dense IB1 patches (112 um squares of the CosMx-section H&E, mapped through step 52's field). The H&E
is a SERIAL section (step 52), so a patch's group describes the cell's NEIGHBOURHOOD on the neighbouring section,
never the cell itself.

A. Groups. k-means (k = S57_K, default 8) on the first 64 PCs of the standardised embedding of the kept patches
   (tissue >= 0.25, >= 10 CosMx cells); groups ordered by mean CosMx chemokine level. Stability: ARI of 5 refits on
   80% subsamples. Profile per group: CosMx targets (step 56), colour stats, a mosaic of example patches, a map.
B. Sources. Step-29 IB1 sources (>= 20 and >= 50 CCL17+CCL22 counts) and step-39 InSituType labels of the >= 20
   sources (`d` = HRS-like activation, `g` = low-information damage). Per group: sources per DNA nucleus (step 49) against the whole
   section (raw), and observed / expected with expected from ring-chemokine deciles (mean log chemokine of the
   neighbouring patches, excluding the patch itself, so a source's own molecules are not its covariate); the share
   of sources that are `d` / `g`. CIs and p by 1 mm block bootstrap (p with the (1 + count)/(1 + n) correction).
   Check: >= 50 sources assigned here must reproduce step 56's per-patch bright_sources.
C. Review (round 1, full217 bundle, IB1). Each reviewed cell -> its patch -> group. Per group and kind: shown,
   adequate, mean score, >= 4. Adequate candidates: score ~ log depth, + group (F test), + the patch's H&E-predicted
   (step-56 CV) chemokine / defect, + the patch's observed CosMx chemokine / defect; a leave-one-out ridge probe of
   the patch PCs on the score residual given depth, permutation p. Adequacy (candidates + controls) by group.
Writes groups.csv, group_stability.csv, patch_groups.csv, sources_by_group.csv, review_by_group.csv,
review_models.csv, review_cells_groups.csv, qa/group_mosaic.png, qa/group_map.png, verdict.txt.
"""
import csv
import gzip
import os
import sys

import numpy as np
from PIL import Image, ImageDraw
from scipy import stats
from scipy.spatial import cKDTree

DATA = os.environ.get("P3_ROOT", "/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2")
REPO = os.environ.get("P3_CODE", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
OUT = sys.argv[1]
O56 = os.path.join(DATA, "output", "56_hoptimus")
SCRATCH = "/gpfs2/scratch/jrboyd/P3_CosMx_v2/56_patches"
KEY = os.path.join(REPO, "pathology_review_app", "keys", "P3HRS-full217-20261106-1244_key.csv")
UM, FOV_PX, DIM, NSTAT, PX = 0.120280945, 4256, 1536, 5, 224
STEP = FOV_PX / 4
K = int(os.environ.get("S57_K", "8"))
NPC, NBOOT, SEED, BLOCK_UM = 64, 2000, 57, 1000.0
TARGETS = ["log_nuclei", "nucleus_area", "defect_frac", "B_rate", "T_rate", "log_chemokine", "bright_sources", "n_cells"]
PAL = np.array([(31, 119, 180), (255, 127, 14), (44, 160, 44), (214, 39, 40), (148, 103, 189), (140, 86, 75),
                (227, 119, 194), (127, 127, 127), (188, 189, 34), (23, 190, 207), (0, 0, 0), (250, 200, 0)], np.uint8)


def write(path, rows, cols=None):
    cols = cols or list(rows[0].keys())
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, extrasaction="ignore"); w.writeheader(); w.writerows(rows)


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


# ------------------------------------------------------------------------------------------------ k-means
def kmeans(X, k, rng, n_init=10, it=100):
    best = None
    for _ in range(n_init):
        c = [X[rng.integers(len(X))]]
        for _ in range(k - 1):                                        # k-means++
            d = np.min(((X[:, None, :] - np.array(c)[None]) ** 2).sum(2), 1)
            c.append(X[rng.choice(len(X), p=d / d.sum())])
        C = np.array(c)
        for _ in range(it):
            lab = np.argmin(((X[:, None, :] - C[None]) ** 2).sum(2), 1)
            Cn = np.array([X[lab == j].mean(0) if (lab == j).any() else C[j] for j in range(k)])
            if np.allclose(Cn, C):
                break
            C = Cn
        inertia = ((X - C[lab]) ** 2).sum()
        if best is None or inertia < best[0]:
            best = (inertia, lab, C)
    return best[1], best[2]


def ari(a, b):
    ua, ia = np.unique(a, return_inverse=True); ub, ib = np.unique(b, return_inverse=True)
    M = np.zeros((len(ua), len(ub))); np.add.at(M, (ia, ib), 1)
    c2 = lambda x: x * (x - 1) / 2
    s, sa, sb, n = c2(M).sum(), c2(M.sum(1)).sum(), c2(M.sum(0)).sum(), c2(len(a))
    e = sa * sb / n
    return (s - e) / (0.5 * (sa + sb) - e)


# ------------------------------------------------------------------------------------------------ models
def ols(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b; df = len(y) - X.shape[1]; s2 = r @ r / df
    se = np.sqrt(np.diag(s2 * np.linalg.pinv(X.T @ X)))
    return b, se, 2 * stats.t.sf(np.abs(b / se), df), r @ r, df


def logit(y, X, it=50, lam=1e-6):
    b = np.zeros(X.shape[1])
    for _ in range(it):
        p = 1 / (1 + np.exp(-X @ b)); W = p * (1 - p)
        H = X.T @ (X * W[:, None]) + lam * np.eye(X.shape[1])
        b = b + np.linalg.solve(H, X.T @ (y - p))
    p = 1 / (1 + np.exp(-X @ b)); W = p * (1 - p)
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ (X * W[:, None]) + lam * np.eye(X.shape[1]))))
    return b, se, 2 * stats.norm.sf(np.abs(b / se))


def boot_p(d):
    d = np.asarray(d); d = d[np.isfinite(d)]
    return min(1.0, 2 * min((1 + (d <= 0).sum()) / (1 + len(d)), (1 + (d >= 0).sum()) / (1 + len(d))))


# ------------------------------------------------------------------------------------------------ main
def main():
    os.makedirs(os.path.join(OUT, "qa"), exist_ok=True)
    rng = np.random.default_rng(SEED)
    log = []
    say = lambda s: (print(s, flush=True), log.append(s))

    # --- patches, embedding, step-56 targets
    prow = list(csv.DictReader(open(os.path.join(O56, "patches", "dense_IB1.csv"))))
    E = np.fromfile(os.path.join(O56, "embed", "dense_IB1.f32"), np.float32).reshape(-1, DIM)
    S = np.fromfile(os.path.join(O56, "embed", "dense_IB1_stats.f32"), np.float32).reshape(-1, NSTAT)
    trow = list(csv.DictReader(open(os.path.join(O56, "dense_IB1.csv"))))
    assert len(prow) == len(E) == len(S) == len(trow)
    xy = np.array([[float(r["cx"]), float(r["cy"])] for r in prow])
    assert np.allclose(xy, np.array([[float(r["cx"]), float(r["cy"])] for r in trow]))
    T = {t: np.array([fnum(r.get(t)) for r in trow]) for t in TARGETS + ["log_chemokine_pred", "defect_frac_pred"]}
    T["n_cells"] = np.expm1(T["log_nuclei"])        # step 56's table carries no cell count: step-49 DNA nuclei per patch
    keep = np.array([fnum(r["keep"]) == 1 for r in trow])
    kidx = np.where(keep)[0]
    say("IB1 patches %d, kept %d" % (len(prow), len(kidx)))

    Xs = E[kidx].astype(np.float64); Xs = (Xs - Xs.mean(0)) / (Xs.std(0) + 1e-6)
    U, sv, Vt = np.linalg.svd(Xs - Xs.mean(0), full_matrices=False)
    PC = U[:, :NPC] * sv[:NPC]

    lab, _ = kmeans(PC, K, rng)
    order = np.argsort([np.nanmean(T["log_chemokine"][kidx][lab == j]) for j in range(K)])
    remap = np.empty(K, int); remap[order] = np.arange(K)
    lab = remap[lab]                                            # G1 = lowest chemokine ... GK = highest
    grp = np.full(len(prow), -1); grp[kidx] = lab

    stab = []
    for s in range(5):
        r2 = np.random.default_rng(100 + s)
        sub = r2.choice(len(PC), int(0.8 * len(PC)), replace=False)
        _, C2 = kmeans(PC[sub], K, r2, n_init=4)
        lab2 = np.argmin(((PC[:, None, :] - C2[None]) ** 2).sum(2), 1)
        stab.append(dict(refit=s + 1, ari=round(ari(lab, lab2), 3)))
    write(os.path.join(OUT, "group_stability.csv"), stab)
    say("k = %d; ARI of 5 subsample refits: %s" % (K, ", ".join(str(r["ari"]) for r in stab)))

    # --- blocks for the bootstrap
    bx = np.floor(xy[:, 0] * UM / BLOCK_UM).astype(int); by = np.floor(xy[:, 1] * UM / BLOCK_UM).astype(int)
    blk = bx * 10000 + by
    ublk, blk_i = np.unique(blk[kidx], return_inverse=True)
    blk_full = np.full(len(prow), -1); blk_full[kidx] = blk_i
    members = [kidx[blk_i == b] for b in range(len(ublk))]

    # --- ring chemokine: mean log chemokine of kept neighbours within 1.5 grid steps, excluding self
    tree_k = cKDTree(xy[kidx])
    ring = np.full(len(prow), np.nan)
    for ii, i in enumerate(kidx):
        nb = [kidx[j] for j in tree_k.query_ball_point(xy[i], 1.5 * STEP) if kidx[j] != i]
        if nb:
            ring[i] = np.nanmean(T["log_chemokine"][nb])
    qs = np.nanpercentile(ring[kidx], np.linspace(0, 100, 11))
    ring_dec = np.full(len(prow), -1)
    ring_dec[kidx] = np.clip(np.searchsorted(qs, ring[kidx], side="right") - 1, 0, 9)

    # --- points -> patches
    tree_all = cKDTree(xy)

    def to_patch(P):
        d, i = tree_all.query(P, p=np.inf, distance_upper_bound=64.0 / UM)
        i = np.where(np.isfinite(d), i, -1)
        return np.where((i >= 0) & keep[np.clip(i, 0, None)], i, -1)

    src = []
    with gzip.open(os.path.join(DATA, "output", "29_bright_cells", "source_cells.csv.gz"), "rt") as fh:
        for r in csv.DictReader(fh):
            if r["samp"] == "IB1":
                src.append((r["cell_id"], float(r["X_px"]), float(r["Y_px"]), float(r["chemo"])))
    sid = np.array([s[0] for s in src]); sxy = np.array([[s[1], s[2]] for s in src]); sch = np.array([s[3] for s in src])
    sp = to_patch(sxy)
    # check against step 56's bright_sources (Chebyshev 56 um there; 64 um here, so allow small differences)
    d56, i56 = tree_all.query(sxy[sch >= 50], p=np.inf, distance_upper_bound=56.0 / UM)
    cnt = np.bincount(i56[np.isfinite(d56)], minlength=len(prow))
    agree = np.mean(cnt[kidx] == T["bright_sources"][kidx])
    say("check: >= 50 sources per kept patch reproduce step 56's bright_sources in %.1f%% of patches" % (100 * agree))
    say("IB1 sources: %d >= 20 (%d in a kept patch), %d >= 50 (%d in a kept patch)" % (
        (sch >= 20).sum(), ((sch >= 20) & (sp >= 0)).sum(), (sch >= 50).sum(), ((sch >= 50) & (sp >= 0)).sum()))

    ist = {}
    with gzip.open(os.path.join(DATA, "output", "39_source_clusters", "insitutype", "cells_ist.csv.gz"), "rt") as fh:
        for r in csv.DictReader(fh):
            if r["samp"] == "IB1" and r["role"] == "source":
                ist[r["cell_id"]] = r["ist"]
    s_ist = np.array([ist.get(c, "") for c in sid])
    say("step-39 InSituType label found for %d of %d IB1 sources >= 20" % ((s_ist != "").sum(), (sch >= 20).sum()))

    cells = np.nan_to_num(T["n_cells"])
    nP = len(prow)

    def src_counts(mask):
        return np.bincount(sp[mask & (sp >= 0)], minlength=nP).astype(float)

    S20, S50 = src_counts(sch >= 20), src_counts(sch >= 50)
    has = (s_ist != "") & (sp >= 0)
    D_ = np.bincount(sp[has & (s_ist == "d")], minlength=nP).astype(float)
    G_ = np.bincount(sp[has & (s_ist == "g")], minlength=nP).astype(float)
    L_ = np.bincount(sp[has], minlength=nP).astype(float)

    def stats_for(idx):
        """Per-group raw rate ratio, field-adjusted O/E (>= 20, >= 50), d and g shares relative to all, on patch set idx."""
        c = cells[idx]; g = grp[idx]; dec = ring_dec[idx]
        out = {}
        for nm, Sx in (("s20", S20[idx]), ("s50", S50[idx])):
            rate = Sx.sum() / c.sum()
            dr = np.array([Sx[dec == q].sum() / max(c[dec == q].sum(), 1) for q in range(10)])
            ex = c * dr[dec]
            for j in range(K):
                m = g == j
                out[(nm, "rr", j)] = (Sx[m].sum() / max(c[m].sum(), 1)) / rate if rate > 0 else np.nan
                out[(nm, "oe", j)] = Sx[m].sum() / ex[m].sum() if ex[m].sum() > 0 else np.nan
        for nm, Sx in (("d", D_[idx]), ("g", G_[idx])):
            tot = Sx.sum() / max(L_[idx].sum(), 1)
            for j in range(K):
                m = g == j
                out[(nm, "share", j)] = Sx[m].sum() / L_[idx][m].sum() if L_[idx][m].sum() > 0 else np.nan
                out[(nm, "ratio", j)] = out[(nm, "share", j)] / tot if tot > 0 else np.nan
        return out

    est = stats_for(kidx)
    boots = []
    rb = np.random.default_rng(SEED + 1)
    for _ in range(NBOOT):
        pick = rb.integers(len(members), size=len(members))
        boots.append(stats_for(np.concatenate([members[b] for b in pick])))
    keys = sorted(est.keys(), key=lambda k: (k[2], k[0], k[1]))
    out = []
    for j in range(K):
        m = grp[kidx] == j
        row = dict(group="G%d" % (j + 1), patches=int(m.sum()), cells=int(cells[kidx][m].sum()),
                   sources20=int(S20[kidx][m].sum()), sources50=int(S50[kidx][m].sum()),
                   labelled20=int(L_[kidx][m].sum()), d=int(D_[kidx][m].sum()), g=int(G_[kidx][m].sum()))
        for k in [k for k in keys if k[2] == j]:
            nm = "%s_%s" % (k[0], k[1]); v = est[k]
            b = np.array([bb[k] for bb in boots], float)
            row[nm] = round(v, 4)
            lo, hi = np.nanpercentile(b, (2.5, 97.5)) if np.isfinite(b).any() else (np.nan, np.nan)
            row[nm + "_lo"], row[nm + "_hi"] = round(lo, 4), round(hi, 4)
            if k[1] in ("rr", "oe", "ratio"):
                row[nm + "_p"] = round(boot_p(np.log(b[b > 0])), 4) if (b > 0).any() else np.nan
        out.append(row)
    write(os.path.join(OUT, "sources_by_group.csv"), out)

    # --- group profiles
    prof = []
    for j in range(K):
        ii = kidx[grp[kidx] == j]
        r = dict(group="G%d" % (j + 1), patches=len(ii), share=round(len(ii) / len(kidx), 3))
        for t in TARGETS:
            r[t] = round(float(np.nanmean(T[t][ii])), 4)
        r["ring_chemokine"] = round(float(np.nanmean(ring[ii])), 4)
        for c, nm in enumerate(["R", "G", "B", "H_od", "E_od"]):
            r[nm] = round(float(S[ii, c].mean()), 4)
        prof.append(r)
    write(os.path.join(OUT, "groups.csv"), prof)
    write(os.path.join(OUT, "patch_groups.csv"),
          [dict(idx=int(i), fov=prow[i]["fov"], cx=prow[i]["cx"], cy=prow[i]["cy"], group="G%d" % (grp[i] + 1),
                block=int(blk_full[i]), ring_chemokine=round(ring[i], 4),
                sources20=int(S20[i]), sources50=int(S50[i])) for i in kidx])

    # --- mosaic and map
    mm = np.memmap(os.path.join(SCRATCH, "dense_IB1.u8"), np.uint8, "r", shape=(len(prow), PX, PX, 3))
    n_ex, th = 12, 112
    M = Image.new("RGB", (60 + n_ex * th, K * (th + 4)), "white"); dr = ImageDraw.Draw(M)
    for j in range(K):
        ii = kidx[grp[kidx] == j]
        pick = np.random.default_rng(SEED + j).choice(ii, min(n_ex, len(ii)), replace=False)
        dr.rectangle([0, j * (th + 4), 54, j * (th + 4) + th], fill=tuple(int(v) for v in PAL[j]))
        dr.text((6, j * (th + 4) + 6), "G%d" % (j + 1), fill="white")
        for c, i in enumerate(pick):
            M.paste(Image.fromarray(np.asarray(mm[i])).resize((th, th), Image.BILINEAR), (60 + c * th, j * (th + 4)))
    M.save(os.path.join(OUT, "qa", "group_mosaic.png"))
    gx = np.round((xy[:, 0] - xy[:, 0].min()) / STEP).astype(int); gy = np.round((xy[:, 1] - xy[:, 1].min()) / STEP).astype(int)
    im = np.full((gy.max() + 1, gx.max() + 1, 3), 235, np.uint8)
    im[gy[kidx], gx[kidx]] = PAL[grp[kidx]]
    big = Image.fromarray(im).resize(((gx.max() + 1) * 4, (gy.max() + 1) * 4), Image.NEAREST)
    s50 = sp[(sch >= 50) & (sp >= 0)]
    d2 = ImageDraw.Draw(big)
    for i in s50:
        x, y = gx[i] * 4 + 2, gy[i] * 4 + 2
        d2.point((x, y), fill="white")
    big.save(os.path.join(OUT, "qa", "group_map.png"))

    # --- review
    key = {r["cell_id"]: r for r in csv.DictReader(open(KEY)) if r["samp"] == "IB1"}
    dl = {r["cell_id"]: fnum(r["dlike"]) for r in csv.DictReader(open(os.path.join(DATA, "output", "39_source_clusters", "cluster_d", "reviewed_candidates_d.csv")))}
    rv = [r for r in csv.DictReader(open(os.path.join(DATA, "output", "38_pathology_review", "review_cells.csv")))
          if r["samp"] == "IB1" and not r.get("repeat_of") and r["cell_id"] in key]
    rxy = np.array([[float(key[r["cell_id"]]["X_px"]), float(key[r["cell_id"]]["Y_px"])] for r in rv])
    rp = to_patch(rxy)
    say("IB1 reviewed cells %d (repeats dropped), %d in a kept patch" % (len(rv), (rp >= 0).sum()))
    PCfull = np.full((len(prow), NPC), np.nan); PCfull[kidx] = PC
    rc = []
    for r, p in zip(rv, rp):
        rc.append(dict(cell_id=r["cell_id"], kind=r["kind"], stratum=r["stratum"], adequate=r["adequate"],
                       score=fnum(r["hrs_confidence"]), depth0=fnum(r["depth0"]), chemo=fnum(r["chemo"]),
                       dlike=dl.get(r["cell_id"], np.nan), patch=int(p), group="G%d" % (grp[p] + 1) if p >= 0 else "",
                       patch_chemokine=T["log_chemokine"][p] if p >= 0 else np.nan,
                       patch_defect=T["defect_frac"][p] if p >= 0 else np.nan,
                       he_pred_chemokine=T["log_chemokine_pred"][p] if p >= 0 else np.nan,
                       he_pred_defect=T["defect_frac_pred"][p] if p >= 0 else np.nan,
                       ring_chemokine=ring[p] if p >= 0 else np.nan))
    write(os.path.join(OUT, "review_cells_groups.csv"), rc)

    tab = []
    for kind in ("candidate", "control"):
        for j in range(K):
            g = "G%d" % (j + 1)
            sel = [c for c in rc if c["kind"] == kind and c["group"] == g]
            ad = [c for c in sel if c["adequate"] == "yes" and np.isfinite(c["score"])]
            sc = np.array([c["score"] for c in ad])
            tab.append(dict(kind=kind, group=g, shown=len(sel), adequate=len(ad),
                            adequate_rate=round(len(ad) / len(sel), 3) if sel else np.nan,
                            mean_score=round(sc.mean(), 3) if len(sc) else np.nan,
                            ge4=round((sc >= 4).mean(), 3) if len(sc) else np.nan,
                            median_depth=float(np.median([c["depth0"] for c in ad])) if ad else np.nan,
                            median_dlike=round(float(np.nanmedian([c["dlike"] for c in ad])), 2) if ad and np.isfinite([c["dlike"] for c in ad]).any() else np.nan))
    write(os.path.join(OUT, "review_by_group.csv"), tab)

    # --- models on adequate candidates
    A = [c for c in rc if c["kind"] == "candidate" and c["adequate"] == "yes" and np.isfinite(c["score"]) and c["patch"] >= 0]
    y = np.array([c["score"] for c in A]); ld = np.log(np.array([c["depth0"] for c in A]))
    X0 = np.c_[np.ones(len(A)), ld]
    b0, se0, p0, rss0, df0 = ols(y, X0)
    mods = [dict(model="score ~ log depth", n=len(A), term="log depth", estimate=round(b0[1], 3), se=round(se0[1], 3), p=round(p0[1], 4), r2=round(1 - rss0 / ((y - y.mean()) ** 2).sum(), 3))]
    gl = np.array([c["group"] for c in A]); present = [g for g in sorted(set(gl)) if (gl == g).sum() >= 1]
    ref = max(present, key=lambda g: (gl == g).sum())
    Xg = np.c_[X0, np.array([[1.0 * (x == g) for g in present if g != ref] for x in gl])]
    bg, seg, pg, rssg, dfg = ols(y, Xg)
    F = ((rss0 - rssg) / (df0 - dfg)) / (rssg / dfg)
    mods.append(dict(model="score ~ log depth + group (F test vs depth alone; ref %s)" % ref, n=len(A), term="group",
                     estimate=round(F, 3), se="", p=round(stats.f.sf(F, df0 - dfg, dfg), 4), r2=round(1 - rssg / ((y - y.mean()) ** 2).sum(), 3)))
    mods.append(dict(model="  (same model) log depth", n=len(A), term="log depth", estimate=round(bg[1], 3), se=round(seg[1], 3), p=round(pg[1], 4), r2=""))
    for nm in ("he_pred_chemokine", "he_pred_defect", "patch_chemokine", "patch_defect", "ring_chemokine", "dlike"):
        v = np.array([c[nm] for c in A], float); ok = np.isfinite(v)
        if ok.sum() < 20:
            continue
        z = (v[ok] - v[ok].mean()) / v[ok].std()
        b, se, p, rss, _ = ols(y[ok], np.c_[X0[ok], z])
        rho, rp_ = stats.spearmanr(v[ok], y[ok])
        mods.append(dict(model="score ~ log depth + %s (per SD)" % nm, n=int(ok.sum()), term=nm, estimate=round(b[2], 3),
                         se=round(se[2], 3), p=round(p[2], 4), r2="rho alone %.2f (p %.3g); depth coef %.2f" % (rho, rp_, b[1])))
    # LOO ridge probe of the patch PCs on the depth residual
    resid = y - X0 @ b0
    Z = PCfull[[c["patch"] for c in A]][:, :16]; Z = (Z - Z.mean(0)) / Z.std(0)

    Hm = Z @ np.linalg.solve(Z.T @ Z + 50.0 * np.eye(Z.shape[1]), Z.T)      # ridge hat matrix (closed-form LOO)
    hd = np.diag(Hm)

    def loo(rv_):
        c = rv_ - rv_.mean()
        pr = (Hm @ c - hd * c) / (1 - hd)
        return stats.pearsonr(pr, c)[0]
    r_obs = loo(resid)
    rp2 = np.random.default_rng(SEED + 2)
    null = np.array([loo(rp2.permutation(resid)) for _ in range(500)])
    mods.append(dict(model="LOO ridge, 16 patch PCs -> score residual given log depth", n=len(A), term="r (LOO)",
                     estimate=round(r_obs, 3), se="", p=round((1 + (null >= r_obs).sum()) / (1 + len(null)), 4), r2="permutation, 500"))
    # adequacy, candidates + controls
    B = [c for c in rc if c["patch"] >= 0 and np.isfinite(c["depth0"])]
    ya = np.array([1.0 * (c["adequate"] == "yes") for c in B])
    for nm in ("he_pred_defect", "patch_defect"):
        v = np.array([c[nm] for c in B], float); ok = np.isfinite(v)
        z = (v[ok] - v[ok].mean()) / v[ok].std()
        Xa = np.c_[np.ones(ok.sum()), np.log(np.array([c["depth0"] for c in B]))[ok], [1.0 * (c["kind"] == "candidate") for c, o in zip(B, ok) if o], z]
        b, se, p = logit(ya[ok], Xa)
        mods.append(dict(model="adequate ~ log depth + kind + %s (logit, per SD)" % nm, n=int(ok.sum()), term=nm,
                         estimate=round(b[3], 3), se=round(se[3], 3), p=round(p[3], 4), r2="OR %.2f" % np.exp(b[3])))
    write(os.path.join(OUT, "review_models.csv"), mods)
    for m in mods:
        say("%s: %s = %s (p %s) %s" % (m["model"], m["term"], m["estimate"], m["p"], m["r2"]))
    open(os.path.join(OUT, "verdict.txt"), "w").write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
