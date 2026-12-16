"""Step 59: new cell clusters, from H-optimus-0 tokens, in the focused subset of IB1 cells near the HRS candidates that
PASSED the round-1 morphology review. One radius per run; each radius is clustered independently.
Cellpose env, CPU.

    python 59_hoptimus_niche.py <OUT> <SCRATCH58> <RADIUS_UM> [smoke]      (OUT = output/59_hoptimus_niche)

Seeds (round 1, IB1, first read only, adequate tile):
  pass  candidates with hrs_confidence >= 4   (65)  -- the focused subset is every cell within R um of one
  low   candidates with hrs_confidence <= 2   (22)  -- reference 1: same selection programme, the reader said no
  ctl   matched controls, any score           (39)  -- reference 2: not bright
Candidates scored 3 (6) are in neither group. Cluster i / defect cells are KEPT (is_defect is reported per cluster).

What the feature is: each CosMx cell is mapped onto the CosMx-section H&E (step-16 slide mm -> canvas -> step-52
per-piece field) and given the mean of the step-58 7 um token PCs (64) within 7 um of that point. The H&E is a SERIAL
section (step 52) and step 58's positive control failed at 15 um, so the feature describes the H&E tissue around
where the cell maps, not the cell. Read clusters as tissue context.

1. Focused subset = cells within R um of any pass seed, minus the seeds themselves. k-means (step 58's), k = 4..12;
   per k, 5 refits on 80% subsamples, ARI against the full fit. k = largest with median ARI >= 0.75 (else the most
   stable; S59_K overrides). Labels for every k are saved.
2. Cells within R of the low / ctl seeds are assigned to the nearest centroid (not refit), with their distance.
3. Profile per cluster: n, step-16 lineage mix, defect share, nCount_RNA, distance to the nearest pass seed.
4. Composition per seed neighbourhood (unit = seed), with and without the seed cell. Per cluster:
   share ~ pass + log(depth0) against each reference. Wald p and 1 mm block bootstrap CI / p ((1 + count)/(1 + n)),
   BH over clusters. Neighbourhoods may overlap; shared cells are counted.
5. QA (INTERNAL, never to the reviewer): H&E examples per cluster; maps of pass-seed neighbourhoods by cluster.
Writes <OUT>/r<RRR>/: k_selection.csv, clusters.csv, cells.csv.gz, seed_composition.csv.gz, contrasts.csv,
qa/*.png, verdict.txt.
"""
import csv
import gzip
import importlib.util
import os
import sys
import time

import numpy as np
from PIL import Image, ImageDraw
from scipy.spatial import cKDTree

REPO = os.environ.get("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
OUT0, S58, RAD = sys.argv[1], sys.argv[2], float(sys.argv[3])
SMOKE = len(sys.argv) > 4 and sys.argv[4] == "smoke"
_argv = sys.argv[:]
sys.argv = [sys.argv[0], OUT0, S58]
_sp = importlib.util.spec_from_file_location("s58", os.path.join(REPO, "scripts", "58_hoptimus_tokens.py"))
s58 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(s58)
sys.argv = _argv
s52, DATA, O56 = s58.s52, s58.DATA, s58.O56
kmeans, assign, ari, ols, bh, write, fnum = s58.kmeans, s58.assign, s58.ari, s58.ols, s58.bh, s58.write, s58.fnum
SAMP, G, NPC = "IB1", s58.G, s58.NPC
PATCH_UM = s58.PATCH_UM
R_TOK = 7.0                                   # um: tokens averaged per cell
KS = [4, 6] if SMOKE else list(range(4, 13))
NREFIT, ARI_MIN = (2 if SMOKE else 5), 0.75
NBOOT = 200 if SMOKE else 2000
SEED = 59
LINEAGES = ["B", "T", "myeloid", "fibro", "endo", "PC", "NK"]
PAL = s58.PAL
OUT = os.path.join(OUT0 + ("_smoke" if SMOKE else ""), "r%03d" % int(round(RAD)))
LOG = []


def say(s):
    print(s, flush=True); LOG.append(s)


def boot_coef(y, X, j, blocks, rng, nboot):
    """Coefficient j of OLS y ~ X, its 1 mm block bootstrap percentile CI and corrected p."""
    ub, bi = np.unique(blocks, return_inverse=True)
    idx = [np.where(bi == b)[0] for b in range(len(ub))]
    B = []
    for _ in range(nboot):
        rows = np.concatenate([idx[b] for b in rng.integers(len(ub), size=len(ub))])
        Xb = X[rows]
        if np.linalg.matrix_rank(Xb) < X.shape[1]:
            continue
        B.append(np.linalg.lstsq(Xb, y[rows], rcond=None)[0][j])
    B = np.array(B)
    lo, hi = np.percentile(B, (2.5, 97.5))
    p = min(1.0, 2 * min((1 + (B <= 0).sum()) / (1 + len(B)), (1 + (B >= 0).sum()) / (1 + len(B))))
    return lo, hi, p, len(B)


def main():
    t0 = time.time()
    os.makedirs(os.path.join(OUT, "qa"), exist_ok=True)
    rng = np.random.default_rng(SEED)
    say("step 59, radius %g um%s" % (RAD, " (SMOKE)" if SMOKE else ""))

    # --- seeds
    rv = [r for r in csv.DictReader(open(DATA + "/output/38_pathology_review/review_cells.csv"))
          if r["samp"] == SAMP and not r["repeat_of"] and r["adequate"] == "yes"]
    seeds = []
    for r in rv:
        s = fnum(r["hrs_confidence"])
        g = ("pass" if s >= 4 else "low" if s <= 2 else None) if r["kind"] == "candidate" else "ctl"
        if g:
            seeds.append(dict(cell_id=r["cell_id"], group=g, score=s, depth0=fnum(r["depth0"])))
    say("seeds: " + ", ".join("%s %d" % (g, sum(x["group"] == g for x in seeds)) for g in ("pass", "low", "ctl")))

    # --- IB1 cells
    cid, cmm, meta, J = [], [], [], []
    src = {}
    for r in csv.DictReader(gzip.open(DATA + "/output/29_bright_cells/source_cells.csv.gz", "rt")):
        if r["samp"] == SAMP:
            src[r["cell_id"]] = (float(r["X_px"]), float(r["Y_px"]))
    for r in csv.DictReader(gzip.open(DATA + "/output/16_regions/cells_meta_all.csv.gz", "rt")):
        if r["samp"] != SAMP:
            continue
        xm, ym = float(r["x_slide_mm"]), float(r["y_slide_mm"])
        cid.append(r["cell_id"]); cmm.append((xm, ym))
        meta.append((r["lineage"], r["inSitu_clusters"], r["is_defect"] == "TRUE", fnum(r["nCount_RNA"]), r["qc_passing_all"] == "TRUE"))
        if r["cell_id"] in src:
            J.append((xm, ym, *src[r["cell_id"]]))
    cid = np.array(cid); cmm = np.array(cmm); J = np.array(J)
    lin = np.array([m[0] for m in meta]); ist = np.array([m[1] for m in meta]); dfc = np.array([m[2] for m in meta])
    ncount = np.array([m[3] for m in meta]); qcp = np.array([m[4] for m in meta]); del meta
    pos = {c: i for i, c in enumerate(cid)}
    A = np.linalg.lstsq(np.c_[J[:, :2], np.ones(len(J))], J[:, 2:], rcond=None)[0]
    res = float(np.median(np.hypot(*(np.c_[J[:, :2], np.ones(len(J))] @ A - J[:, 2:]).T)))
    assert res < 1, res
    say("IB1 cells %d; mm -> canvas affine residual %.3f px" % (len(cid), res))
    seeds = [s for s in seeds if s["cell_id"] in pos]
    sidx = np.array([pos[s["cell_id"]] for s in seeds]); sgrp = np.array([s["group"] for s in seeds])
    sdep = np.array([s["depth0"] for s in seeds])
    assert (sgrp == "pass").sum() >= 60, (sgrp == "pass").sum()

    # --- neighbourhoods (slide mm)
    ctree = cKDTree(cmm)
    nb = ctree.query_ball_point(cmm[sidx], RAD / 1000.0)
    nb = [np.array(L, int) for L in nb]
    is_seed = np.zeros(len(cid), bool); is_seed[sidx] = True
    near = {g: np.unique(np.concatenate([nb[j] for j in np.where(sgrp == g)[0]])) for g in ("pass", "low", "ctl")}
    focus = near["pass"][~is_seed[near["pass"]]]
    allc = np.unique(np.concatenate(list(near.values())))
    say("cells within %g um: pass %d (focused subset, seeds removed: %d), low %d, ctl %d; pass&low shared %d, pass&ctl %d" % (
        RAD, len(near["pass"]), len(focus), len(near["low"]), len(near["ctl"]),
        len(np.intersect1d(near["pass"], near["low"])), len(np.intersect1d(near["pass"], near["ctl"]))))

    # --- map to H&E, token features
    prow = list(csv.DictReader(open(os.path.join(O56, "patches", "dense_IB1.csv"))))
    n = len(prow)
    Tk = np.memmap(os.path.join(S58, "dense_IB1_tokens_pc64.f16"), np.float16, "r", shape=(n, G * G, NPC))
    tf, _, um0 = s52.open_he(SAMP); tf.close()
    side = int(round(PATCH_UM / um0)); tpx = side / G
    hx = np.array([float(r["hx"]) for r in prow]); hy = np.array([float(r["hy"]) for r in prow])
    cc, rr = np.meshgrid(np.arange(G), np.arange(G))
    txy = np.c_[(hx[:, None] - side / 2 + (cc.ravel()[None] + 0.5) * tpx).ravel(),
                (hy[:, None] - side / 2 + (rr.ravel()[None] + 0.5) * tpx).ravel()]
    ttree = cKDTree(txy)
    X = Tk.reshape(-1, NPC)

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

    H = np.full((len(cid), 2), np.nan)
    H[allc] = to_he(np.c_[cmm[allc], np.ones(len(allc))] @ A)
    F = np.full((len(cid), NPC), np.nan, np.float32); ntok = np.zeros(len(cid), int)
    ok = allc[np.isfinite(H[allc, 0])]
    for i, L in zip(ok, ttree.query_ball_point(H[ok], R_TOK / um0)):
        if len(L):
            F[i] = np.asarray(X[np.sort(L)], np.float32).mean(0); ntok[i] = len(L)
    mapped = np.isfinite(F[:, 0])
    say("cells mapped onto H&E tokens: %d of %d (median %d tokens within %g um)" % (
        mapped[allc].sum(), len(allc), int(np.median(ntok[allc][mapped[allc]])), R_TOK))
    fit = focus[mapped[focus]]
    Xf = F[fit]

    # --- 1. k selection and clustering
    ksel, Cs, labs = [], {}, {}
    for k in KS:
        C = kmeans(Xf, k, np.random.default_rng(SEED + k))
        lab = assign(Xf, C); Cs[k] = C; labs[k] = lab
        a = []
        for j in range(NREFIT):
            r2 = np.random.default_rng(1000 * k + j)
            sub = r2.choice(len(Xf), int(0.8 * len(Xf)), replace=False)
            C2 = kmeans(Xf[sub], k, r2, n_init=2)
            a.append(ari(lab, assign(Xf, C2)))
        ksel.append(dict(k=k, ari_median=round(float(np.median(a)), 3), ari_min=round(float(np.min(a)), 3),
                         smallest_cluster=int(np.bincount(lab, minlength=k).min())))
        say("k %2d: refit ARI median %.3f (min %.3f), smallest cluster %d" % (k, np.median(a), np.min(a), ksel[-1]["smallest_cluster"]))
    if os.environ.get("S59_K"):
        K = int(os.environ["S59_K"]); why = "S59_K"
    else:
        good = [r["k"] for r in ksel if r["ari_median"] >= ARI_MIN]
        K = max(good) if good else max(ksel, key=lambda r: r["ari_median"])["k"]
        why = ("largest k with median ARI >= %.2f" % ARI_MIN) if good else "no k reached %.2f; most stable" % ARI_MIN
    for r in ksel:
        r["chosen"] = r["k"] == K
    write(os.path.join(OUT, "k_selection.csv"), ksel)
    say("chosen k = %d (%s)" % (K, why))
    C = Cs[K]
    # order clusters by size in the focused subset, largest first
    order = np.argsort(-np.bincount(labs[K], minlength=K)); remap = np.empty(K, int); remap[order] = np.arange(K)
    C = C[order]
    names = ["N%02d" % (k + 1) for k in range(K)]

    # --- 2. assign every mapped cell (focused, seeds, references) to the nearest centroid
    cl = np.full(len(cid), -1, int); dcen = np.full(len(cid), np.nan)
    am = allc[mapped[allc]]
    D2 = ((F[am][:, None, :] - C[None]) ** 2).sum(2)
    cl[am] = D2.argmin(1); dcen[am] = np.sqrt(D2.min(1))
    labk = {k: np.full(len(cid), -1, int) for k in KS}
    for k in KS:
        labk[k][am] = assign(F[am], Cs[k])
    fit_d = dcen[fit]; d_hi = np.percentile(fit_d, 95)

    # distance to nearest pass seed
    pseed = cKDTree(cmm[sidx[sgrp == "pass"]])
    dpass = np.full(len(cid), np.nan); dpass[allc] = pseed.query(cmm[allc])[0] * 1000

    # --- 3. cluster profile
    prof = []
    for k in range(K):
        m = fit[cl[fit] == k]
        d = dict(cluster=names[k], n_focus=len(m), share_focus=round(len(m) / len(fit), 4))
        for g in ("low", "ctl"):
            ref = near[g][mapped[near[g]] & ~is_seed[near[g]]]
            d["share_near_" + g] = round(float((cl[ref] == k).mean()), 4)
            d["outlying_near_" + g] = round(float((dcen[ref][cl[ref] == k] > d_hi).mean()), 3) if (cl[ref] == k).any() else ""
        d["defect_share"] = round(float(dfc[m].mean()), 3)
        d["ist_i_share"] = round(float((ist[m] == "i").mean()), 3)
        d["qc_passing_share"] = round(float(qcp[m].mean()), 3)
        for L in LINEAGES + ["ambiguous"]:
            d["lin_" + L] = round(float((lin[m] == L).mean()), 3)
        d["lin_other"] = round(float((~np.isin(lin[m], LINEAGES + ["ambiguous"])).mean()), 3)
        d["median_nCount"] = float(np.median(ncount[m]))
        d["median_dist_pass_um"] = round(float(np.median(dpass[m])), 1)
        d["median_tokens"] = int(np.median(ntok[m]))
        prof.append(d)
    write(os.path.join(OUT, "clusters.csv"), prof)
    for d in prof:
        top = sorted(((d["lin_" + L], L) for L in LINEAGES + ["ambiguous"]), reverse=True)[:3]
        say("%s n %5d (%.1f%%) | near low %.1f%%, near ctl %.1f%% | defect %.2f | %s | dist to pass seed %.0f um" % (
            d["cluster"], d["n_focus"], 100 * d["share_focus"], 100 * d["share_near_low"], 100 * d["share_near_ctl"],
            d["defect_share"], ", ".join("%s %.2f" % (L, v) for v, L in top), d["median_dist_pass_um"]))

    # cells table
    rows = []
    gsets = {g: set(near[g].tolist()) for g in near}
    for i in allc:
        r = dict(cell_id=cid[i], x_slide_mm=round(cmm[i, 0], 5), y_slide_mm=round(cmm[i, 1], 5),
                 near_pass=i in gsets["pass"], near_low=i in gsets["low"], near_ctl=i in gsets["ctl"],
                 seed_group=sgrp[np.where(sidx == i)[0][0]] if is_seed[i] else "", in_fit=False,
                 lineage=lin[i], inSitu_clusters=ist[i], is_defect=dfc[i], nCount_RNA=ncount[i],
                 dist_pass_seed_um=round(dpass[i], 1), he_x=round(H[i, 0], 1) if np.isfinite(H[i, 0]) else "",
                 he_y=round(H[i, 1], 1) if np.isfinite(H[i, 1]) else "", n_tokens=ntok[i],
                 cluster=names[cl[i]] if cl[i] >= 0 else "", dist_centroid=round(dcen[i], 3) if cl[i] >= 0 else "")
        for k in KS:
            r["k%02d" % k] = int(labk[k][i]) + 1 if labk[k][i] >= 0 else ""
        rows.append(r)
    fs = set(fit.tolist())
    for r, i in zip(rows, allc):
        r["in_fit"] = i in fs
    write(os.path.join(OUT, "cells.csv.gz"), rows)

    # --- 4. composition per seed neighbourhood and contrasts
    blk = (np.floor(cmm[sidx, 0]).astype(int) * 10000 + np.floor(cmm[sidx, 1]).astype(int))
    comp = {}
    srows = []
    for ver in ("without_seed", "with_seed"):
        M = np.full((len(sidx), K), np.nan); nn = np.zeros(len(sidx), int)
        for j, L in enumerate(nb):
            if ver == "without_seed":
                L = L[L != sidx[j]]
            L = L[cl[L] >= 0]
            nn[j] = len(L)
            if len(L):
                M[j] = np.bincount(cl[L], minlength=K) / len(L)
        comp[ver] = (M, nn)
        for j in range(len(sidx)):
            d = dict(version=ver, seed=cid[sidx[j]], group=sgrp[j], depth0=sdep[j], n_cells=nn[j], seed_cluster=names[cl[sidx[j]]] if cl[sidx[j]] >= 0 else "")
            for k in range(K):
                d[names[k]] = round(M[j, k], 4) if np.isfinite(M[j, k]) else ""
            srows.append(d)
    write(os.path.join(OUT, "seed_composition.csv.gz"), srows)

    crows = []
    for ver, (M, nn) in comp.items():
        for ref in ("low", "ctl"):
            m = np.isin(sgrp, ["pass", ref]) & (nn >= 5) & np.isfinite(sdep) & (sdep > 0)
            Xd = np.c_[np.ones(m.sum()), (sgrp[m] == "pass").astype(float), np.log(sdep[m])]
            tmp = []
            for k in range(K):
                y = M[m, k]
                b, se, p = ols(y, Xd)
                lo, hi, pb, nb_ok = boot_coef(y, Xd, 1, blk[m], np.random.default_rng(SEED + 7 * k), NBOOT)
                tmp.append(dict(version=ver, reference=ref, cluster=names[k], n_pass=int((sgrp[m] == "pass").sum()), n_ref=int((sgrp[m] == ref).sum()),
                                share_pass=round(float(y[sgrp[m] == "pass"].mean()), 4), share_ref=round(float(y[sgrp[m] == ref].mean()), 4),
                                diff_adj_depth=round(b[1], 4), se=round(se[1], 4), p_wald=round(p[1], 4),
                                boot_lo=round(lo, 4), boot_hi=round(hi, 4), p_boot=round(pb, 4), depth_coef=round(b[2], 4), boots=nb_ok))
            for r, q1, q2 in zip(tmp, bh([r["p_wald"] for r in tmp]), bh([r["p_boot"] for r in tmp])):
                r["q_wald"] = round(q1, 4); r["q_boot"] = round(q2, 4); crows.append(r)
    write(os.path.join(OUT, "contrasts.csv"), crows)
    for r in crows:
        if r["version"] == "without_seed":
            flag = " *" if (r["q_wald"] < 0.05 and r["q_boot"] < 0.05) else ""
            say("pass vs %-3s %s: %.3f vs %.3f, depth-adj diff %+.4f [%+.4f, %+.4f] q_wald %.3g q_boot %.3g%s" % (
                r["reference"], r["cluster"], r["share_pass"], r["share_ref"], r["diff_adj_depth"], r["boot_lo"], r["boot_hi"],
                r["q_wald"], r["q_boot"], flag))

    # --- 5. QA (INTERNAL)
    tfh, zh, _ = s52.open_he(SAMP); z0 = zh["0"]

    def crop_at(h, w_um=40.0, size=112):
        hw = int(round(w_um / 2 / um0)); x0, y0 = int(h[0]) - hw, int(h[1]) - hw
        if x0 < 0 or y0 < 0 or y0 + 2 * hw > z0.shape[0] or x0 + 2 * hw > z0.shape[1]:
            return None
        im = Image.fromarray(np.asarray(z0[y0:y0 + 2 * hw, x0:x0 + 2 * hw])[..., :3]).resize((size, size), Image.BILINEAR)
        rad = R_TOK / w_um * size
        ImageDraw.Draw(im).ellipse([size / 2 - rad, size / 2 - rad, size / 2 + rad, size / 2 + rad], outline=(0, 200, 0), width=1)
        return im

    th, W = 112, 10
    M_ = Image.new("RGB", (70 + W * th, K * (th + 4)), "white"); dr = ImageDraw.Draw(M_)
    for k in range(K):
        m = fit[cl[fit] == k]
        pick = np.random.default_rng(SEED + k).choice(m, min(3 * W, len(m)), replace=False)
        dr.rectangle([0, k * (th + 4), 64, k * (th + 4) + th], fill=tuple(int(v) for v in PAL[k % len(PAL)]))
        dr.text((6, k * (th + 4) + 6), "%s\n%.1f%%" % (names[k], 100 * prof[k]["share_focus"]), fill="white")
        j = 0
        for i in pick:
            im = crop_at(H[i])
            if im is None:
                continue
            M_.paste(im, (70 + j * th, k * (th + 4))); j += 1
            if j == W:
                break
    M_.save(os.path.join(OUT, "qa", "cluster_gallery.png"))
    tfh.close()

    # neighbourhood maps: up to 12 pass seeds (highest score first), cells coloured by cluster
    ps = np.where(sgrp == "pass")[0]
    ps = ps[np.argsort(-np.array([seeds[j]["score"] for j in ps]), kind="stable")][:12]
    S, pad = 220, 10
    Mp = Image.new("RGB", (4 * (S + pad), 3 * (S + pad + 14)), "white"); dr = ImageDraw.Draw(Mp)
    for t, j in enumerate(ps):
        ox, oy = (t % 4) * (S + pad), (t // 4) * (S + pad + 14)
        c0 = cmm[sidx[j]]; L = ctree.query_ball_point(c0, 1.2 * RAD / 1000.0)
        sc = S / (2.4 * RAD / 1000.0)
        dr.ellipse([ox + S / 2 - RAD / 1000 * sc, oy + 14 + S / 2 - RAD / 1000 * sc, ox + S / 2 + RAD / 1000 * sc, oy + 14 + S / 2 + RAD / 1000 * sc], outline=(160, 160, 160))
        for i in L:
            x = ox + S / 2 + (cmm[i, 0] - c0[0]) * sc; y = oy + 14 + S / 2 + (cmm[i, 1] - c0[1]) * sc
            col = tuple(int(v) for v in PAL[cl[i] % len(PAL)]) if cl[i] >= 0 else (220, 220, 220)
            rr_ = 6 if i == sidx[j] else 3
            dr.ellipse([x - rr_, y - rr_, x + rr_, y + rr_], fill=col, outline=(0, 0, 0) if i == sidx[j] or dfc[i] else None)
        dr.text((ox + 2, oy), "%s score %d" % (cid[sidx[j]], seeds[j]["score"]), fill="black")
    Mp.save(os.path.join(OUT, "qa", "pass_neighbourhoods.png"))

    say("QA images are INTERNAL (H&E at mapped cell positions; cluster labels). Never to the reviewer.")
    say("done in %.0f s" % (time.time() - t0))
    open(os.path.join(OUT, "verdict.txt"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
