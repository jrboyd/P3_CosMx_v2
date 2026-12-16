"""Step 59 (H&E-first), clustering: new clusters of H&E NUCLEI near the mapped round-1 pass candidates, from
nucleus-centred H-optimus-0 embeddings. One radius per run; each radius is clustered independently. Cellpose env, CPU.

    python 59_he_cluster.py <NUC> <SCRATCH> <RADIUS_UM> [smoke]      (NUC = output/59_he_nuclei)
    env S59_EMB = centre (default; 14 um around the nucleus) | cls (112 um context);  S59_K forces k

Units are H&E nuclei on IB1's CosMx-section H&E (a SERIAL section, step 52; ~15 um registration error): the
neighbourhood of a seed is the corresponding tissue on the next section, not the candidate's own neighbours.
1. Focused subset = nuclei within R of any mapped pass seed. PCA (64) fitted on it; k-means (step 58's), k = 4..12,
   5 refits on 80% subsamples, ARI vs the full fit; k = largest with median ARI >= 0.75 (else the most stable).
2. Nuclei within R of the low / ctl seeds are assigned to the nearest centroid (not refit).
3. Profile per cluster: n, nucleus area / diameter, mask H and E OD, distance to the nearest pass seed.
4. Composition per seed (unit = seed), all nuclei and without those within EXCL_UM of the mapped point. Per cluster:
   share ~ pass + log(depth0) against each reference; Wald p and 1 mm block bootstrap CI / p ((1 + count)/(1 + n)),
   BH over clusters.
4b. Distance from the centre (the mapped seed): per seed and cluster, cluster share in 25 um rings, the linear slope of
   membership on distance (share change per 100 um, over that seed's nuclei) and inner (<= R/3) minus outer (> 2R/3)
   share. Tests per cluster: each group's mean slope / inner-outer vs 0 (Wald + 1 mm block bootstrap, BH over
   clusters), and pass vs each reference, adjusted for log(depth0). Registration error (~15 um) blurs the first ring.
5. QA (INTERNAL): nucleus gallery per cluster; maps of pass-seed neighbourhoods by cluster.
Writes output/59_he_niche[_<emb>][_smoke]/r<RRR>/: k_selection.csv, clusters.csv, nuclei.csv.gz,
seed_composition.csv.gz, contrasts.csv, ring_composition.csv.gz, distance_trends.csv, qa/*.png, verdict.txt.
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
NUC, SCR, RAD = sys.argv[1], sys.argv[2], float(sys.argv[3])
SMOKE = len(sys.argv) > 4 and sys.argv[4] == "smoke"
TAG = "_smoke" if SMOKE else ""
EMB = os.environ.get("S59_EMB", "centre")
_argv = sys.argv[:]
sys.argv = [sys.argv[0], NUC, "none"]
_sp = importlib.util.spec_from_file_location("s58", os.path.join(REPO, "scripts", "58_hoptimus_tokens.py"))
s58 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(s58)
sys.argv = _argv
s52 = s58.s52
kmeans, assign, ari, ols, bh, write, fnum = s58.kmeans, s58.assign, s58.ari, s58.ols, s58.bh, s58.write, s58.fnum
PX, DIM, NPC = 224, 1536, 64
KS = [4, 6] if SMOKE else list(range(4, 13))
NREFIT, ARI_MIN = (2 if SMOKE else 5), 0.75
NBOOT = 200 if SMOKE else 2000
EXCL_UM = 15.0
SEED = 59
PAL = s58.PAL
_SET = os.path.basename(os.path.normpath(NUC)).replace("59_he_nuclei", "").replace("_smoke", "")   # "" or e.g. "_r150"
OUT = os.path.join("output", "59_he_niche" + ("" if EMB == "centre" else "_" + EMB) + TAG,
                   "r%03d" % int(round(RAD)) + ("" if _SET in ("", "_r%d" % int(round(RAD))) else _SET))
RING_UM = 25.0
LOG = []


def say(s):
    print(s, flush=True); LOG.append(s)


def boot_coef(y, X, j, blocks, rng, nboot):
    ub, bi = np.unique(blocks, return_inverse=True)
    idx = [np.where(bi == b)[0] for b in range(len(ub))]
    B = []
    for _ in range(nboot):
        rows = np.concatenate([idx[b] for b in rng.integers(len(ub), size=len(ub))])
        if np.linalg.matrix_rank(X[rows]) < X.shape[1]:
            continue
        B.append(np.linalg.lstsq(X[rows], y[rows], rcond=None)[0][j])
    B = np.array(B)
    lo, hi = np.percentile(B, (2.5, 97.5))
    p = min(1.0, 2 * min((1 + (B <= 0).sum()) / (1 + len(B)), (1 + (B >= 0).sum()) / (1 + len(B))))
    return lo, hi, p, len(B)


def main():
    t0 = time.time()
    os.makedirs(os.path.join(OUT, "qa"), exist_ok=True)
    say("step 59 H&E-first clustering, radius %g um, embedding %s%s" % (RAD, EMB, " (SMOKE)" if SMOKE else ""))
    um0 = 0.22964

    # --- inputs
    seeds = [x for x in csv.DictReader(open(os.path.join(NUC, "seeds.csv"))) if x["he_x"] != ""]
    pidx = list(csv.DictReader(open(os.path.join(NUC, "patch_index%s.csv" % TAG))))
    n = len(pidx)
    E = np.memmap(os.path.join(SCR, "he_nuclei%s_%s.f16" % (TAG, EMB)), np.float16, "r", shape=(n, DIM))
    U8 = np.memmap(os.path.join(SCR, "he_nuclei%s.u8" % TAG), np.uint8, "r", shape=(n, PX, PX, 3))
    row = {r["nucleus_uid"]: i for i, r in enumerate(pidx)}
    hod = np.array([fnum(r["H_od"]) for r in pidx]); eod = np.array([fnum(r["E_od"]) for r in pidx])
    area = np.full(n, np.nan); diam = np.full(n, np.nan); xy = np.full((n, 2), np.nan)
    for r in csv.DictReader(gzip.open(os.path.join(NUC, "nuclei.csv.gz"), "rt")):
        i = row.get(r["nucleus_uid"])
        if i is not None:
            area[i] = float(r["area_um2"]); diam[i] = float(r["eq_diam_um"]); xy[i] = (float(r["x_l0"]), float(r["y_l0"]))
    mem = [(row[m["nucleus_uid"]], m["seed"], float(m["dist_um"])) for m in csv.DictReader(gzip.open(os.path.join(NUC, "membership.csv.gz"), "rt"))
           if m["nucleus_uid"] in row and float(m["dist_um"]) <= RAD]
    sid = {x["seed"]: j for j, x in enumerate(seeds)}
    mem = [m for m in mem if m[1] in sid]
    sgrp = np.array([x["group"] for x in seeds]); sdep = np.array([fnum(x["depth0"]) for x in seeds])
    sxy = np.array([(float(x["he_x"]), float(x["he_y"])) for x in seeds])
    nb = [[] for _ in seeds]; nbd = [[] for _ in seeds]
    for i, s, d in mem:
        nb[sid[s]].append(i); nbd[sid[s]].append(d)
    nb = [np.array(L, int) for L in nb]; nbd = [np.array(L) for L in nbd]
    near = {g: np.unique(np.concatenate([nb[j] for j in np.where(sgrp == g)[0]] + [np.zeros(0, int)])) for g in ("pass", "low", "ctl")}
    allc = np.unique(np.concatenate(list(near.values())))
    focus = near["pass"]
    say("seeds: %s; nuclei within %g um: pass %d (focused subset), low %d, ctl %d; pass&low shared %d, pass&ctl %d" % (
        ", ".join("%s %d" % (g, (sgrp == g).sum()) for g in ("pass", "low", "ctl")), RAD, len(focus), len(near["low"]),
        len(near["ctl"]), len(np.intersect1d(focus, near["low"])), len(np.intersect1d(focus, near["ctl"]))))

    # --- 1. PCA on the focused subset, then k-means
    Xf_raw = np.asarray(E[np.sort(focus)], np.float32); focus = np.sort(focus)
    mu = Xf_raw.mean(0)
    ev, evec = np.linalg.eigh(np.cov((Xf_raw - mu).T))
    ev, evec = ev[::-1], evec[:, ::-1]
    W = evec[:, :NPC]
    say("PCA on %d focused nuclei: top %d PCs carry %.1f%% of variance" % (len(focus), NPC, 100 * ev[:NPC].sum() / ev.sum()))
    proj = lambda I: (np.asarray(E[I], np.float32) - mu) @ W
    Xf = (Xf_raw - mu) @ W
    ksel, Cs, labs = [], {}, {}
    for k in KS:
        C = kmeans(Xf, k, np.random.default_rng(SEED + k)); lab = assign(Xf, C); Cs[k] = C; labs[k] = lab
        a = []
        for j in range(NREFIT):
            r2 = np.random.default_rng(1000 * k + j)
            sub = r2.choice(len(Xf), int(0.8 * len(Xf)), replace=False)
            a.append(ari(lab, assign(Xf, kmeans(Xf[sub], k, r2, n_init=2))))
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
    order = np.argsort(-np.bincount(labs[K], minlength=K))
    C = Cs[K][order]
    names = ["H%02d" % (k + 1) for k in range(K)]

    # --- 2. assign all nuclei near any seed
    cl = np.full(n, -1, int); dcen = np.full(n, np.nan)
    Xa = proj(allc)
    D2 = ((Xa[:, None, :] - C[None]) ** 2).sum(2)
    cl[allc] = D2.argmin(1); dcen[allc] = np.sqrt(D2.min(1))
    labk = {}
    for k in KS:
        labk[k] = np.full(n, -1, int); labk[k][allc] = assign(Xa, Cs[k])
    d_hi = np.percentile(dcen[focus], 95)
    pt = cKDTree(sxy[sgrp == "pass"])
    dpass = np.full(n, np.nan); dpass[allc] = pt.query(xy[allc])[0] * um0

    # --- 3. profile
    prof = []
    for k in range(K):
        m = focus[cl[focus] == k]
        d = dict(cluster=names[k], n_focus=len(m), share_focus=round(len(m) / len(focus), 4))
        for g in ("low", "ctl"):
            ref = near[g]
            d["share_near_" + g] = round(float((cl[ref] == k).mean()), 4) if len(ref) else ""
            d["outlying_near_" + g] = round(float((dcen[ref][cl[ref] == k] > d_hi).mean()), 3) if (cl[ref] == k).any() else ""
        d.update(median_area_um2=round(float(np.median(area[m])), 1), median_diam_um=round(float(np.median(diam[m])), 2),
                 p90_area_um2=round(float(np.percentile(area[m], 90)), 1),
                 median_H_od=round(float(np.nanmedian(hod[m])), 3), median_E_od=round(float(np.nanmedian(eod[m])), 3),
                 median_dist_pass_um=round(float(np.median(dpass[m])), 1))
        prof.append(d)
    write(os.path.join(OUT, "clusters.csv"), prof)
    for d in prof:
        say("%s n %5d (%.1f%%) | near low %s, near ctl %s | area %.1f um2 (p90 %.1f) | H %.3f E %.3f | dist to pass seed %.0f um" % (
            d["cluster"], d["n_focus"], 100 * d["share_focus"],
            "%.1f%%" % (100 * d["share_near_low"]) if d["share_near_low"] != "" else "-",
            "%.1f%%" % (100 * d["share_near_ctl"]) if d["share_near_ctl"] != "" else "-",
            d["median_area_um2"], d["p90_area_um2"], d["median_H_od"], d["median_E_od"], d["median_dist_pass_um"]))
    gs = {g: set(near[g].tolist()) for g in near}
    rows = []
    for i in allc:
        r = dict(nucleus_uid=pidx[i]["nucleus_uid"], x_l0=xy[i, 0], y_l0=xy[i, 1], near_pass=i in gs["pass"], near_low=i in gs["low"],
                 near_ctl=i in gs["ctl"], area_um2=area[i], H_od=hod[i], E_od=eod[i], dist_pass_seed_um=round(dpass[i], 1),
                 cluster=names[cl[i]], dist_centroid=round(dcen[i], 3))
        for k in KS:
            r["k%02d" % k] = int(labk[k][i]) + 1
        rows.append(r)
    write(os.path.join(OUT, "nuclei.csv.gz"), rows)

    # --- 4. composition per seed and contrasts
    blk = np.floor(sxy[:, 0] * um0 / 1000).astype(int) * 10000 + np.floor(sxy[:, 1] * um0 / 1000).astype(int)
    comp, srows = {}, []
    for ver in ("all", "excl%dum" % EXCL_UM):
        M = np.full((len(seeds), K), np.nan); nn = np.zeros(len(seeds), int)
        for j in range(len(seeds)):
            L = nb[j] if ver == "all" else nb[j][nbd[j] > EXCL_UM]
            nn[j] = len(L)
            if len(L):
                M[j] = np.bincount(cl[L], minlength=K) / len(L)
            d = dict(version=ver, seed=seeds[j]["seed"], group=sgrp[j], score=seeds[j]["score"], depth0=sdep[j], n_nuclei=nn[j])
            for k in range(K):
                d[names[k]] = round(M[j, k], 4) if np.isfinite(M[j, k]) else ""
            srows.append(d)
        comp[ver] = (M, nn)
    write(os.path.join(OUT, "seed_composition.csv.gz"), srows)
    crows = []
    for ver, (M, nn) in comp.items():
        for ref in ("low", "ctl"):
            m = np.isin(sgrp, ["pass", ref]) & (nn >= 5) & np.isfinite(sdep) & (sdep > 0)
            if (sgrp[m] == ref).sum() < 2 or (sgrp[m] == "pass").sum() < 2:
                continue
            Xd = np.c_[np.ones(m.sum()), (sgrp[m] == "pass").astype(float), np.log(sdep[m])]
            tmp = []
            for k in range(K):
                y = M[m, k]
                b, se, p = ols(y, Xd)
                lo, hi, pb, nbo = boot_coef(y, Xd, 1, blk[m], np.random.default_rng(SEED + 7 * k), NBOOT)
                tmp.append(dict(version=ver, reference=ref, cluster=names[k], n_pass=int((sgrp[m] == "pass").sum()), n_ref=int((sgrp[m] == ref).sum()),
                                share_pass=round(float(y[sgrp[m] == "pass"].mean()), 4), share_ref=round(float(y[sgrp[m] == ref].mean()), 4),
                                diff_adj_depth=round(b[1], 4), se=round(se[1], 4), p_wald=round(p[1], 4), boot_lo=round(lo, 4),
                                boot_hi=round(hi, 4), p_boot=round(pb, 4), depth_coef=round(b[2], 4), boots=nbo))
            for r, q1, q2 in zip(tmp, bh([r["p_wald"] for r in tmp]), bh([r["p_boot"] for r in tmp])):
                r["q_wald"] = round(q1, 4); r["q_boot"] = round(q2, 4); crows.append(r)
    write(os.path.join(OUT, "contrasts.csv"), crows)
    for r in crows:
        if r["version"] == "all":
            flag = " *" if (r["q_wald"] < 0.05 and r["q_boot"] < 0.05) else ""
            say("pass vs %-3s %s: %.3f vs %.3f, depth-adj diff %+.4f [%+.4f, %+.4f] q_wald %.3g q_boot %.3g%s" % (
                r["reference"], r["cluster"], r["share_pass"], r["share_ref"], r["diff_adj_depth"], r["boot_lo"], r["boot_hi"],
                r["q_wald"], r["q_boot"], flag))

    # --- 4b. distance from the centre
    edges = np.arange(0, RAD + 1e-9, RING_UM)
    rrows = []
    SL = np.full((len(seeds), K), np.nan); IO = np.full((len(seeds), K), np.nan)
    for j in range(len(seeds)):
        L, d = nb[j], nbd[j]
        if len(L) < 5:
            continue
        ri = np.clip(np.digitize(d, edges) - 1, 0, len(edges) - 2)
        for r in range(len(edges) - 1):
            m = ri == r
            row_ = dict(seed=seeds[j]["seed"], group=sgrp[j], ring_lo=edges[r], ring_hi=edges[r + 1], n_nuclei=int(m.sum()))
            for k in range(K):
                row_[names[k]] = round(float((cl[L[m]] == k).mean()), 4) if m.any() else ""
            rrows.append(row_)
        dc = d - d.mean(); vd = (dc ** 2).sum()
        inn, out = d <= RAD / 3, d > 2 * RAD / 3
        for k in range(K):
            I = (cl[L] == k).astype(float)
            SL[j, k] = 100 * (dc * I).sum() / vd
            if inn.any() and out.any():
                IO[j, k] = I[inn].mean() - I[out].mean()
    write(os.path.join(OUT, "ring_composition.csv.gz"), rrows)
    drows = []
    for met, A in (("slope_per100um", SL), ("inner_minus_outer", IO)):
        for g in ("pass", "low", "ctl"):
            m = (sgrp == g) & np.isfinite(A[:, 0])
            if m.sum() < 3:
                continue
            Xd = np.ones((m.sum(), 1)); tmp = []
            for k in range(K):
                y = A[m, k]; b, se, p = ols(y, Xd)
                lo, hi, pb, nbo = boot_coef(y, Xd, 0, blk[m], np.random.default_rng(SEED + 11 * k), NBOOT)
                tmp.append(dict(metric=met, test="%s vs 0" % g, cluster=names[k], n=int(m.sum()), mean_pass="", mean_ref="",
                                estimate=round(b[0], 4), se=round(se[0], 4), p_wald=round(p[0], 4), boot_lo=round(lo, 4),
                                boot_hi=round(hi, 4), p_boot=round(pb, 4), boots=nbo))
            for r, q1, q2 in zip(tmp, bh([r["p_wald"] for r in tmp]), bh([r["p_boot"] for r in tmp])):
                r["q_wald"] = round(q1, 4); r["q_boot"] = round(q2, 4); drows.append(r)
        for ref in ("low", "ctl"):
            m = np.isin(sgrp, ["pass", ref]) & np.isfinite(A[:, 0]) & np.isfinite(sdep) & (sdep > 0)
            if (sgrp[m] == ref).sum() < 2 or (sgrp[m] == "pass").sum() < 2:
                continue
            Xd = np.c_[np.ones(m.sum()), (sgrp[m] == "pass").astype(float), np.log(sdep[m])]; tmp = []
            for k in range(K):
                y = A[m, k]; b, se, p = ols(y, Xd)
                lo, hi, pb, nbo = boot_coef(y, Xd, 1, blk[m], np.random.default_rng(SEED + 13 * k), NBOOT)
                tmp.append(dict(metric=met, test="pass vs %s" % ref, cluster=names[k], n=int(m.sum()),
                                mean_pass=round(float(y[sgrp[m] == "pass"].mean()), 4), mean_ref=round(float(y[sgrp[m] == ref].mean()), 4),
                                estimate=round(b[1], 4), se=round(se[1], 4), p_wald=round(p[1], 4), boot_lo=round(lo, 4),
                                boot_hi=round(hi, 4), p_boot=round(pb, 4), boots=nbo))
            for r, q1, q2 in zip(tmp, bh([r["p_wald"] for r in tmp]), bh([r["p_boot"] for r in tmp])):
                r["q_wald"] = round(q1, 4); r["q_boot"] = round(q2, 4); drows.append(r)
    write(os.path.join(OUT, "distance_trends.csv"), drows)
    for r in drows:
        if r["metric"] == "slope_per100um":
            flag = " *" if (r["q_wald"] < 0.05 and r["q_boot"] < 0.05) else ""
            say("distance slope %-12s %s: %+.4f per 100 um [%+.4f, %+.4f] q_wald %.3g q_boot %.3g%s" % (
                r["test"], r["cluster"], r["estimate"], r["boot_lo"], r["boot_hi"], r["q_wald"], r["q_boot"], flag))

    # --- 5. QA (INTERNAL)
    c0, cw, Z, Wn = PX // 2 - 32, 64, 2, 12                       # 32 um crop at 0.5 um/px, x2
    th = cw * Z
    G_ = Image.new("RGB", (70 + Wn * th, K * (th + 4)), "white"); dr = ImageDraw.Draw(G_)
    for k in range(K):
        m = focus[cl[focus] == k]
        pick = np.sort(np.random.default_rng(SEED + k).choice(m, min(Wn, len(m)), replace=False))
        dr.rectangle([0, k * (th + 4), 64, k * (th + 4) + th], fill=tuple(int(v) for v in PAL[k % len(PAL)]))
        dr.text((6, k * (th + 4) + 6), "%s\n%.1f%%\n%.0f um2" % (names[k], 100 * prof[k]["share_focus"], prof[k]["median_area_um2"]), fill="white")
        for j, i in enumerate(pick):
            im = Image.fromarray(np.asarray(U8[i, c0:c0 + cw, c0:c0 + cw])).resize((th, th), Image.NEAREST)
            ImageDraw.Draw(im).rectangle([th / 2 - 2, th / 2 - 2, th / 2 + 2, th / 2 + 2], outline=(0, 255, 0))
            G_.paste(im, (70 + j * th, k * (th + 4)))
    G_.save(os.path.join(OUT, "qa", "cluster_gallery.png"))
    ps = np.where(sgrp == "pass")[0]
    ps = ps[np.argsort(-np.array([fnum(seeds[j]["score"]) for j in ps]), kind="stable")][:12]
    S, pad = 240, 10
    Mp = Image.new("RGB", (4 * (S + pad), 3 * (S + pad + 14)), "white"); dr = ImageDraw.Draw(Mp)
    for t, j in enumerate(ps):
        ox, oy = (t % 4) * (S + pad), (t // 4) * (S + pad + 14)
        sc = S / (2.1 * RAD / um0)
        cx, cy = ox + S / 2, oy + 14 + S / 2; rr = RAD / um0 * sc
        dr.ellipse([cx - rr, cy - rr, cx + rr, cy + rr], outline=(160, 160, 160))
        for i in nb[j]:
            x = cx + (xy[i, 0] - sxy[j, 0]) * sc; y = cy + (xy[i, 1] - sxy[j, 1]) * sc
            dr.ellipse([x - 2, y - 2, x + 2, y + 2], fill=tuple(int(v) for v in PAL[cl[i] % len(PAL)]))
        dr.line([cx - 6, cy, cx + 6, cy], fill=(0, 0, 0), width=2); dr.line([cx, cy - 6, cx, cy + 6], fill=(0, 0, 0), width=2)
        dr.text((ox + 2, oy), "%s score %s" % (seeds[j]["seed"], seeds[j]["score"]), fill="black")
    Mp.save(os.path.join(OUT, "qa", "pass_neighbourhoods.png"))
    say("QA images are INTERNAL. Never to the reviewer.")
    say("done in %.0f s" % (time.time() - t0))
    open(os.path.join(OUT, "verdict.txt"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
