"""Step 56, analysis: what H-optimus-0 embeddings of the H&E say about CosMx at region level, and whether they carry
biology across stain batches. Cellpose env, CPU (~16 GB).

    python 56_hoptimus_analyse.py <OUT>          (OUT = output/56_hoptimus; reads OUT/patches, OUT/embed)

A. CosMx-section H&Es (dense_IB1, dense_RB1; region-level only: serial sections, step 52). Per 112 um patch, the
   CosMx measures in the same canvas square (step 53's layers: step-49 DNA nuclei, step-16 cells with defect
   flag joined to step-49 label-free T / B marker counts and depth, step-29 CCL17+CCL22 molecules (IB1 only) and
   bright sources). Targets: log nuclei, mean nucleus area, defect fraction, RNA B rate and T rate per 1000
   transcripts, log chemokine molecules (IB1). Probe: ridge on the first 64 PCs of the standardised embedding,
   5-fold CV GROUPED BY 1 mm BLOCKS (neighbouring patches never straddle train and test), alpha by inner CV.
   Two baselines with the same CV: the 5 colour stats alone (mean RGB, hematoxylin and eosin OD), which says how
   much is stain intensity, and the patch's position (cx, cy, quadratic), which says how much is a smooth map.
   Also the IB1 -> RB1 and RB1 -> IB1 transfer of the shared targets.
B. Stain batches (step-55 tile patches of all 12 H&Es). Case test: a logistic classifier IB1-case vs RB1-case
   trained on the 2024 H&Es (excision A1 L1 / L21 + A2 L1 / L5 / L7 vs recurrence A2 L1 / A3 L1; RB1 A1 is fat and
   left out), tested on the CosMx-section H&Es (another stain batch, a year later): if it calls them right,
   the embedding carries case biology across the batch. Plus leave-one-slide-out within the 2024 slides, and
   the slide R^2 of the first PCs.
C. The dense probes applied to every slide's tile patches: sample-level predicted CosMx measures per slide, for
   setting beside the step-54 IHC (B rate vs CD20 / PAX5; chemokine vs CD30). Only meaningful if B passes.
Writes probe_cv.csv, transfer.csv, case_test.csv, batch_pcs.csv, slide_predictions.csv, dense_<samp>.csv,
qa/map_<samp>_<target>.png (observed | CV-predicted, on the canvas grid).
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
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1]
sys.argv = [sys.argv[0], OUT, "none"]
_sp = importlib.util.spec_from_file_location("s53", os.path.join(HERE, "53_ihc_pilot.py"))
s53 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(s53)
UM, FOV_PX = s53.UM, s53.FOV_PX
DIM, NSTAT, NPC, BLOCK_UM, SEED = 1536, 5, 64, 1000.0, 56
ALPHAS = (1, 10, 100, 1000, 10000)
STEP = FOV_PX / 4


def load_set(name):
    rows = list(csv.DictReader(open(os.path.join(OUT, "patches", name + ".csv"))))
    E = np.fromfile(os.path.join(OUT, "embed", name + ".f32"), np.float32).reshape(-1, DIM)
    S = np.fromfile(os.path.join(OUT, "embed", name + "_stats.f32"), np.float32).reshape(-1, NSTAT)
    assert len(rows) == len(E) == len(S), name
    return rows, E, S


# ------------------------------------------------------------------------------------------------ ridge + CV
def zfit(X):
    m, s = X.mean(0), X.std(0) + 1e-6
    return lambda Z: (Z - m) / s


def pca_fit(X, k):
    _, _, Vt = np.linalg.svd(X - X.mean(0), full_matrices=False)
    mu = X.mean(0)
    return lambda Z: (Z - mu) @ Vt[:k].T


def ridge(X, y, a):
    Xc = np.c_[X, np.ones(len(X))]
    I = np.eye(Xc.shape[1]); I[-1, -1] = 0
    return np.linalg.solve(Xc.T @ Xc + a * I, Xc.T @ y)


def ridge_pred(w, X):
    return np.c_[X, np.ones(len(X))] @ w


def make_feats(kind, E, S, xy):
    if kind == "embedding":
        return E
    if kind == "colour":
        return S.astype(np.float64)
    x, y = xy[:, 0] / 1e4, xy[:, 1] / 1e4
    return np.c_[x, y, x * x, y * y, x * y]


def cv_predict(F, y, groups, kind, rng):
    """Grouped 5-fold CV predictions; within each training fold: standardise, PCA (embedding only), alpha by an
    inner grouped 3-fold CV."""
    ug = np.unique(groups); rng.shuffle(ug)
    fold = {g: i % 5 for i, g in enumerate(ug)}
    f = np.array([fold[g] for g in groups])
    pred = np.full(len(y), np.nan)
    for k in range(5):
        tr, te = f != k, f == k
        if te.sum() == 0 or tr.sum() < 50:
            continue
        z = zfit(F[tr]); Xtr, Xte = z(F[tr]), z(F[te])
        if kind == "embedding":
            p = pca_fit(Xtr, NPC); Xtr, Xte = p(Xtr), p(Xte)
        gi = groups[tr]; ui = np.unique(gi); fi = np.array([dict(zip(ui, np.arange(len(ui)) % 3))[g] for g in gi])
        best = (np.inf, ALPHAS[0])
        for a in ALPHAS:
            err = 0.0
            for j in range(3):
                w = ridge(Xtr[fi != j], y[tr][fi != j], a)
                err += np.sum((ridge_pred(w, Xtr[fi == j]) - y[tr][fi == j]) ** 2)
            best = min(best, (err, a))
        pred[te] = ridge_pred(ridge(Xtr, y[tr], best[1]), Xte)
    return pred


def score(y, p):
    ok = np.isfinite(y) & np.isfinite(p)
    r2 = 1 - np.sum((y[ok] - p[ok]) ** 2) / np.sum((y[ok] - y[ok].mean()) ** 2)
    return float(spearmanr(y[ok], p[ok])[0]), float(r2), int(ok.sum())


# ------------------------------------------------------------------------------------------------ CosMx targets
def cosmx_targets(samp, xy):
    s53.SAMP = samp
    L = s53.cosmx_layers()
    tree = cKDTree(xy)
    half = 56.0 / UM

    def owner(P):
        d, i = tree.query(P, p=np.inf, distance_upper_bound=half)
        return np.where(np.isfinite(d), i, -1)

    n = len(xy)
    def acc(P, w=None):
        o = owner(P); k = o >= 0
        return np.bincount(o[k], weights=None if w is None else w[k], minlength=n)
    nuc = L["nuc"]
    n_nuc = acc(nuc[:, :2]); a_nuc = acc(nuc[:, :2], nuc[:, 2])
    C = L["cells"]; okc = np.isfinite(C[:, 3])
    n_cell = acc(C[:, :2]); n_def = acc(C[:, :2], C[:, 2])
    dep = acc(C[okc, :2], C[okc, 3]); t4 = acc(C[okc, :2], C[okc, 4]); b4 = acc(C[okc, :2], C[okc, 5])
    with np.errstate(divide="ignore", invalid="ignore"):
        T = dict(log_nuclei=np.log1p(n_nuc), nucleus_area=np.where(n_nuc >= 10, a_nuc / n_nuc, np.nan),
                 defect_frac=np.where(n_cell >= 10, n_def / n_cell, np.nan),
                 B_rate=np.where(dep >= 2000, 1000 * b4 / dep, np.nan), T_rate=np.where(dep >= 2000, 1000 * t4 / dep, np.nan))
        if samp == "IB1":
            T["log_chemokine"] = np.log1p(acc(L["tx"][:, :2]))
            T["bright_sources"] = acc(L["bright"][:, :2]) if len(L["bright"]) else np.zeros(n)
    T["n_cells"] = n_cell
    return T


def grid_png(xy, vals, path, title):
    """Two panels (observed | predicted) on the patch grid; colour = rank within the panel pair."""
    gx = np.round((xy[:, 0] - xy[:, 0].min()) / STEP).astype(int); gy = np.round((xy[:, 1] - xy[:, 1].min()) / STEP).astype(int)
    W, H = gx.max() + 1, gy.max() + 1
    allv = np.concatenate([v[np.isfinite(v)] for v in vals])
    lo, hi = np.percentile(allv, (2, 98))
    panels = []
    for v in vals:
        im = np.full((H, W, 3), 235, np.uint8)
        ok = np.isfinite(v)
        t = np.clip((v[ok] - lo) / (hi - lo + 1e-9), 0, 1)
        col = np.c_[255 * t, 60 + 0 * t, 255 * (1 - t)].astype(np.uint8)      # blue low -> red high
        im[gy[ok], gx[ok]] = col
        panels.append(Image.fromarray(im).resize((W * 4, H * 4), Image.NEAREST))
    S = Image.new("RGB", (panels[0].size[0] * 2 + 10, panels[0].size[1] + 24), "white")
    S.paste(panels[0], (0, 24)); S.paste(panels[1], (panels[0].size[0] + 10, 24))
    ImageDraw.Draw(S).text((4, 4), title + "   (observed | CV-predicted; blue low, red high)", fill="black")
    S.save(path)


# ------------------------------------------------------------------------------------------------ main
def main():
    os.makedirs(os.path.join(OUT, "qa"), exist_ok=True)
    rng = np.random.default_rng(SEED)
    probes, cv_rows, data = {}, [], {}
    for samp in ("IB1", "RB1"):
        t0 = time.time()
        rows, E, S = load_set("dense_" + samp)
        xy = np.array([[float(r["cx"]), float(r["cy"])] for r in rows])
        tissue = np.array([float(r["tissue_frac"]) for r in rows])
        T = cosmx_targets(samp, xy)
        keep = (tissue >= 0.25) & (T["n_cells"] >= 10)          # H&E tissue and CosMx cells both present
        groups = (np.floor(xy[:, 0] * UM / BLOCK_UM) * 1000 + np.floor(xy[:, 1] * UM / BLOCK_UM)).astype(int)
        data[samp] = dict(xy=xy, E=E, S=S, T=T, keep=keep, groups=groups)
        out_rows = {"cx": xy[:, 0], "cy": xy[:, 1], "tissue_frac": tissue, "keep": keep.astype(int)}
        for tname in [t for t in T if t != "n_cells"]:
            y = T[tname]; ok = keep & np.isfinite(y)
            for kind in ("embedding", "colour", "position"):
                F = make_feats(kind, E, S, xy)[ok]
                p = np.full(len(y), np.nan)
                p[ok] = cv_predict(F, y[ok], groups[ok], kind, rng)
                rho, r2, n = score(y[ok], p[ok])
                cv_rows.append(dict(samp=samp, target=tname, features=kind, n_patches=n, n_blocks=len(np.unique(groups[ok])),
                                    spearman=round(rho, 3), r2=round(r2, 3)))
                print(cv_rows[-1], flush=True)
                if kind == "embedding":
                    out_rows[tname] = y; out_rows[tname + "_pred"] = p
                    grid_png(xy[ok], [y[ok], p[ok]], os.path.join(OUT, "qa", "map_%s_%s.png" % (samp, tname)), "%s %s" % (samp, tname))
            # full-data probe for transfer / slide predictions
            z = zfit(E[ok]); pc = pca_fit(z(E[ok]), NPC)
            Xf = pc(z(E[ok]))
            a = min(ALPHAS, key=lambda a_: np.mean([np.sum((ridge_pred(ridge(Xf[groups[ok] % 3 != j], y[ok][groups[ok] % 3 != j], a_), Xf[groups[ok] % 3 == j]) - y[ok][groups[ok] % 3 == j]) ** 2) for j in range(3)]))
            w = ridge(Xf, y[ok], a)
            probes[(samp, tname)] = (z, pc, w)
        with open(os.path.join(OUT, "dense_%s.csv" % samp), "w", newline="") as fh:
            ks = list(out_rows); wr = csv.writer(fh); wr.writerow(ks)
            for i in range(len(xy)):
                wr.writerow([("" if not np.isfinite(out_rows[k][i]) else round(float(out_rows[k][i]), 4)) for k in ks])
        print(samp, "done in %.0f s" % (time.time() - t0), flush=True)
    write(os.path.join(OUT, "probe_cv.csv"), cv_rows)

    # transfer between the CosMx-section H&Es (same stain batch, different case)
    tr_rows = []
    for a_, b_ in (("IB1", "RB1"), ("RB1", "IB1")):
        for tname in ("log_nuclei", "nucleus_area", "defect_frac", "B_rate", "T_rate"):
            z, pc, w = probes[(a_, tname)]
            d = data[b_]; y = d["T"][tname]; ok = d["keep"] & np.isfinite(y)
            p = ridge_pred(w, pc(z(d["E"][ok])))
            rho, r2, n = score(y[ok], p)
            tr_rows.append(dict(train=a_, test=b_, target=tname, n=n, spearman=round(rho, 3), r2=round(r2, 3),
                                mean_obs=round(float(np.mean(y[ok])), 4), mean_pred=round(float(np.mean(p)), 4)))
    write(os.path.join(OUT, "transfer.csv"), tr_rows)

    # B. stain batches: case classifier across batches
    plan_sets = sorted(f[:-4] for f in os.listdir(os.path.join(OUT, "patches")) if f.endswith(".csv") and not f.startswith("dense_"))
    tiles = {s: load_set(s) for s in plan_sets}
    case_of = lambda s: "IB1" if s.startswith("IB1_") or s == "cosmx_HE_IB1" else ("RB1" if s.startswith("RB1_") or s == "cosmx_HE_RB1" else "core")
    train_sets = [s for s in plan_sets if (s.startswith("IB1_") or s.startswith("RB1_A2") or s.startswith("RB1_A3"))]
    test_sets = ["cosmx_HE_IB1", "cosmx_HE_RB1"]
    def XY(sets):
        X = np.concatenate([tiles[s][1][np.array([float(r["tissue_frac"]) for r in tiles[s][0]]) >= 0.25] for s in sets])
        y = np.concatenate([np.full(int((np.array([float(r["tissue_frac"]) for r in tiles[s][0]]) >= 0.25).sum()), case_of(s) == "IB1", float) for s in sets])
        g = np.concatenate([np.full(int((np.array([float(r["tissue_frac"]) for r in tiles[s][0]]) >= 0.25).sum()), i) for i, s in enumerate(sets)])
        return X, y, g
    def logit_fit(X, y, lam=1.0, it=300):
        Xc = np.c_[X, np.ones(len(X))]; w = np.zeros(Xc.shape[1])
        for _ in range(it):                                         # Newton steps on L2-penalised logistic loss
            p = 1 / (1 + np.exp(-Xc @ w)); g = Xc.T @ (p - y) + lam * np.r_[w[:-1], 0]
            Hm = (Xc * (p * (1 - p))[:, None]).T @ Xc + lam * np.diag(np.r_[np.ones(len(w) - 1), 0])
            step = np.linalg.solve(Hm, g); w -= step
            if np.abs(step).max() < 1e-6:
                break
        return w
    def logit_p(w, X):
        return 1 / (1 + np.exp(-(np.c_[X, np.ones(len(X))] @ w)))
    case_rows = []
    Xtr, ytr, gtr = XY(train_sets)
    if len(np.unique(ytr)) < 2:
        print("case test skipped: one class only", flush=True); return
    z = zfit(Xtr); pc = pca_fit(z(Xtr), 32)
    w = logit_fit(pc(z(Xtr)), ytr)
    for s in test_sets + [x for x in plan_sets if case_of(x) == "core" or x.startswith("RB1_A1")]:
        Xs, ys, _ = XY([s])
        p = logit_p(w, pc(z(Xs)))
        case_rows.append(dict(test=s, trained_on="2024 IB1 A1/A2 vs RB1 A2/A3 H&Es", n=len(p), mean_p_IB1=round(float(p.mean()), 3),
                              frac_called_IB1=round(float((p > 0.5).mean()), 3), truth=case_of(s)))
    for i, s in enumerate(train_sets):                              # leave one slide out
        tr = gtr != i
        z2 = zfit(Xtr[tr]); pc2 = pca_fit(z2(Xtr[tr]), 32); w2 = logit_fit(pc2(z2(Xtr[tr])), ytr[tr])
        p = logit_p(w2, pc2(z2(Xtr[~tr])))
        case_rows.append(dict(test=s, trained_on="other 2024 H&Es (leave one slide out)", n=len(p), mean_p_IB1=round(float(p.mean()), 3),
                              frac_called_IB1=round(float((p > 0.5).mean()), 3), truth=case_of(s)))
    # stain-only control: the same classifier on the 5 colour stats
    def XS(sets):
        return np.concatenate([tiles[s][2][np.array([float(r["tissue_frac"]) for r in tiles[s][0]]) >= 0.25] for s in sets])
    zs = zfit(XS(train_sets)); ws = logit_fit(zs(XS(train_sets)).astype(np.float64), ytr)
    for s in test_sets:
        p = logit_p(ws, zs(XS([s])).astype(np.float64))
        case_rows.append(dict(test=s, trained_on="colour stats only (control)", n=len(p), mean_p_IB1=round(float(p.mean()), 3),
                              frac_called_IB1=round(float((p > 0.5).mean()), 3), truth=case_of(s)))
    write(os.path.join(OUT, "case_test.csv"), case_rows)

    # slide R^2 of the first PCs over all tile patches
    allX = np.concatenate([tiles[s][1] for s in plan_sets]); lab = np.concatenate([[s] * len(tiles[s][1]) for s in plan_sets])
    Zall = zfit(allX)(allX)
    pcs = pca_fit(Zall, 10)(Zall)
    total_var = float(Zall.var(0).sum())
    cs = np.array([case_of(s) for s in lab])
    pc_rows = []
    for j in range(10):
        v = pcs[:, j]; tot = np.var(v)
        within_slide = sum(np.sum((v[lab == s] - v[lab == s].mean()) ** 2) for s in plan_sets) / len(v)
        within_case = sum(np.sum((v[cs == c] - v[cs == c].mean()) ** 2) for c in np.unique(cs)) / len(v)
        pc_rows.append(dict(pc=j + 1, var_share=round(float(tot / total_var), 4),
                            r2_slide=round(float(1 - within_slide / tot), 3), r2_case=round(float(1 - within_case / tot), 3)))
    write(os.path.join(OUT, "batch_pcs.csv"), pc_rows)

    # C. dense probes applied to every slide's tile patches
    sp_rows = []
    for s in plan_sets:
        rows, E, S = tiles[s]
        ok = np.array([float(r["tissue_frac"]) for r in rows]) >= 0.25
        r_ = dict(slide=s, case=case_of(s), n=int(ok.sum()))
        for (samp, tname), (z, pc, w) in sorted(probes.items()):
            r_["%s_probe_%s" % (samp, tname)] = round(float(np.mean(ridge_pred(w, pc(z(E[ok]))))), 4)
        sp_rows.append(r_)
    write(os.path.join(OUT, "slide_predictions.csv"), sp_rows)


def write(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(dict.fromkeys(k for r in rows for k in r)), restval=""); w.writeheader(); w.writerows(rows)
    print("wrote", path, len(rows), flush=True)


if __name__ == "__main__":
    main()
