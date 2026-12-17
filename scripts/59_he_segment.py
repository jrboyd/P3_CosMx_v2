"""Step 59 (H&E-first): map round-1 review seeds onto IB1's CosMx-section H&E, then segment the H&E nuclei around
each mapped point with Cellpose (cpsam, as steps 45/49/52). Cellpose env, GPU.

    python 59_he_segment.py <OUT> [smoke]          (OUT = output/59_he_nuclei; smoke: 4 seeds -> <OUT>_smoke)

Seeds (round 1, IB1, first read only, adequate tile): pass = candidates scored >= 4, low = candidates <= 2,
ctl = matched controls (any score). Candidates scored 3 are not used.

Order of operations: the SEED is mapped (step-16 slide mm -> canvas -> step-52 per-piece field and transform) and
the neighbourhood is then defined on the H&E itself: every H&E nucleus whose centroid lies within R_MAX um of the
mapped point. The H&E is a SERIAL section (step 52) with ~15 um registration error in IB1: the nucleus at the mapped
point is not the HRS candidate, and the neighbourhood is the corresponding tissue on the next section.

Per seed, a (2 * (R_MAX + MARGIN)) um square window at level 0 (0.23 um/px) is segmented. Nuclei are kept if their
centroid is within R_MAX um of the mapped point; 50 / 75 / 100 um subsets are cut downstream from dist_um.
Windows overlap where seeds are close: a nucleus found in several windows (centroids within DEDUP_UM) keeps the
copy whose centroid is nearest its own window's centre, and gets one nucleus_uid.
Writes seeds.csv, nuclei.csv.gz (one row per unique nucleus), membership.csv.gz (nucleus_uid x seed within R_MAX),
windows/<seed>.npz (rgb, labels, x0, y0), qa/*.png, verdict.txt.
"""
import csv
import gzip
import importlib.util
import os
import sys
import time

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
from scipy.spatial import cKDTree

REPO = os.environ.get("P3_CODE", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
OUT0 = sys.argv[1]
SMOKE = len(sys.argv) > 2 and sys.argv[2] == "smoke"
OUT = OUT0 + ("_smoke" if SMOKE else "")
_argv = sys.argv[:]
sys.argv = [sys.argv[0], OUT, "none"]
_sp = importlib.util.spec_from_file_location("s58", os.path.join(REPO, "scripts", "58_hoptimus_tokens.py"))
s58 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(s58)
sys.argv = _argv
s52, DATA, write, fnum = s58.s52, s58.DATA, s58.write, s58.fnum
SAMP = "IB1"
R_MAX = float(os.environ.get("S59_RMAX", "100"))           # 150 -> run with OUT = output/59_he_nuclei_r150
MARGIN, DEDUP_UM = 15.0, 2.0
RADII = [R for R in (50, 75, 100, 150) if R <= R_MAX]
LOG = []


def say(s):
    print(s, flush=True); LOG.append(s)


def main():
    t0 = time.time()
    os.makedirs(os.path.join(OUT, "windows"), exist_ok=True); os.makedirs(os.path.join(OUT, "qa"), exist_ok=True)

    # --- seeds
    seeds = []
    for r in csv.DictReader(open(DATA + "/output/38_pathology_review/review_cells.csv")):
        if r["samp"] != SAMP or r["repeat_of"] or r["adequate"] != "yes":
            continue
        s = fnum(r["hrs_confidence"])
        g = ("pass" if s >= 4 else "low" if s <= 2 else None) if r["kind"] == "candidate" else "ctl"
        if g:
            seeds.append(dict(seed=r["cell_id"], group=g, score=s, depth0=fnum(r["depth0"])))
    if SMOKE:
        seeds = [x for x in seeds if x["group"] == "pass"][:2] + [x for x in seeds if x["group"] != "pass"][:2]
    say("seeds: " + ", ".join("%s %d" % (g, sum(x["group"] == g for x in seeds)) for g in ("pass", "low", "ctl")))
    want = {x["seed"] for x in seeds}

    # --- slide mm of seeds; mm -> canvas affine from step-29 source cells (as step 58)
    src = {}
    for r in csv.DictReader(gzip.open(DATA + "/output/29_bright_cells/source_cells.csv.gz", "rt")):
        if r["samp"] == SAMP:
            src[r["cell_id"]] = (float(r["X_px"]), float(r["Y_px"]))
    mm, J = {}, []
    for r in csv.DictReader(gzip.open(DATA + "/output/16_regions/cells_meta_all.csv.gz", "rt")):
        if r["samp"] != SAMP:
            continue
        xm, ym = float(r["x_slide_mm"]), float(r["y_slide_mm"])
        if r["cell_id"] in want:
            mm[r["cell_id"]] = (xm, ym)
        if r["cell_id"] in src:
            J.append((xm, ym, *src[r["cell_id"]]))
    J = np.array(J)
    A = np.linalg.lstsq(np.c_[J[:, :2], np.ones(len(J))], J[:, 2:], rcond=None)[0]
    res = float(np.median(np.hypot(*(np.c_[J[:, :2], np.ones(len(J))] @ A - J[:, 2:]).T)))
    assert res < 1, res
    seeds = [x for x in seeds if x["seed"] in mm]

    pt = {int(r["piece"]): s52.mat_load(r["C"]) for r in csv.DictReader(open(os.path.join(s52.OUT, "piece_transforms.csv"))) if r["samp"] == SAMP}
    fields, _ = s52.load_fields()
    plab = np.load(os.path.join(s52.OUT, "pieces_canvas_l6.npz"))[SAMP]
    P = np.c_[np.array([mm[x["seed"]] for x in seeds]), np.ones(len(seeds))] @ A
    k = plab[np.clip(P[:, 1].astype(int) // 64, 0, plab.shape[0] - 1), np.clip(P[:, 0].astype(int) // 64, 0, plab.shape[1] - 1)]
    Hs = np.full((len(seeds), 2), np.nan)
    for piece in np.unique(k):
        if int(piece) not in pt:
            continue
        m = k == piece; q = P[m].astype(np.float64)
        f = fields.get((SAMP, int(piece)))
        if f is not None:
            q = q + f(q * s52.UM / 1000) / s52.UM
        Hs[m] = (np.c_[q, np.ones(len(q))] @ np.linalg.inv(pt[int(piece)]).T)[:, :2]
    for x, h, pc in zip(seeds, Hs, k):
        x["piece"] = int(pc); x["he_x"] = round(h[0], 1) if np.isfinite(h[0]) else ""; x["he_y"] = round(h[1], 1) if np.isfinite(h[1]) else ""
    say("seeds mapped onto the H&E: %d of %d (mm -> canvas residual %.3f px)" % (np.isfinite(Hs[:, 0]).sum(), len(seeds), res))

    # --- segment
    from cellpose import models
    import torch
    model = models.CellposeModel(gpu=torch.cuda.is_available())
    say("cellpose gpu: %s" % torch.cuda.is_available())
    tf, zh, um0 = s52.open_he(SAMP); z0 = zh["0"]
    hw = int(round((R_MAX + MARGIN) / um0))
    nuc = []                                                       # all copies, before dedup
    for j, x in enumerate(seeds):
        if not np.isfinite(Hs[j, 0]):
            x["n_nuclei"] = ""; continue
        cx, cy = int(round(Hs[j, 0])), int(round(Hs[j, 1]))
        x0, y0 = max(cx - hw, 0), max(cy - hw, 0)
        x1, y1 = min(cx + hw, z0.shape[1]), min(cy + hw, z0.shape[0])
        rgb = np.asarray(z0[y0:y1, x0:x1])[..., :3].copy()
        L = np.asarray(model.eval(rgb, channel_axis=2)[0]).astype(np.uint32)
        np.savez_compressed(os.path.join(OUT, "windows", x["seed"] + ".npz"), rgb=rgb, labels=L, x0=x0, y0=y0)
        idx = np.arange(1, int(L.max()) + 1)
        nk = 0
        if len(idx):
            area = ndimage.sum(np.ones_like(L), L, idx)
            yy, xx = np.array(ndimage.center_of_mass(np.ones_like(L), L, idx)).T
            gx, gy = xx + x0, yy + y0
            d = np.hypot(gx - Hs[j, 0], gy - Hs[j, 1]) * um0
            dc = np.hypot(gx - (x0 + x1) / 2, gy - (y0 + y1) / 2) * um0
            for i in np.where(d <= R_MAX + DEDUP_UM)[0]:
                nuc.append((j, int(idx[i]), gx[i], gy[i], area[i] * um0 ** 2, dc[i]))
                nk += d[i] <= R_MAX
        x["n_nuclei"] = int(nk)
        x["window_clipped"] = (x1 - x0 < 2 * hw) or (y1 - y0 < 2 * hw)
        say("%-4s %s score %s: %d nuclei within %g um" % (x["group"], x["seed"], x["score"], nk, R_MAX))
    tf.close()

    # --- dedup across windows
    N = np.array([(a[2], a[3]) for a in nuc]); dcen = np.array([a[5] for a in nuc])
    order = np.argsort(dcen)                                       # most central copy claims first
    tree = cKDTree(N); uid = np.full(len(nuc), -1); nxt = 0
    for i in order:
        if uid[i] >= 0:
            continue
        for o in tree.query_ball_point(N[i], DEDUP_UM / um0):
            if uid[o] < 0 and nuc[o][0] != nuc[i][0]:
                uid[o] = nxt
        uid[i] = nxt; nxt += 1
    keep = {}
    for i in order:                                                # first (most central) copy per uid
        keep.setdefault(uid[i], i)
    nrows = []
    for u, i in sorted(keep.items()):
        j, lab, gx, gy, a, _ = nuc[i]
        nrows.append(dict(nucleus_uid="h%06d" % u, window_seed=seeds[j]["seed"], label=lab, x_l0=round(gx, 1), y_l0=round(gy, 1),
                          area_um2=round(a, 2), eq_diam_um=round(2 * np.sqrt(a / np.pi), 2)))
    U = np.array([(r["x_l0"], r["y_l0"]) for r in nrows])
    utree = cKDTree(U)
    mem = []
    for j, x in enumerate(seeds):
        if not np.isfinite(Hs[j, 0]):
            continue
        for i in utree.query_ball_point(Hs[j], R_MAX / um0):
            mem.append(dict(nucleus_uid=nrows[i]["nucleus_uid"], seed=x["seed"], group=x["group"],
                            dist_um=round(float(np.hypot(*(U[i] - Hs[j]))) * um0, 2)))
    write(os.path.join(OUT, "seeds.csv"), seeds)
    write(os.path.join(OUT, "nuclei.csv.gz"), nrows)
    write(os.path.join(OUT, "membership.csv.gz"), mem)
    say("unique nuclei %d (from %d copies); memberships %d" % (len(nrows), len(nuc), len(mem)))
    for g in ("pass", "low", "ctl"):
        for R in RADII:
            per = [sum(1 for m in mem if m["seed"] == x["seed"] and m["dist_um"] <= R) for x in seeds if x["group"] == g and x["he_x"] != ""]
            if per:
                say("%-4s within %3d um: median %d nuclei per seed (%.0f per mm^2)" % (g, R, np.median(per), np.median(per) / (np.pi * (R / 1000) ** 2)))
    area = np.array([r["area_um2"] for r in nrows])
    say("nucleus area um^2: median %.1f, IQR %.1f-%.1f" % (np.median(area), *np.percentile(area, (25, 75))))

    # --- QA (INTERNAL): outlines and 50 / 75 / 100 (/ 150) um circles, up to 3 pass + 3 reference seeds
    pick = [x for x in seeds if x["group"] == "pass" and x["he_x"] != ""][:3] + [x for x in seeds if x["group"] != "pass" and x["he_x"] != ""][:3]
    S = 520
    M = Image.new("RGB", (3 * (S + 8), 2 * (S + 22)), "white"); dr = ImageDraw.Draw(M)
    for t, x in enumerate(pick):
        d = np.load(os.path.join(OUT, "windows", x["seed"] + ".npz"))
        rgb, L = d["rgb"].copy(), d["labels"]
        edge = (L != np.roll(L, 1, 0)) | (L != np.roll(L, 1, 1))
        rgb[edge & (L > 0)] = (0, 230, 0)
        im = Image.fromarray(rgb); sc = S / max(im.size); im = im.resize((int(im.size[0] * sc), int(im.size[1] * sc)), Image.BILINEAR)
        d2 = ImageDraw.Draw(im)
        cx, cy = (float(x["he_x"]) - int(d["x0"])) * sc, (float(x["he_y"]) - int(d["y0"])) * sc
        for R in RADII:
            rr = R / um0 * sc; d2.ellipse([cx - rr, cy - rr, cx + rr, cy + rr], outline=(255, 255, 0), width=2)
        d2.ellipse([cx - 4, cy - 4, cx + 4, cy + 4], fill=(255, 0, 0))
        ox, oy = (t % 3) * (S + 8), (t // 3) * (S + 22)
        dr.text((ox + 2, oy + 4), "%s %s score %s (%s nuclei <= %g um)" % (x["group"], x["seed"], x["score"], x["n_nuclei"], R_MAX), fill="black")
        M.paste(im, (ox, oy + 20))
    M.save(os.path.join(OUT, "qa", "segmentation_examples.png"))
    # full-resolution 60 um insets at the mapped point, raw | outlined, to judge the segmentation itself
    w = int(round(30 / um0)); Z = 2
    Mi = Image.new("RGB", (2 * (2 * w * Z) + 8, len(pick) * (2 * w * Z + 20)), "white"); dr = ImageDraw.Draw(Mi)
    for t, x in enumerate(pick):
        d = np.load(os.path.join(OUT, "windows", x["seed"] + ".npz"))
        cx, cy = int(round(float(x["he_x"]))) - int(d["x0"]), int(round(float(x["he_y"]))) - int(d["y0"])
        raw = d["rgb"][max(cy - w, 0):cy + w, max(cx - w, 0):cx + w]; L = d["labels"][max(cy - w, 0):cy + w, max(cx - w, 0):cx + w]
        out = raw.copy(); edge = ((L != np.roll(L, 1, 0)) | (L != np.roll(L, 1, 1)) | (L != np.roll(L, -1, 0)) | (L != np.roll(L, -1, 1))) & (L > 0); out[edge] = (0, 255, 0)
        y = t * (2 * w * Z + 20)
        dr.text((2, y + 4), "%s %s (60 um, full resolution)" % (x["group"], x["seed"]), fill="black")
        for c, a in enumerate((raw, out)):
            Mi.paste(Image.fromarray(a).resize((a.shape[1] * Z, a.shape[0] * Z), Image.NEAREST), (c * (2 * w * Z + 8), y + 18))
    Mi.save(os.path.join(OUT, "qa", "segmentation_insets.png"))
    say("QA images are INTERNAL. Never to the reviewer.")
    say("done in %.0f s" % (time.time() - t0))
    open(os.path.join(OUT, "verdict.txt"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
