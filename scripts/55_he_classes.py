"""Step 55: HoVer-Net (PanNuke) nucleus classes on every available H&E, per sample, with consistency between tiles,
pieces, levels and blocks -- the H&E counterpart of step 54.

H&E slides: the two CosMx-section H&Es (cosmx_HE_IB1, cosmx_HE_RB1) and every 2024 H&E of the three cases
(excision_IB1 A1 L1 / L21, A2 L1 / L5 / L7; recurrence_RB1 A1 L1 / L12, A2 L1, A3 L1; core_2024-01 A1 L7).

STAGES (argv[2]); run from the data folder, OUT = output/55_he_classes[_smoke]:
  plan    (cellpose env, CPU) step 54's tissue pieces and 400 um tile sampling (30 per piece) on each H&E.
          -> pieces.csv, tiles_plan.csv (carries the scan file name: data folder only), qa/masks_<case>.png
  (hovernet: 55_hovernet_tiles.py inside the TIAToolbox container, GPU -> nuclei/<slide>.csv)
  summary (cellpose env, CPU) per tile: nuclei per mm^2 and the share of each PanNuke class (unclassified,
          neoplastic, inflammatory, connective, dead, epithelial), median nucleus area per class; per piece /
          slide / case means with between-tile SD; variance split tile / piece / slide within each case.
          -> tile_classes.csv, piece_classes.csv, slide_classes.csv, consistency.csv, qa/classes_<slide>.png
          (a 300 um crop per slide with nuclei outlined by class, for checking the calls by eye)

What the classes can mean here (ghule_neighborhoods validated them in breast tissue, not lymph node): PanNuke was
trained without lymphoma; "inflammatory" is small round lymphocyte-like nuclei, "neoplastic" large atypical
nuclei. In a lymph node with FL and cHL, neoplastic should take centroblasts / HRS-like cells and some histiocytes
and endothelium; it is NOT an HRS or lymphoma-cell count until checked against the IHC (step 54) and the crops.

PHI: tissue pyramid only. Slides named by case / block / level, never by file name.

    cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
    bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/55_submit.sh [smoke]
"""
import csv
import importlib.util
import os
import sys

import numpy as np
from PIL import Image, ImageDraw

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, STAGE = sys.argv[1], sys.argv[2]
SMOKE = len(sys.argv) > 3 and sys.argv[3] == "smoke"
_argv = sys.argv[:]
sys.argv = [sys.argv[0], OUT, "none"]
_sp = importlib.util.spec_from_file_location("s54", os.path.join(HERE, "54_ihc_sample_levels.py"))
s54 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(s54)
sys.argv = _argv
s51 = s54.s51

TYPES = {0: "unclassified", 1: "neoplastic", 2: "inflammatory", 3: "connective", 4: "dead", 5: "epithelial"}
TILES_PER_PIECE = 30
SEED = 55


def slides():
    """[(sid, case, block, level, file)] for every H&E of the three 2024 cases plus the CosMx-section H&Es."""
    out = []
    for r in csv.DictReader(open(s51.INV)):
        if r["stain"] != "H&E":
            continue
        if r["alias"] == "cosmx_HE":
            out.append(("cosmx_HE_%s" % r["cosmx_sample"], r["cosmx_sample"] + "_cosmx", "", "", r["file"]))
        elif r["alias"] in s54.CASES:
            c = s54.CASES[r["alias"]]
            out.append(("%s_%s_HE_L%s" % (c, r["block"], r["level"]), c, r["block"], r["level"], r["file"]))
    out.sort()
    assert len({o[0] for o in out}) == len(out), "slide ids collide"
    return out


def stage_plan():
    os.makedirs(os.path.join(OUT, "qa"), exist_ok=True)
    rng = np.random.default_rng(SEED)
    prow, trow, sheets = [], [], {}
    todo = slides()
    if SMOKE:
        todo = [s for s in todo if s[0] in ("cosmx_HE_IB1", "RB1_A3_HE_L1")]
    for sid, case, block, level, fn in todo:
        tf, z, um0 = s54.open_scan(fn)
        rgb = s54.read_level(z, s54.L_MASK)
        tf.close()
        um = um0 * 2 ** s54.L_MASK
        lab, bg, line = s54.piece_mask(rgb, um)
        tpx = s54.TILE_UM / um
        nt = 2 if SMOKE else TILES_PER_PIECE
        for k in range(1, int(lab.max()) + 1):
            mk = lab == k
            ys, xs = np.nonzero(mk)
            cand = [(gx, gy) for gy in np.arange(ys.min(), ys.max() - tpx, tpx) for gx in np.arange(xs.min(), xs.max() - tpx, tpx)
                    if mk[int(gy):int(gy + tpx), int(gx):int(gx + tpx)].size and mk[int(gy):int(gy + tpx), int(gx):int(gx + tpx)].mean() >= 0.9]
            pick = sorted(rng.choice(len(cand), min(nt, len(cand)), replace=False)) if cand else []
            for i in pick:
                gx, gy = cand[i]
                trow.append(dict(slide=sid, file=fn, piece=k, tile=len([t for t in trow if t["slide"] == sid]),
                                 x0_l0=int(round(gx * 2 ** s54.L_MASK)), y0_l0=int(round(gy * 2 ** s54.L_MASK)),
                                 size_l0=int(round(s54.TILE_UM / um0)), um0=round(um0, 5)))
            prow.append(dict(slide=sid, case=case, block=block, level=level, piece=k, area_mm2=round(float(mk.sum() * (um / 1000) ** 2), 2),
                             n_tiles_possible=len(cand), n_tiles=len(pick), pen_line_col=line))
        vis = rgb.copy()
        cols = [(230, 60, 60), (60, 120, 230), (60, 180, 60), (200, 120, 0), (150, 60, 200), (0, 170, 170), (120, 120, 0), (200, 0, 120)]
        for k in range(1, int(lab.max()) + 1):
            vis[lab == k] = (0.5 * vis[lab == k] + 0.5 * np.array(cols[k - 1])).astype(np.uint8)
        im = Image.fromarray(vis); d = ImageDraw.Draw(im)
        for t in trow:
            if t["slide"] == sid:
                x, y = t["x0_l0"] / 2 ** s54.L_MASK, t["y0_l0"] / 2 ** s54.L_MASK
                d.rectangle([x, y, x + tpx, y + tpx], outline=(0, 0, 0))
        im.thumbnail((700, 700)); d = ImageDraw.Draw(im)
        d.rectangle([0, 0, 200, 14], fill=(255, 255, 255)); d.text((3, 2), sid, fill=(0, 0, 0))
        sheets.setdefault(case, []).append(im)
        print(sid, "pieces", int(lab.max()), "tiles", sum(t["slide"] == sid for t in trow), flush=True)
    ims = [i for v in sheets.values() for i in v]
    ncol = 4
    H = max(i.size[1] for i in ims)
    S = Image.new("RGB", (ncol * 706, ((len(ims) + ncol - 1) // ncol) * (H + 6)), "white")
    for j, im in enumerate(ims):
        S.paste(im, ((j % ncol) * 706, (j // ncol) * (H + 6)))
    S.save(os.path.join(OUT, "qa", "masks_HE.png"))
    for name, rows in (("pieces", prow), ("tiles_plan", trow)):
        with open(os.path.join(OUT, name + ".csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)


def stage_summary():
    meta = {s[0]: s for s in slides()}
    plan = list(csv.DictReader(open(os.path.join(OUT, "tiles_plan.csv"))))
    trows = []
    for sid in sorted({r["slide"] for r in plan}):
        p = os.path.join(OUT, "nuclei", sid + ".csv")
        if not os.path.exists(p):
            print("missing", sid); continue
        N = np.loadtxt(p, delimiter=",", skiprows=1, ndmin=2)
        _, case, block, level, _ = meta[sid]
        for r in (r for r in plan if r["slide"] == sid):
            ti = int(r["tile"])
            sel = N[:, 0] == ti if len(N) else np.zeros(0, bool)
            n = int(sel.sum())
            area_mm2 = (s54.TILE_UM / 1000) ** 2
            d = dict(slide=sid, case=case, block=block, level=level, piece=int(r["piece"]), tile=ti, n_nuclei=n,
                     nuclei_per_mm2=round(n / area_mm2, 1))
            for k, name in TYPES.items():
                d["share_" + name] = round(float((N[sel, 3] == k).mean()), 4) if n else ""
            for k in (1, 2):
                a = N[sel & (N[:, 3] == k), 5] if n else []
                d["median_area_" + TYPES[k]] = round(float(np.median(a)), 1) if len(a) else ""
            trows.append(d)
    keys = ["nuclei_per_mm2"] + ["share_" + t for t in TYPES.values()]
    with open(os.path.join(OUT, "tile_classes.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(trows[0])); w.writeheader(); w.writerows(trows)

    def agg(by):
        g = {}
        for r in trows:
            g.setdefault(tuple(r[b] for b in by), []).append(r)
        res = []
        for k, rs in sorted(g.items()):
            d = dict(zip(by, k)); d["n_tiles"] = len(rs)
            for c in keys + ["median_area_neoplastic", "median_area_inflammatory"]:
                v = np.array([float(r[c]) for r in rs if r[c] != ""])
                d[c] = round(float(v.mean()), 4) if len(v) else ""
                d[c + "_sd_tiles"] = round(float(v.std(ddof=1)), 4) if len(v) > 1 else ""
            res.append(d)
        return res
    for name, by in (("piece_classes", ["case", "slide", "piece"]), ("slide_classes", ["case", "block", "level", "slide"])):
        rs = agg(by)
        with open(os.path.join(OUT, name + ".csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, list(rs[0])); w.writeheader(); w.writerows(rs)
    crow = []
    for case in sorted({r["case"] for r in trows}):
        rs = [r for r in trows if r["case"] == case]
        for c in keys:
            v = [(r["slide"], r["piece"], float(r[c])) for r in rs if r[c] != ""]
            pm, sm = {}, {}
            for s_, p_, x in v:
                pm.setdefault((s_, p_), []).append(x); sm.setdefault(s_, []).append(x)
            wp = [np.var(x, ddof=1) for x in pm.values() if len(x) > 1]
            pmean = {k: np.mean(x) for k, x in pm.items()}
            smean = {k: np.mean(x) for k, x in sm.items()}
            crow.append(dict(case=case, measure=c, n_slides=len(sm), n_pieces=len(pm), n_tiles=len(v),
                             mean=round(float(np.mean([x[2] for x in v])), 4),
                             sd_tiles_within_piece=round(float(np.sqrt(np.mean(wp))), 4) if wp else "",
                             sd_pieces_within_slide=round(float(np.sqrt(np.var([pmean[k] - smean[k[0]] for k in pmean]))), 4),
                             sd_slides=round(float(np.std(list(smean.values()))), 4) if len(smean) > 1 else "",
                             slide_means=";".join("%s=%.4f" % (k, m) for k, m in sorted(smean.items()))))
    with open(os.path.join(OUT, "consistency.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(crow[0])); w.writeheader(); w.writerows(crow)
    crops(meta, plan)


def crops(meta, plan, crop_um=300):
    """Per slide, the centre of its first tile: H&E with each nucleus ringed by PanNuke class."""
    os.makedirs(os.path.join(OUT, "qa"), exist_ok=True)
    COL = {0: (150, 150, 150), 1: (230, 30, 30), 2: (0, 190, 0), 3: (0, 110, 255), 4: (40, 40, 40), 5: (255, 160, 0)}
    for sid, (_, case, block, level, fn) in meta.items():
        p = os.path.join(OUT, "nuclei", sid + ".csv")
        rows = [r for r in plan if r["slide"] == sid]
        if not os.path.exists(p) or not rows:
            continue
        N = np.loadtxt(p, delimiter=",", skiprows=1, ndmin=2)
        r = rows[len(rows) // 2]
        um0 = float(r["um0"]); c = int(crop_um / um0)
        x0 = int(r["x0_l0"]) + (int(r["size_l0"]) - c) // 2; y0 = int(r["y0_l0"]) + (int(r["size_l0"]) - c) // 2
        tf, z, _ = s54.open_scan(fn)
        a = np.asarray(z["0"][y0:y0 + c, x0:x0 + c])
        tf.close()
        sc = 1000 / c
        im = Image.fromarray(a).resize((1000, 1000)); d = ImageDraw.Draw(im)
        sel = (N[:, 0] == int(r["tile"])) & (N[:, 1] >= x0) & (N[:, 1] < x0 + c) & (N[:, 2] >= y0) & (N[:, 2] < y0 + c)
        for row in N[sel]:
            u, v = (row[1] - x0) * sc, (row[2] - y0) * sc
            d.ellipse([u - 5, v - 5, u + 5, v + 5], outline=COL[int(row[3])], width=2)
        leg = Image.new("RGB", (1000, 30), "white"); dl = ImageDraw.Draw(leg)
        for i, (k, nm) in enumerate(TYPES.items()):
            dl.ellipse([8 + i * 165, 9, 20 + i * 165, 21], outline=COL[k], width=3)
            dl.text((26 + i * 165, 9), "%s (%d)" % (nm, int((N[sel, 3] == k).sum())), fill="black")
        full = Image.new("RGB", (1000, 1050), "white"); full.paste(im, (0, 0)); full.paste(leg, (0, 1000))
        ImageDraw.Draw(full).text((4, 1034), "%s  300 um crop" % sid, fill="black")
        full.save(os.path.join(OUT, "qa", "classes_%s.png" % sid))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    dict(plan=stage_plan, summary=stage_summary)[STAGE]()
