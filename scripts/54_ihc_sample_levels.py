"""Step 54: IHC marker levels per sample, and how consistent they are between tiles, pieces and blocks.

Step 53 showed the 2024 IHC slides cannot be placed on the CosMx map below ~1 mm, so this step asks only what each
slide says at sample level, and whether slides of one sample agree. Every IHC / ISH slide of the three 2024 cases
is used: excision_IB1 (IB1's case; blocks A1, A2), recurrence_RB1 (RB1's case; blocks A1, A3) and core_2024-01
(the needle core a month before the excision: a third time point, not a replicate).

STAGES (argv[2]); run from the data folder, OUT = output/54_ihc_sample_levels[_smoke]:
  pieces  (CPU) per slide, at level 6 (14.7 um/px): tissue mask (background from the slide's own glass), pen ink
          removed, the control tissue left of the vertical pen line dropped, pieces = connected components >= 10%
          of the largest and >= 1 mm^2. A grid of 400 um tiles over each piece (>= 90% inside it), up to
          TILES_PER_PIECE drawn at random. -> pieces.csv, tiles_plan.csv, qa/masks_<case>.png (check these)
  tiles   (GPU) per planned tile: level-0 RGB (0.23 um/px), colour deconvolution (rgb2hed), Cellpose (cpsam)
          objects; per object: area, hematoxylin and DAB in the object and in a 2 um ring (step 53's
          nucleus_table); objects touching the tile edge dropped. Per tile: tissue pixels and the DAB-stained area
          fraction at OD 0.05 / 0.10 / 0.20. -> tiles/<slide>.npz  (env S54_SHARD=i/n splits the slides)
  summary (CPU) per object the marker read (nuclear markers: the object; membrane / cytoplasmic markers: the
          stronger of object and ring), positive at OD 0.05 / 0.10 / 0.20; per tile positive fraction and DAB area
          fraction; per piece, slide, block and sample the mean over tiles with its between-tile SD; the
          variance split tile / piece / block where a marker was stained on two blocks. -> tile_levels.csv,
          piece_levels.csv, slide_levels.csv, consistency.csv, qa/gallery_<slide>.png (objects in DAB bands,
          for choosing each marker's threshold by eye)
  The report is R: scripts/54_summary_report.Rmd.

PHI: tissue pyramid pages only (series 0); never the macro / label page. Slides are named by case alias / block /
stain (e.g. IB1_A1_CD3), never by file name (file names carry the case accession).

    cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
    bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/54_submit.sh [smoke]
"""
import csv
import importlib.util
import os
import sys
import time

import cv2
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage

cv2.setNumThreads(1)
HERE = os.path.dirname(os.path.abspath(__file__))
OUT, STAGE = sys.argv[1], sys.argv[2]
SMOKE = len(sys.argv) > 3 and sys.argv[3] == "smoke"
_argv = sys.argv[:]
sys.argv = [sys.argv[0], OUT, "none"]                         # step 53 reads OUT / STAGE from argv at import
_sp = importlib.util.spec_from_file_location("s53", os.path.join(HERE, "53_ihc_pilot.py"))
s53 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(s53)
sys.argv = _argv
s51 = s53.s51

CASES = {"excision_IB1": "IB1", "recurrence_RB1": "RB1", "core_2024-01": "core"}
NUCLEAR = {"BCL6", "MUM1", "Ki67", "PAX5", "OCT2", "BOB1", "EBER"}
MESHWORK = {"CD21", "CD23"}                                    # follicular dendritic cell meshworks: area only
L_MASK = 6
TILE_UM = 400.0
TILES_PER_PIECE = 30
MIN_PIECE_MM2 = 1.0
TISSUE_OD_SLIDE = {"RB1_A3_EBER": 0.15}   # a faint smear on the glass joins its pieces at 0.08
MIN_TILE_TISSUE = 0.5           # summary: tiles under half tissue at level 0 are dropped
TISSUE_OD = 0.08                # tissue = summed OD above the slide's glass by this (0.15 lost fatty / faint tissue)
OD_THR = (0.05, 0.10, 0.20)
SEED = 54


def slides():
    """[(sid, case, block, stain, file)] for every IHC / ISH slide of the three 2024 cases."""
    out = []
    for r in csv.DictReader(open(s51.INV)):
        if r["alias"] in CASES and r["kind"] in ("IHC", "ISH") and "control" not in r["stain"]:
            stain = r["stain"].replace("-", "").replace(" ", "")
            out.append(("%s_%s_%s" % (CASES[r["alias"]], r["block"], stain), CASES[r["alias"]], r["block"], stain, r["file"]))
    out.sort()
    assert len({o[0] for o in out}) == len(out), "slide ids collide"
    return out


def open_scan(fn):
    import tifffile, zarr
    tf = tifffile.TiffFile(os.path.join(s51.SCANS, fn))
    n, d = tf.pages[0].tags["XResolution"].value
    return tf, zarr.open(tf.series[0].aszarr(), mode="r"), 1e4 * d / n          # series 0 = tissue pyramid only


def read_level(z, L):
    nlev = len([k for k in z.keys() if k.isdigit()])
    Lr = min(L, nlev - 1)
    rgb = np.asarray(z[str(Lr)])
    if Lr < L:
        f = 2 ** (L - Lr)
        rgb = cv2.resize(rgb[:rgb.shape[0] // f * f, :rgb.shape[1] // f * f], (rgb.shape[1] // f, rgb.shape[0] // f),
                         interpolation=cv2.INTER_AREA)
    return rgb


def od_sum(rgb):
    return -np.log(np.clip(rgb.astype(np.float32) / 255.0, 1e-3, 1)).sum(2)


# ------------------------------------------------------------------------------------------------ pieces
def piece_mask(rgb, um, tissue_od=None):
    """Label image of the case pieces, the tissue OD background, and the pen-line column (or -1)."""
    x = rgb.astype(np.int16)
    od = cv2.GaussianBlur(od_sum(rgb), (0, 0), 2)
    bg = float(np.percentile(od, 5))
    # black pen: dark AND colour-neutral (dense DAB is dark but brown: red well above blue); blue / green marker
    black = (x.max(2) < 110) & (x.max(2) - x.min(2) < 40)
    ink = black | ((x[..., 2] - x[..., 0] > 100) & (x[..., 2] > x[..., 1])) | ((x[..., 1] - x[..., 0] > 40) & (x[..., 1] >= x[..., 2]))
    # the vertical pen line on the IHC slides: black ink surviving a vertical opening 25% of the slide tall
    kh = max(5, int(0.25 * rgb.shape[0]))
    tall = cv2.morphologyEx(ndimage.binary_dilation(black, iterations=2).astype(np.uint8), cv2.MORPH_OPEN,
                            np.ones((kh, 1), np.uint8)) > 0
    line = -1
    if tall.any():
        tl, tn = ndimage.label(tall)
        tsz = np.bincount(tl.ravel()); tsz[0] = 0
        line = int(np.median(np.nonzero(tl == tsz.argmax())[1]))
    ink = ndimage.binary_dilation(ink, iterations=max(1, int(30 / um)))
    m = (od > bg + (tissue_od or TISSUE_OD)) & ~ink
    m = ndimage.binary_fill_holes(ndimage.binary_closing(ndimage.binary_opening(m, iterations=2), iterations=3))
    lab, n = ndimage.label(m)
    sz = np.bincount(lab.ravel()); sz[0] = 0
    cx = ndimage.center_of_mass(np.ones_like(lab), lab, np.arange(n + 1))
    keep = []
    for c in np.argsort(-sz):
        if c == 0 or sz[c] == 0:
            continue
        if line >= 0 and cx[c][1] < line:              # left of the pen line: control tissue
            continue
        keep.append(c)
    big = max([sz[c] for c in keep], default=0)
    keep = [c for c in keep if sz[c] >= 0.10 * big and sz[c] * (um / 1000) ** 2 >= MIN_PIECE_MM2]
    out = np.zeros(lab.shape, np.uint8)
    for j, c in enumerate(keep[:8]):
        out[lab == c] = j + 1
    return out, bg, line


def stage_pieces():
    os.makedirs(os.path.join(OUT, "qa"), exist_ok=True)
    rng = np.random.default_rng(SEED)
    prow, trow, sheets = [], [], {}
    todo = slides()
    if SMOKE:
        todo = [s for s in todo if s[0] in ("IB1_A1_CD3", "RB1_A3_CD3")]
    for sid, case, block, stain, fn in todo:
        tf, z, um0 = open_scan(fn)
        rgb = read_level(z, L_MASK)
        tf.close()
        um = um0 * 2 ** L_MASK
        lab, bg, line = piece_mask(rgb, um, TISSUE_OD_SLIDE.get(sid))
        tpx = TILE_UM / um
        for k in range(1, int(lab.max()) + 1):
            mk = lab == k
            area = float(mk.sum() * (um / 1000) ** 2)
            ys, xs = np.nonzero(mk)
            cand = []
            for gy in np.arange(ys.min(), ys.max() - tpx, tpx):
                for gx in np.arange(xs.min(), xs.max() - tpx, tpx):
                    sub = mk[int(gy):int(gy + tpx), int(gx):int(gx + tpx)]
                    if sub.size and sub.mean() >= 0.9:
                        cand.append((gx, gy))
            nt = 3 if SMOKE else TILES_PER_PIECE
            pick = rng.choice(len(cand), min(nt, len(cand)), replace=False) if cand else []
            for i in sorted(pick):
                gx, gy = cand[i]
                trow.append(dict(slide=sid, piece=k, x0_l0=int(round(gx * 2 ** L_MASK)), y0_l0=int(round(gy * 2 ** L_MASK)),
                                 size_l0=int(round(TILE_UM / um0))))
            prow.append(dict(slide=sid, case=case, block=block, stain=stain, piece=k, area_mm2=round(area, 2),
                             n_tiles_possible=len(cand), n_tiles=len(pick), bg_od=round(bg, 3), pen_line_col=line,
                             um0=round(um0, 4)))
        # QA: pieces coloured, pen line, sampled tiles
        vis = rgb.copy()
        cols = [(230, 60, 60), (60, 120, 230), (60, 180, 60), (200, 120, 0), (150, 60, 200), (0, 170, 170), (120, 120, 0), (200, 0, 120)]
        for k in range(1, int(lab.max()) + 1):
            vis[lab == k] = (0.5 * vis[lab == k] + 0.5 * np.array(cols[k - 1])).astype(np.uint8)
        im = Image.fromarray(vis); d = ImageDraw.Draw(im)
        if line >= 0:
            d.line([(line, 0), (line, vis.shape[0])], fill=(255, 0, 255), width=2)
        for t in trow:
            if t["slide"] == sid:
                x, y = t["x0_l0"] / 2 ** L_MASK, t["y0_l0"] / 2 ** L_MASK
                d.rectangle([x, y, x + tpx, y + tpx], outline=(0, 0, 0))
        im.thumbnail((700, 700))
        d = ImageDraw.Draw(im); d.rectangle([0, 0, 200, 14], fill=(255, 255, 255)); d.text((3, 2), sid, fill=(0, 0, 0))
        sheets.setdefault(case, []).append(im)
        print(sid, "pieces", int(lab.max()), "tiles", sum(t["slide"] == sid for t in trow), "pen line", line, flush=True)
    for case, ims in sheets.items():
        ncol = 4
        W, H = 700, max(i.size[1] for i in ims)
        S = Image.new("RGB", (ncol * (W + 6), ((len(ims) + ncol - 1) // ncol) * (H + 6)), "white")
        for j, im in enumerate(ims):
            S.paste(im, ((j % ncol) * (W + 6), (j // ncol) * (H + 6)))
        S.save(os.path.join(OUT, "qa", "masks_%s.png" % case))
    for name, rows in (("pieces", prow), ("tiles_plan", trow)):
        with open(os.path.join(OUT, name + ".csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)


# ------------------------------------------------------------------------------------------------ tiles
def stage_tiles():
    from cellpose import models
    from skimage.color import rgb2hed
    import torch
    os.makedirs(os.path.join(OUT, "tiles"), exist_ok=True)
    model = models.CellposeModel(gpu=torch.cuda.is_available())
    print("gpu", torch.cuda.is_available(), flush=True)
    plan = list(csv.DictReader(open(os.path.join(OUT, "tiles_plan.csv"))))
    pieces = {(r["slide"], int(r["piece"])): r for r in csv.DictReader(open(os.path.join(OUT, "pieces.csv")))}
    files = {s[0]: s[4] for s in slides()}
    sids = sorted({r["slide"] for r in plan})
    shard = os.environ.get("S54_SHARD")
    if shard:
        i, n = map(int, shard.split("/"))
        sids = sids[i::n]
    for sid in sids:
        dst = os.path.join(OUT, "tiles", sid + ".npz")
        if os.path.exists(dst):
            continue
        t0 = time.time()
        tf, z, um0 = open_scan(files[sid])
        z0 = z["0"]
        HH, WW = z0.shape[:2]
        nuc, tl = [], []
        rows = [r for r in plan if r["slide"] == sid]
        for ti, r in enumerate(rows):
            x0, y0, s = int(r["x0_l0"]), int(r["y0_l0"]), int(r["size_l0"])
            rgb = np.asarray(z0[y0:min(y0 + s, HH), x0:min(x0 + s, WW)])
            hed = rgb2hed(rgb).astype(np.float32)
            bg = float(pieces[(sid, int(r["piece"]))]["bg_od"])
            tissue = cv2.GaussianBlur(od_sum(rgb), (0, 0), 4) > bg + TISSUE_OD
            D = hed[..., 2]
            nt = int(tissue.sum())
            tl.append([ti, int(r["piece"]), x0, y0, nt, float(D[tissue].mean()) if nt else np.nan] +
                      [float((D[tissue] > t).mean()) if nt else np.nan for t in OD_THR])
            lab = np.asarray(model.eval(rgb, channel_axis=2)[0]).astype(np.int32)
            edge = np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])
            lab[np.isin(lab, edge[edge > 0])] = 0
            tab = s53.nucleus_table(lab, hed, um0)                    # x, y, area, h, dab_obj, dab_ring, (0)
            tab = tab[tab[:, 2] > 0]
            if len(tab):
                tab[:, 0] += x0; tab[:, 1] += y0; tab[:, 6] = ti
                nuc.append(tab)
            tl[-1].append(len(tab))
        tf.close()
        N = np.concatenate(nuc) if nuc else np.zeros((0, 7), np.float32)
        np.savez_compressed(dst, nuclei=N.astype(np.float32),
                            cols=np.array(["x_l0", "y_l0", "area_um2", "h_obj", "dab_obj", "dab_ring", "tile"]),
                            tiles=np.array(tl, np.float64),
                            tile_cols=np.array(["tile", "piece", "x0_l0", "y0_l0", "tissue_px", "dab_mean"] +
                                               ["dab_area_%.2f" % t for t in OD_THR] + ["n_objects"]), um0=um0)
        print("%s: %d tiles, %d objects, %.0f s" % (sid, len(rows), len(N), time.time() - t0), flush=True)


# ------------------------------------------------------------------------------------------------ summary
def marker_read(stain, N):
    return N[:, 4] if stain in NUCLEAR else np.maximum(N[:, 4], N[:, 5])


def stage_summary():
    meta = {s[0]: s for s in slides()}
    pieces = list(csv.DictReader(open(os.path.join(OUT, "pieces.csv"))))
    trows = []
    for sid in sorted({p["slide"] for p in pieces}):
        p = os.path.join(OUT, "tiles", sid + ".npz")
        if not os.path.exists(p):
            print("missing", sid); continue
        Z = np.load(p)
        N, T = Z["nuclei"], Z["tiles"]
        _, case, block, stain, _ = meta[sid]
        rd = marker_read(stain, N)
        for row in T:
            ti = int(row[0])
            side = (TILE_UM / float(Z["um0"])) ** 2
            if row[4] < MIN_TILE_TISSUE * side:
                continue
            sel = N[:, 6] == ti
            d = dict(slide=sid, case=case, block=block, stain=stain, piece=int(row[1]), tile=ti,
                     tissue_mm2=round(row[4] * (float(Z["um0"]) / 1000) ** 2, 4), n_objects=int(sel.sum()),
                     dab_mean=round(row[5], 4))
            for j, t in enumerate(OD_THR):
                d["dab_area_%.2f" % t] = round(row[6 + j], 4)
                d["pos_frac_%.2f" % t] = round(float((rd[sel] > t).mean()), 4) if sel.any() else ""
            d["objects_per_mm2"] = round(d["n_objects"] / d["tissue_mm2"], 1) if d["tissue_mm2"] > 0 else ""
            trows.append(d)
    keys = ["dab_area_%.2f" % t for t in OD_THR] + ["pos_frac_%.2f" % t for t in OD_THR] + ["objects_per_mm2"]
    with open(os.path.join(OUT, "tile_levels.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(trows[0])); w.writeheader(); w.writerows(trows)

    def agg(rows, by):
        out = {}
        for r in rows:
            out.setdefault(tuple(r[b] for b in by), []).append(r)
        res = []
        for k, rs in sorted(out.items()):
            d = dict(zip(by, k)); d["n_tiles"] = len(rs)
            for c in keys:
                v = np.array([float(r[c]) for r in rs if r[c] != ""])
                d[c] = round(float(v.mean()), 4) if len(v) else ""
                d[c + "_sd_tiles"] = round(float(v.std(ddof=1)), 4) if len(v) > 1 else ""
            res.append(d)
        return res
    for name, by in (("piece_levels", ["case", "block", "stain", "slide", "piece"]),
                     ("slide_levels", ["case", "block", "stain", "slide"])):
        rs = agg(trows, by)
        with open(os.path.join(OUT, name + ".csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, list(rs[0])); w.writeheader(); w.writerows(rs)
    # consistency: for each case x stain, variance of the tile values split into block / piece-within-block /
    # tile-within-piece (method of moments on the nested means; descriptive, n = 1 patient)
    crow = []
    for (case, stain) in sorted({(r["case"], r["stain"]) for r in trows}):
        rs = [r for r in trows if r["case"] == case and r["stain"] == stain]
        for c in keys:
            v = [(r["block"], r["piece"], float(r[c])) for r in rs if r[c] != ""]
            if len(v) < 4:
                continue
            arr = np.array([x[2] for x in v])
            pm = {}
            for b, p, x in v:
                pm.setdefault((b, p), []).append(x)
            bm = {}
            for b, p, x in v:
                bm.setdefault(b, []).append(x)
            within_piece = np.mean([np.var(x, ddof=1) for x in pm.values() if len(x) > 1]) if any(len(x) > 1 for x in pm.values()) else np.nan
            piece_means = {k: np.mean(x) for k, x in pm.items()}
            block_means = {b: np.mean(x) for b, x in bm.items()}
            between_piece = np.var([piece_means[k] - block_means[k[0]] for k in piece_means], ddof=0)
            between_block = np.var(list(block_means.values()), ddof=0) if len(block_means) > 1 else np.nan
            crow.append(dict(case=case, stain=stain, measure=c, n_blocks=len(block_means), n_pieces=len(pm), n_tiles=len(arr),
                             mean=round(float(arr.mean()), 4), sd_tiles_within_piece=round(float(np.sqrt(within_piece)), 4),
                             sd_pieces_within_block=round(float(np.sqrt(between_piece)), 4),
                             sd_blocks=round(float(np.sqrt(between_block)), 4) if np.isfinite(between_block) else "",
                             block_means=";".join("%s=%.4f" % (b, m) for b, m in sorted(block_means.items())),
                             piece_means=";".join("%s/%s=%.4f" % (k[0], k[1], m) for k, m in sorted(piece_means.items()))))
    with open(os.path.join(OUT, "consistency.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(crow[0])); w.writeheader(); w.writerows(crow)
    galleries(meta)


def galleries(meta, n=8, crop_um=40):
    """Per slide: objects drawn at random from DAB-read bands, to choose each marker's threshold by eye."""
    bands = [("<0.03", 0, 0.03), ("0.03-0.07", 0.03, 0.07), ("0.07-0.14", 0.07, 0.14), ("0.14-0.28", 0.14, 0.28), (">0.28", 0.28, 9)]
    os.makedirs(os.path.join(OUT, "qa"), exist_ok=True)
    rng = np.random.default_rng(SEED)
    for sid, (_, case, block, stain, fn) in meta.items():
        p = os.path.join(OUT, "tiles", sid + ".npz")
        if not os.path.exists(p):
            continue
        N = np.load(p)["nuclei"]
        rd = marker_read(stain, N)
        tf, z, um0 = open_scan(fn)
        z0 = z["0"]
        c = int(crop_um / um0)
        tiles = []
        for name, lo, hi in bands:
            idx = np.nonzero((rd >= lo) & (rd < hi))[0]
            pick = rng.choice(idx, min(n, len(idx)), replace=False) if len(idx) else []
            row = []
            for i in pick:
                x, y = int(N[i, 0]), int(N[i, 1])
                im = Image.fromarray(np.asarray(z0[max(y - c // 2, 0):y + c // 2, max(x - c // 2, 0):x + c // 2])).resize((140, 140))
                d = ImageDraw.Draw(im); d.line([(66, 70), (74, 70)], fill=(0, 255, 255)); d.line([(70, 66), (70, 74)], fill=(0, 255, 255))
                d.text((2, 2), "%.3f" % rd[i], fill=(0, 0, 0))
                row.append(im)
            tiles.append((name, len(idx), row))
        tf.close()
        S = Image.new("RGB", (110 + n * 144, len(bands) * 144 + 20), "white")
        d = ImageDraw.Draw(S); d.text((4, 4), "%s  (read: %s)" % (sid, "object DAB" if stain in NUCLEAR else "max(object, 2 um ring) DAB"), fill=(0, 0, 0))
        for r, (name, cnt, row) in enumerate(tiles):
            d.text((4, 24 + r * 144 + 60), "%s\n%.1f%%" % (name, 100 * cnt / max(len(rd), 1)), fill=(0, 0, 0))
            for j, im in enumerate(row):
                S.paste(im, (110 + j * 144, 20 + r * 144))
        S.save(os.path.join(OUT, "qa", "gallery_%s.png" % sid))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    dict(pieces=stage_pieces, tiles=stage_tiles, summary=stage_summary)[STAGE]()
