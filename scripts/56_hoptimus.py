"""Step 56: H-optimus-0 patch embeddings of the H&Es, and what they tell about CosMx at region level.

Two patch sets, 112 um patches at 0.5 um/px (224 px, the model's input), cut axis-aligned from the NDPI level 0
(0.23 um/px) and shrunk:
  dense_IB1, dense_RB1  the CosMx-section H&Es, 4 x 4 patches per CosMx FOV (128 um apart, so 16 per FOV and the
                        FOV grid tiles the imaged area). Each centre p on the CosMx canvas goes to the H&E through
                        step 52's per-piece affine C and displacement field d: h = C^-1 (p + d(p)) (~5 um RB1,
                        ~15 um IB1). These sections are SERIAL to the CosMx section (step 52): a patch shows the
                        neighbouring section's tissue at that place, so the link to CosMx is region-level only.
  <slide>               every H&E of step 55 (the 2024 slides and the CosMx-section H&Es again), 3 x 3 patches
                        per step-55 tile (centres -128 / 0 / +128 um from the tile centre): for the batch check.

STAGES (argv[2]); run from the data folder, OUT = output/56_hoptimus[_smoke]:
  patches (cellpose env, CPU) -> $SCRATCH/<set>.u8 (uint8 patch x 224 x 224 x 3), OUT/patches/<set>.csv (row i =
          patch i: centre on the canvas and in the scan, FOV, piece, tissue fraction)
  (embed: 56_hoptimus_embed.py in the PyTorch container, GPU -> OUT/embed/<set>.f32 (patch x 1536 float32),
          <set>_stats.f32 (mean R, G, B, hematoxylin OD, eosin OD))
  analyse (cellpose env, CPU) -> see 56_hoptimus_analyse.py
PHI: tissue pyramid only (series 0). Slides named by alias, never by file name.

    cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
    bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/56_submit.sh [smoke]
"""
import csv
import importlib.util
import os
import sys
import time

import cv2
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, STAGE = sys.argv[1], sys.argv[2]
SMOKE = len(sys.argv) > 3 and sys.argv[3] == "smoke"
_argv = sys.argv[:]
sys.argv = [sys.argv[0], OUT, "none"]
_sp = importlib.util.spec_from_file_location("s54", os.path.join(HERE, "54_ihc_sample_levels.py"))
s54 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(s54)
sys.argv = _argv
s52 = s54.s53.s52
s52.OUT = s52.DATA + "/output/52_he_fine_registration"
SCRATCH = "/gpfs2/scratch/jrboyd/P3_CosMx_v2/56_patches" + ("_smoke" if SMOKE else "")
PATCH_UM, PX = 112.0, 224
GRID = 4                                       # patches per FOV side (dense sets)
TILE_OFF_UM = (-128.0, 0.0, 128.0)             # patch centres within a step-55 tile


def od_tissue(rgb):
    """Fraction of a patch's pixels carrying stain (summed OD > 0.25), the step-55 crop rule, roughly."""
    od = -np.log(np.clip(rgb.astype(np.float32) / 255.0, 1e-3, 1)).sum(2)
    return float((od > 0.25).mean())


def cut(region, rx0, ry0, hx, hy, side):
    """Square of `side` px centred at scan (hx, hy) from `region` (whose origin is scan (rx0, ry0)), resized to PX."""
    x0, y0 = int(round(hx - side / 2)) - rx0, int(round(hy - side / 2)) - ry0
    if x0 < 0 or y0 < 0 or y0 + side > region.shape[0] or x0 + side > region.shape[1]:
        return None
    return cv2.resize(region[y0:y0 + side, x0:x0 + side], (PX, PX), interpolation=cv2.INTER_AREA)


class Writer:
    def __init__(self, name, cols):
        self.f = open(os.path.join(SCRATCH, name + ".u8.tmp"), "wb")
        self.rows, self.cols, self.name = [], cols, name

    def add(self, img, row):
        self.f.write(np.ascontiguousarray(img, np.uint8).tobytes()); self.rows.append(row)

    def close(self):
        self.f.close()
        os.replace(os.path.join(SCRATCH, self.name + ".u8.tmp"), os.path.join(SCRATCH, self.name + ".u8"))
        with open(os.path.join(OUT, "patches", self.name + ".csv"), "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(self.cols); w.writerows(self.rows)
        print("%s: %d patches" % (self.name, len(self.rows)), flush=True)


def dense(samp):
    pt = {(r["samp"], int(r["piece"])): s52.mat_load(r["C"]) for r in csv.DictReader(open(os.path.join(s52.OUT, "piece_transforms.csv")))}
    fields, _ = s52.load_fields()
    lab = np.load(os.path.join(s52.OUT, "pieces_canvas_l6.npz"))[samp]
    fovs = [(int(r["fov"]), int(float(r["x0"])), int(float(r["y0"]))) for r in csv.DictReader(open(s52.FOV_LIST)) if r["samp"] == samp]
    if SMOKE:
        fovs = fovs[len(fovs) // 2:len(fovs) // 2 + 3]
    tf, z, um0 = s52.open_he(samp)
    z0 = z["0"]; HH, WW = z0.shape[:2]
    side = int(round(PATCH_UM / um0))
    W = Writer("dense_" + samp, ["idx", "samp", "fov", "piece", "cx", "cy", "hx", "hy", "tissue_frac"])
    step = s52.FOV_PX / GRID
    t0 = time.time()
    for fov, x0, y0 in fovs:
        P = np.array([[x0 + (i + 0.5) * step, y0 + (j + 0.5) * step] for j in range(GRID) for i in range(GRID)])
        ks = [int(lab[min(int(p[1]) // 64, lab.shape[0] - 1), min(int(p[0]) // 64, lab.shape[1] - 1)]) for p in P]
        Hs = []
        for p, k in zip(P, ks):
            if (samp, k) not in pt:
                Hs.append(None); continue
            C = pt[(samp, k)]; f = fields.get((samp, k))
            q = p + (f(p[None] * s52.UM / 1000)[0] / s52.UM if f is not None else 0)
            Hs.append((np.linalg.inv(C) @ np.r_[q, 1])[:2])
        hv = np.array([h for h in Hs if h is not None])
        if not len(hv):
            continue
        rx0, ry0 = int(max(hv[:, 0].min() - side, 0)), int(max(hv[:, 1].min() - side, 0))
        rx1, ry1 = int(min(hv[:, 0].max() + side, WW)), int(min(hv[:, 1].max() + side, HH))
        region = np.asarray(z0[ry0:ry1, rx0:rx1])
        for p, k, h in zip(P, ks, Hs):
            if h is None:
                continue
            img = cut(region, rx0, ry0, h[0], h[1], side)
            if img is None:
                continue
            W.add(img, [len(W.rows), samp, fov, k, round(p[0], 1), round(p[1], 1), round(h[0], 1), round(h[1], 1), round(od_tissue(img), 3)])
    tf.close(); W.close()
    print("dense %s: %.0f s" % (samp, time.time() - t0), flush=True)


def tiles():
    plan = list(csv.DictReader(open(os.path.join(s52.DATA, "output", "55_he_classes", "tiles_plan.csv"))))
    for sid in sorted({r["slide"] for r in plan}):
        rows = [r for r in plan if r["slide"] == sid]
        if SMOKE:
            if sid not in ("IB1_A1_HE_L21", "cosmx_HE_IB1"):
                continue
            rows = rows[:3]
        tf, z, um0 = s54.open_scan(rows[0]["file"])
        z0 = z["0"]
        side = int(round(PATCH_UM / um0))
        W = Writer(sid, ["idx", "slide", "piece", "tile", "dx_um", "dy_um", "hx", "hy", "tissue_frac"])
        for r in rows:
            x0, y0, s = int(r["x0_l0"]), int(r["y0_l0"]), int(r["size_l0"])
            m = side
            region = np.asarray(z0[max(y0 - m, 0):y0 + s + m, max(x0 - m, 0):x0 + s + m])
            rx0, ry0 = max(x0 - m, 0), max(y0 - m, 0)
            cx, cy = x0 + s / 2, y0 + s / 2
            for dy in TILE_OFF_UM:
                for dx in TILE_OFF_UM:
                    hx, hy = cx + dx / um0, cy + dy / um0
                    img = cut(region, rx0, ry0, hx, hy, side)
                    if img is not None:
                        W.add(img, [len(W.rows), sid, r["piece"], r["tile"], dx, dy, round(hx, 1), round(hy, 1), round(od_tissue(img), 3)])
        tf.close(); W.close()


def stage_patches():
    os.makedirs(SCRATCH, exist_ok=True)
    os.makedirs(os.path.join(OUT, "patches"), exist_ok=True)
    which = os.environ.get("S56_PART", "all")
    if which in ("all", "dense"):
        for samp in ("IB1", "RB1"):
            dense(samp)
    if which in ("all", "tiles"):
        tiles()


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    dict(patches=stage_patches)[STAGE]()
