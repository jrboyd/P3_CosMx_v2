"""Step 59 (H&E-first), patches: one nucleus-centred H-optimus-0 input per segmented H&E nucleus. Cellpose env, CPU.

    python 59_he_patches.py <NUC> <SCRATCH> [smoke]
        NUC = output/59_he_nuclei (from 59_he_segment.py); smoke: nuclei of 2 seeds per group only

Per nucleus: a 112 um square centred on its centroid, cut from the NDPI level 0 (0.23 um/px, tissue pyramid only)
and shrunk to 224 px (0.5 um/px, the model's input) with INTER_AREA, as step 56. In the model's 16 x 16 token grid
the centroid sits at the corner of tokens (7, 7)-(8, 8); 59_he_embed.py averages those four (a 14 um square).
Per nucleus, from its Cellpose mask in its window: mean hematoxylin and eosin OD (step 58's Ruifrok vectors).
Writes <SCRATCH>/he_nuclei[_smoke].u8 (n x 224 x 224 x 3) and <NUC>/patch_index[_smoke].csv (row i = patch i:
nucleus_uid, H_od, E_od).
"""
import csv
import gzip
import importlib.util
import os
import sys
import time

import cv2
import numpy as np
from scipy import ndimage

REPO = os.environ.get("P3_REPO", "/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2")
NUC, SCR = sys.argv[1], sys.argv[2]
SMOKE = len(sys.argv) > 3 and sys.argv[3] == "smoke"
TAG = "_smoke" if SMOKE else ""
_argv = sys.argv[:]
sys.argv = [sys.argv[0], NUC, "none"]
_sp = importlib.util.spec_from_file_location("s58", os.path.join(REPO, "scripts", "58_hoptimus_tokens.py"))
s58 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(s58)
sys.argv = _argv
s52, write = s58.s52, s58.write
PX, PATCH_UM = 224, 112.0


def main():
    t0 = time.time()
    os.makedirs(SCR, exist_ok=True)
    seeds = list(csv.DictReader(open(os.path.join(NUC, "seeds.csv"))))
    nuc = list(csv.DictReader(gzip.open(os.path.join(NUC, "nuclei.csv.gz"), "rt")))
    if SMOKE:
        keep = set()
        for g in ("pass", "low", "ctl"):
            keep |= set([x["seed"] for x in seeds if x["group"] == g][:2])
        nuc = [r for r in nuc if r["window_seed"] in keep]
    by_win = {}
    for i, r in enumerate(nuc):
        by_win.setdefault(r["window_seed"], []).append(i)
    print("nuclei %d in %d windows%s" % (len(nuc), len(by_win), " (SMOKE)" if SMOKE else ""), flush=True)

    tf, zh, um0 = s52.open_he("IB1"); z0 = zh["0"]
    side = int(round(PATCH_UM / um0)); half = side // 2
    path = os.path.join(SCR, "he_nuclei%s.u8" % TAG)
    U8 = np.memmap(path + ".tmp", np.uint8, "w+", shape=(len(nuc), PX, PX, 3))
    hod = np.full(len(nuc), np.nan); eod = np.full(len(nuc), np.nan)
    RI = s58.RUIF_INV.astype(np.float32)
    for w, (seed, rows) in enumerate(by_win.items()):
        xy = np.array([(float(nuc[i]["x_l0"]), float(nuc[i]["y_l0"])) for i in rows])
        rx0 = max(int(xy[:, 0].min()) - half - 2, 0); ry0 = max(int(xy[:, 1].min()) - half - 2, 0)
        rx1 = min(int(xy[:, 0].max()) + half + 3, z0.shape[1]); ry1 = min(int(xy[:, 1].max()) + half + 3, z0.shape[0])
        reg = np.asarray(z0[ry0:ry1, rx0:rx1])[..., :3]
        for i, (x, y) in zip(rows, xy):
            x0, y0 = int(round(x)) - half - rx0, int(round(y)) - half - ry0
            crop = np.full((side, side, 3), 255, np.uint8)               # glass beyond the scan edge
            sx0, sy0 = max(x0, 0), max(y0, 0); sx1, sy1 = min(x0 + side, reg.shape[1]), min(y0 + side, reg.shape[0])
            crop[sy0 - y0:sy1 - y0, sx0 - x0:sx1 - x0] = reg[sy0:sy1, sx0:sx1]
            U8[i] = cv2.resize(crop, (PX, PX), interpolation=cv2.INTER_AREA)
        # stain of each nucleus mask in its window
        d = np.load(os.path.join(NUC, "windows", seed + ".npz"))
        od = -np.log10(np.clip(d["rgb"].astype(np.float32), 1, 255) / 255) @ RI
        labs = np.array([int(nuc[i]["label"]) for i in rows])
        hod[rows] = ndimage.mean(od[..., 0], d["labels"], labs); eod[rows] = ndimage.mean(od[..., 1], d["labels"], labs)
        if w % 20 == 0:
            print("window %d / %d (%.0f s)" % (w + 1, len(by_win), time.time() - t0), flush=True)
    tf.close()
    U8.flush(); del U8
    os.replace(path + ".tmp", path)
    write(os.path.join(NUC, "patch_index%s.csv" % TAG),
          [dict(row=i, nucleus_uid=r["nucleus_uid"], H_od=round(hod[i], 4), E_od=round(eod[i], 4)) for i, r in enumerate(nuc)])
    print("done: %d patches -> %s in %.0f s" % (len(nuc), path, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
