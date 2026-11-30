"""Step 41, part 1: image features of each review tile, for predicting adequacy.

Reads the tiles the reader actually saw (pathology_review_app/output/full/tiles/<cell>/<channel>.jpg,
8-bit, per-slide display range fixed by build/02_render_tiles.py, 150 um = 1247 px windows centred
on the cell) and writes one row per cell to output/41_adequacy/tile_features.csv.

Features are measured in DISPLAY space on purpose: adequacy is a judgement about what was on
screen. They are deployable before review because the renderer can cut the same tile for any cell.
Only numpy is used (no scipy/skimage in the cosmx-img env): the Laplacian is a 5-point stencil.

    cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
    ~/miniforge3/envs/cosmx-img/bin/python ~/repos/.../scripts/41_tile_features.py   (light: ~200 cells)
"""
import csv
import os
import sys

import numpy as np
import pyvips

TILES = "pathology_review_app/output/full/tiles"
OUT = "output/41_adequacy"
UM_PER_PX = 0.120280945
R_CELL = int(round(10 / UM_PER_PX))     # 10 um radius: the cell under the crosshair
BOX = int(round(40 / UM_PER_PX))        # 40 um box: the cell and its immediate neighbours
CHANNELS = ["DNA", "CD45", "Membrane", "PanCK"]


def load(path):
    im = pyvips.Image.new_from_file(path, access="sequential")
    a = np.ndarray(buffer=im.write_to_memory(), dtype=np.uint8, shape=[im.height, im.width, im.bands])
    return a[:, :, 0].astype(np.float64)


def lap_var(a):
    lap = 4 * a[1:-1, 1:-1] - a[:-2, 1:-1] - a[2:, 1:-1] - a[1:-1, :-2] - a[1:-1, 2:]
    return float(lap.var())


def feats(a, prefix):
    h, w = a.shape
    cy, cx = h // 2, w // 2
    yy, xx = np.ogrid[:h, :w]
    disk = (yy - cy) ** 2 + (xx - cx) ** 2 <= R_CELL ** 2
    b = a[cy - BOX // 2: cy + BOX // 2, cx - BOX // 2: cx + BOX // 2]
    v = a.var()
    return {
        f"{prefix}_mean": a.mean(),
        f"{prefix}_centre_mean": a[disk].mean(),
        f"{prefix}_centre_p90": np.percentile(a[disk], 90),
        f"{prefix}_centre_rel": a[disk].mean() / max(a.mean(), 1e-6),
        f"{prefix}_sat": float((a >= 250).mean()),
        f"{prefix}_dark": float((a <= 5).mean()),
        f"{prefix}_sharp": lap_var(a),
        f"{prefix}_sharp_norm": lap_var(a) / max(v, 1e-6),          # focus, independent of brightness
        f"{prefix}_box_sharp_norm": lap_var(b) / max(b.var(), 1e-6),
        f"{prefix}_box_contrast": b.std() / max(b.mean(), 1e-6),
    }


def main():
    os.makedirs(OUT, exist_ok=True)
    cells = sorted(os.listdir(TILES))
    rows = []
    for c in cells:
        row = {"cell_id": c}
        for ch in CHANNELS:
            p = os.path.join(TILES, c, f"{ch}.jpg")
            if os.path.exists(p):
                row.update(feats(load(p), ch))
        rows.append(row)
    keys = ["cell_id"] + sorted({k for r in rows for k in r if k != "cell_id"})
    with open(os.path.join(OUT, "tile_features.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=keys)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{r[k]:.6g}" if isinstance(r.get(k), float) else r.get(k, "")) for k in keys})
    print(f"wrote {len(rows)} cells x {len(keys) - 1} features to {OUT}/tile_features.csv")


if __name__ == "__main__":
    sys.exit(main())
