"""Step 55, inference: HoVer-Net (TIAToolbox, hovernet_fast-pannuke) on the planned H&E tiles. Runs INSIDE the
TIAToolbox container (it has torch + tiatoolbox, not this project's other helpers), so it is standalone.

Reads OUT/tiles_plan.csv (from 55_he_classes.py plan): slide, file, piece, tile, x0_l0, y0_l0, size_l0, um0.
Per tile: the tile plus a 24 um margin at level 0 (OpenSlide via TIAToolbox's WSIReader: the tissue pyramid,
never the macro / label image), resampled from um0 to 0.25 um/px (PanNuke 40x), 256-in / 164-out windows, the
model's own postproc on the tile; a nucleus is kept if its centroid falls inside the tile proper (no double count
between abutting tiles). Writes OUT/nuclei/<slide>.csv: tile, x_l0, y_l0, type (PanNuke 0-5), type_prob, area_um2.
Resumable per slide. PanNuke types: 0 unclassified, 1 neoplastic, 2 inflammatory, 3 connective, 4 dead,
5 non-neoplastic epithelial. Weights CC BY-NC-SA 4.0 (PanNuke): non-commercial.

    tia_py 55_hovernet_tiles.py <OUT> [--shard=i/n] [--norm]       (see scripts/sbatch/55_submit.sh)

--norm: Macenko stain normalisation of every tile (TIAToolbox) to one reference before inference, so slides from
different stain batches are classified in one colour space. Reference = a mosaic of REF_TILES tiles from each
CosMx-section H&E (the plan's cosmx_HE_IB1 / cosmx_HE_RB1 rows), centre 1024 px crops; saved as OUT/norm_reference.png.
"""
import csv
import os
import sys
import time

import numpy as np
import torch
import torch.nn.functional as Fn
from tiatoolbox.models.architecture import get_pretrained_model
from tiatoolbox.wsicore.wsireader import WSIReader

OUT = sys.argv[1]
SCANS = "/netfiles/volaric_research/DLBCL_EBV_detection/image_files/HE_and_other_scans"
UM_MODEL, IN_PX, OUT_PX = 0.25, 256, 164
PAD = (IN_PX - OUT_PX) // 2
MARGIN_UM = 24.0
NORM = "--norm" in sys.argv
REF_TILES = 4
normalizer = None
dev = "cuda" if torch.cuda.is_available() else "cpu"
model, _ = get_pretrained_model("hovernet_fast-pannuke")
model = model.to(dev).eval()


def infer_region(img):
    h, w = img.shape[:2]
    nh, nw = -(-h // OUT_PX), -(-w // OUT_PX)
    big = np.pad(img, ((PAD, nh * OUT_PX - h + PAD), (PAD, nw * OUT_PX - w + PAD), (0, 0)), mode="reflect")
    wins, pos = [], []
    for i in range(nh):
        for j in range(nw):
            wins.append(big[i * OUT_PX:i * OUT_PX + IN_PX, j * OUT_PX:j * OUT_PX + IN_PX]); pos.append((i, j))
    maps = None
    for b in range(0, len(wins), 64):
        out = model.infer_batch(model, torch.from_numpy(np.stack(wins[b:b + 64])), device=dev)
        out = [o.cpu().numpy() if torch.is_tensor(o) else np.asarray(o) for o in out]
        if maps is None:
            maps = [np.zeros((nh * OUT_PX, nw * OUT_PX, o.shape[-1]), np.float32) for o in out]
        for k, (i, j) in enumerate(pos[b:b + 64]):
            for m, o in zip(maps, out):
                m[i * OUT_PX:(i + 1) * OUT_PX, j * OUT_PX:(j + 1) * OUT_PX] = o[k]
    return [m[:h, :w] for m in maps]


def tile_nuclei(rd, x0, y0, size, um0):
    s = um0 / UM_MODEL                                     # level-0 px -> model px
    mg = int(MARGIN_UM / um0)
    W, H = rd.slide_dimensions(resolution=0, units="level")
    bx0, by0 = max(0, x0 - mg), max(0, y0 - mg)
    bx1, by1 = min(W, x0 + size + mg), min(H, y0 + size + mg)
    a = rd.read_bounds((bx0, by0, bx1, by1), resolution=0, units="level")[:, :, :3]
    if normalizer is not None:
        a = np.clip(normalizer.transform(np.ascontiguousarray(a)), 0, 255).astype(np.uint8)
    ti = torch.from_numpy(np.ascontiguousarray(a)).permute(2, 0, 1)[None].float()
    ti = Fn.interpolate(ti, scale_factor=s, mode="bilinear", align_corners=False)
    img = ti[0].permute(1, 2, 0).round().clamp(0, 255).byte().numpy()
    res = model.postproc(infer_region(img))
    if isinstance(res, (tuple, list)):
        res = [r for r in res if isinstance(r, dict)][0]
    d = res["info_dict"]
    cen = np.asarray(d["centroid"], float).reshape(-1, 2)
    typ = np.asarray(d["type"]).astype(int).ravel()
    prob = np.asarray(d["prob"] if "prob" in d else np.full(len(typ), np.nan), float).ravel()
    ids, cnt = np.unique(res["predictions"], return_counts=True)
    area_px = dict(zip(ids.tolist(), cnt.tolist()))
    rows = []
    for i in range(len(typ)):
        cx, cy = cen[i, 0] / s + bx0, cen[i, 1] / s + by0
        if x0 <= cx < x0 + size and y0 <= cy < y0 + size:
            rows.append((round(cx, 1), round(cy, 1), int(typ[i]), round(float(prob[i]), 3),
                         round(area_px.get(i + 1, 0) * UM_MODEL ** 2, 1)))
    return rows


def main():
    plan = list(csv.DictReader(open(os.path.join(OUT, "tiles_plan.csv"))))
    sids = sorted({r["slide"] for r in plan})
    sh = [a for a in sys.argv if a.startswith("--shard=")]
    if sh:
        i, n = map(int, sh[0].split("=")[1].split("/"))
        sids = sids[i::n]
    os.makedirs(os.path.join(OUT, "nuclei"), exist_ok=True)
    if NORM:
        global normalizer
        from tiatoolbox.tools.stainnorm import get_normalizer
        crops = []
        for ref in ("cosmx_HE_IB1", "cosmx_HE_RB1"):
            rr = [r for r in plan if r["slide"] == ref][:REF_TILES]
            rdr = WSIReader.open(os.path.join(SCANS, rr[0]["file"]))
            for r in rr:
                c = int(r["size_l0"]) // 2
                x, y = int(r["x0_l0"]) + c - 512, int(r["y0_l0"]) + c - 512
                crops.append(rdr.read_bounds((x, y, x + 1024, y + 1024), resolution=0, units="level")[:, :, :3])
        mosaic = np.concatenate(crops, axis=1)
        normalizer = get_normalizer("macenko")
        normalizer.fit(np.ascontiguousarray(mosaic))
        from PIL import Image
        Image.fromarray(mosaic[::4, ::4]).save(os.path.join(OUT, "norm_reference.png"))
        print("Macenko reference fitted on", len(crops), "CosMx-section H&E crops", flush=True)
    print(len(sids), "slides |", dev, flush=True)
    for sid in sids:
        dst = os.path.join(OUT, "nuclei", sid + ".csv")
        if os.path.exists(dst):
            continue
        rows = [r for r in plan if r["slide"] == sid]
        rd = WSIReader.open(os.path.join(SCANS, rows[0]["file"]))
        t0, out = time.time(), []
        for r in rows:
            for n in tile_nuclei(rd, int(r["x0_l0"]), int(r["y0_l0"]), int(r["size_l0"]), float(r["um0"])):
                out.append((int(r["tile"]),) + n)
        tmp = "%s.%d.tmp" % (dst, os.getpid())
        with open(tmp, "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["tile", "x_l0", "y_l0", "type", "type_prob", "area_um2"]); w.writerows(out)
        os.replace(tmp, dst)
        print("%s: %d tiles, %d nuclei, %.0f s" % (sid, len(rows), len(out), time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
