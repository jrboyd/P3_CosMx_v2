"""Step 56, embedding: H-optimus-0 (Bioptimus, Apache 2.0, gated on Hugging Face; weights cached, run OFFLINE) on
the patch sets of 56_hoptimus.py. Runs INSIDE the PyTorch container (torch 2.5.1 / CUDA 12.4; timm etc. from
pylib on PYTHONPATH), so it is standalone. Adapted from ghule_neighborhoods py/he_embed.py (raw, no stain
normalisation: that project's analysis of record, and step 55 here found Macenko made PanNuke worse).

    python 56_hoptimus_embed.py <OUT> <SCRATCH> [set ...]       (see scripts/sbatch/56_submit.sh)
Reads  <SCRATCH>/<set>.u8 (uint8 patch x 224 x 224 x 3), <OUT>/patches/<set>.csv (row count checked)
Writes <OUT>/embed/<set>.f32        float32 (patch, 1536), C order
       <OUT>/embed/<set>_stats.f32  float32 (patch, 5): mean R, G, B (0-255), mean hematoxylin OD, mean eosin OD
                                    (Ruifrok vectors)
Resumable per set; written to temp names, then renamed.
"""
import os
import sys
import time

import numpy as np
import timm
import torch

OUT, SCR = sys.argv[1], sys.argv[2]
sets = sys.argv[3:] or sorted(f[:-3] for f in os.listdir(SCR) if f.endswith(".u8"))
EDIR = os.path.join(OUT, "embed"); os.makedirs(EDIR, exist_ok=True)
PX, DIM, BATCH, NSTAT = 224, 1536, 256, 5
MEAN = torch.tensor([0.707223, 0.578729, 0.703617]).view(1, 3, 1, 1)      # H-optimus-0 model card
STD = torch.tensor([0.211883, 0.230117, 0.177517]).view(1, 3, 1, 1)
RUIF = np.array([[0.650, 0.704, 0.286], [0.072, 0.990, 0.105], [0.268, 0.570, 0.776]])
RUIF = RUIF / np.linalg.norm(RUIF, axis=1, keepdims=True); RUIF_INV = np.linalg.inv(RUIF)
dev = "cuda" if torch.cuda.is_available() else "cpu"
print(len(sets), "sets |", dev, torch.cuda.get_device_name(0) if dev == "cuda" else "", flush=True)
model = timm.create_model("hf-hub:bioptimus/H-optimus-0", pretrained=True, init_values=1e-5, dynamic_img_size=False).to(dev).eval()
MEAN, STD = MEAN.to(dev), STD.to(dev)


def stats(x):
    od = -torch.log10(torch.clamp(x, min=1) / 255).reshape(x.shape[0], -1, 3)
    he = od @ torch.tensor(RUIF_INV, dtype=torch.float32, device=dev)
    return torch.cat([x.reshape(x.shape[0], -1, 3).mean(1), he[:, :, :2].mean(1)], 1)


for s in sets:
    n = os.path.getsize(os.path.join(SCR, s + ".u8")) // (PX * PX * 3)
    with open(os.path.join(OUT, "patches", s + ".csv")) as fh:
        n_csv = sum(1 for _ in fh) - 1
    if n != n_csv:
        raise SystemExit("%s: %d patches in the .u8 but %d rows in the csv" % (s, n, n_csv))
    out, ost = os.path.join(EDIR, s + ".f32"), os.path.join(EDIR, s + "_stats.f32")
    if os.path.exists(out) and os.path.getsize(out) == n * DIM * 4 and os.path.exists(ost):
        continue
    a = np.memmap(os.path.join(SCR, s + ".u8"), dtype=np.uint8, mode="r", shape=(n, PX, PX, 3))
    feats = np.empty((n, DIM), np.float32); st = np.empty((n, NSTAT), np.float32)
    t0 = time.time()
    with torch.inference_mode():
        for i in range(0, n, BATCH):
            x = torch.from_numpy(np.ascontiguousarray(a[i:i + BATCH])).to(dev).float()
            st[i:i + BATCH] = stats(x).cpu().numpy()
            with torch.autocast(device_type=dev, dtype=torch.float16, enabled=dev == "cuda"):
                feats[i:i + BATCH] = model((x.permute(0, 3, 1, 2).div(255) - MEAN) / STD).float().cpu().numpy()
    if not (np.isfinite(feats).all() and np.isfinite(st).all()):
        raise SystemExit(s + ": non-finite output")
    feats.tofile(out + ".tmp"); os.replace(out + ".tmp", out)
    st.tofile(ost + ".tmp"); os.replace(ost + ".tmp", ost)
    print("%-16s %6d patches %6.1f s" % (s, n, time.time() - t0), flush=True)
print("done")
