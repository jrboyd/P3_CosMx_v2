"""Step 59 (H&E-first), embedding: H-optimus-0 on the nucleus-centred patches of 59_he_patches.py. Runs INSIDE the
PyTorch container (see 59_submit_he.sh), like 58_hoptimus_tokens_embed.py.

    python 59_he_embed.py <SCRATCH> [smoke]

Per patch: the mean of the four tokens around the centre (rows 7-8, columns 7-8 of the 16 x 16 grid; a 14 um square
centred on the nucleus centroid), 1,536-d, plus the class token (112 um context) for comparison.
Writes <SCRATCH>/he_nuclei[_smoke]_centre.f16 and _cls.f16 (n x 1536 float16), row i = patch i.
"""
import os
import sys
import time

import numpy as np
import timm
import torch

SCR = sys.argv[1]
TAG = "_smoke" if len(sys.argv) > 2 and sys.argv[2] == "smoke" else ""
PX, DIM, BATCH, GRID = 224, 1536, 128, 16
MEAN = torch.tensor([0.707223, 0.578729, 0.703617]).view(1, 3, 1, 1)
STD = torch.tensor([0.211883, 0.230117, 0.177517]).view(1, 3, 1, 1)
dev = "cuda"
print(torch.cuda.get_device_name(0), flush=True)
model = timm.create_model("hf-hub:bioptimus/H-optimus-0", pretrained=True, init_values=1e-5, dynamic_img_size=False).to(dev).eval()
NPREF = model.num_prefix_tokens
MEAN, STD = MEAN.to(dev), STD.to(dev)
src = os.path.join(SCR, "he_nuclei%s.u8" % TAG)
n = os.path.getsize(src) // (PX * PX * 3)
a = np.memmap(src, dtype=np.uint8, mode="r", shape=(n, PX, PX, 3))
centre = [r * GRID + c for r in (7, 8) for c in (7, 8)]
print("%d patches, %d prefix tokens, centre tokens %s" % (n, NPREF, centre), flush=True)
outs = {k: os.path.join(SCR, "he_nuclei%s_%s.f16" % (TAG, k)) for k in ("centre", "cls")}
mm = {k: np.memmap(p + ".tmp", np.float16, "w+", shape=(n, DIM)) for k, p in outs.items()}
t0 = time.time()
with torch.inference_mode():
    for i in range(0, n, BATCH):
        x = torch.from_numpy(np.ascontiguousarray(a[i:i + BATCH])).to(dev).float()
        with torch.autocast(device_type="cuda", dtype=torch.float16):
            t = model.forward_features((x.permute(0, 3, 1, 2).div(255) - MEAN) / STD).float()
        assert t.shape[1] == NPREF + GRID * GRID, t.shape
        mm["cls"][i:i + BATCH] = t[:, 0].cpu().numpy().astype(np.float16)
        mm["centre"][i:i + BATCH] = t[:, NPREF:][:, centre].mean(1).cpu().numpy().astype(np.float16)
        if (i // BATCH) % 100 == 0:
            print("%d / %d (%.0f s)" % (i, n, time.time() - t0), flush=True)
for k, p in outs.items():
    mm[k].flush()
    os.replace(p + ".tmp", p)
print("done: %d patches in %.0f s" % (n, time.time() - t0), flush=True)
