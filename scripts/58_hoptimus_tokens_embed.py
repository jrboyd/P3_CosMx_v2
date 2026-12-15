"""Step 58, embedding: H-optimus-0 PATCH TOKENS (16 x 16 per 224 px patch = one token per 14 px = 7 um at 0.5 um/px)
on step 56's dense IB1 patches. Runs INSIDE the PyTorch container (see 58_submit.sh), like 56_hoptimus_embed.py.

    python 58_hoptimus_tokens_embed.py <OUT> <SCRATCH56> <SCRATCH58> [set]       (set default dense_IB1)

Pass 1: mean and covariance of the 1,536-d tokens over a random 1,500 patches (384k tokens), top 64 eigenvectors.
Pass 2: every patch's 256 tokens projected onto them.
Writes <SCRATCH58>/<set>_tokens_pc64.f16   float16 (patch, 256, 64); token k = row k // 16, column k % 16 of the patch
       <OUT>/tokens/<set>_pca.npz          mean, components (64 x 1536), eigenvalues, total variance
"""
import os
import sys
import time

import numpy as np
import timm
import torch

OUT, S56, S58 = sys.argv[1], sys.argv[2], sys.argv[3]
SET = sys.argv[4] if len(sys.argv) > 4 else "dense_IB1"
PX, DIM, NPC, BATCH, NFIT, GRID = 224, 1536, 64, 128, 1500, 16
MEAN = torch.tensor([0.707223, 0.578729, 0.703617]).view(1, 3, 1, 1)
STD = torch.tensor([0.211883, 0.230117, 0.177517]).view(1, 3, 1, 1)
os.makedirs(os.path.join(OUT, "tokens"), exist_ok=True); os.makedirs(S58, exist_ok=True)
dev = "cuda"
print(torch.cuda.get_device_name(0), flush=True)
model = timm.create_model("hf-hub:bioptimus/H-optimus-0", pretrained=True, init_values=1e-5, dynamic_img_size=False).to(dev).eval()
NPREF = model.num_prefix_tokens
MEAN, STD = MEAN.to(dev), STD.to(dev)
n = os.path.getsize(os.path.join(S56, SET + ".u8")) // (PX * PX * 3)
a = np.memmap(os.path.join(S56, SET + ".u8"), dtype=np.uint8, mode="r", shape=(n, PX, PX, 3))
print("%s: %d patches, %d prefix tokens" % (SET, n, NPREF), flush=True)


def tokens(idx):
    x = torch.from_numpy(np.ascontiguousarray(a[idx])).to(dev).float()
    with torch.autocast(device_type="cuda", dtype=torch.float16):
        t = model.forward_features((x.permute(0, 3, 1, 2).div(255) - MEAN) / STD)
    t = t[:, NPREF:].float()
    assert t.shape[1] == GRID * GRID, t.shape
    return t                                                   # (b, 256, 1536)


t0 = time.time()
with torch.inference_mode():
    fit = np.sort(np.random.default_rng(58).choice(n, min(NFIT, n), replace=False))
    s1 = torch.zeros(DIM, dtype=torch.float64, device=dev); s2 = torch.zeros(DIM, DIM, dtype=torch.float64, device=dev); m = 0
    for i in range(0, len(fit), BATCH):
        t = tokens(fit[i:i + BATCH]).reshape(-1, DIM).double()
        s1 += t.sum(0); s2 += t.T @ t; m += t.shape[0]
    mu = s1 / m; cov = s2 / m - torch.outer(mu, mu)
    ev, evec = torch.linalg.eigh(cov)
    ev, evec = ev.flip(0), evec.flip(1)
    comp = evec[:, :NPC].T.float()                             # (64, 1536)
    mu_f = mu.float()
    print("PCA on %d tokens: top %d PCs carry %.1f%% of variance (%.0f s)" % (m, NPC, 100 * float(ev[:NPC].sum() / ev.sum()), time.time() - t0), flush=True)
    np.savez(os.path.join(OUT, "tokens", SET + "_pca.npz"), mean=mu_f.cpu().numpy(), components=comp.cpu().numpy(),
             eigenvalues=ev[:NPC].cpu().numpy(), total_variance=float(ev.sum()))
    path = os.path.join(S58, SET + "_tokens_pc64.f16")
    out = np.memmap(path + ".tmp", dtype=np.float16, mode="w+", shape=(n, GRID * GRID, NPC))
    for i in range(0, n, BATCH):
        t = tokens(np.arange(i, min(i + BATCH, n)))
        out[i:i + BATCH] = ((t - mu_f) @ comp.T).cpu().numpy().astype(np.float16)
    out.flush(); del out
    os.replace(path + ".tmp", path)
print("done: %d patches in %.0f s" % (n, time.time() - t0), flush=True)
