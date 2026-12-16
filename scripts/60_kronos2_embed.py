"""Step 60, embed: KRONOS2 CLS embeddings (768-d) of the crops cut by `60_kronos2_cells.py crops`.
kronos2 env (envs/kronos2; scripts/setup_kronos2_env.sh), Hopper GPU, offline:

    HF_HOME=<envs>/hf_home HF_HUB_OFFLINE=1 python 60_kronos2_embed.py <OUT> <SCRATCH60>

Two scalings of the same uint16 crops, both then through the model's own `preprocess` (per-marker z-score with the
pretraining mean/SD):
  native  -- x / 65535, KRONOS2's own dtype scaling.
  matched -- each channel linearly mapped so our tissue mean/SD (channel_stats.json) equal the pretraining marker's;
             after preprocess this is our tissue z-score. CosMx channels sit far from the pretraining stats on the
             native scale (Membrane ~6x NAKATP_B2M's mean), so this is the main variant.
fp32, batch 16 (CORAL: bit-exact to the reference only at fp32, batch >= 8). Writes emb_{native,matched}.npy (float16).
"""
import json
import os
import sys
import time

import numpy as np
import torch
from transformers import AutoModel

OUT, S60 = sys.argv[1], sys.argv[2]
SAMP = os.environ.get("S60_SAMP", "IB1")
SFX = ("_" + sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != "lineage" else "") + ("" if SAMP == "IB1" else "_" + SAMP)
STATS = "channel_stats%s.json" % ("" if SAMP == "IB1" else "_" + SAMP)
CH_NAMES = ["DAPI", "CD45", "CYTOKERATIN", "NAKATP_B2M"]
BATCH = 16


def main():
    t0 = time.time()
    model = AutoModel.from_pretrained("MahmoodLab/KRONOS2", trust_remote_code=True).cuda().eval()
    # the pretraining mean/SD the model will apply, read back through its own preprocess (0 -> -m/s, 1 -> (1-m)/s);
    # an unmatched marker would get the default stats, which the check against a nonsense name catches
    z0 = model.preprocess(np.zeros((1, len(CH_NAMES) + 1, 1, 1), np.float32), CH_NAMES + ["NOT_A_MARKER_XYZ"])[0, :, 0, 0]
    z1 = model.preprocess(np.ones((1, len(CH_NAMES) + 1, 1, 1), np.float32), CH_NAMES + ["NOT_A_MARKER_XYZ"])[0, :, 0, 0]
    sd = 1 / (z1 - z0); mu = -z0 * sd
    pre = {}
    for j, n in enumerate(CH_NAMES):
        assert abs(mu[j] - mu[-1]) > 1e-6 or abs(sd[j] - sd[-1]) > 1e-6, "%s fell back to default stats" % n
        pre[n] = (float(mu[j]), float(sd[j]))
        print("marker %s: pretraining mean %.4f sd %.4f" % (n, mu[j], sd[j]), flush=True)
    print("default (unmatched) mean %.4f sd %.4f" % (mu[-1], sd[-1]), flush=True)
    cs = json.load(open(os.path.join(OUT, STATS)))
    crops = np.load(os.path.join(S60, "crops%s.npy" % SFX), mmap_mode="r")
    n = len(crops)
    a = np.array([pre[c][1] / cs[c]["sd"] for c in CH_NAMES], np.float32)[:, None, None]
    b = np.array([pre[c][0] - cs[c]["mean"] * pre[c][1] / cs[c]["sd"] for c in CH_NAMES], np.float32)[:, None, None]
    for scl in ["native", "matched"]:
        E = np.zeros((n, 768), np.float16)
        for i in range(0, n, 512):
            x = np.asarray(crops[i:i + 512]).astype(np.float32) / 65535
            if scl == "matched":
                x = x * a + b
            x = model.preprocess(x, CH_NAMES)
            for k in range(0, len(x), BATCH):
                xb = torch.from_numpy(np.ascontiguousarray(x[k:k + BATCH])).cuda()
                with torch.inference_mode():
                    E[i + k:i + k + len(xb)] = model(xb, CH_NAMES).float().cpu().numpy()
            if i % 20480 == 0:
                print("%s %d / %d (%.0f s)" % (scl, i, n, time.time() - t0), flush=True)
        assert np.isfinite(E).all()
        np.save(os.path.join(S60, "emb_%s%s.npy" % (scl, SFX)), E)
        print("%s done: %d x 768, mean |e| %.3f" % (scl, n, float(np.abs(E.astype(np.float32)).mean())), flush=True)


if __name__ == "__main__":
    main()
