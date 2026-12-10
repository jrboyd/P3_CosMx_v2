# Plasma-cell review app

Blinded morphology review of plasma cells called with different kinds and strengths of
evidence, for a pathologist (Ben Lee) on his own machine. Follow-up to the leakage demo figure
in the data folder's `ben_lee_demo_figure/`: that showed where plasma-cell transcripts go; this
asks what the cells the callers call plasma cells look like.

A fork of `pathology_review_app/` (the HRS review). The app, the image pipeline, the blinding
and the saving model are the same; read that README for the design rationale. What differs:

- **Form**: an image-adequacy gate (Yes/No) and one 1-5 score, "Morphology consistent with a
  plasma cell". No checklist. Column `pc_score` in the export.
- **Strata** (per slide, IB1 and RB1; population = defect-free, matched-tier, clustered cells):

  | stratum | rule |
  |---|---|
  | `both_ig` | argmax PC AND step-19 cluster `Plasma cell` AND own Ig >= 20 |
  | `argmax_only` | argmax PC, cluster not PC |
  | `cluster_only` | cluster PC, argmax not PC (most exposed to light-chain leakage) |
  | `control` | neither caller PC; matched to a PC-stratum cell on area +/-10%, depth +/-15% |

  "Own Ig" = the cell's count of IGKC, IGLC1/2, IGHG1/2, IGHA1, IGHM, JCHAIN, MZB1 (the demo
  figure's gene set and centre-cell rule). Order within a stratum is random, not ranked; the key
  carries per-gene Ig counts, so the score can be read against Ig as a continuous covariate.
  Cells called PC by both callers but with Ig < 20 are counted in the select log, not reviewed.
- **Window**: 100 um (831 px), not 150 um; plasma cells are small and the reader zooms.
- **Paths**: code and keys live here in the repo; tiles and bundles in the data folder
  (`/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2/plasma_review_app/output/<size>/`).
- **Storage keys** in the browser are `p3pc:*`, separate from the HRS app's `p3hrs:*`.

## Build and send

```bash
bash plasma_review_app/build/submit_build.sh test    # 6 per stratum x 4 x 2 slides = 48 + 4 repeats
bash plasma_review_app/build/submit_build.sh full    # 20 per stratum = 160 + 16 repeats
cat /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2/plasma_review_app/output/<size>/apptest/results.txt  # ALL PASS
```

Send the three files in `output/<size>/send/` (`reviewer.html`, `P3PC-*.zip`,
`READ_ME_FIRST.txt`). Commit the new `keys/<bundle_id>_key.csv` -- a rebuild makes a new bundle
id, and returned CSVs reference the id they were made under. Never send the key.
Returned CSVs go in `returns/`.
