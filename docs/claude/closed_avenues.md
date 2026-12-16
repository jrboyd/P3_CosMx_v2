# Closed avenues — do not redo

Detail behind the index in `CLAUDE.md` (split out 2026-12-07). Maintain it here, in the same change that invalidates it; CLAUDE.md carries only the one-line rule.

- **Per-cell HRS/CD30 calling.** TNFRSF8 maxes out at 6 counts in IB1 with 78%
  singletons and depth predicts detection at AUC 0.716. Step 10 established this; step 11
  replaced it with a regional chemokine readout.
- **Light-chain regionalisation of RB1.** Closed on **178/178 neighbourhoods being
  kappa-restricted** (`output/07_lightchain/RB1/lightchain_neighborhoods_r40um.csv`): there is
  no lambda-restricted or polyclonal B region to contrast against, so clonality cannot
  partition the sample. That is the whole of the evidence and it is sufficient.

  **Two claims previously attached to this are WRONG — do not repeat them.** (a) "1,276,791 of
  1,286,223 cells sit inside a kappa-restricted neighbourhood" is a category error: it puts a
  B-cell-subset numerator over the whole-sample denominator. Only **466,764** RB1 cells were
  ever light-chain-evaluable, of which **454,370** have a neighbourhood and **12,394** do not.
  So "the clone *is* the node" is overstated ~3x. (b) Step 14 **never ran on RB1** —
  `output/14_lightchain_in_out/` contains `IB1/` only, and the `coverage_verdict.csv` this file
  used to cite **does not exist**. The 12,394 unassigned evaluable cells have never been
  examined; if they are spatially clustered they would be RB1's only internal reference.
- **Compartment-restricted cell typing.** Nuclear-only argmax scores **-3.53 pp** against a
  marker-matched random control; non-nuclear scores -1.57. `CellComp` is assigned relative to
  the segmentation mask, so a transcript that bled into the wrong cell and landed over that
  cell's nucleus is called `Nuclear` — compartment tracks position inside a possibly-wrong
  boundary, never provenance. Markers are also the cytoplasm-enriched fraction (64.0% nuclear
  vs 78.4% overall), so nuclei are the marker-POOR compartment.
- **Per-cell leakage flags of any kind.** Every candidate score is at chance for flagging a
  miscalled cell: positional displacement AUC 0.446-0.526, donor marker load 0.354-0.605,
  nucleus-vs-cytoplasm discrepancy 0.383-0.554. The myeloid effect is +0.127 log2 across
  5,913 cells and is invisible in any one of them. **Leakage is real at the population level
  and unmeasurable at the single-cell level** — correct it per cluster or not at all. The
  compartment version specifically measures marker SPARSITY: its relationship to positional
  displacement is a symmetric U (myeloid 0.329 / 0.104 / 0.343 across the z range), and where
  the slope is significant it runs the wrong way (B -0.237, p = 1e-6).
- **Imputation before projecting cells into a reference embedding.** 68% of the cells outside
  step 19's high-confidence set are over-fixation defect, and defect cells are NOT sparse —
  median nCount 623, deeper than the non-defect cells that project successfully at 475 — with
  label agreement **flat at 0.26-0.29 across a 7x depth span**. That is corruption, not
  sparsity; imputation fabricates plausible values from a biased observation. The two standard
  forms are also blocked here: expression-space imputation is circular with the projection it
  would feed, and spatial imputation manufactures the halo artefact by construction.
- **9p24.1 copy-number inference from this panel.** Attempted properly in step 23 and it
  FAILS ITS OWN NEGATIVE CONTROL. The panel carries **nine** 9p24.1 genes, five not
  immune-functional (`CDC37L1`, `ERMP1`, `KDM4C`, `MLANA`, `PLPP6`), so gain (raises all) is
  separable from interferon induction (raises only `CD274`/`PDCD1LG2`/`JAK2`); the null is the
  other 440+ cytobands on the same panel. IB1's hotspots DO score in the **99th percentile**
  (rank 5/439 in T, 5/443 in fibro) with the non-immune subset rising more than the immune
  one. But **RB1's fibroblasts also fire** (0.195, q = 0.039) and RB1 has no Hodgkin
  component; and the signal is spread across three of four lineages when a clonal event must
  be **confined to one**. Both say regional expression gradient, not dosage. **Step 17's
  9p24.1 module stays EXPLORATORY — step 23 is the reason not to upgrade it.**
  `output/23_dosage/matched/dosage_9p24.csv` (its `verdict` column is control-aware; an
  earlier version did not consult RB1 and labelled RB1's own fibroblasts "DOSAGE-CONSISTENT").
- **Reading a ligand-receptor proximity enrichment without looking at the cells.** Step 22's
  snapshots (`output/22_lr/matched/snapshots/figures/`, 16 figures, 8 pairs x
  {cherry, repr}) crop real cell pairs onto real morphology with every segmentation boundary
  and both genes' transcripts drawn. Two lessons visible only there: the receptor side is at
  the 2-count positivity floor in 8 of 9 representative panels even for the strongest pair
  (CXCL13-CXCR5), so a "pair" is typically a well-expressed ligand cell beside a barely
  positive receptor cell; and PDCD1LG2-PDCD1's entire candidate pool is **10 pairs in 6
  FOVs, every one 2-vs-2 counts**, with representative cell-type combinations (B-B,
  Endothelial-Stromal, Myeloid-NK) that are not the myeloid/DC-to-T axis PD-L2 signals on.
  **`Hodgkin chemokine niche` must be excluded from every cell-type role** — it is a region
  label; leaving it in put a region in 16 panels as a lineage and supplied 60% of
  CCL22-CCR4's candidate pool (50 -> 20 pairs once removed).
- **Reading a ligand-receptor proximity enrichment without its distance profile.** Step 22
  measured co-expression in proximity for 2,315 curated pairs (`scDiffCom` LRI_human,
  both partners on the panel) across five distance bands. Effects are **1.01–1.18 fold** and
  only reach significance where FOV counts run to the hundreds — IB1's hotspots (16 FOVs) and
  FL foci (25) yield nothing. What survives: `CXCL13`-`CXCR5` enriched across **all four**
  bands in IB1 background (1.14/1.16/1.15/1.13), then `CCL19`/`CCL21`-`CCR7` at 1.01–1.07;
  `CCL17`/`CCL22`-`CCR4` only 1.055–1.075 and **below 1 inside the FL foci**, so the CCR4
  gradient is regional, not pairwise. **The largest value in the whole table is an artefact
  and the design caught it**: `PDCD1LG2`-`PDCD1` in IB1 FL foci runs
  **2.28 → 1.54 → 1.14 → 1.01** across the bands (q = 0.167) — a monotone decay to nothing by
  40–80 um, which is the leakage signature step 18 measured. Never quote a single band.
- **Distance-to-hotspot as the Hodgkin field-exposure axis.** REJECTED on its own positive
  control: CCL17+CCL22 inside FL tissue is 23.3 cp10k in the near half against 26.5 in the far
  half, and exposure is uncorrelated with distance across the 22 FL FOVs (rho −0.126, p = 0.575).
  The hotspots are IB1's **top 1%** of chemokine bins and do not enumerate the field's sources —
  step 17 flagged this — and only **47 of the 80** survive the low-information filter. FL FOVs
  693/694 sit ~3,000 um from any hotspot at 37 and 77 cp10k. **Use the bin's own CCL17+CCL22
  level as the exposure axis**, which is what `16_script_field_gradient.R` already did.
  `output/21_interface/matched/gate_verdict.csv`.
- **The FL response to the Hodgkin field, as a within-IB1 interaction.** Built properly (step 21:
  FL slope minus background slope on the field axis, within cell type, FOV cluster bootstrap,
  depth and defect burden as covariates) and it is a **bounded null** — 0 of 44 pre-declared
  genes in each of B/T/myeloid, and 0 of 6 cell types on composition. Median resolvable effect
  **1.09–1.14 fold** on 20–22 FL FOVs. This is a power limit, not a demonstration that the FL is
  indifferent: it wants **more FL tissue**, the same remedy CD274 needs. The genome-wide tier
  returns 15 genes which are **not interpreted** — on the detection floor, no coherent programme,
  and *CD3D* called down in B cells while *CD3E* and *TRAC* do not move.
- **"No spatial relationship between the two diseases" as a CLEAN null.** The verdict survives
  but the claim of cleanliness does not, and the reason is fact 9. Step 13 rested on one
  bin-level Wilcoxon over 11 foci (p = 0.233); with the FOV as the unit it is p = 0.332, so
  pseudoreplication was **not** the defect. Under a null that relocates the Hodgkin foci
  preserving their number, size and clustering, observed 949 um against a null median 1105
  (p = 0.53). Under the same null **matched on defect burden** — which the real hotspots
  have and average tissue does not — the null median is 1503 um and p = 0.152 (0.085 in the
  reverse direction). Nothing reaches significance either way, so **arrangement is UNRESOLVED**,
  not negative. A label-permutation null gives a nominal p = 0.045 and is rejected: it inflates
  within-pattern spacing 1.37x, i.e. it destroys the clustering it should hold fixed.
  `output/21_interface/matched/arrangement_verdict.csv`.
- **Cross-sample neighbourhood matching for B cells.** Not identifiable: IB1's most B-dense
  quartile is less B-rich than RB1's least B-dense quartile, so 2 of 89 bins find a partner.

  **The IB1-vs-RB1 B-marker difference it was meant to test is RESOLVED, and it is mostly an
  artefact of the label.** IB1's B-cell label is only 14.8% argmax-confirmed at a median 221
  counts, against RB1's 51.3% at 658 — so a pooled cp10k over B-labelled cells compares two
  different populations, which is what makes IB1's column pale in the by-sample heatmap.
  Restricted to argmax-confirmed cells IB1's share is HIGHER (73.6 vs 68.3); depth-matched
  within nCount deciles it settles at IB1 ~10-15% lower, consistently. **Dilution was tested
  within IB1 and REFUTED**: the absolute B-marker count falls with a less-B neighbourhood
  (slope -1.11 [-1.41, -0.77]) while the share does not move (-2.80 [-8.12, 2.12]), the
  opposite of the dilution signature, and the count decline just tracks total depth. Any
  cross-sample marker comparison must use argmax-confirmed cells within depth strata; see
  `output/19_celltypes/figures/README_marker_heatmap_versions.md`.
- **Cluster-based T-cell subsetting (Tfh / Treg / CD8 / CD4).** Tested three ways in step 19
  and it fails every time. Sub-clustering the 142,361 T cells jointly separated SAMPLE, not
  subset (4.6%-82.7% IB1 against a 26.2% baseline) while every sub-cluster had CD4_conv as
  its modal argmax subset at enrichment 0.75-1.26. Removing that confound by sub-clustering
  each sample on its own changed nothing: 12 sub-clusters across two independent runs, all
  CD4_conv, enrichment 0.89-1.14 (IB1) and 0.67-1.23 (RB1). The input is too thin -- only
  **10-23% of T-labelled cells carry an argmax subset call** and CD4_conv is ~50% of those.
  At ~500 counts/cell the separating genes (FOXP3 has 3, CD8A/GZMK/GZMB, CXCL13/ICOS/CXCR5)
  cannot drive a neighbour graph that whole-transcriptome variation dominates. **T stays a
  single label; Tfh comes from the per-cell argmax subsets, which is what step 16 already
  does.** `output/19_celltypes/t_subcluster_labels_{IB1,RB1}.csv`.
- **Per-cell CD45 protein intensity as a CD45-negative (HRS) marker.** Step 30
  (`scripts/30_script_cd45_rosette.R`) built a "CD45-dim cell among CD45-bright neighbours"
  score from the vendor's `Mean.CD45`, behind a pre-declared gate, and the GATE FAILED: the
  per-cell intensity does not separate CD45+ from CD45- lineages -- T/B over fibro/endo AUC
  **0.52 in IB1 and 0.47 in RB1**, `Max.CD45` no better (0.52 / 0.47), B cells dimmer than
  fibroblasts, and only Spearman **0.08** with PTPRC RNA. RB1 fails as badly, so it is the
  per-cell measurement, not IB1's staining defect: in packed lymphoid tissue CD45 sits on
  shared membranes and a segmented cell's intensity is mostly its neighbours'. The gene
  results it produced are NOT interpretable and must not be quoted (the score marks cells
  with FEWER lymphocyte transcripts -- CD3D 0.41x, PTPRC 0.71x top vs bottom quintile).
  `output/30_cd45_rosette/gate_verdict.csv`, `gate_diagnostics.csv`. The same caution
  applies to `Mean.Membrane` and every other per-cell stain mean here; a CD45-negative cell
  can be judged by eye on the step-29 `_gray.png` panels, not by these numbers.
- **HCA tonsil label transfer.** Disabled 2026-08-06; its labels anti-track marker
  evidence. `celltype_coarse`/`celltype_fine` are not carried past step 03.
- **Transcript-level proximity of PDCD1 to CD274.** Three null designs built, all three
  failed their own positive control (centroid/transcript mismatch; lost over-dispersion;
  carrier-cell resampling). Withdrawn per a pre-committed stopping rule.
  `output/17_pd1/matched/tx_proximity.csv` exists and **is not a result** — see the
  `tx_proximity_NOT_DELIVERED.md` beside it. Spatial engagement of the axis is *unmeasured*,
  not measured-and-null.
- **Positional IHC-CosMx comparison with the 2024 slides (step 53, 2026-12-14).** Outline-only fits leave
  rotation loose on IB1's round pieces; a sister-level chain via A1 H&E L21 finds no rotation peak in any band
  25-1500 um. Calibration (IHC nucleus density vs CosMx DNA nuclei) ~0 for L1 and CD3 at every bin size; all
  CD3/CD30-vs-CosMx bin correlations ~0. Only sample-level IHC numbers are usable (step 54). Reopening needs
  hand-clicked landmarks, and would still hold only at ~1 mm.
- **HoVer-Net PanNuke class shares on these H&Es (step 55, 2026-12-15).** Raw calls split lymphocytes into
  "epithelial" (up to 33% in a lymph node) on the 2024 H&Es; Macenko normalisation to the CosMx-section H&Es
  made it worse and moved the CosMx pair's own shares by up to 19 points (IB1-vs-RB1 "neoplastic" 39 vs 50% raw,
  33 vs 33% normalised). Class shares follow stain colour. Nucleus density is stable (<= 13%) and usable.
- **H&E foundation-model embeddings (H-optimus-0, steps 56-58, 2026-12-15).** Region level within one section
  only. Probes beat colour/position baselines inside a section (IB1 defect rho 0.68, chemokine 0.61) but do not
  transfer between samples (R^2 to -45) and a case classifier fails across the stain batch (cosmx_HE_RB1 56%
  called IB1). Step 57 (112 um patches, IB1): group G8 holds 43% of >= 50 sources (O/E 1.61 after the field
  adjustment), but group does not predict the review score given depth (p 0.54); G8 candidates are mostly
  unscoreable (adequacy 13/33). Step 58 (7 um tokens): the positive control FAILS -- tokens within 15 um of a
  cell predict its RNA lineage no better than the 40-80 um ring (fibro 0.67 vs 0.74), so nothing cell-scale
  crosses the serial section; sources vs paired controls AUC 0.50-0.53, review score not predicted. Step 58's
  token tissue filter passes ~all tokens (glass not excluded) -- does not change the conclusion. Cell-scale
  morphology needs the CosMx section's own images (KRONOS2, in progress).
- **H&E neighbourhood of round-1 PASS vs REJECTED candidates (step 59, 2026-12-16).** IB1 seeds mapped onto the
  CosMx-section H&E, Cellpose nuclei within 50 / 75 / 100 um, nucleus-centred H-optimus-0 tokens, k-means fitted on
  the pass neighbourhoods (k 9 / 7 / 7; 50 um never reached refit ARI 0.75). Pass (65) vs rejected (<= 2, 22):
  **0 clusters differ at any radius** (depth-adjusted, Wald and 1 mm block bootstrap both q < 0.05). Pass vs
  matched controls (39): 4 / 3 / 6 clusters differ, all surviving the 15 um exclusion -- more dense small
  lymphocytes (100 um H02 19% vs 10%) and eosinophil-rich mixed tissue (H05 7.6% vs 2.8%), less pale fibrous
  stroma (H04 19% vs 28%) and vessel/stroma (H06). So the H&E neighbourhood follows candidate SELECTION (bright
  chemokine cells in a Hodgkin-type background), not the reader's call. Bounded by n = 22 rejected (H05 near
  them 5.4% per-seed mean, in between). Do not re-run at other radii or k hoping for a pass-vs-rejected split; a reader
  correlate needs the CosMx section's own images. Report `output/59_summary/step59_he_niche.html` (INTERNAL).
  **150 um (2026-12-16, own segmentation `output/59_he_nuclei_r150`, k 11): same answer** -- pass vs rejected 0,
  pass vs controls 9 of 11 clusters. **No distance-from-centre gradient** (`r150/distance_trends.csv`, per-seed
  slope of cluster membership on distance and inner <= 50 vs outer > 100 um share, 25 um rings): 0 clusters with
  both q < 0.05 in any group (pass, rejected, control vs 0) or contrast; pass slopes all within +-0.02 per 100 um
  (largest H02 -0.016, nominal). The pass-vs-control difference is already full size in the 0-25 um ring and flat
  to 150 um: it is a tissue-scale field (> 150 um), not a niche centred on the candidate. Within ~15 um registration
  error, so a single-cell-scale centre effect is not testable on the serial H&E.
- **Sign consistency across T compartments.** RETRACTED, and the primary reason is
  pseudoreplication, not the slide offset: the 5 T compartments have **ICC 0.875**, i.e.
  **1.11 effective observations per gene**, so the null p = 2*0.5^5 = 0.0625 is wrong. All 14
  "consistent" genes have a compartment mean exceeding their compartment SD, so agreement is
  arithmetic. Under the correct null (p = 0.5) the same 14/22 gives **p = 0.143, not
  significant** (`sign_pseudoreplication.csv`). Secondary reason: 7 of 9 checkable genes point
  the same way between the *reference* zones (`sign_offset_check.csv`). Only PDCD1 and CXCL9
  survive either check. **This is the region-as-unit rule broken with "compartment"
  substituted for "cell"** — when inventing a new consistency statistic, first ask what a
  uniform group-level shift does to it, and count the effective replicates.

