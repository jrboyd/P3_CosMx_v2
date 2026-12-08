# Chemokine source cells (steps 27-37)

Detail behind the index in `CLAUDE.md` (split out 2026-12-07). Maintain it here, in the same change that invalidates it; CLAUDE.md carries only the one-line rule.

## Chemokine source cells (steps 27-29)

Who makes CCL17/CCL22: HRS cells or dendritic cells. `scripts/27_script_hotspot_sources.R`
(the 80 hotspots vs RB1's own top-1% bins) and `scripts/28_script_bright_sources.R` (per
cell, sample-wide, by brightness tier) are the analysis; step 29 is the per-cell list, the
figures and the ROI review set. Outputs in `output/27_hotspot_sources/`,
`output/28_bright_sources/` and `output/29_bright_cells/`.

- **The hotspots are a DENSITY detector and miss most bright cells.** Pooled bin cp10k
  dilutes an isolated bright cell (one 100-count cell adds ~52 cp10k to a ~58-cell bin,
  under half the cut), so hotspots are clusters of moderate cells. Only **14% of IB1 cells
  with >= 50 chemokine counts (237 of 1,693) and 18% of those >= 100 (70 of 392) sit in a
  hotspot**; 38 of 80 hotspots contain no >= 100 cell. Step 11's 50/100/200 um sweep kept
  the same pooled rule and so never tested this. For anything about the sources, call
  cells, not bins.
- **Bright cells are Hodgkin-specific; moderate ones are not.** >= 50 counts: IB1 1,693 of
  767k cells vs RB1 **9** of 1.29M; >= 100: IB1 392, RB1 **0**. Cells with 10-49 counts
  exist in both (IB1 ~1.9%, RB1 ~0.1%).
- **Brighter = more HRS-leaning, not more DC.** In IB1, against depth-matched < 10 cells
  (depth EXCLUDES the chemokine counts), BATF3 8.5x -> 25x, IL13 1.9 -> 4.0, TNFRSF8
  1.5 -> 2.9, IRF4 2.3 -> 5.8 from the 10-19 to the 100+ tier (100+ vs 10-19: LTA 3.4,
  BATF3 3.0, IL13 2.1, TNFRSF8 1.9, all q < 1e-10), while DC-lineage genes do not rise
  (LAMP3 1.12 -> 0.74, XCR1 0.88 -> 0.60, CD1C and IDO1 flat). CCR7/CD80/CD83/CD40/CD86 rise
  too -- an activated-APC programme HRS cells also carry, so not discriminating. Area rises
  58 -> 108 um^2 but 10-49 sources are the same size in RB1, so size is partly generic.
- **IL13, BATF3, TNFRSF8 co-occur in the same IB1 sources beyond a matched null**: triple
  O/E **1.36** [1.29, 1.56] vs random detection-matched triples median 1.09 (p = 0.005);
  pairs 1.09-1.18. Lineage controls give 1.47 (CD79A-MS4A1) and 1.57 (CD3D-CD3E), so the
  triple is of lineage-like strength. **CCR7-LAMP3 does NOT co-occur (0.97)** -- no mregDC
  subpopulation among the sources. Two limits: BATF3's matched null pool is only 13 genes
  (its 52% detection among sources is unusual), and O/E shrinks under high detection, so
  do not compare O/E across tiers -- use the k-of-3 shares (>= 2 of 3: 10.6% at 10-19,
  54.6% at 100+; RB1 4.8% at 10-19). RB1's co-occurrence test is underpowered (its lineage
  controls barely clear their null), so it is not a usable contrast.
- **Step 27's pooled source excess is a population average over 23% of hotspot cells**,
  too many to be HRS; read it as "IB1 sources carry an HRS-compatible excess RB1's lack"
  (IL13 4.5x, BATF3 3.5x, CCR7 2.8x IB1/RB1), not as a cell identity.
- **Still NOT established: that any cell is an HRS cell.** Leakage localises a programme to
  a cell OR its contact (fact 6); FUT4 is flat (CD15 is a protein glycan, weak as RNA).
- **A k-of-3 gate is NOT a usable HRS filter; brightness is.** Among >= 50 cells the
  IL13/BATF3/TNFRSF8 triple is 123 observed vs ~108 expected under independence, and
  ">= 2 of 3" is only ~2x more common in IB1 than RB1 at matched brightness, so ~45% of
  passers would pass without HRS biology. Brightness >= 50 is ~300x Hodgkin-specific.
  Rank within the bright cells by the step-29 score; never gate on the genes.
- **Bright cells are NOT excluded from FL neighbourhoods.** Raw rates look enriched near FL
  (>= 50: 2.4x inside the 40 um footprint) but FL tissue is deeper (median depth0 ~500 vs
  ~290 beyond 800 um) and a count cut is easier to reach in deep cells. Depth-standardised,
  no FL-distance band excludes 1 (>= 50 in footprint 1.61 [0.83, 2.40]). On the control
  axis (ANY light-chain neighbourhood) >= 10 sources run 0.65-0.83x at 40-400 um and 1.59x
  beyond 800 um -- a lean away from B-cell clusters in general, not from FL, and >= 50
  cells do not share it. `output/29_bright_cells/fl_exclusion.csv`.

- **Radial CD45 (step 31) -- candidates are CD45-dim at the centre, but NOT rosetted.**
  Segmentation-free: mean CD45 in 5 um rings to 100 um around 500 random >= 50 cells and 500
  area-matched < 10 controls, read from the full-resolution image, each profile over its own
  50-100 um mean (`scripts/31_submit_radial_cd45.sh`). Centre (0-5 um) log2 **-0.44
  [-0.54, -0.34]** vs controls **-0.08 [-0.14, -0.02]** (FOV bootstrap), but no bright ring:
  10-20 um sits at -0.03 vs +0.02. Sorting both groups onto the candidate k-means shapes, the
  dim-centre-bright-ring shape is **equally common** (20.7% vs 19.3%), dim-centre-no-ring
  shapes are 1.8x enriched and the CD45-bright-centre shape 0.55x. And the HRS-leaning score
  does NOT track dimness (median 0.45-0.56 in the dim shapes vs 0.83-0.87 in the ring and
  bright-centre shapes), plausibly because IL13/TNFRSF8 leak in from activated T neighbours.
  **The classes are not discrete**: only k = 5 of k = 2-6 beat the single-Gaussian null, by
  0.001 in silhouette (0.177 vs 0.176), with silhouettes ~0.18 throughout -- a smear sliced
  by k-means. The rule as written had no correction for trying five k; next time require
  the pass at the 99th pct or across adjacent k. `output/31_radial_cd45/`.
- **The step-31 CD45 shapes do NOT separate the RNA (step 33).** Per cluster, the
  controls nearest each centroid reproduce the shape almost exactly -- including cluster 1
  (dim centre, bright ring at 10-20 um; 19% of controls) and cluster 5 (deeply dim centre,
  ring at 25-35 um) -- so the shapes are things ordinary cells do; only their frequency
  differs (clusters 4/5 1.8x, cluster 3 0.55x). Clusters 4/5 are simply LARGE cells (area
  109 um^2 vs 85-94; the DNA dip at 5-10 um is deeper), and cluster 1 is any cell with
  CD45-bright neighbours. In the step-28 gene framework (obs/exp vs depth-matched < 10
  cells, FOV bootstrap), **no HRS-leaning, DC or lineage gene is heterogeneous across the
  five clusters** (label-permutation test, BH q 0.45-0.94): IL13 2.8-4.1x, TNFRSF8 1.7-2.5x,
  LTA 2.3-4.2x everywhere. The one hit is **BATF3** (q = 0.036): 22-25x in the CD45-RICH
  contexts (clusters 1, 3) vs 12.6-15.7x in the dim ones (4, 5) -- the opposite of what an
  HRS-by-morphology reading predicts, and not T leakage (CD3E is < 1 in every cluster and
  CD3D is highest in cluster 4). Power: 63-140 cells per cluster, intervals ~2-fold wide, so
  this excludes large RNA differences only; it was decisive for BATF3 because BATF3 is the
  best-detected gene. `scripts/33_script_cluster_followup.R`, `output/33_cluster_followup/`.
- **Wide CD45 (step 32): candidates sit in a CD45-dim zone >= 400 um across, and it is
  mostly LYMPHOID COMPOSITION, not a CD45-negative niche.** Same cells, 25 um bands to 500 um
  at pyramid level 3, each profile over its own 400-500 um ring
  (`scripts/32_submit_wide_cd45.sh`). Candidate minus control: **-0.33 log2 at 0-25 um,
  -0.24 at 100 um, -0.10 at 250 um, 0 by ~400** (FOV bootstrap excludes 0 to 350 um); DNA
  is slightly HIGHER around candidates (+0.05 to +0.08), so it is not sparse tissue; the
  defect fraction is identical in both groups (~0.46) and adjusting for it changes nothing.
  What explains it: the zone is B-rich (19-23% vs 11%), T-rich (19-26% vs 11%) and
  myeloid-poor (24% vs 31%), decaying over the same ~400 um, and B cells are the dimmest
  CD45 lineage on this stain (step 30: B 1,209 vs T 1,508 vs myeloid 1,789). Adjusting for
  the band's B share cuts the deficit to **-0.14 at 25-50 um and -0.08 at 75-250 um**,
  intervals grazing zero; only the centre band keeps -0.26 (the cell itself, step 31).
  Consistent with fact 4 (chemokines concentrate in B-dense tissue). Two limits: the own-
  ring reference forces zero at 400-500, so ">= 400 um" is a floor not a size; and 100 um
  is plenty for the rosette question (all centre structure is inside 15 um) but any
  environment question needs this wider design. `output/32_wide_cd45/wide_profile.csv`.

- **Nuclear size / shape (step 34): the candidates' nuclei are PALE-FILLED, not larger, and
  the RNA runs the other way.** `scripts/34_script_nuclear_size.R` (vendor NucArea /
  NucAspectRatio / Mean.DAPI, population-wide) + `34_extract_polygons.R` +
  `34_nuclear_in_polygon.py` (DNA measured inside each cell's vendor polygon, the 1,000
  step-31 cells) + `34_polygon_qa_sheet.py` (look at them). `output/34_nuclear_size/`.
  - **Vendor NucArea rises with brightness** (IB1 30.7 -> 50 -> 56 -> 61 -> 70 um^2 across
    tiers) and is 1.2-1.45x larger in >= 50 cells than < 10 cells of the same cell-area
    decile -- but the IMAGE, area-matched, finds no dense-nucleus difference (42.7 vs 40.0
    um^2, ns). The vendor's nuclear segmentation is staining-dependent (nuclear fraction
    0.78 in RB1 vs 0.54 in IB1 at < 10; Spearman with the image area only 0.57), so do not
    read its within-IB1 contrasts as nuclear size.
  - **What IS different, from the picture:** candidate polygons are filled with pale,
    uniform DNA at ~0.7 of dense-nucleus intensity -- pale fraction 0.82 vs 0.72, DNA CV
    0.26 vs 0.33, "mostly pale, not dense" 33% vs 13% of controls [diff 0.15, 0.25] -- with
    fewer dense pixels at the centroid (54% dim vs 36%) and more bright nuclei pressed
    against the outside (0.46 vs 0.39). Lobation (DNA maxima) and nucleoli (dark holes) do
    not differ. **By eye the pale-filled polygons cannot be told from focus blur** in a
    single plane (`qa_polygons_*_pale.png`); vesicular HRS chromatin would look the same.
  - **The HRS-leaning RNA goes with dense, bright nuclei, not pale ones.** Within brightness
    band, brightest vs palest Mean.DAPI quintile: IRF4 1.8-2.1x, BATF3 1.4-1.6x, IL13
    1.3-1.7x (q < 0.01 at 10-49), LYZ 0.36-0.58x; largest vs smallest NucArea quintile:
    LTA 0.5-0.6x, CCR7 0.6-0.7x, IRF4/BATF3/CD40/CD83 0.6-0.8x, nothing up. Among the 500
    candidates, pale-fill vs HRS-leaning score rho = -0.19. Third axis in a row (CD45 shape,
    step 33; nuclear size; DAPI paleness) where morphology-HRS-like and RNA-HRS-like cells
    are different cells. Either the bright population is two populations (pale large
    nuclei, RNA-quiet; dense activated nuclei carrying IRF4/BATF3/IL13) or the pale ones
    are out of focus and lose in-plane transcripts; the data here cannot say which.
  - **Two gate revisions are recorded in the script header.** The first pre-declared gate
    (lymphocyte nuclei smaller than myeloid/fibro; NucArea vs the 5-10 um DNA band) was
    wrong on both premises and was replaced by image agreement BEFORE the full run; and a
    centroid-anchored image measure was abandoned because candidate centroids sit on dim
    pixels (725/1,000 flooded). Polygon-bounded measurement is the usable design.
  - Image reads from scratch are I/O-bound and variable (0.2-2 s per 40 um window).

- **Fragment reconstruction (step 35): chemokine-bright polygons are CONTIGUOUS far beyond
  chance, but the composites are mostly multi-nucleated groups, not single carved-up giant
  cells.** `scripts/35_submit_giant_cells.sh` (select -> per-FOV polygon rasterisation and
  adjacency as a SLURM array -> analyze; ~1 h). Two partitions: connected components of
  touching positive polygons (contact >= 3 px) and a nucleus-anchored assignment (one dense
  nucleus per composite); null = 200 within-FOV permutations of the expression rows.
  - At >= 20 counts **60% of IB1 seed composites have >= 2 members vs 6% under the null,
    20% exceed 300 um^2 vs 0.1%** (p at the 0.005 floor); anchored 20% vs 1.5%; holds at
    >= 50 (22% vs 1.4%) and without seam composites. RB1's brightest cluster only at >= 10
    (19% vs 1.3%), not at >= 20 (1.7%).
  - Nuclei: multi-member composites hold FEWER dense nuclei per member than random
    contiguous sets (0.75 vs 0.84 at >= 20, 0.71 vs 0.85 at >= 50) but 44% contain >= 2
    nuclei and the "<= 1 nucleus" share is not elevated (26% vs 28%). The typical composite
    is several nucleated bright cells plus some nucleus-free fragments.
  - RNA within composites (anchored, 312 composites): fragments carry MORE programme than
    the nucleus member (CCR7 1.84x [1.51, 2.27], BATF3 1.25x, LTA 1.25x, TNFRSF8 1.34x ns)
    and LESS T transcript (CD3E 0.45x, CD3D 0.64x) -- the predicted direction, modest size,
    same under the split/dropped ambiguity variants (8% of fragments ambiguous).
  - **"Nucleus-free" means no DENSE nucleus** (DNA >= the field's Otsu, set by packed small
    lymphocytes). The panels (`panels_IB1_thr20_anch.png`) show many fragments enclosing a
    PALE nucleus, so composites are groups of chemokine-bright pale-nucleus cells around one
    dense nucleus -- step 34's pale phenotype, spatially grouped -- not cytoplasm carved off a
    nucleus. Read "fragment" accordingly. **The panels also draw every CCL17/CCL22 molecule**
    (from step 29's `ib1_chemokine_tx.csv.gz`, IB1 only) with the step-29 density rings and a
    bar per touching pair carrying step 36's class. cid 3505 is the anchor rule failing on
    screen: 787 molecules in three pale-nucleus polygons attached to a 21-count dense-nucleus
    bystander. **Do not judge the mixture from the panel sheet** -- it is the 24 LARGEST
    composites by area, which favours chains, and by eye it read as "mostly chains"; step 36
    scored every pair and found the opposite.

- **One cloud or two (step 36): ~75% of touching member pairs are ONE molecule cloud across
  the polygon boundary, so the typical composite is one source carved into polygons.**
  `scripts/36_script_molecule_dip.R` (~1 min on 8 cores). Statistic: members' molecules
  projected on the centroid axis, 1 um KDE, density at the polygon boundary (from the polygon
  support functions) over the smaller side's peak; cut 0.74 = equal-error point between two
  count-matched references from isolated bright polygons (one cell cut by a random line vs two
  cells placed polygon-tangent), each misclassified ~10% (3-7% once the dimmer member has
  >= 35 counts). Real pairs are bimodal on exactly those two modes. Anchored, >= 20, seed
  composites: 78% of pairs one cloud; 75% of composites one cloud on every edge, 13% separate
  on every edge, 12% mixed; components chain more (61% / 7% / 32%). Flat across thresholds and
  count bins. Nucleus-to-fragment edges are MORE continuous (79%) than fragment-to-fragment
  (65%). **Two earlier statistics failed their own references and must not be revived**: a
  density sampled along the centroid LINE (sigma 2 um merges clouds 10 um apart; sigma 1 um
  misses any cloud off the line) and an unsupervised mixtools EM (spurious optima with a
  near-empty component in a third of the two-cell reference). "One cloud" cannot separate a
  carved cell from a dim neighbour holding only spill-over -- both mean the fragment is not an
  independent source. `output/36_molecule_dip/{cut.csv, summary.csv, pair_class.csv,
  composite_class.csv, pairs_by_nucleus.csv, panel_sheet_pairs.csv}`.
  - **Design gap found, not fixed:** anchors had to be chemokine-positive, so 69% of
    nucleus-free fragments at >= 20 are ORPHANS touching no positive nucleated polygon. A
    giant cell's nucleus polygon has little cytoplasm and may not clear the threshold. The
    follow-up is "any nucleus-bearing polygon can anchor", with step 34's pale-nucleus
    measures on those anchors. `output/35_giant_cells/`; `35_composite_panels.py` draws the
    largest composites on morphology; report: `output/35_summary/hrs_candidates.html`
    (`scripts/35_summary_report.Rmd`, rendered by `scripts/sbatch/render_35_summary.R` after
    `scripts/35_report_figures.py`).

### Step 29: per-cell list, figures, ROI review set

- `source_cells.csv.gz`: every source (>= 10) in both samples with canvas px, tier, the
  HRS-leaning score and k-of-3. **The score** is the mean over IL13/BATF3/TNFRSF8 of
  log2((obs + 0.5) / (exp + 0.5)), exp from the same sample's < 10 cells in the same depth0
  decile -- step 28's reference. It ranks; it does not call.
- `roi_png/<group>/`: 120 full-resolution 150 um PNGs (+ a contact sheet per group) in six
  groups of 20 -- high (100+), medium (50-99), low (10-49) x {random draw, top score} -- in
  the step-15 style (imports `15_roi_pngs.py`: same ranges, Membrane x0.5, G omitted).
  **Rings are CCL17+CCL22 density contours** (sigma 8 um) at 6 / 12 / 24 molecules per
  100 um^2, roughly a 25 / 50 / 100-count cell's own peak, so ring count reads as
  brightness. `roi_png_index.csv` has `own_tx_matches`: the selected cell's assigned
  molecules must equal its chemo count (all 120 do). This is the G2 review set. Each
  composite has a `_gray.png` twin (sorts straight after it): DNA / CD45 / Membrane / PanCK
  as single grey panels over the same fixed ranges, **no** Membrane gain, same rings and
  crosshair, and a "what to look for" caption line for the pathologist.
- `ib1_chemokine_tx.csv.gz`: all 1,272,591 IB1 CCL17/CCL22 molecules (54,945 unassigned) in
  canvas px from the flat tx file via `cosmx_local_to_px`; agrees with the per-FOV transcript
  files (4,921 vs 4,918 in a test box).
- **Two traps from building it.** (a) The smoke run reads the tx file's first lines, which
  cover only FOVs 1-4 and cut the last one part-way; smoke candidates are therefore drawn
  from the fully read FOVs, or their windows carry no molecules and the ring code never runs
  -- which is how the first smoke PNGs came out ringless. (b) The full R run takes ~40 min,
  almost all of it the awk pass over the 13 GB tx file.
- Regenerate: `J=$(sbatch --parsable --mem=48G --time=1:30:00 scripts/sbatch/run_rscript.sh
  scripts/29_script_bright_cells.R)` then `sbatch --dependency=afterok:$J --mem=16G
  scripts/sbatch/run_python.sh scripts/29_bright_cell_rois.py` (~9 min). Both take `smoke`.

### Step 37: the hotspot blind spot on the image

`scripts/37_hotspot_zoom.py` (`sbatch --mem=16G scripts/sbatch/run_python.sh ...`, 3 min)
renders `output/37_hotspot_zoom/hotspots_miss_most_bright_cells.png` (1 mm on hotspot
IB1_55_162, DAPI + molecule density at level 2, clamp 21.1) and `IB1_57_161_zoom.png` (200 um
at full resolution, two panels: A the same overlay, B the step-35 panel style with every
polygon, molecule and ring). Both are embedded at the top of section 4 of the step-35 report.
**`HRS_hotspots_miss_most_bright_cells.png` in the project root is the superseded scratchpad
preview of the first figure** (gitignored); the step-37 copy is the one to use.
`IB1_57_161_box_molecules.csv` is the figure's one number: the box holds 305 molecules, 177
(58%) of them in four >= 20 polygons, 153 in one 90/38/25 three-polygon composite -- so this hotspot DOES contain the
brightest source in its field, and the blind spot is specifically the ISOLATED bright cell
(the 112-count cell at the window's left edge is outside every bin). Density bins find
clusters and grouped sources; they miss most of the isolated ones (fact in step 28 above).


- **Seeded HRS resegmentation, tier 1 (step 45): merging carved pieces back onto bright seeds FITS
  HRS cells better than a size-matched random merge, on every pre-declared test; it merges rarely.**
  `scripts/45_script_hrs_units.R` (fovs / build / analyze) + `45_nuclei_cellpose.py` + `45_qa_nuclei_sheet.py`;
  run `bash scripts/sbatch/45_submit_hrs_units.sh` from the data folder (~25 min: Cellpose on 16 GPUs,
  then ~13 min R). Outputs `output/45_hrs_units/` (`fit_tests.csv`, `merge_summary.csv`,
  `gate1_contamination.csv`, `t1_reader.csv`, `units.csv.gz`, `masks/`, `overlap_*`/`nuclei_*`,
  `qa_nuclei_sheet.png`). Tier 1 = whole vendor polygons joined, counts summed; nothing reassigned
  below the polygon (tier 2 = step 48, below).
  - **Rule B** (primary): from each defect-free tier >= 50 seed (1,693 in step 35's 294 IB1 FOVs) follow
    step-36 one-cloud edges into polygons that do NOT own a Cellpose nucleus; adopt one nucleated
    one-cloud neighbour only if the unit has none. Rule A = whole one-cloud component (sensitivity).
  - **Nuclei MUST come from Cellpose here.** At the FOV Otsu, packed nuclei fuse into blobs up to
    ~33,000 um^2 (erosion and higher cuts do not separate them), and step 35's dense threshold misses
    pale nuclei -- B built on it visibly merged neighbours holding a whole nucleus (smoke QA sheet).
    Cellpose (cpsam, 2x downsampled DNA) gives a nucleus to 93.0% of polygons vs 78.4% by threshold;
    dim controls hold their own nucleus (median capture 1.00). Env: see ENVIRONMENTS.md (VACC).
  - **What B does:** merges in 24% of >= 50 seeds (413; 554 pieces, 1% outside the matched tier);
    seed polygons without a nucleus 9.3% -> 1.3%; nucleus held whole (capture >= 0.8) 86% -> 94%
    (dim controls 95%). Typical merge = the other half of a nucleus the vendor split, or a sliver.
  - **Fit vs 20 size-matched random connected merges per seed (FOV bootstrap, all p ~0.002-0.004):**
    F1 per-transcript d-likeness (step-39b profiles, lldist) +0.0077 [0.0054, 0.0099] over random;
    F2 HRS-leaning : lineage ratio (log) +0.39 [0.31, 0.47] -- real merges keep it (-0.04), random
    ones dilute it (-0.43); F3 ring HRS-leaning rate -0.15 [-0.25, -0.06] per 1000 depth0 below the
    random-merge ring. G1: added pieces carry FEWER lineage markers than the unit's neighbours
    (T 0.70 [0.60, 0.82], B 0.61, myeloid 0.51).
  - **Read the effect sizes with the generic drift:** random merging of DIM seeds raises their
    d-likeness by +0.034 per transcript -- more than real merging moves a seed (+0.014) -- so "toward
    d" is partly what any mixing does; only the real-vs-random contrast is evidence. And the ring
    falls mostly because it moves outward (seed ring 1.84 -> B 1.95 / random 2.00 medians; mean
    drops -0.71 vs -0.56): the real merge's extra depletion is modest. Source neighbourhoods stay
    far above dim controls' rings (0.70) -- spill-over and contact (39f/39h) remain.
  - Rule A (whole cloud) predicts the reader WORSE than the polygon (R^2 0.16 vs 0.25): the cloud
    over-merges; use B.
  - **Dimmer sources (20-49 chemokine counts) replicate every test, more strongly.**
    `bash scripts/sbatch/45_submit_hrs_units.sh dim` (build -> analyze only, ~25 min; reuses the
    >= 50 run's Cellpose nuclei; `output/45_hrs_units_dim/`; no reviewed candidates, so no T1).
    4,771 seeds in the same 294 FOVs; B merges 18% (856; 1,134 pieces, 2% outside the tier); seed
    polygons without a nucleus 12.1% -> 4.4%. Real minus random: F1 +0.0127 [0.0110, 0.0142], F2
    +0.41 [0.35, 0.46], F3 -0.21 [-0.28, -0.15]; G1 T 0.68 [0.58, 0.79]. Generic drift is the same
    size (dim-seed random merge +0.038), so again only the contrast is evidence. Unlike >= 50, the
    ring median RISES after the merge (1.47 -> 1.55) but less than after random merges (1.69).
- **Pixel-level units, tier 2 (step 48): drawing the boundary from the Membrane image instead of the
  vendor polygon does NOT make seeds more HRS-like; the tier-1 multi-piece merge stays the best fit.**
  `scripts/48_script_pixel_units.R` (prep / analyze) + `48_pixel_units.py` (segment; Cellpose env) +
  `sbatch/48_extract_tx.sh` (one awk pass over the netfiles tx file, ~1 h, 73M molecules in 294 FOV
  boxes -> `output/48_pixel_units/tx/`, 1.4 GB; rerun only if units change) + `48_qa_sheet.py`
  (INTERNAL outline check, `QA48=<n>` env). `bash scripts/sbatch/48_submit_pixel_units.sh noextract`
  from the data folder (~2 min). Outputs `output/48_pixel_units/` (`tests.csv`, `variants_summary.csv`,
  `t1_reader.csv`, `unit_variants.csv.gz`, `verdict.txt`).
  - Units per seed / dim control: **M** watershed on Membrane (ch 2) from every Cellpose nucleus, cap
    10 um own / 4 um others, opened 0.5 um (watershed_ift spurs); **MC** = M where chemokine density
    >= 25% of max (CIRCULAR: report only beside M); **N** nucleus grown isotropically to M's area; **P**
    vendor polygon re-rasterised; **B** tier-1 rule-B merge. All molecules inside counted, whoever the
    vendor gave them to. 8% of seeds share a nucleus with another seed: tests keep one per nucleus.
  - **Frame check passes:** P depth reproduces the vendor depth's reader link (R^2 0.248 vs 0.251).
  - **In packed tissue a cell is its nucleus plus a thin rim**: M median 93 um^2 vs P 104 (seeds),
    and M, N, P mostly coincide by eye. The variants cannot differ much.
  - Seed M - N (FOV bootstrap, n 1,641): d-likeness +0.0008 [0.0001, 0.0015] (passes, but ~1% of the
    seed-vs-control gap of ~0.09); purity -0.013 [-0.040, 0.014] fail; ring +0.07 [0.01, 0.13] WRONG
    way (M leaves more HRS transcripts outside than the disc). Controls M - N: 0 on fit.
  - M vs P improves controls as much as seeds (purity +0.085 controls, -0.09 seeds): not HRS-specific.
    **M vs B: B wins on every measure** (fit -0.0016, purity -0.067, ring +0.31 for M): the HRS signal
    sits in pieces beyond the main nucleus's membrane basin, so a one-nucleus unit cannot hold it.
  - On the QA sheet several chemokine clouds sit BESIDE the chosen nucleus, over a neighbour: either
    the cloud's cell is the neighbour or the cytoplasm spans several basins. Unresolved.
  - **Reader (T1, n 89): the score follows the vendor cell's depth, not the membrane unit's.** P depth
    R^2 0.248; M depth 0.152, and adds nothing given P (0.08, p 0.84); transcripts over the Cellpose
    nucleus 0.157. M's d-likeness adds weakly on top of P depth (p 0.054). Note step 47's "nuclear"
    is the vendor's CellComp, not the Cellpose nucleus; the two do not say the same thing.
- **Nuclear form of the resegmented units (step 46): sources have larger, paler, irregular,
  nucleolated nuclei than matched dim cells -- modestly; true lobation and multinucleation are
  ABSENT.** `scripts/46_nuclear_form.py` (every Cellpose nucleus, 1.20M in 294 FOVs; Cellpose env)
  + `46_script_nuclear_form.R` + `46_form_sheet.py`; `bash scripts/sbatch/46_submit_nuclear_form.sh`
  from the data folder (~5 min). `output/46_nuclear_form/` (`B_sources_vs_controls.csv`,
  `C_rna_vs_form.csv`, `A_reader.csv`, `unit_form.csv.gz`, `form_sheet.png` INTERNAL).
  - Measures on the unit's main Cellpose nucleus: n_lobes (bodies separated by a waist, distance
    transform), n_indent (convexity defects >= 1 um), form 4piA/P^2 (perimeter on a 1.5 px-simplified
    outline: the 2x-upsampled masks' staircase otherwise reads a disk as 0.76), elongation, DNA
    relative to the FOV's median nucleus, chromatin CV, clearing (interior < half the median), dark
    holes >= 0.5 um^2 (nucleoli-like), and nuclei the unit owns. Gate L0 (dim controls: 98% one lobe,
    median 42 um^2) passed.
  - **Separated lobes essentially never occur** (>= 2 lobes: 0 of 1,715 >= 50 source units, 0.06%
    of controls). Units owning >= 2 nuclei: ~15% of sources AND of controls -- no binucleate excess.
    No Reed-Sternberg form is visible at this resolution in either measure.
  - **Sources vs their paired dim control (B unit, FOV bootstrap, all q < 0.01), >= 50 band:** nucleus
    area x1.31 (58 vs 47 um^2 medians), indented 21% vs 11%, form -0.018, DNA -10% relative to the
    field (paler), chromatin CV +0.019, clearing x2.9, dark holes 10% vs 3%. The 20-49 band repeats
    every one except DNA level, smaller where it is graded (indent, holes, clearing). Controls are
    matched on POLYGON area, so part of the area difference is the merge.
  - **Within sources, RNA HRS-likeness now tracks form (whole cells, within FOV, given depth):** >= 50
    band d-likeness with area +0.12, DNA level +0.13 (raw +0.45), clearing +0.09, chromatin CV +0.07,
    form -0.09 (more irregular); 20-49 band repeats form (-0.13) and CV (+0.11), not area. Small
    (|rho| <= 0.13) but it softens "morphology-HRS-like and RNA-HRS-like are different cells": on
    whole cells, size and irregularity lean WITH the RNA. DNA level still points the step-34 way
    (RNA-HRS-like = brighter nuclei) while sources as a group are paler than controls.
  - By eye (`form_sheet.png`): among candidates, most ">= 2 indentations" are Cellpose cut lines where
    a nucleus is packed against a neighbour; unreviewed >= 50 sources include large (100-190 um^2),
    pale, vesicular, kidney-shaped nuclei -- the most HRS-like forms on the sheet.
