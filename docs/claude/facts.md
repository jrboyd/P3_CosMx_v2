# Ten facts not derivable from the code

Detail behind the index in `CLAUDE.md` (split out 2026-12-07). Maintain it here, in the same change that invalidates it; CLAUDE.md carries only the one-line rule.

1. **Cluster labels come through `scripts/lib/cluster_labels.R`, never from HierAnnot.**
   HierAnnot's `annot_path` is wrong for a substantial minority of clusters on this data
   (stroma called macrophage, endothelium called neutrophil, pDC called plasma cell).
   `scripts/09b_script_marker_relabel.R` holds the audit. The lookup `stop()`s rather
   than falling back, on purpose.

   **The audit covers IB1, RB1 and merged, at three clusterings each** —
   `pearson_clusters_low`, `pearson_clusters_high` and `inSitu_clusters` (the vendor
   InSituType call). Only IB1 has HierAnnot labels to compare against, so RB1's and
   merged's `agrees` column is empty: marker calls with no independent comparator.

   **Do not use the merged labels for cell identity.** `09c_script_cluster_consistency.R`
   shows why: merged `pearson_clusters_low` cluster 1 is 93.6% IB1 cells that IB1's own
   audit calls `low-information, defect_dominated` at 70.1% defect — pooling dilutes the
   defect fraction to 42%, under the 50% `DEFECT_MAX` guard, so it escapes the guard and
   acquires the label "Neutrophil". Merged cluster 0 does the same for RB1's unresolved
   mass and gets "B cell". **Pooling launders defect-dominated tissue into a lineage
   label.** Per-sample audits decline both. Cross-sample cell type comes from the argmax
   marker caller (`output/16_celltypes/`), which is now a checked result and not an
   assumption.

   **The ban is about DILUTION, not about merging, and step 19 lifts it under one
   condition.** The failure needs defect cells present to dilute. `output/19_celltypes/`
   drops them per cell BEFORE clustering, so there is nothing left to launder, and its
   merged labels are valid — the gate in `19_script_cluster_health.R` confirms no large
   low-signal cluster survives. Merged labels built any other way remain banned.

   **`inSitu_clusters` is the only clustering whose ids mean the same thing in every
   object** (the vendor assigns them once; `pearson_clusters_*` are re-derived per object
   and so IB1's cluster 3 and RB1's cluster 3 are unrelated). Both samples' audits agree on
   7 of 10 vendor clusters. The three that differ each have a mechanical cause visible in
   the audit's own columns: `f` is Mast cell in all three but capped out in IB1 (14.97% vs
   the 6% cap); `d` is `ambiguous` everywhere with margins of 0.009-0.034; `c` is T cell on
   clean CD3D/CD3E/CD3G in IB1 and merged, and "Neutrophil" in RB1 on a **single gene**.

   **The Neutrophil family has one gene on this panel** (CSF3R; FCGR3B is absent), so it
   cannot reach `confident` — `MIN_FAM_GENES` enforces that. Every Neutrophil call in the
   project rests on one marker. Treat them all as unresolved.

2. **The spatial QC is asymmetric between samples.** IB1 lost 2,013,225 cells to a
   staining/section rule that RB1 was never evaluated for (`qc_spatial_staining ==
   "not_evaluated"`, `fail_staining = 0`). Any cross-sample claim on the `qc_passing_all`
   pools (IB1 400,111 vs RB1 1,399,189) inherits that. A symmetric tier is
   `qc_spatial_fovpx == "ok" & qcCellsPassed`, which gives IB1 1,877,697 / RB1 1,399,189.
   See `output/02_spatial_QC/qc_spatial_attrition.csv`.

3. **The Hodgkin chemokine field is real, has a measured extent, and contaminates
   "background".** Step 13 called the field "tissue-wide"; step 17 read the same IB1-vs-RB1
   background difference as a slide offset. `field_extent_verdict.csv` settles the part that
   is settleable, by asking whether the elevation *decays with distance* from the hotspots —
   a field must, a slide effect cannot. Each sample's OWN top-1% bins are the peaks, so RB1
   is a construction-identical control.

   - **The field is real and Hodgkin-specific.** IB1 falls 2.71x [1.95, 3.91] from near field
     (100-400um) to far field (>1600um); RB1 falls only 1.20x [1.14, 1.26]. Ratio **2.27x
     [1.62, 3.25]**, FOV cluster bootstrap, excludes 1. Most of the decay is spent by
     **400-800um** (75.7 -> 47.6 -> 29.4 -> 12.1 cp10k), then it plateaus.
   - **The field does NOT explain the whole background elevation.** At >1600um IB1 is still
     **4.07x** RB1, flat in distance. Whether that residual is a slide offset or diffuse
     sub-threshold HRS cells is **NOT RESOLVED** — a far-field spatial-coherence test was
     built and is uninformative (IB1 ratio 0.909 p=0.030, RB1 0.944 p=0.007: the no-Hodgkin
     control is *more* clustered, so clustering here is generic).
   - **Do not use all of IB1 `background` as disease-free reference.** 40% of it (2,360 of
     5,898 non-peak bins) sits within 800um of a hotspot and carries field signal. The clean
     reference is `background` **>800um from any hotspot**: 3,538 bins, 60% of it. The binomial
     model is fitted under BOTH definitions (`refdef` column in `binomial_model.csv`); use
     `far_background` for anything referencing IB1 background.
   - **What cleaning it actually did, both directions tested:** every within-IB1 ligand result
     strengthened (CD274 pooled 1.743 -> 1.833, myeloid 1.930 -> 2.014; PDCD1LG2 pooled
     1.810 -> 1.915, B 3.132 -> 3.494), confirming the contaminated reference was diluting
     them. But it did **not** shrink the between-slide offset (CXCL13 in T 5.33 -> 5.55, LAG3
     3.20 -> 2.98), so **the offset is NOT field contamination — that explanation is excluded**.
     And the DiD stayed **0 of 30**: CD274 myeloid reached nominal p = 0.047 and CD274 T
     p = 0.075, i.e. 1 nominal hit against 1.5 expected by chance, nothing surviving BH.
     Cleaning the reference is closed as a route to rescuing the cross-sample comparison.
   - Spearman rho does NOT separate the samples (IB1 -0.180 vs RB1 -0.095 at bin level;
     -0.287 vs -0.280 at FOV level). Both decline monotonically because the field is
     spatially autocorrelated. **The amplitude of the decay is the discriminating quantity,
     not its monotonicity** — a general lesson about rho.

4. **`B_dense` means different biology in the two samples.** The shared architecture axis
   (per-bin B share among typed cells, within-sample quantiles) is the only way to regionalise
   RB1 — its light-chain readout is degenerate, 178/178 neighbourhoods kappa-restricted. But
   RB1's `B_dense` carries the FL germinal-centre programme graded across its boundary
   (BCL2 -0.70, BCL6 -0.70, MME -0.74) while IB1's does not (all flat). IB1's B-dense tissue is
   where the Hodgkin chemokines concentrate instead (CCL17 21.8 -> 7.3 across the boundary,
   flat in RB1). Any `arch`-based result is about B-dense tissue, not about FL.

5. **The between-slide offset is larger than the within-slide regional effects.** Measured
   on the two samples' *reference* zones (IB1 background vs RB1 interfollicular, within T
   cells, depth stratified out), the checkpoint/exhaustion genes differ by odds ratios up to
   **5.33** (CXCL13 5.33, LAG3 3.20, CTLA4 1.88). The largest *within*-sample regional effect
   anywhere in the project is 1.93 (CD274, IB1 hotspot) or 1.82 (PDCD1, RB1 follicles).
   **Check the reference contrast per gene before concluding anything cross-sample** —
   `did_within_celltype.csv` carries `or_reference`/`ref_class` for exactly this. Where the
   reference contrast is large the comparison is foreclosed by the design, not by the
   analysis, and no depth or method fixes it (CXCL13 5.21 disease vs 5.33 reference; LAG3
   4.64 vs 3.20).

   **Do not over-read the 0-of-30 null.** The DiD variance is the sum of two bootstrap
   variances, so its median detectable effect is only **1.8-2.5 fold** — the weakest test in
   the project. Where the reference contrast is *null*, a DiD null is a power failure, not a
   retraction. **CD274 is the live exception**: reference OR 1.11/1.07 (ns, so no offset), DiD
   1.76 in T cells (p = 0.054) and 1.53 in myeloid (p = 0.069). PD-L1 higher in IB1's FL than
   RB1's is unresolved and is the best remaining cross-sample candidate; it wants more FL
   tissue in IB1 (20 FL FOVs vs RB1's 346), not more genes.

   Prefer within-IB1 designs (the CCR4 field gradient is the model) over anything that
   subtracts RB1 from IB1.

6. **Both cell-type callers are neighbourhood-contaminated, and the CLUSTERING is the worse
   of the two.** Holding a cell's own PC-marker count at zero, the cluster calls it PC 30.1%
   of the time within 10um of a plasma cell and 3.6% beyond 80um — an 8.4x gradient on
   proximity alone. Across that range the cluster's PC rate moves **6.8x against argmax's
   2.5x**. The mechanism is specific: the leaked mass is light chains, which
   whole-transcriptome clustering sees and argmax's narrow PC set excludes. **Argmax is
   partly protected because its marker set is narrow** — prefer it wherever a promiscuous
   high-abundance neighbour exists. Step 18 also measured leakage directly: marker
   transcripts are displaced toward the marker-rich neighbour, more where the two callers
   disagree (myeloid +0.127 log2 [0.070, 0.189], T +0.114, fibro +0.103), and those are
   floors because cells where leakage captured BOTH callers sort into the "agrees" column.

7. **A neighbourhood gradient is NOT evidence of leakage on its own.** The step-19e halo test
   (P(label) against a neighbour's marker load, own markers held fixed) cannot separate
   leakage from ordinary tissue architecture, and rising lines are the EXPECTED null: cell
   types cluster, so a cell with no markers beside a marker-rich neighbour genuinely is more
   likely to be that type with dropout. The Plasma cell label was flagged at 12.7x and the
   flag was WRONG — conditioning on the cell's own light chain collapsed it to 1.6x, and
   PC-labelled cells carry half the B markers and 5-10x the light chain of non-PC-labelled
   cells in the SAME donor-load bins. A high fold marks a label to investigate
   (`needs_conditioning`), never one to distrust. `output/19_celltypes/pc_halo_test.csv`.

8. **`cp10k` means two different things.** Step 11 and the bin tables use the *pooled*
   share of a bin's transcriptome; step 10 per-gene uses the *mean of per-cell* shares.
   They are not comparable. cp10k is also compositional and fakes depression in
   top-abundance genes, so results are gated on cp10k **and** detection rate agreeing in
   direction (`scripts/14_script_lightchain_in_out.R:450-460`).

9. **The over-fixation defect is spatially confounded with almost everything in IB1, and
   dropping it per cell does NOT make the surviving area uniform.** Removing the cells is
   necessary and is done everywhere (`16_script_regions.R:166`,
   `16_script_celltype_pseudobulk.R:51`), but it leaves a defect-shaped *sampling* of the
   section. Measured in `output/21_interface/matched/defect_qc_verdict.csv`:

   - **Burden differs by region.** Per-bin defect fraction is **0.33 in FL bins, 0.45 in
     background, 0.59 in cHL hotspots** (IB1 loses 59.1% of its cells overall). Any two-region
     contrast is therefore between differently depleted tissue — SMD −0.60 for FL vs background.
   - **It is a rim, and the rim is the confounder.** rho(defect fraction, distance to tissue
     edge) = **−0.578**; median fraction 0.445 at 100–400 um from the edge and 0.036 beyond
     400 um. Because of that it also rises with distance to the nearest FL focus
     (rho **+0.379**, p = 1.4e-145).
   - **It tracks the chemokine axis.** Inside FL tissue, defect fraction against CCL17+CCL22
     is rho **0.412** at bin level (0.379 at FOV level, SMD 0.85 across a low/high split).
     Consistent with `qc_11_flattening_vs_chemokine.R`, which found the discarded cells
     chemokine-**enriched** (CCL17 1.20x).
   - **Consequence: carry per-bin defect fraction as a covariate**, not just the per-cell drop.
     In step 21 the adjustment moved individual gene deltas by a median 40–50% of their own
     magnitude and flipped 9–20% of signs, without changing the overall verdict.
   - **IB1's "tissue pieces" are coverage, not anatomy.** The same single-linkage decomposition
     gives **2** pieces pre-drop and **3** post-drop — the defect split the lower tissue mass.
     Do not read a piece boundary as a tissue boundary.

10. **The two cell-type callers agree on only 70.2% of cells, and step 16's "RB1 is
   spatially homogeneous" is WRONG — corrected, with the control run.** Step 24 re-ran step
   16's co-occurrence permutation under both label sources; step 24b then ran the control
   that separates better labels from more statistical power
   (`output/24_arch_relabel/matched/`).

   - **Agreement is 70.2%** over 998,544 cells named by both, and collapses for minor
     lineages: B 77.7%, myeloid 63.5%, endo 63.3%, T 59.4%, fibro 57.8%, **PC 37.5%, NK
     32.1%**. Any claim resting on NK or PC identity rests on a coin flip between callers.
   - **The step-19 labels see more spatial structure, and it is NOT a power artefact.**
     Matching every cell type in every region to `min(n16, n19)` — so n_a and n_b are
     identical for every pair by construction — leaves RB1's fraction-at-chance at
     **0.818 (step-16 labels) vs 0.535 (step-19 labels)**, i.e. the gap does not close, it
     slightly widens against the unmatched 0.776/0.503. Threshold-free, the median
     |log2 enrichment| is **0.0594 vs 0.1276** — step-19 labels put RB1's enrichments
     **2.15x further from chance at matched n**. Paired per (region x pair x seed), the same
     pair is further from chance under step-19 labels in **80.3% of 441** comparisons
     (median +0.081 log2, sign test *p* = 2.9e-39).
   - **So step 16's "RB1 sits at chance, 0.93-1.09" is a CORRECTION, not a flag.** RB1 is
     less structured than IB1, but it is not unstructured; step 16 measured the argmax
     caller's silence, not RB1's architecture. Note the matching also reveals why: at matched
     n, step-16's number gets WORSE (0.776 -> 0.818) while step-19's barely moves
     (0.503 -> 0.535), so the step-19 labels are more informative per cell, not merely more
     numerous.
   - **IB1 is where the labels matter least.** Matched, its fraction-at-chance is 0.705 vs
     0.693 — a 0.012 difference — though threshold-free it still moves 0.1751 -> 0.2646.
     IB1's segregation was real under either caller.
   - **Two methodological notes carried from the control.** Step 24 rebuilt the neighbour
     graph separately for each label source, since it subset to labelled cells before
     `nn2()`; step 24b builds it once per region from ALL cells and lets unnamed cells carry
     NA, which moved IB1's own number by ~0.06. And `frac_at_chance` is a poor primary
     statistic: its q comes from a permutation p floored at 1/(N_PERM+1), and BH only passes
     pairs when many pile up at that floor together, so prefer the threshold-free effect size.
   - **Step 16's Tfh findings are NOT re-testable and never will be from clusters.** Step 19
     has no Tfh label by design, so Tfh self-aggregation (2.74x) and the Tfh composition
     result can only ever come from per-cell argmax subsets.

   - **No per-cell T call is reliable, under either caller (established 2026-12-07, step 39h).**
     IB1 reads ~5% T (step-19 FOV median 3.1%, `output/25_figures/composition_fov_summary.csv`) --
     implausibly low for cHL. Sensitivity: of IB1 step-19 T cells CD3D is detected in 24%, CD3E 22%,
     TRAC 29%; 35% are argmax T and 48% get no marker call. Purity: only 44.7% of argmax-T cells are
     step-19 T, 32% are step-19 B (`output/24_arch_relabel/matched/label_agreement.csv`). In a
     source's neighbour pool 53% of cells are untyped. Step 19 also files the T cells nearest a
     source as "Hodgkin chemokine niche". Consequences: per-cell T counts (contacts, rosettes, T
     shares) are sensitivity FLOORS, not measurements; test T presence label-free (CD3D/E/G+TRAC
     summed over polygons, over their summed depth, with a non-T lineage as yardstick -- 39h) or as a
     count model with depth as exposure (47). A single cell's CD3 >= 2 is as weak a call as argmax
     (60% of reviewed candidates have zero CD3).
   - **Where IB1's T cells went (step 49, 2026-12-09): into the over-fixation defect cells, as
     lymphocyte NUCLEI whose lineage RNA is gone.** `output/49_t_census/` (`t_accounting.csv`,
     `census2_lymph_fraction.csv`, `census2_classifier_rates.csv`); every cell and every Cellpose nucleus
     of both slides (2.54M / 1.87M cells, 2.76M / 2.00M nuclei, all 758 / 443 FOVs).
     - RNA, label-free (CD3D/E/G+TRAC pooled over depth, 0 = confident-B background, 1 = confident T):
       IB1's T-marker rate per 1000 transcripts EQUALS RB1's (0.71 vs 0.73); T share 6.2% [5.9, 6.5] vs
       9.2% (a FLOOR: confident T are selected for T counts, 3.0 molecules/cell vs 1.4-1.5 for step-19 T;
       ~14% vs ~19% on that yield). B 4.5% vs 48%. The RNA T share is the same in IB1's defect (6.1%),
       clean (6.3%) and FOV-edge-dropped (6.2%) cells -- RNA alone cannot see where lymphocytes are.
     - DNA, RNA-independent (Cellpose nuclei; logistic classifier per slide on FOV-relative and absolute
       size, solidity, elongation, DNA density, cross-fitted over alternating FOVs; call rate in confident
       lymphocytes s ~0.75, in confident non-lymphoid f ~0.36; lymphocyte fraction by mixture inversion
       L = (p - f)/(s - f), self-calibrating within each slide). **Control passes: RB1 DNA 0.59 [0.56,
       0.63] vs RNA T+B 0.58**, and roughly by category. **IB1: DNA 0.48 [0.46, 0.50] vs RNA 0.11 (4.5x)**;
       the gap is in DEFECT cells (DNA 0.71 lymphocyte-like vs RNA 0.09, 7.7x) and FOV-edge drops (3.3x);
       clean B19/T19 agree as in RB1 (1.2-1.3x). RB1's defect cells show the same pattern (0.76 vs 0.24).
     - Reading: cluster `i` cells are largely lymphocytes whose lineage transcripts the over-fixation
       removed; per-cell drops of defect cells (the project's standard, fact 9) therefore remove most of
       IB1's lymphocytes, and every RNA composition of IB1 under-counts them. Their T:B split is unknown;
       the defect cells' residual markers lean T (T 6.1% : B 3.2% of transcripts vs 6.3 : 6.8 in clean
       IB1), so IF loss is non-selective they are mostly T -- an inference, not a measurement.
     - Limits: the nuclear classifier is weak (s - f ~0.39, bounds from the least/most lymphocyte-like
       non-lymphoid type in the CSV); it assumes defect nuclei look like clean-tier references (FOV-relative
       size absorbs region-level shifts, not cell-level damage). Pyknosis (shrunken, dense nuclei of any
       type) would mimic lymphocytes, but IB1's defect nuclei are LARGER (median 37 um^2) than its clean
       ones (24-28). The CosMx-section H&Es turned out to be SERIAL sections (step 52), so no per-cell H&E test exists;
       only a region-level one (H&E lymphocyte density per bin vs CosMx counts). CD3 IHC would settle T vs B -- **at sample level it now has (step 54, 2026-12-15): IB1's own block A1 is
       T-dominant (CD3 stains 36% of tissue vs PAX5 13%, CD20 20%; RB1's stand-in block A3 reverses it, CD3 27% vs
       PAX5 43%), so the lymphocyte-like defect nuclei are most plausibly T, as inferred above.** Still not per cell
       (different section), and per-cell CD3 fractions move 79% -> 23% between OD 0.05 and 0.20 (area fraction is
       the stable measure). `output/54_summary/step54_55_sample_levels.html`.
       **The nucleus sheet (`output/49_t_census/nuclei_sheet.png`, `scripts/49_nuclei_sheet.py`; INTERNAL)
       downgrades "lymphocyte" to "consistent with"**: on the DNA channel confident T, B, myeloid and stromal
       nuclei mostly look alike (round-oval, 20-60 um^2, textured); only spindle stroma, some irregular
       myeloid and small dense lymphocytes stand out. The classifier in effect separates round intact nuclei
       from spindle/irregular ones, so a histiocyte, activated lymphocyte or centroblast also passes. IB1's
       defect nuclei are intact and round (not pyknotic), textured like its confident lymphocytes, median
       37 um^2 vs 34-35. Supported: the defect compartment is intact round-nucleus cells whose lineage RNA
       is missing. Not shown: that they are lymphocytes -- and the H&E cannot decide it per cell (serial section, step 52).
     - **RB1's cluster `i` is T-ENRICHED by RNA (T share 0.26, B ~0; 17% of RB1's T-equivalents)**, so
       dropping defect cells removes T cells from RB1 preferentially -- another bias in any IB1-vs-RB1 T
       contrast.
   - **Results that rest on a per-cell T call (audit 2026-12-09; none carried a T-sensitivity caveat).**
     All use step-16 argmax unless noted. MOST EXPOSED -- absolute T shares, IB1-vs-RB1 T contrasts and
     Tfh/subsets: step 16's "IB1 B-poor tissue is T-depleted (0.53x) vs RB1's T-zone (2.07x)"
     (`16_summary_report.Rmd:171`) is the unequal-detection confound itself; Tfh results R10 (Tfh tracks FL
     B, 0.465/0.416), Tfh self-aggregation 2.74x / Tfh-B 1.62x (Fig 6a/6c), "Tfh is the PD-1 source",
     Tfh validation -- subsets reach only 10-23% of T-labelled cells, so they sample a floor; the
     cross-sample co-occurrence (R9 / G1, both callers; T pairs differ in power AND purity). MODERATE --
     IB1-vs-RB1 expression "in T cells" (step 16 LAG3/CXCL13/CTLA4 within T; step 17 reference ORs CXCL13
     5.33, LAG3 3.20; CD274 DiD in T): the label only selects cells, but 32% of argmax-T are step-19 B and
     that contamination may differ by slide. LESS EXPOSED -- within-sample, within-label contrasts (R8
     RB1 PDCD1 in T OR 1.82, the sturdiest; R11/R15 "zero genes within T" nulls, weaker than stated since a
     floor cuts power; G5 9p24.1 score in T): unbiased only if T purity does not vary by region, unchecked,
     and fact 9 says the defect tracks region. Also step 32's "CD45-dim zone is T-rich (19-26% vs 11%)".
     Step 49 (label-free accounting + DNA census) is the measurement these wait on.
