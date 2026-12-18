# P3_CosMx_v2

CosMx 6K spatial transcriptomics, **n = 1 patient, two slides**. Every result is
descriptive; nothing here is population-level inference.

| | IB1 | RB1 |
|---|---|---|
| What it is | **composite lymph node: classic Hodgkin (cHL) + follicular lymphoma (FL)** | **the FL recurrence — same clone, no Hodgkin component** |
| Role | the case | negative control for Hodgkin signal; positive control for full FL involvement |

## Two roots: code here, data in the data folder (since 2026-12-17)

| | Variable | VACC path |
|---|---|---|
| Code (this clone) | `P3_CODE` (scripts default to it when unset) | `~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2` |
| Data, outputs, logs, report HTML | `P3_ROOT` (from `~/.config/repos-env.sh`, set by `repos.tsv`) | `/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2` |

- **Every job runs with cwd = `$P3_ROOT`**; every `output/...`, `input/...`, `logs/...` path in the
  code is relative to it. Code is loaded only through `REPO <- Sys.getenv("P3_CODE", <clone>)` (R),
  `REPO`/`HERE` (Python), `$REPO` (shell). `run_rscript.sh`, `run_python.sh` and every `*_submit.sh`
  source `repos-env.sh` and `cd "$P3_ROOT"` themselves, and the two wrappers take a relative
  `scripts/...` argument from the clone. Submit from the data folder so sbatch's `logs/` lands there:
  `cd "$P3_ROOT" && sbatch --mem=.. $P3_CODE/scripts/sbatch/run_rscript.sh scripts/NN_x.R`.
- **Trap: the data folder is also an OLD clone of this repo** (68 commits behind, being cleaned by
  the claude-config migration). Anything relative like `source("scripts/lib/...")` or
  `sbatch scripts/sbatch/...` from `$P3_ROOT` silently runs that stale code. Never use it.
- No links into the data folder inside the clone (the old `output` / `work_dir` symlinks are gone).
- **Check**: `scripts/tools/p3_paths_check.R` resolves both roots, every code and data path the
  scripts rely on, the external envs and the scratch OME-TIFFs, and scans the tracked code for
  relative code loads or hard-coded roots. Run it after touching paths (command in its header).
- Read in place, never moved: raw CosMx export `input/CosMx -> /netfiles/volaric_research/DLBCL/CosMx`;
  H&E/IHC scans on `/netfiles/volaric_research/DLBCL_EBV_detection/image_files/`; OME-TIFFs on
  `/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/`; conda envs (cellpose, kronos2, cellpose_models,
  hf_home) in `/gpfs1/pi/avolaric/files_jrboyd/envs/`; `cosmx-img` in `~/miniforge3/envs/`.
- Report HTML is never committed. `reports/MANUSCRIPT_PLAN.md` is in git; its HTML companion is
  `$P3_ROOT/reports/manuscript_plan.html`. Every `output/...` report path below is under `$P3_ROOT`.

## Read these first

These are generated documents and are the project's institutional memory. Read them
before proposing analysis — most questions are already answered, and several avenues
are closed with evidence.

- `output/13_summary/IB1_summary.html` (source `scripts/13_summary_report.Rmd`) — the
  project report for steps 07-12: what was asked, what held, what failed, and the retracted
  results. **REVISED 2026-09-01** and it carries a dated "Revision notice" changelog at the
  top, because an earlier copy was already circulated to the primary researchers. Four
  findings were superseded by steps 16-17: the PRE-QC negative control (FAILED -> resolved),
  the CD30 depth-AUC leg (withdrawn, conclusion unchanged), "tissue-wide" field (now measured),
  and the FL-foci null (power -> compositional). **Keep the filename stable and keep the
  changelog** — collaborators need to tell their copy from this one.
- `output/07_overfixation/ib1_overfixation_summary.md` — the IB1 over-fixation
  diagnostic (InSituType cluster `i`, 37.1% of IB1 vs 8.1% of RB1).
- `output/16_summary/step16_FL_comparison.html` (source `scripts/16_summary_report.Rmd`) —
  the IB1-vs-RB1 FL comparison. Read its "What this step cannot support" section before
  proposing any cross-sample regional analysis: the direct contrast is **not identifiable**
  (IB1's most B-dense quartile is less B-rich than RB1's least B-dense quartile, so 2 of 89
  FL bins find a composition-matched partner), and the difference-in-differences that was
  meant to rescue it is withdrawn.
- `output/24_summary/step22_24_gap_closure.html` (source `scripts/24_summary_report.Rmd`) —
  steps 22, 23 and 24 together. Read before proposing a ligand-receptor analysis, any 9p24.1
  copy-number claim, or any re-run of the step-16 architecture result on step-19 labels.
- `output/21_summary/step21_interface.html` (source `scripts/21_summary_report.Rmd`) — the
  FL/Hodgkin interface, the design step 17 asked for. Read fact 9 before proposing any
  within-IB1 regional analysis: the over-fixation defect is spatially confounded with the
  regions, with the chemokine axis and with distance-to-FL, so per-cell removal is not enough.
- `output/17_summary/step17_PD1_PDL1.html` (source `scripts/17_summary_report.Rmd`) — the
  checkpoint question, exhausted. Read facts 3 and 5 below before proposing any cross-sample
  contrast at all; step 17 bounds the two-section design, not just the FL question.


## How this file is organised

This file is the index: one or two lines per rule, always loaded. The evidence, numbers and
file pointers behind each line live in `docs/claude/`, read on demand. **Before acting on a
topic below, read its detail file** -- the one-liners are reminders, not the whole rule.
When a finding changes, edit the detail file and, if the rule itself changed, the line here,
in the same commit.

| File | Read before |
|---|---|
| `docs/claude/facts.md` | any cell typing, cross-sample contrast, regional analysis, or use of cp10k |
| `docs/claude/closed_avenues.md` | proposing any new analysis (most ideas are already closed) |
| `docs/claude/reports_and_figures.md` | touching a report, the manuscript review, or step-25 panels |
| `docs/claude/chemokine_sources.md` | anything about CCL17/CCL22 sources, HRS candidates, CD45 / nuclear morphology, resegmentation, nuclear form, steps 27-37 and 45-48 |
| `docs/claude/pathology_review.md` | the review app, the reader's results, steps 38-42, review phase 2 |
| `docs/claude/images_and_coords.md` | any image read, coordinate transform, or tissue map |
| `docs/claude/he_registration_plan.md` | any H&E/IHC registration to CosMx, or using the H&E for cells or regions |
| `docs/claude/colours_and_channels.md` | any figure: channel order and colours, disease and sample hues, scales |

## Ten facts not derivable from the code (detail: `docs/claude/facts.md`)

1. **Cluster labels come only from `scripts/lib/cluster_labels.R`, never HierAnnot.** Merged
   labels are banned (pooling launders defect clusters into lineage labels), except step 19's,
   which drop defect cells before clustering. Every Neutrophil call rests on one gene.
2. **Spatial QC is asymmetric**: IB1 lost 2.0M cells to a staining rule RB1 never had. Use
   `qc_spatial_fovpx == "ok" & qcCellsPassed` for a symmetric cross-sample tier.
3. **The Hodgkin chemokine field is real** (decays 2.71x IB1 vs 1.20x RB1, mostly by 800 um),
   but IB1 stays 4.07x RB1 far away, unexplained. Use IB1 background **> 800 um from any
   hotspot** (`far_background`) as reference.
4. **`B_dense` means different biology per sample**: FL germinal-centre programme in RB1,
   Hodgkin chemokines in IB1. `arch` results are about B-dense tissue, not FL.
5. **The between-slide offset (ORs up to 5.33) exceeds any within-slide effect (max 1.93).**
   Check the per-gene reference contrast before any cross-sample claim; prefer within-IB1
   designs. CD274 is the one live cross-sample candidate.
6. **Both cell-type callers are neighbourhood-contaminated; clustering worse than argmax**
   (light-chain leakage). Prefer argmax near promiscuous high-abundance neighbours.
7. **A neighbourhood gradient alone is not evidence of leakage**: condition on the cell's own
   markers first (the PC 12.7x flag collapsed to 1.6x).
8. **`cp10k` means two things** (pooled per bin vs mean of per-cell shares) and is
   compositional: gate on cp10k AND detection rate agreeing.
9. **The over-fixation defect is spatially confounded** with region, tissue rim, chemokine axis
   and distance to FL. Drop defect cells per cell AND carry per-bin defect fraction as a
   covariate. IB1 "tissue pieces" are coverage, not anatomy.
10. **The callers agree on only 70.2% of cells** (PC 37.5%, NK 32.1%). Step 16's "RB1 is
    spatially homogeneous" is WRONG: step-19 labels see real structure in RB1 at matched n.
    No per-cell T call is reliable (IB1 reads ~5% T): count T label-free, never by contacts. Step 49:
    IB1's defect cells are ~71% round, intact, lymphocyte-like nuclei with lineage RNA lost (lymphocyte
    identity unproven; the H&Es are SERIAL sections (step 52), so no per-cell H&E check); RNA
    composition under-counts them. Step 54: CD3 IHC on IB1's block reads T-dominant (CD3 area ~2.8x PAX5),
    so they are most plausibly T -- at sample level only.

## Closed avenues -- do not redo (detail: `docs/claude/closed_avenues.md`)

One line each; the detail file has the evidence and the claims that must not be repeated.

- Per-cell HRS/CD30 calling (TNFRSF8 too sparse; replaced by the regional chemokine readout).
- Light-chain regionalisation of RB1 (178/178 kappa). Two claims once attached to it are wrong.
- Compartment-restricted (nuclear-only) cell typing.
- Per-cell leakage flags of any kind: leakage is population-level only.
- Imputation before reference projection: defect cells are corrupt, not sparse.
- 9p24.1 copy-number inference: fails its RB1 negative control; step 17's module stays exploratory.
- Reading a ligand-receptor enrichment without the snapshots, or without its distance profile.
  Exclude `Hodgkin chemokine niche` from every cell-type role.
- Distance-to-hotspot as field exposure: use the bin's own CCL17+CCL22 level.
- FL response to the Hodgkin field within IB1: bounded null, power-limited.
- "No spatial relationship between the two diseases" as a CLEAN null: arrangement is unresolved.
- Cross-sample neighbourhood matching for B cells; the B-marker difference is mostly a label artefact.
- Cluster-based T-cell subsetting: T stays one label; Tfh only from per-cell argmax.
- Per-cell CD45 (or any per-cell stain mean) as an HRS marker: gate failed in both samples.
- HCA tonsil label transfer (disabled).
- Transcript-level PDCD1-CD274 proximity: withdrawn; `tx_proximity.csv` is not a result.
- Sign consistency across T compartments: retracted (pseudoreplication, ICC 0.875).
- Positional IHC-vs-CosMx with the 2024 slides (step 53): no registration below ~1 mm; sample level only.
- HoVer-Net PanNuke class shares (step 55): follow stain colour, even after normalisation; nucleus density only.
- H&E foundation-model embeddings (steps 56-58): region level within a section only; nothing cell-scale, no cross-sample or cross-batch use.
- H&E neighbourhood (50-150 um) as a correlate of the reader's call (step 59): pass = rejected; both differ from controls (selection, not the call), with no gradient from the centre.

## Where the project stands

- **Reports**: cross-project reviews in `reports/` (manuscript plan: open gaps **G2** (top
  priority), **G3**, **G6**; G8 closed by step 25 -- keep the original gap numbers); per-step reports in `output/NN_summary/`. Every
  report inlines `scripts/lib/methods_notes.Rmd` as a child and sets `mathjax: null`. The
  lexicon `output/17_summary/composite_node_lexicon.html` is the only copy; never re-publish it
  as a hosted artifact. Detail: `docs/claude/reports_and_figures.md`.
- **HRS candidates (steps 27-37)**: bright cells (>= 50 chemokine counts) are ~300x
  Hodgkin-specific and mostly outside the density hotspots; no cell is established as HRS;
  morphology-HRS-like and RNA-HRS-like cells keep turning out to be different cells. Step 45: rejoining
  carved pieces onto bright seeds (Cellpose nuclei, one-cloud edges) fits HRS cells better than random
  merges (dimmer 20-49 sources too). Step 46: sources' nuclei are larger, paler, irregular and
  nucleolated vs matched dim cells, modestly; no lobed or binucleate forms; on whole cells RNA
  HRS-likeness leans with size and irregularity. Step 48 (pixel-level units on the
  Membrane image) does not beat the polygon or the tier-1 merge; the reader follows vendor-cell depth. Nuclei here must come from Cellpose, never a DNA
  threshold. Detail:
  `docs/claude/chemokine_sources.md`.
- **Pathology review (steps 38-42)**: round 1 done (IB1 candidates beat controls; the score
  follows depth; neither z-plane geometry, step 40, image focus, step 43, nor T contamination,
  rosettes or edge spill-over, step 47, explains that: it is transcripts over the nucleus). **Never show step-29 ROI PNGs, the full step-38 report or anything from steps
  39-42 to the reviewer.** Round 2 (decided 2026-12-18): IB1 only, primary = depth slope in lymphoid-compatible
  local controls, two readers on the new bundle. Decisions and open items are at the end of
  `docs/claude/pathology_review.md`.
- **Plasma-cell review (`plasma_review_app/`)**: blinded 1-5 plasma-morphology score for Ben Lee,
  forked from the HRS app; strata = both callers + Ig >= 20 / argmax-only / cluster-only / matched
  non-PC controls, both slides. Code and keys in the repo, tiles and bundles in the data folder;
  its README has the build command. Argmax-only cells carry almost no own Ig (median 1 IB1, 5 RB1).
- **Images**: OME-TIFFs are on scratch; go through `scripts/lib/cosmx_tiff.R`. **Canvas px
  reverses BOTH axes; slide mm reverses NEITHER.** H&E/IHC scans (CosMx-section H&Es plus the 2024
  clinical slides, IB1 = `excision_IB1` block A1, RB1 = `recurrence_RB1` probably A2) are on netfiles, inventoried by step
  50; **their slide-photo page shows the patient's name: never use it, and never write a case accession
  into git** (aliases only; the mapping is in the data folder). **The CosMx-section H&Es are SERIAL sections
  (step 52: no nucleus correspondence in 40 FOVs vs a z~20 positive control): no per-cell H&E use.** Register
  through step 52's per-piece displacement field (non-rigid, 40-200 um; ~5 um RB1, ~15 um IB1), never an affine.
  **The 2024 IHC/H&E levels give sample-level numbers only** (steps 53-55; report
  `output/54_summary/step54_55_sample_levels.html`): IB1 is T-dominant by CD3 IHC; CD30+ ~12x RB1's.
  Detail: `docs/claude/images_and_coords.md`, `docs/claude/he_registration_plan.md`.
- **Figures**: FL orange `#eb6834`, Hodgkin blue `#0b3d7a`; `SAMP_COLS = c(IB1 = "#2a78d6",
  RB1 = "#eb6834")`; diverging scales red = high; channel G is unknown, not CD68. Detail:
  `docs/claude/colours_and_channels.md`.
- **Flat-file trap**: `input/CosMx` points into `/netfiles/volaric_research`. During a netfiles
  outage (2026-12-07) every `*_exprMat_file.csv.gz` reader fails; the step-01 BPCells matrix
  on gpfs1 holds the same counts (step 39h reads it). The v1 project also keeps gpfs1 copies of
  `*_exprMat_file`, `*_metadata_file` and `*-polygons` for both slides in
  `/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx/data/flatFiles/` (March 2026; NOT yet checked to be the
  same export as `input/CosMx/export1` -- compare md5s before relying on them). No copy of the
  per-molecule `*_tx_file` exists off netfiles; only step 29's CCL17/CCL22 extract.

## Conventions

- Region is the unit of every p-value. 154 neighbourhoods are not 400k independent
  observations — step 11 lost a Tfh result to exactly this.
- Circular results are reported twice, with and without the defining cells/genes. Only
  the second is evidence.
- **A percentile bootstrap p needs the `(1 + count)/(1 + n)` correction.** Scored as
  `2*min(mean(d<=0), mean(d>=0))` it returns **exactly 0** when every resample falls one side,
  and BH then reads 0 as infinite significance. In step 21 that alone manufactured **143
  genome-wide "hits"**, every one an artifact. Its floor is `2/(n+1)`, which over ~6,000 genes
  can never reach q < 0.05 — so a genome-wide scan needs a Wald p as well, with the percentile
  interval as the check on it.
- **Composition is a SHARE, never a count.** Total cells per bin falls with chemokine exposure
  inside IB1 FL tissue (rho −0.34 against −0.16 in background), so every cell type's count
  correlates negatively whether or not its share moves. Endothelium is the diagnostic: rho
  −0.378 on counts, **+0.236** on shares. A measure that flips sign with the denominator was
  measuring the denominator.
- **`tgt <- DT[cond]` takes a COPY; a later `DT[, new := ...]` does not reach it.** In step 23
  the target row was extracted before the rank column was added, so `tgt$rank_desc` was NULL,
  a derived value became zero-length, and `data.table()` silently produced a **0-row** table —
  surfacing as "nothing to report" rather than as an error. Add the column first, then
  extract, and `stopifnot()` the row.
- **A permutation null often has a closed form; check before simulating.** Step 22's first
  design was ~24 million permutations over million-element neighbour lists. With A the sparse
  adjacency and P the gene-by-cell positivity matrix, `OBS = P A P^T / sum(A)` and
  `EXP = Pbar (S A S^T) Pbar^T / sum(A)` are exact and take seconds.
- **Do not put an sbatch script or its inputs in `/tmp`.** Compute nodes cannot see the login
  node's node-local `/tmp`; the job fails instantly. `scripts/sbatch/` is the place. This is
  in `~/.claude/CLAUDE.md` and was still walked into during step 23's debugging.
- **An expensive job should be smoke-testable.** `21_script_interface_response.R` takes ~22 min
  and three early runs died on typos in its last few expressions, discarding all the compute.
  It now takes a `smoke` argument (tiny bootstrap, gene subsample, separate output directory)
  that exercises every code path in ~20 s. Run it before every real submit.
- Cluster `i` (over-fixation) is dropped per cell, never via the FOV-level
  `qc_spatial_i_fraction` flag, which is far too aggressive (it cuts IB1 to 196,316).
- `.Rds` objects hold **BPCells pointers** to on-disk matrix directories. They are not
  portable on their own; the `output/01_import_v1/` and `output/03_filter_and_process/bpcells/`
  paths must stay intact.
- Cell ids are `c_<slide>_<fov>_<cell>`; FOV is the second-to-last token.
  **The slide token is counter-intuitive: `c_2_` is IB1 and `c_1_` is RB1.** Never infer
  the sample from the prefix -- join on a sample column (`merge_sample`, `samp`,
  `Run_Tissue_name`) instead. Guessing it the obvious way round silently swaps the two
  samples in every row of the output and nothing errors.
- Sample column is `Run_Tissue_name` in step-01 objects, `merge_sample` in the step-04
  merged object, `sample_id` in the step-02 QC CSVs, `samp` in most derived tables.

## Environment

See `~/.claude/CLAUDE.md` for the cluster rules. In short: this is a SLURM login node,
anything over 1 CPU / 4 GB goes through `sbatch $P3_CODE/scripts/sbatch/run_rscript.sh` (from
`$P3_ROOT`, see "Two roots"), and reading any `.Rds` here exceeds that.

