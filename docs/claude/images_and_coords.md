# Images and coordinate spaces

Detail behind the index in `CLAUDE.md` (split out 2026-12-07). Maintain it here, in the same change that invalidates it; CLAUDE.md carries only the one-line rule.

## Images: where they are and how to get into their coordinate space

**Assembled OME-TIFFs live on SCRATCH**, not with the project:

```
/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/{IB1,RB1}.ome.tiff   # 87 / 48 GiB
```

That path is `COSMX_TIFF_DIR` in `scripts/lib/cosmx_tiff.R:101`. It is **scratch** — subject
to purge policy, and re-assembling is expensive. Do not assume it is still there; check
before planning image work. `output/15_imagej/README.md` has the geometry (IB1 is
124,852 × 170,561 px, 5 channels) and the pyramid-level table.

`scripts/lib/cosmx_tiff.R` is the only supported way in. Read its "DO NOT SIMPLIFY" block
(lines 44–79) before changing anything in it. It depends on **`TiffPlotR`** (0.1.16) and
**`scPearsonPCA`**, which are local/GitHub packages, not CRAN — a fresh environment will
not have them.

### There are TWO coordinate transforms, and only one of them is analytic

| from | to | how |
|---|---|---|
| FOV-local px (`x_FOV_px`, `y_FOV_px`) | canvas px | `cosmx_local_to_px(sample, fov, x, y)` — analytic, from `input/fov_positions.csv` |
| slide mm (`x_slide_mm`, `y_slide_mm`) | canvas px | `cosmx_fit_mm_affine(sample, seu)` then `cosmx_mm_to_px(mm, aff)` — a **fitted** affine, not a constant |

There is no stored mm→px mapping, so it is regressed from cells that exist in both spaces.
`cosmx_fit_mm_affine()` already checks the three things that make a bad fit look like a
good one, and warns on each: both slopes **negative**, `|slope|` within 1% of
`1/COSMX_MM_PER_PX` (≈ 8,314 px/mm), residual SD under 1 px. If you fit it by hand — step 12
does, because it works from CSVs rather than an object — assert the same three
(`scripts/12_script_fl_vs_hodgkin_overlay.R:78-85`). A residual SD over 1 px means the
affine is wrong; do not trust the figure.

### THE AXIS RULE, in one line

**Canvas px reverses BOTH axes. Slide mm reverses NEITHER.** Nothing else.

Both fitted affine slopes are negative (`ax = ay ≈ -8314` px/mm), so slide mm runs opposite to
canvas px on *both* x and y. Canvas-px panels therefore need `scale_x_reverse()` *and*
`scale_y_reverse()` to render in image orientation; mm panels need neither, because reversing
twice returns you to the default. Getting this wrong mirrors a panel without erroring, and a
mirrored tissue map looks entirely plausible.

| space | x | y | canonical example |
|---|---|---|---|
| canvas px | `scale_x_reverse()` | `scale_y_reverse()` | `.coord_px()` + `.coord_win()`, `scripts/11_script_hodgkin_niche_views.R:96-110` |
| slide mm | plain | plain | the locator, `scripts/12_script_fl_vs_hodgkin_overlay.R:143-151` |

Step 16 got this wrong twice — the region maps and the Tfh view locator both applied
`scale_y_reverse()` in mm space, which mirrored them vertically against the image panels beside
them. Neither errored. If a tissue map looks upside down next to its image, this is why.

### Three further orientation traps, in the order people hit them

1. **Both affine slopes are negative** — the axes are mirrored, so the mm *minimum* maps to
   the px *maximum*. Use `cosmx_px_rect()`, which normalises the bounds, rather than
   passing mapped corners into `TiffRect()` (`cosmx_tiff.R:433`).
2. **`scale_*_reverse()`, never reversed `coord_*` limits.** ggplot2 sorts the limits given
   to `coord_fixed`/`coord_cartesian`, so `coord_fixed(xlim = c(max, min))` silently does
   nothing. Only the scale transform flips the axis. Verified on ggplot2 4.0.3; the one
   canonical definition is `.coord_px()` at `scripts/07_script_lightchain_views.R:576-591`.
3. **A mm panel beside a px panel reads mirrored** unless the rule above is applied to each —
   which is the whole reason the rule exists.


## H&E and IHC scans (arrived 2026-12-07; inventoried 2026-12-13, step 50)

`/netfiles/volaric_research/DLBCL_EBV_detection/image_files/HE_and_other_scans/`: 77 Hamamatsu `.ndpi`,
190 GiB, all 40x at 0.2300 um/px (CosMx is 0.120 um/px), 8-page pyramids, read with `tifffile` (cellpose env;
cosmx-img has no PIL). Read in place; never move them off netfiles. Inventory with the scan header and a role per
file: `output/50_he_inventory/he_scan_inventory.csv`, tissue thumbnails in `thumbs/`, one `sheet_<accession>.png`
each (`scripts/50_he_inventory.py`; the command is in its docstring).

**PHI trap: each `.ndpi` holds a photo of the whole slide (macro page, NDPI magnification tag 65421 = -1) showing
the patient's full name on the label.** Never put a macro/label image in a report, the review apps or git; take
tiles from the tissue pyramid only (tag > 0), as step 50 does. **The filenames carry the clinical case accession
numbers, which are identifiers too: never write an accession into git.** Use the aliases below; the
alias -> accession table is `input/he_case_aliases.csv` in the data folder only (step 50 reads it).

All labels name the same patient, so none of these files belong to another case. Three clinical cases plus
the two CosMx sections:

| Alias | Label date | What | Blocks scanned |
|---|---|---|---|
| `core_2024-01` | 2024-01 | outside needle-core biopsy, before the excision | A1: H&E recut + 16 IHC/EBER (incl. PD-L1 + its control) |
| **`excision_IB1`** | 2024-02 (A2 IHC 2024-03) | the excision: **IB1's case** | A1: H&E levels 1 and 21 (L21 = "Recut Teach 12/10/2025") + 13 IHC/EBER; A2: H&E, 2 recuts, ALK/BCL2/BCL6/CD30; 2 "SPA" smears |
| **`recurrence_RB1`** | 2024-10 | the recurrence: **RB1's case** | A1 (fat-rich, little tissue), A2 and A3 H&E; ~10 IHC/EBER each on A1 and A3, none on A2; "SPA1" smears |

- **The CosMx H&Es** are the files ending `A1_IB1 ...` and `_RB1 ...` (alias `cosmx_HE`). Labels: "UW MANTIS LAB / VOLARIC / CosMx /
  IB1 (2) or RB1 (3) / 2025-12-12". The same 6-digit number is handwritten on BOTH (also the RB1 filename prefix), so it is not RB1's accession;
  the excision accession in the IB1 filename was added at scanning and is not on that label.
- **IB1 = `excision_IB1` block A1**: confident. Two pieces, the irregular one with pink fibrous bands, same layout as
  its H&E levels 1 and 21 and as the CosMx FOV map (`output/02_spatial_QC/figures/fov_qc_ok.png`).
- **RB1 = `recurrence_RB1`, probably block A2**: by eye. A2 has three pieces including a tailed one and a ragged
  one with debris, as RB1 has; A3's three pieces are smooth ovals. Step 51's outline fit cannot decide (A3
  marginally higher Dice, which smooth ovals get anyway). Confirm with whoever cut the CosMx sections before any
  analysis that leans on the block.
- **Same section or serial? SERIAL, both slides (step 52, 2026-12-14).** After a non-rigid field brought the
  H&E to within ~5 um (RB1) / ~15 um (IB1), H&E nuclei and CosMx DNA nuclei show no correspondence in any of 40
  FOVs (alignment-free scan z <= 4.7; a synthetic same-section control gives z 16-23). Consistent with the label
  date (2025-12-12, before the 2025-12-18 run). Per-cell H&E use is closed; region-level use goes through the
  step-52 displacement field. Detail: `docs/claude/he_registration_plan.md`.
- **H&E nuclei exist around every round-1 IB1 seed (step 59, 2026-12-16):** `output/59_he_nuclei/` -- Cellpose
  (cpsam) on level 0 (0.23 um/px) in a 230 um window per mapped seed (126 seeds, 69,164 unique nuclei within
  100 um; `membership.csv.gz` = nucleus x seed x distance; masks in `windows/<seed>.npz`; coordinates are H&E level-0
  px). ~16-18k nuclei/mm^2, median 18 um^2. **The palest large (HRS-like) nuclei are sometimes missed or only
  partly outlined** -- check `qa/segmentation_insets.png` before trusting counts of large pale nuclei. Seed
  mapping is `59_he_segment.py` (step-58 route: slide mm -> canvas affine from step-29 sources -> step-52 field).
  Nucleus-centred H-optimus-0 tokens for them are on scratch (`59_he_nuclei/he_nuclei_centre.f16`).
  A 150 um set (330 um windows, 150,808 nuclei) is `output/59_he_nuclei_r150/` (`S59_RMAX=150`), tokens in scratch
  `59_he_nuclei_r150/`; its nucleus ids are NOT the same as the 100 um set's.
- **Registration (step 51, coarse) and the plan for the rest: `docs/claude/he_registration_plan.md`.** Viewer:
  `output/51_he_registration/he_cosmx_viewer.html` (every scan in slide-mm orientation, over the CosMx DNA).
  The H&E scans are the MIRROR of slide-mm orientation on both slides. IB1's CosMx H&E fits one rigid transform
  (Dice 0.976); RB1's does not (one piece sits ~2.6 mm off). Fine registration (step 52) is a per-piece
  displacement field, not an affine: serial sections deform 40-200 um non-rigidly. All 17
  slides of `excision_IB1` A1 fit IB1 at one orientation (Dice 0.91-0.95), confirming the IB1 block.
- **CD3 IHC exists on both source blocks** (`excision_IB1` A1; `recurrence_RB1` A1 and A3). They are 2024 levels, not
  neighbours of the CosMx sections. **They give sample-level numbers only (steps 53-54):** the 2024 levels do not
  register to CosMx below ~1 mm (step 53: outline-only fits leave rotation loose on these round pieces, the
  outline itself is off by up to ~1 mm, and neither CosMx DNA nor a sister level (L21) shares enough 25-1500 um
  structure to fix it; nucleus-density calibration vs CosMx ~0 for L1 / CD3 even at 800 um, 0.67 for L21 at
  800 um). Sample-level marker levels and their block/piece consistency are step 54
  (`output/54_summary/step54_55_sample_levels.html`). RB1's block A1 is mostly fat / fibrous (B markers a third
  of A3's); use A3 as RB1's stand-in.
- **Masking 2024 slides (step 54, `piece_mask`):** threshold tissue against each slide's own glass (5th
  percentile OD), call ink only dark AND colour-neutral (dense DAB is dark but brown; "min channel < 50"
  deletes DAB-rich tissue), find the pen line as a tall vertical stroke of that ink and drop the control tissue
  left of it. Check `output/54_ihc_sample_levels/qa/masks_*.png` after any change.

## Older search (2026-12-08): Visium H&E, not this case

Before the scans above arrived, the only brightfield H&E on `/netfiles/volaric_research` were two Visium tissue
images, and **neither is shown to be this case**: their outlines match neither IB1 (two pieces) nor RB1 (three
pieces) in the CosMx DNA overviews.
- `DLBCL/10X_visium_run1/CL-1.tiff` -- 27,011 x 25,200 RGB, uncompressed (ImageJ; open with
  `tifffile.memmap(path, mode="r")`, the default r+ is refused). Visium HD CytAssist run "AV_DLBCL"
  (sample CL-1, 2024-06; the original is under `/netfiles/1_frietze/AV_DLBCL/`). One kite-shaped lymph
  node section with follicle-like nodules.
- `visium/CGSTYHY241210-1/images/V45F03-386-A1-CGSTYHY241210-1.tif` -- Aperio 20x, 13,948 x 14,733 RGB
  (series 2 is the slide label: "CGSTYHY241210-1", "S2025002..."). One near-square lymph node block.
**H&E of the CosMx slides: arrived (see the section above).** Expected before arrival (Joe, 2026-12-09):
the SAME section, stained after the CosMx run -- it is NOT: serial sections (step 52), see above. Format and pixel
size are checked (NDPI, 0.23 um/px); tissue loss or folding is not yet. Per-cell registration is therefore closed;
the remaining use is region-level: an RNA-independent lymphocyte census per bin to
test where IB1's missing T cells went (`docs/claude/facts.md`, fact 10), calibrating the per-cell T call.
H&E cannot tell T from B lymphocytes; only CD3 IHC on an adjacent section identifies T cells.
**On hold until it arrives (Joe, 2026-12-09): no further interpretation of step 49 and no edits to the
T-dependent results listed in `docs/claude/facts.md` (fact 10 audit).** First jobs for the H&E: register
hematoxylin to the CosMx DNA channel per FOV (step-49 Cellpose masks are in `output/49_t_census/masks/`);
classify IB1's defect-cell (cluster `i`) nuclei as small lymphocyte / large cell / histiocyte / other, against
the same classes in clean-tier confident T, B and non-lymphoid cells (as in `nuclei_sheet.png`); rerun step 49's
mixture inversion with the H&E classes in place of the DNA-only classifier. Then decide on the audit list.
Everything else large is Phenocycler / RNAscope fluorescence (`DLBCL_EBV_detection/image_files/`) or
the CosMx morphology export (`DLBCL/CosMx/download/.../Morphology2D`, the source of our OME-TIFFs).
