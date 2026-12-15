# H&E <-> CosMx registration: plan (written 2026-12-13)

What the scans are and where they live: `docs/claude/images_and_coords.md` ("H&E and IHC scans"). This file is
the plan for putting the CosMx-section H&Es onto the CosMx canvas, from the coarse fit that exists to the
per-cell match the step-49 question needs. Edit it as stages land; delete stages that are done into a pointer.

## Why register at all

- **Step 49 (the reason this is urgent):** IB1's defect cells (cluster `i`) have round, intact, lymphocyte-like
  nuclei on DNA alone, but lymphocyte identity is unproven (`docs/claude/facts.md`, fact 10). The H&E can
  classify those nuclei (small lymphocyte / large cell / histiocyte / other) **only if a CosMx cell can be found
  in the H&E**. That needs per-cell registration, which needs the H&E to be the SAME section.
- **HRS candidates (steps 27-48):** the pathology reader saw CosMx morphology channels only. H&E at the
  candidate positions is the stain they would normally judge HRS morphology on. Needs per-cell precision too.
- **Region-level questions** (FL vs Hodgkin areas, sclerosis, the step-21 interface, T density from the 2024
  CD3 IHC) only need ~50-100 um. A serial section gives that (step 52); **the 2024 levels do not** (step 53: no
  registration below ~1 mm, see `docs/claude/closed_avenues.md`), so 2024 IHC is sample-level only (step 54).

## Stage 1 -- coarse (done: step 51)

`scripts/51_he_coarse_register.py`: tissue-mask rigid fit at 7.7 um/px, per-piece refit, and the viewer
`output/51_he_registration/he_cosmx_viewer.html`. Findings that shape the rest:
- **The H&E scans are MIRRORED relative to slide-mm orientation, on both slides.** The free mirror search chose
  "mirrored" on all 36 registered slides. Every transform must carry the mirror; a fit without it fails
  silently on round pieces.
- **IB1 CosMx H&E:** one rigid transform fits (Dice 0.976); each piece's own fit is within ~1 deg and ~35 um of
  it. Consistent with the same section, or a serial one laid down with the same layout.
- **RB1 CosMx H&E:** one rigid transform does NOT fit (Dice 0.828; 0.928 per piece). Piece 2 sits ~2.6 mm away
  from where the others put it; pieces 1 and 3 differ by 4.3 deg / 0.3 mm and 0.6 deg / 0.06 mm. Pieces of one section stuck to
  one slide cannot move like that, so **RB1's H&E is very likely a serial section**, not the CosMx section
  stained afterwards. Together with the label date (cut 2025-12-12; the run started 2025-12-18) the default
  assumption for BOTH slides became "serial"; step 52 confirmed it (below).
- **The 2024 clinical slides are other levels of the block** and their tissue is LARGER: best scale 0.85-0.90
  (IB1's A1, all 17 slides at 78-98 deg, Dice 0.91-0.95) and 0.8-0.9 (RB1 candidates). Useful for orientation
  and region-level reading, never for cell matching.
- **RB1's block is still open.** A3's slides fit the outline marginally better (per-piece Dice 0.84-0.87 vs
  A2's 0.82), but A2 carries the two features the RB1 CosMx section has (a ragged piece with debris at one
  edge, and a tailed piece) and A3 has neither. Smooth ovals fit any smooth mask, so Dice cannot decide this.

## Stages 2-3 (done: step 52, 2026-12-14) -- RESULT: both CosMx-section H&Es are SERIAL sections

`scripts/52_he_fine_register.py` (stages pieces -> field -> fovs -> nuclei -> match; submit with
`scripts/sbatch/52_submit.sh`, ~45 min CPU + ~5 min GPU). Outputs in `output/52_he_fine_registration/`.

- **Stage 2, piece affine:** ECC of CosMx DNA vs H&E hematoxylin (`rgb2hed`), levels 5 then 4. It leaves
  40-150 um of local, non-rigid error inside each piece.
- **Stage 2b, displacement field per piece** (`field_nodes.csv`, `field_fit.csv`, `qa_field_*`): band-passed
  NCC on a 500 um node grid, pass 1 at level 5 (25-200 um band, 3 mm templates, +-250 um), pass 2 at level 4
  (15-120 um, 1.5 mm, +-50 um around pass 1), outliers rejected (ambiguous peak, search edge, > 40 um off the
  neighbours' median), thin-plate spline with smoothing by 5-fold CV. Cross-validated node error: IB1 9-17 um,
  RB1 3-6 um (one affine: 15-55 um). Band-passed correlation, piece fit -> field: IB1 0.21-0.23 -> 0.32,
  RB1 0.19-0.54 -> 0.52-0.70. Displacements median 40-140 um, p90 up to 200 um. **This field is the H&E ->
  CosMx registration to use for region-level work**; `load_fields()` rebuilds it.
- **Stage 3, same-section test, 20 FOVs per slide:** Cellpose nuclei on the warped H&E vs step-49 DNA nuclei.
  - Alignment-free scan (`dot_scan`): cross-correlation of the two nucleus-centroid maps over +-50 um of
    shift. **No FOV shows a peak: z 2.7-4.7 in all 40** (the noise maximum over ~170k shifts), peak r ~0.05.
  - Positive control (synthetic: the DNA nuclei with 40% dropped, 1 um jitter, 40% random extras, at a planted
    12 um shift): **z 16-23 in all 40, shift recovered exactly**. A same-section H&E would have been seen.
  - Nearest-neighbour rates sit at chance at every radius (1.5 um: IB1 0.115 vs 0.108, RB1 0.161 vs 0.149);
    size correlation of "matched" pairs ~0.
  - With the label date (2025-12-12, run started 2025-12-18) and RB1's 2.6 mm piece displacement: the H&Es
    are neighbouring sections cut before the run, not the CosMx sections stained after it.
- **Band trap:** serial sections share tissue structure (follicles, vessels, fibrous bands, 25-200 um), not
  nuclei. On a 4-40 um band the NCC has no signal at all (peaks 0.03-0.05); 25-200 um gives 0.38.
- **IB1 registers worse than RB1** (lower correlation, 3x the field error) -- consistent with its weaker
  DNA signal (over-fixation, `facts.md` fact 9) and a more homogeneous lymphoid field; treat IB1 as ~15-20 um.

**Per-cell use of the H&E is closed** (step 49's lymphocyte-identity question and H&E at HRS-candidate
positions cannot be answered cell by cell). Stage 4's serial branch applies.

## Stage 4 -- products (only what the test allows)

If **same section**: a per-cell table `cell_id -> H&E nucleus` with H&E nuclear area, hematoxylin density,
shape and texture, and the match distance; H&E tiles centred on cells for the step-49 nuclear classes and for
the HRS candidates. Then rerun step 49's mixture inversion with H&E classes (the first jobs listed in
`images_and_coords.md`).

If **serial**: per-cell use is closed. Use region-level H&E instead: lymphocyte-nucleus density, large-cell
density and sclerosis per 100 um bin from the H&E, joined to the CosMx bins by the stage-2/3 transforms, and
compare with CosMx T+B counts per bin (the label-free version of the step-49 question, at bin scale). Say so
in the step-49 write-up; it changes what the H&E can settle.

## Tooling (checked 2026-12-13)

Present in the cellpose env (`/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose`): OpenCV 5.1 (ECC, phase
correlation, ORB/SIFT, `estimateAffine2D`), scipy, tifffile, zarr, PIL, Cellpose 4 + torch (GPU). scikit-image 0.26 added 2026-12-13. Missing:
SimpleITK / elastix (B-spline non-rigid), VALIS (whole-slide registration; heavy: libvips,
Bio-Formats/Java). The plan above needs none of them; non-rigid per-FOV warping would need SimpleITK. Ask
before installing anything.

## Traps already met

- **Mirror:** the H&E is the mirror of slide-mm orientation (stage 1), and so is the canvas ARRAY (slide-mm =
  canvas mirrored left-right). So H&E -> canvas has NO mirror (det > 0); only H&E -> slide-mm views does. The
  transforms tables map to the true canvas.
- **ECC's mask is the moving image's**, not the template's (OpenCV `inputMask`); passing a template-grid mask
  fails with an assertion inside `setTo`.
- **Round pieces cannot be oriented by outline alone**; step 51 breaks ties with a cell-density correlation,
  which is weak (r ~0.1-0.4), and keeps the global fit unless another placement clearly wins. Do not read a
  step-51 fit of a 2024 slide as more than orientation.
- **The glass is grey in these scans** (background OD ~0.27) and marker pen saturates a plain Otsu: the first
  full run missed all pale IHC tissue (Dice 0.01-0.04). Threshold relative to the glass level (histogram mode).
- **NDPI macro page = PHI** (patient name). Read tissue pages only (magnification tag > 0).
