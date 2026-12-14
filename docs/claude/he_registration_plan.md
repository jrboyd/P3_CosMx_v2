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
  CD3 IHC) only need ~50-100 um, which a serial section or the 2024 levels can give.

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
  assumption for BOTH slides is now "serial, unproven either way" until stage 3's test.
- **The 2024 clinical slides are other levels of the block** and their tissue is LARGER: best scale 0.85-0.90
  (IB1's A1, all 17 slides at 78-98 deg, Dice 0.91-0.95) and 0.8-0.9 (RB1 candidates). Useful for orientation
  and region-level reading, never for cell matching.
- **RB1's block is still open.** A3's slides fit the outline marginally better (per-piece Dice 0.84-0.87 vs
  A2's 0.82), but A2 carries the two features the RB1 CosMx section has (a ragged piece with debris at one
  edge, and a tailed piece) and A3 has neither. Smooth ovals fit any smooth mask, so Dice cannot decide this.

## Status 2026-12-13 (step 52 smoke, IB1 piece 1): read before continuing

- **The per-piece affine (stage 2) leaves 40-130 um LOCAL error**, varying in direction within one piece (seen
  on 1.5 mm side-by-side crops: the sclerotic band, the capsule and vessels all correspond, each displaced
  differently). One affine per piece cannot follow it, and the hoped-for ~2-5 um is out of reach this way.
- **CosMx DNA vs H&E hematoxylin correlate weakly.** Raw NCC surfaces are broad ridges set by large-scale
  density gradients (no usable peak); band-passed (blur 4-8 um minus blur 40 um) they give weak (r 0.04-0.09)
  but scale-consistent peaks over 2 mm windows: FOV 723 (-8, +58) um, FOV 733 (+115, +66) um. Use band-pass,
  2 mm windows, and judge a shift by agreement across levels, not by peak height.
- **Serial section is now the working assumption for BOTH slides**: local non-rigid offsets of ~100 um inside
  one piece cannot happen between a section and its own post-run stain, but are what floating a neighbouring
  section produces. With RB1's 2.6 mm piece displacement and the label date (cut before the run), the
  evidence is consistent. Not yet shown at nucleus level: the two smoke FOVs matched at chance, but their
  alignment was still tens of um off, so that is not evidence.
- **Next (needed in BOTH branches):** a dense displacement field per piece: band-passed NCC of 2 mm DNA
  windows on a ~500 um grid (levels 5 then 4), outlier rejection by agreement across levels and with
  neighbours, smoothed and interpolated; then the FOV fit starts from the field. Region-level use (100 um
  bins) needs this too, since 60-130 um errors exceed a bin. Then rerun the nucleus test on 20 FOVs/slide.
- `scripts/52_he_fine_register.py` is work in progress: its pieces, nuclei and match stages work; its fovs
  stage still uses un-band-passed NCC (ambiguous) and should take its start from the field above.

## Stage 2 -- per piece, intensity-based (~2-5 um)

Per CosMx piece, starting from the stage-1 piece fit:
- **Signals:** CosMx DNA (channel 5) at pyramid level 3 (0.96 um/px) vs H&E hematoxylin optical density at
  the matching NDPI level (0.23 um/px x 4 = 0.92 um/px, resampled to 0.96). Both are bright where nuclei are,
  so a correlation-based method works (ECC); no mutual information needed.
- **Hematoxylin:** colour deconvolution (Ruifrok-Johnston). scikit-image (`rgb2hed`) is NOT installed; the
  red-channel optical density step 51 uses is a usable proxy, or the deconvolution is a 3x3 matrix inverse.
  **Decision for Joe** (Missing software rule): install scikit-image into the cellpose env, or use the matrix
  inline.
- **Model:** ECC `MOTION_AFFINE` (allows the few-% shrinkage that H&E processing causes), multi-scale (level 5 ->
  4 -> 3). Accept only if the correlation rises and the affine's scale stays within 0.9-1.1 and shear < 2%.
- **Output:** one 2x3 affine per (slide, piece), H&E level-0 px -> CosMx canvas level-0 px, plus its
  correlation. Cheap: one CPU job, minutes.

## Stage 3 -- per FOV, and the same-section test (~1 um, if same section)

- **Tiles:** each CosMx FOV (4,256 px, 512 um at 0.120 um/px; 758 IB1, 443 RB1 in `input/fov_positions.csv`),
  mapped into the H&E by the stage-2 piece affine, cut with a ~50 um margin. Register CosMx DNA at level 1
  (0.24 um/px) to H&E hematoxylin at NDPI level 0 (0.23 um/px, resampled): phase correlation for the
  translation, then ECC affine. Per-FOV transforms absorb FOV stitching offsets and local warping.
- **Regularise:** a FOV whose fit disagrees with its neighbours by > ~5 um, or has low correlation (blank
  FOVs, folds, tissue lost after cycling), takes the median of its neighbours' transforms; flag it.
- **The same-section test (decides everything after it):** segment H&E nuclei with Cellpose (cpsam takes RGB
  H&E; the env and weights are installed, GPU partition `nvgpu`), and match them to the step-49 Cellpose DNA
  nuclei (`output/49_t_census/masks/`) by nearest neighbour within 4 um after the per-FOV fit.
  - **Same section:** most DNA nuclei (say > 60%) find a partner, median offset < ~1.5 um, and big shapes
    (large cells, vessels) coincide nucleus for nucleus.
  - **Serial section (~4-5 um apart):** a match rate near what random placement at the same density gives
    (compute that null by shifting the H&E nuclei by 20-50 um), and only large structures coincide.
  Run the test on ~20 well-registered FOVs per slide first: a smoke test before any full run.
- **Compute:** per-FOV registration is CPU (array job over FOVs, one task per ~50 FOVs); H&E Cellpose is GPU,
  as in step 49. Write per-FOV results into one table per slide, not one file per FOV (gpfs1 file quota).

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
correlation, ORB/SIFT, `estimateAffine2D`), scipy, tifffile, zarr, PIL, Cellpose 4 + torch (GPU). Missing:
scikit-image, SimpleITK / elastix (B-spline non-rigid), VALIS (whole-slide registration; heavy: libvips,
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
