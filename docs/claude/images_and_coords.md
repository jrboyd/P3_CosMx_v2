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


## H&E images (searched 2026-12-08, /netfiles/volaric_research)

No file or folder there is named for H&E, and there are no .svs / .ndpi / .czi / .mrxs files. The only
brightfield H&E scans are the two Visium tissue images, and **neither is shown to be this case**: their
outlines match neither IB1 (two pieces) nor RB1 (three pieces) in the CosMx DNA overviews.
- `DLBCL/10X_visium_run1/CL-1.tiff` -- 27,011 x 25,200 RGB, uncompressed (ImageJ; open with
  `tifffile.memmap(path, mode="r")`, the default r+ is refused). Visium HD CytAssist run "AV_DLBCL"
  (sample CL-1, 2024-06; the original is under `/netfiles/1_frietze/AV_DLBCL/`). One kite-shaped lymph
  node section with follicle-like nodules.
- `visium/CGSTYHY241210-1/images/V45F03-386-A1-CGSTYHY241210-1.tif` -- Aperio 20x, 13,948 x 14,733 RGB
  (series 2 is the slide label: "CGSTYHY241210-1", "S2025002..."). One near-square lymph node block.
**H&E of the CosMx slides themselves is out for imaging (Joe, 2026-12-09).** Expected (Joe's
understanding, confirm on arrival): the SAME section, stained after the CosMx run, scanned at 40x
(~0.25 um/px, vs CosMx 0.120 um/px) -- so per-cell registration to the CosMx DNA channel (hematoxylin
<-> DNA) is the plan. Check on arrival: format, pixel size, tissue loss or folding after cycling. Planned use: an RNA-independent lymphocyte census to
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
