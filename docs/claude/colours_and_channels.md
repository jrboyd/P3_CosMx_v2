# Colour and channel conventions

Detail behind the index in `CLAUDE.md` (split out 2026-12-07). Maintain it here, in the same change that invalidates it; CLAUDE.md carries only the one-line rule.

## Colour and channel conventions

These are arbitrary choices that several figures and the ImageJ ROI sets depend on, so
changing one silently breaks the correspondence between a figure and its caption. The
canonical *values* live in code — don't restate them, point at them — but the *decisions*
are these:

- **Channel order** is 1 PanCK (blue), 2 G (green), 3 Membrane (yellow), 4 CD45 (red),
  5 DNA (violet). Defined by `cosmx_channel_names()` / `cosmx_channel_colors()`. The
  OME-TIFF names them only B/G/Y/R/U; the marker names are the project's mapping.
- **Channel G's marker is UNKNOWN and is not CD68.** The vendor names it nowhere (`Mean.G` in
  the metadata). `scripts/15_script_channel_identity.R` ranks genes by per-cell correlation
  with each channel's intensity; raw correlation is a generic brightness axis (all five
  channels share top genes, CD45 ranks PTPRC only ~100-300th), so read the channel-SPECIFIC
  version (r minus mean r of the other four). On that, Membrane -> B2M/MHC I and DAPI ->
  nuclear genes behave, but G has no signal of its own: per-cell r 0.94 (IB1) / 0.83 (RB1)
  with PanCK, specific correlations <= +0.008 in RB1, and CD68 ranks 5080 / 3362 of ~6,170.
  Visually it is sparse ~1 um puncta, not macrophage cytoplasm. Do not caption it as a marker.
  `output/15_imagej/channel_identity/`.
- **Annotated ROI PNGs** (45 regions, full resolution, fixed crop ranges, hotspot/FL outlines,
  **G omitted by default**, `--with-G` restores it):
  `sbatch --mem=8G scripts/sbatch/run_python.sh scripts/15_roi_pngs.py IB1` ->
  `output/15_imagej/roi_png/` (~40 s, 4.2 GB peak). Reads the crop TIFFs, so it survives a
  scratch purge.
- **The two diseases have fixed hues: FL is orange `#eb6834`, Hodgkin is blue `#0b3d7a`.**
  Set in `scripts/12_script_fl_vs_hodgkin_overlay.R:51-52` and carried through step 16.
- **The two samples have fixed hues** in every comparison plot: `SAMP_COLS = c(IB1 = "#2a78d6",
  RB1 = "#eb6834")`.
- **ImageJ ROI colours: cyan = Hodgkin chemokine hotspot, orange = FL neighbourhood.** ROI
  names carry the metric (`c` = CCL17+CCL22 cp10k, `k` = kappa fraction) and flags
  (`_seam`). See `output/15_imagej/README.md`.
- **Diverging scales run blue -> red: red is the HIGH/positive end, blue the LOW/negative
  end.** In a differential comparison red marks the UP group and blue the DOWN group. This
  covers z-scores, log fold changes, and ratios about a midpoint — anything with a
  direction. It does **not** apply to one-hue sequential scales, which carry magnitude with
  no "down" direction and keep whatever hue suits the figure; the CCL17+CCL22 maps in
  `scripts/11_*` and `scripts/12_*` stay on Hodgkin blue, and the ImageJ ROI sets depend on
  that. Where a diverging scale would collide with a fixed categorical hue above, the
  categorical rule wins — flag the clash rather than silently flipping one of them.
- **Sequential scales are clamped to a percentile window, not the data range.** CCL17+CCL22
  per bin runs 0-272 cp10k post-QC with 80% of bins under 20, so a ramp stretched to the max
  renders four-fifths of the map in one pale band. Steps 11 and 12 clamp to the 5th-99th
  percentile with `oob = scales::squish` and say so in the legend.

- House palette and `theme_viz()` / `sf()` / `sc()` are copy-pasted into ~15 scripts rather
  than shared; the canonical copy is `scripts/07_script_lightchain_neighborhoods.R:126-147`.
  Contrast ranges differ between the overview and the crops **on purpose** (30th/99th
  percentile of non-zero pixels per resolution).
