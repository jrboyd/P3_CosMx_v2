# Reports and manuscript figure panels

Detail behind the index in `CLAUDE.md` (split out 2026-12-07). Maintain it here, in the same change that invalidates it; CLAUDE.md carries only the one-line rule.

## Reports

**Cross-project reviews live in `reports/`, not in the numbered `output/NN_*` namespace.**
The HTML is in the DATA folder, `$P3_ROOT/reports/manuscript_plan.html` (untracked since
2026-12-17: report HTML is not committed); its markdown companion `reports/MANUSCRIPT_PLAN.md`
is in git. Edit the HTML there, not in the clone.
`reports/manuscript_plan.html` (+ `MANUSCRIPT_PLAN.md`) is the manuscript-readiness review:
what is established, the remaining gaps, a draft abstract and a figure list. **Revised
2026-09-08.** Four of the original eight gaps are closed (G1 by steps 24+24b, G4 by step 22,
G5 by step 23, G7 by step 21) and are **no longer listed** -- only a summary table of them
survives. **Gap numbering is preserved**, so the open gaps keep their original identifiers:
**G2, G3, G6, G8**, with G2 (no morphological or protein confirmation) the top priority. Do not
renumber them; earlier drafts and this file cross-reference the originals. The review also
carries R9 in its CORRECTED form and a draft abstract revised to match -- the claim that RB1
had *lost* spatial organisation is withdrawn. Its figure list carries **embedded previews** of every panel:
`scripts/26_script_embed_review_figures.py` downscales each referenced PNG and inlines it as a
`data:` URI, so the page stays self-contained (10.5 MB, no external refs). It is **re-runnable**
-- it strips the previous embed before inserting the current one, so run it again after
rebuilding any panel. Two things it has to get right and does: it excludes non-primary variants
(`preqc`, `_prev`, `SUPERSEDED`) so a pre-QC map cannot appear unlabelled beside the matched-tier
one it must not be compared with, and it prints the full-resolution path under every thumbnail
so the original stays findable. Per-step reports stay with their step, in
`output/NN_summary/`. Note the global rule says `report/` singular; this project uses
`reports/` -- do not create both.


`output/17_summary/composite_node_lexicon.html` is the companion glossary — the immunology
and the statistics, terms tagged field-standard vs project-specific. **This file is the only
copy; edit it here.** It was briefly also published as a hosted artifact, which is abandoned
and stale: something republished it from outside the session and reverted a correction, so the
hosted page still teaches the retracted sign-consistency result as sound method. Do not link
to it and do not re-publish this file — see the house rule below.

**Reports are local HTML files in this repo, never hosted artifacts.** That rule exists partly
because of the above: a hosted copy acquires its own edit history that the repo cannot see, and
the two silently diverge.

Every summary report includes `scripts/lib/methods_notes.Rmd` as a knitr **child**, not a
link — collaborators get a single HTML file with no repo, so the methods text must be
compiled in. One source of truth, inlined into each report. Reports also set
`mathjax: null` and use plain markup for formulae: `self_contained: true` still fetches
MathJax from a CDN, which breaks every equation for a reader without internet.

## Manuscript figure panels

`scripts/25_script_figure_panels.R` builds every panel the review tagged `[make]` into
`output/25_figures/` (15 PNGs). It is **plotting only** -- each panel reads a saved result
table and recomputes nothing, so a panel cannot drift from the result it depicts.
`scripts/25_script_composition_fov.R` is the one piece of new analysis, and it closed **G8**.

Three things this step established that are easy to walk back into:

- **`lr_proximity_profile.csv` and `lr_proximity_tier1.csv` hold DIFFERENT enrichments.** The
  profile's `e_*` columns are the analytic estimate over ALL band pairs including cross-FOV
  ones; `enrich_fov` in the tier-1 table is within-FOV only and is what the bootstrap
  resamples and what step 22, the review and this file all quote. Plotting the analytic column
  gave PDCD1LG2-PDCD1 as NA/1.65/1.13/1.03 instead of 2.28/1.54/1.14/1.01 -- losing the 0-10
  band to the expected-count floor, i.e. losing the entire point of the panel. **Use
  `enrich_fov`.**
- **Always give explicit `breaks` on a log axis.** `scale_x_continuous(trans = "log2")` with
  default breaks rendered the odds-ratio forests as `7.6293954.8628123.045...` -- run together
  and unreadable. `OR_BREAKS <- c(0.25, 0.5, 1, 2, 4, 8)` in that script is the fix.
- **`module_contrasts.csv` mixes within-sample and CROSS-SAMPLE contrasts.** Two of its five
  are IB1-vs-RB1, which fact 5 forecloses for the offset-affected genes. Any figure drawing
  from it must mark them; the step-25 panel uses a triangle and says so in the caption.

**G8 is closed, and it qualifies a phrasing.** IB1's composition is much less stable across
the section than RB1's: its two largest fractions have almost completely overlapping IQRs
(myeloid 17.7-34.1% vs B cell 17.5-35.2%), so **"IB1 is myeloid-dominant" is not supportable**
-- though "IB1 23.6% B vs RB1 71.4%" is, RB1's B IQR being 66.1-77.7% and disjoint. The pooled
myeloid estimate also sits 4.4 points above the FOV median, so a few dense fields carry it.
`output/25_figures/composition_fov_summary.csv`.

