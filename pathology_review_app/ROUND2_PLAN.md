# Pathology review, round 2: analysis plan

**INTERNAL. Never send this file, or anything it points to, to either reader.** Written 2026-12-18, before
any round-2 cell is drawn. Changes after the build starts go in the change log at the end, dated, and the
original text stays. Background: `docs/claude/pathology_review.md` (round 1 = step 38; follow-up steps 39-63).

## 1. Why a second round

In round 1 (one reader, AV, bundle `P3HRS-full217-20261106-1244`), IB1 candidates scored above matched
controls. Within candidates, though, the score followed transcript depth (slope 1.46 points per log depth0,
SE 0.26), and none of the visible or computed features tested in steps 40-48 explains that link.
Two readings remain:

- **Common cause.** Deep chemokine-bright cells are the real HRS cells, and they look like it. Deep cells
  that are NOT HRS should then score low: the control slope is flat.
- **Reader bias.** The reader favours big, RNA-rich cells whatever they are. Deep controls should then score
  high too: the control slope matches the candidates'.

Round 1 cannot decide: its control slope is 0.20 with SE 0.43 (39 adequate controls), and its interaction
p (0.009) falls to 0.055 without the five shallowest candidates.

## 2. Decisions already taken (Joe, 2026-12-18)

- **Primary question: the depth slope of the score in CONTROLS.** `d`-likeness is secondary.
- **IB1 only.** RB1 is dropped: 12 of its 17 round-1 candidates were unscoreable, and its control arm was
  nearly empty.
- **Controls are lymphoid-compatible**, so the deep arm does not reduce to "HRS vs macrophage" (step 62).
  Gate from step 63: lymphoid share of lineage-specific panel counts `ratio_lymph >= 0.2`, plus
  `n_hrs <= 1` (BATF3 + IL13 + TNFRSF8).
- **Two readers on the same new bundle**: AV and a second reader (R2). R2 does not read round 1.
- **New candidates, plus a bridge set** of round-1 cells kept out of the primary analysis (section 4.4).

## 3. Readers and blinding

- Both readers get the same bundle (identical tiles and order), the round-1 app and an unchanged
  `review_form.json`, so scores are comparable across rounds and readers. One bundle id, one key.
- R2 gets nothing from round 1. AV gets nothing new. **The round-1 reader summary
  (`pathology_review_round1_reader.html`) stays unsent until AV has finished round 2**: it could steer the read.
- As in round 1: no rings, outlines or captions on any tile; display range per slide from the seeded 256-cell
  sample (the same range as round 1); stratified, seeded interleave, never ranked.
- Each reader types their own initials in the app. The ingest keys records by reader.

## 4. Sample

Every tile is a 150 um window (`WIN_UM`). **No two tiles' windows overlap**, and no main-sample window
overlaps a round-1 reviewed cell's window. Main-sample cells come from the matched tier, defect-free, in IB1.

### 4.1 Candidates (main): 80 shown

- Pool: IB1 cells with chemo >= 50, excluding every round-1 reviewed cell. Supply 1,613 (step 61).
- **Five depth0 bins**: < 1000, 1000-1499, 1500-1999, 2000-2499, >= 2500. 16 per bin, drawn at random
  within the bin. Spreading the draw across bins raises the depth spread over round 1's (SD of log
  depth0 0.49) and with it the slope's precision. The >= 2500 bin has only 51 cells at chemo >= 50: if
  fewer than 16 pass, fill from chemo 20-49 at >= 2500 and flag those tiles in the key.
- **Within each bin, half `d`, half non-`d`** (InSituType cluster `d`, step 39b, defined for sources >= 20)
  where supply allows; otherwise as many `d` as exist. This oversamples `d` for the secondary question at
  matched depth.
- **`g` (low-information, over-fixation damage, step 39g)**: not excluded. Labelled in the key and used as a
  sensitivity term.
- **Adequacy pre-filter** (step 41: density + DNA noise + DNA centre, IB1 only): applied to the candidate pool
  before drawing. A random **audit of 8 flagged cells** goes into the bundle (section 4.5), because the filter
  removes exactly the bright, shallow cells the depth question is about.

### 4.2 Controls (main): 90 shown

- Pool: step 63's (IB1 dim: chemo < 10, defect-free, matched tier, window clear of any chemo >= 50 cell),
  gated on `ratio_lymph >= 0.2` and `n_hrs <= 1`.
- **18 per depth bin** (the same five bins), so the control slope is estimated across the whole range.
  Round 1's controls only sat where candidates happened to be.
- **Local first.** Each control is paired with a candidate in the same bin: depth0 within +-15%, window
  non-overlapping, within 500 um; failing that, within 1 mm; failing that, a slide-wide draw from the gated
  pool in that bin, matched on depth only. Step 63's supply at 1 mm: about 95% of candidates at 1500-1999,
  73% at 2000-2499, 22% at >= 2500, so the deepest bin will be mostly slide-wide. The key records
  `matched_to`, the distance and the tier (local500 / local1000 / slidewide).
- Area is not matched: step 61 found it costs 15-40 points of supply. Area is recorded and used as a covariate.

### 4.3 Repeats: 20

Planned repeats as in round 1 (about 10%, re-shown at least max(10, n/3) items later, fresh ids), drawn
evenly from candidates and controls. They measure within-reader agreement for each reader.

### 4.4 Bridge set: 18 round-1 cells

- **12 round-1 candidates and 6 round-1 controls**, chosen from AV's round-1 first reads: 10 adequate
  candidates spread over scores 1-5 (two per score where available) and across depth; 2 candidates AV rated
  inadequate; 6 adequate controls across depth.
- New blind ids. The tiles are re-rendered by the round-2 build: the display range is the same, so they look
  the same as in round 1.
- **Not part of any primary or secondary estimate.** They are used for AV's drift between rounds and for
  cross-reader calibration (section 6.4) only.

### 4.5 Adequacy-filter audit: 8

Eight random cells the step-41 filter flags (would remove), shown as ordinary items. They are scored, and
excluded from the main estimates.

**Total: 80 + 90 + 20 + 18 + 8 = 216 tiles**, the size of round 1 (217), which AV read in three sessions.

## 5. Recorded per tile (in the key; never shown)

Arm and stratum; depth0 and its bin; area; chemo; `d` membership and continuous `d`-likeness (InSituType
`lldist`, computed for the new cells as step 39c does); `g`; `ratio_lymph`, `n_hrs` and the per-panel counts;
control tier and distance (`matched_to`); bridge and audit flags. Also open items 7 and 8: vendor
nuclear-compartment depth (CellComp), Cellpose nuclear area and nuclear transcripts, units owned by the
nucleus (steps 45-47), and the window context of step 61 (density, median area, large-cell share, defect
share, coarse lineage shares). Lobe counts are dropped (step 46).

## 6. Analysis (pre-declared)

Unit: one reader's first read of a main-sample tile rated adequate. Repeats, bridge and audit tiles are
excluded unless stated. Depth = log depth0. Every model is fitted per reader, then pooled with a reader term
(reader fixed: there are two).

### 6.1 Primary: the control slope

`score ~ arm * log_depth (+ reader)` on adequate main tiles. Estimands: the control slope b_ctl, the
candidate slope b_cand, and their difference (the interaction), with 95% CIs. Wald CIs, checked by a
cell-level bootstrap (cells resampled, both readers' rows kept together).

**Decision rule** (on the pooled fit, and stated for each reader as well):

- **Common cause**: the interaction is positive with p < 0.05, AND the upper 95% bound of b_ctl is below
  b_cand / 2.
- **Reader bias**: the lower 95% bound of b_ctl is above 0, AND the 95% CI of b_ctl − b_cand includes 0.
- Otherwise **inconclusive**. Report the estimates. Do not choose an interpretation.

Round 1's candidate slope is not used anywhere: round 2 re-estimates it on new cells.

**Power (rough).** With about 88 adequate controls (98% adequacy) at SD of log depth near 0.6, residual SD
1.3, one reader: SE(b_ctl) about 0.23. About 62 adequate candidates (78%; higher with the pre-filter): SE
about 0.29. If the truth is round 1's (1.46 vs 0.20), the interaction z is about 3.4. If the control slope is
half the candidates', z is about 1.9: **the design separates flat from equal, not finer.** A second reader
lowers reader-specific noise, not cell-level noise.

**Sensitivity** (reported, does not change the rule): (a) controls with `n_hrs = 0` only; (b) local controls
only (drop slide-wide); (c) adding area and the visible window context (step 61's PC1-3); (d) nuclear depth in
place of depth0; (e) dropping candidates filled from chemo 20-49; (f) adding `g` to the candidate rows.

### 6.2 Secondary: `d`-likeness

Among adequate candidates: `score ~ log_depth + d (+ reader)`, with `d` binary and, separately, continuous
`d`-likeness. One-sided interest, but reported two-sided. Round 1 found +0.72-0.92 points for `d` in the
original partition. That partition was unstable on refit (step 39c), so a null here closes the question.

### 6.3 Secondary: between readers

- Agreement: adequacy (kappa), score (quadratically weighted kappa, and the mean difference by arm).
- **Does R2's score follow depth in candidates?** If both readers track depth and both show the same control
  slope, the effect lies in the cells, not in one reader's habit.
- Within-reader repeats: kappa per reader, against round 1's 0.82.

### 6.4 Bridge

- AV, round 2 vs round 1 on the 18 bridge cells: quadratically weighted kappa, and the mean shift with a 95%
  CI. **A shift of more than 0.5 points means round-1 and round-2 scores are not pooled** on a common scale.
- R2 against AV's round-1 calls on the same cells: a reader anchor that does not depend on AV's round-2 read.
- Adequacy consistency on the two cells AV rated inadequate in round 1.

### 6.5 Secondary: the candidate-control gap and context (open item 8)

The candidate-control difference at matched depth, with and without the visible window context. Report
both. Do not stratify on context.

### 6.6 Exploratory

Nuclear area and nuclear transcripts as mediators of depth, on both readers (steps 45-47). Lineage of the
deep controls (`ratio_lymph`, per-panel counts). The adequacy-filter audit's inadequacy rate (step 41
predicted ~94% precision).

## 7. Bundle checks before sending (pass marks)

- `build/test_app_headless.py`: ALL PASS.
- Display-range split-half: within 10% on every channel. The range is seeded, so it should be identical to
  round 1's.
- Main-sample counts per bin as specified, or the shortfall written into the change log before sending.
- No overlapping windows, and no main-sample window overlapping a round-1 reviewed cell's window (asserted by
  the build).
- Key written to `keys/` and committed. Every key a reader has been sent is kept.
- Nothing from steps 29, 38 (full report), 39-42, 59 or 61-63, and nothing from this file, goes to a reader.

## 8. Build work

1. `build/01_select_cells.R`: round-2 mode (IB1 only; depth bins; `d` halves; adequacy pre-filter and audit;
   gated local-then-slide-wide controls from `output/63_round2_controls/pool_gated.csv.gz`; bridge set from
   the full217 key and step 38's review table; global non-overlap).
2. Per-tile measures for the new cells: `d`-likeness (39c's `lldist`), steps 45-47 nuclear measures, step 61
   context.
3. `02_render_tiles.py` and `03_make_bundle.py`: unchanged apart from item lists and the key's new columns.
4. Ingest: `ingest_reviews.R` already handles several readers. A round-2 analysis script
   (`scripts/64_review_round2.R` or similar) implements section 6. Step 38's script stays single-reader.
5. Smoke-test bundle (`test` size) before the full one.

## Change log

- 2026-12-18: written.
