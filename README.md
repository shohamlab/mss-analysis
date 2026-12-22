# mss-analysis

MATLAB tools for exploring data from the multiscale stimulation system (MSS):
2-photon imaging combined with whisker puffs, 1-photon DMD optogenetic stimulation,
and 2-photon holographic (SLM) stimulation.

## MSS_Day1_Explorer

An interactive GUI for one experiment day of suite2p-processed data
(written for DT3468 / 260514).

```matlab
MSS_Day1_Explorer('C:\path\to\DT3468\260514')
```

Requires MATLAB R2021a or newer. No toolboxes are needed.

You can also pass the animal folder (e.g. `...\DT3468`); the first day folder inside it
opens. Once the GUI is open, the **Day** dropdown at the top of the left panel switches
between the day folders next to each other (e.g. `260514`, `260521`), and **Browse...**
opens any other folder.

### Expected files (one set per block)

| File | Contents |
| :--- | :--- |
| `<prefix>_<type>_<NNNNN>.mat` | `F`, `Fneu` (cells x frames, from suite2p) |
| `<prefix>_<type>_<NNNNN>_StimTimes.mat` | `StimTimes`: `onsets`, `SLM_Pattern`, `DMD_Pattern`, `includedTrials`, ... |
| `<prefix>_<type>_<NNNNN>_stim_cell_id.mat` | `stimcellid`, `pattern_coordinates`, `spot_distance`, `flagged_cells` |
| `cell_loc.mat` | `cell_loc` (cells x 2, `[x y]` in pixels) |
| `<prefix>.txt` | experiment log; each block's notes are shown in the GUI |

`<type>` is `puff`, `DMD`, `cellseries` or `DMDcellseries`.

### Tabs

- **Response map**: map of every cell coloured by its response to the chosen
  stimulation (dots or smoothed heatmap). Click a cell to see its average trace and
  single-trial raster.
- **All conditions**: one map per stimulation on a shared colour scale.
- **Population**: trial-averaged dF/F of all cells, sorted by response.
- **Targets**: response of each SLM target to each pattern; response vs distance.
- **Top responders**: table of the strongest cells for the chosen stimulation.
- **Block summary**: target activation and number of responsive cells across all
  blocks of a type; can be saved as CSV.
- **Tuning**: tuning index `(|A| - |B|) / (|A| + |B|)` from each cell's mean dF/F in
  two block/condition pairs (e.g. short vs long whisker puff, DMD roi 1 vs roi 2), shown
  as an A-vs-B scatter and a spatial map. **Network effects** then takes every SLM target
  in the cellseries (or DMDcellseries, no-DMD trials) blocks, finds the significant
  non-target responders, and compares responder dF/F by the sign of the target's and the
  responders' tuning index (Welch t-test). Targets can instead be split by the DMD ROI
  they sit in (roi 1 / roi 2 / outside) or by ROI and tuning sign, and the trials can
  be SLM only, SLM + DMD roi 1, SLM + DMD roi 2, or all.

### Conventions and defaults

- `onsets(k)` is the onset frame of trial `includedTrials(k)`.
- `spotNNNN.bmp` targets cell `stimcellid(NNNN)`; `stimcellid` is the row in `F`.
- `spot_blank.bmp` and `None` are control (no-target) patterns.
- Puff blocks: `spot0001.bmp` trials are puff trials, `spot_blank.bmp` trials are no-puff.
- dF/F = (mean of `F - 0.7*Fneu` in the response window - mean in the 1 s before
  onset) / median of `F - 0.7*Fneu` over the block.
- Artifact blanking: "Blank frames from onset" (default 2 = onset frame and the
  next one) and "Blank frames before onset" (default 0) are set to NaN in all
  traces, rasters and population plots. The baseline window (1 s) ends before the
  blanked pre-onset frames; the response window (1 s) starts after the blanked
  post-onset frames.
- Frame rate defaults to 30 Hz (not stored in the data files); adjust it in the GUI.
- dF/F denominator: block median F0 (default) or each trial's own pre-onset baseline.
- Cells whose mean `F - r*Fneu` is negative are excluded by default (shown as grey x).
- Statistics (choose in the panel): Welch's t-test vs the control condition, or a
  Wilcoxon signed-rank test of each trial vs its own baseline; optional
  Benjamini-Hochberg FDR correction across cells; adjustable alpha. Implemented in base
  MATLAB and checked against scipy.

Data files are not stored in this repository (see `.gitignore`).

### Influence tab (barrel-to-barrel network effects)

Recording days are always analysed separately (cells are not matched across days).

1. **Targets**: every SLM target in the day's cellseries or DMDcellseries blocks (choose
   SLM-only or SLM + DMD trials); by default only targets that were themselves activated
   (Welch vs blank) and whose spot was not flagged.
2. **Influence** of a target on every other cell: (response on target trials - response
   on blank trials) / SD of blank trials (or plain dF/F difference). All cells are used,
   not only significant responders; cells within an exclusion radius of the target are
   left out (set the pixel size to work in um).
3. **Barrel labels**: from the tuning index on the Tuning tab (|index| >= threshold,
   optionally significant to A or B; others unassigned) or from the DMD ROI a cell is in.
4. **Results**: same-barrel / other-barrel / unassigned influence per target barrel; a
   target-label x cell-label matrix; influence vs distance; influence vs tuning
   similarity (cosine of the cells' response vectors over chosen conditions, or Pearson
   with 3+ conditions).
5. **Similarity vs influence** (select 2+ tuning conditions, e.g. puff and DMD-only
   blocks, so similarity and influence come from different trials):
   - only cells with reliable tuning (significant to >= 1 tuning condition, or split-half
     reliable) are used;
   - influence vs similarity is plotted per distance band (edges set in the panel);
   - per-target regression slopes of influence on similarity, with distance-bin
     covariates (also inside each band) and optionally the blank-trial noise
     correlation, are tested across targets (t-test and sign test);
   - a distance-preserving null shuffles similarity within each target x distance bin;
   - `fitlme(influence ~ similarity + distance bin [+ noise] + (1 + similarity | target))`;
   - a similarity-vs-distance plot shows how strong the distance confound is.
   On synthetic data with similarity confounded with distance (r = -0.41) and no real
   effect, the raw correlation is r = 0.19 but all of these tests are null (p > 0.39);
   with a real effect they recover the true slope.
6. **Statistics**: same-minus-other difference tested by permuting the cells' barrel
   labels, raw and after subtracting the mean influence at each distance; plus
   `fitlme(influence ~ category + distance bin + (1|target))` when the Statistics Toolbox
   is available.

### DMD ROIs (day 2 now; day 1 once its files are added)

If the day folder contains `DMDStim.mat` (`SequenceParameters.roiMask_stack`, masks in
1x-FOV pixels), `1xRef.tif` and `2xRef.tif`, the 2x reference (downsampled by 2) is
located in the 1x reference with `normxcorr2` (Image Processing Toolbox). The masks are
mapped into the 2x imaging frame, drawn on all maps, and each cell is assigned to the ROI
it lies in (within 2 px; `DMD_ROI` column in the tables). **Check DMD ROI registration...**
shows the alignment. `cell_loc` is `[x y]` (verified against the 2x reference image and
against DMD ROI selectivity on day 2).

### ANOVA tab

Per-cell one-way ANOVA of trial responses across selected conditions (presets: DMD roi 1
or 2 with no SLM / each SLM spot), with Dunnett comparisons against a reference
condition via `multcompare` (Statistics Toolbox; Bonferroni-corrected Welch tests if it
is unavailable). Shows how many cells are higher / lower than the reference per
condition, a map of significant cells and a table.

## MSS_Figures (paper figures)

A separate app that builds publication figures for one experiment day, one tab per
figure, using the same loading and statistics code as the explorer.

```matlab
MSS_Figures('C:\path\to\DT3468\260514')
```

| Tab | Question | Panels |
| :--- | :--- | :--- |
| Whisker | Did whisker puffs activate cells, and which? | response map (significant cells coloured), example cell puff vs no puff, its single trials, all cells sorted |
| DMD | Did DMD stimulation activate cells, and which? | maps for roi 1 and roi 2 (ROI outlines if registered), example traces, % excited vs AOM power (or per block), response vs distance from each roi's centre (Spearman rho; centre and radius from the roi mask) |
| Whisker vs DMD | How do whisker- and DMD-activated cells differ? | map of whisker-only / DMD-only / both, overlap counts with hypergeometric test, best whisker vs best DMD response, whisker preference (A vs B) vs DMD preference (roi 1 vs roi 2), and one example cell's traces for puff A vs puff B and DMD roi 1 vs roi 2 (auto-picked to show clear high vs low in both) |
| SLM | Did holographic stimulation activate the targets? | stimulation matrix (values: dF/F response - pre-onset baseline by default, or z / dF/F minus SLM blank; significance always vs SLM blank; each targeted cell once, as stimulated cell x responding cell, on-target on the diagonal; cells targeted in several blocks are pooled; optionally activated targets only; ordered by recording order, on-target response, or nearest DMD roi then response; block type cellseries, DMDcellseries no-DMD trials, or both pooled into one matrix), sorted on-target responses, target map, example target trace, map of every cell's response to the example target (significant responders emphasised), off-target activation vs distance |

| SLM + DMD | Is SLM + DMD different from DMD alone? (DMDcellseries) | example target (baseline, SLM alone, DMD alone, SLM + DMD), target additivity (observed vs SLM alone + DMD alone), on-target SLM effect per DMD state, map of what adding SLM changes, off-target SLM effect vs distance per DMD state, % cells changed by adding SLM vs a trial-shuffle null |
| DMD tuning | How does a target's DMD-pattern (or whisker) preference relate to the cells it affects? Tuning from a DMD source or from two puff blocks (whisker A vs B). | DMD preference map with targets, significant responders by target x responder preference, influence on same- vs opposite-preference cells vs distance, per-target same-minus-opposite (distance-corrected, targets as the unit), map of tuned cells with those in or near the other roi circled, noise correlations with roi-1- vs roi-2-tuned cells (no-DMD trials, distance-corrected) |

**Day 2 / DMDcellseries.** In the DMD tab every good DMDcellseries block is listed as its own
DMD source (its DMD-only, i.e. no-SLM, trials), shown exactly like a DMD block; the last
entry pools all of them. These blocks have no trials without both SLM and DMD, so the baseline is
"SLM blank + no DMD" (blank hologram, no target, no DMD).

**Excluded blocks** are listed per day in `mss_exclusions.txt` in the day folder (one line
per block type, e.g. `DMDcellseries 1 2 % DMD laser issues`), editable in the app's left
panel. If the file doesn't exist, blocks the experiment log flags for dropped packets are
suggested.

**Map metric** (Whisker, DMD and SLM tabs): z vs the control trials, dF/F minus the control mean, or
dF/F (response - baseline), the mean over stimulus trials of (response window - pre-onset baseline) / F0
with nothing subtracted. The metric only changes the values shown; significance is always tested
against the control trials.

To set a colorbar's range by hand, pick its panel under **Colorbar limits (current tab)**, enter min
and max and press **Apply**. **Auto** goes back to automatic limits. Fixed limits are kept per tab
and panel letter for redraws and exports, and the dropdown marks them "(fixed)".

Press **Update** in a tab to compute and preview it, then **Export current figure**:
it writes a vector PDF, a 600-dpi PNG and a `.fig` at the chosen size (cm) and font, plus
`_data.csv` (the numbers behind the figure) and `_methods.txt` (settings, n, statistics).
Defaults for figures: Welch t-test vs control with BH-FDR across cells, alpha 0.05.
Puff blocks are labelled short / long whisker from the log notes; trials can be excluded
per puff block (e.g. `25:30` when the whisker was stuck); cellseries blocks the log flags
for dropped packets (10-13 on 260514) start unselected in the SLM tab.

## Credits

The per-trial baseline dF/F, signed-rank + FDR statistics, negative-F cell exclusion,
tuning index, network analysis, DMD ROI registration and per-cell ANOVA follow Darnel's earlier analysis scripts
(`MSSload.m`, `MSSplots.m`, `get_responsestats3.m`, `stimtrigresponse_allcells.m`).
