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
- Statistics: Welch's t-test across trials against the control condition.

Data files are not stored in this repository (see `.gitignore`).
