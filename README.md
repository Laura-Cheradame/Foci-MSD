# 53BP1 Foci & Nucleoli Dynamics Pipeline

Automated image-analysis pipeline for live-cell fluorescence microscopy of 53BP1 DNA damage foci
and nucleolar dynamics in cell nuclei, split by cell-cycle class (G1 / S-G2) and genotype
(WT / KO).

The pipeline takes a raw multi-channel timelapse through nucleus segmentation and tracking,
cell-cycle classification, per-nucleus cropping and registration, Ilastik-based pixel
classification, foci/nucleoli segmentation and tracking, and ends in per-track CSVs and MSD
(mobility) fits ready for statistical comparison between conditions.

## Pipeline overview

Run the scripts in this order:

| Step | Script | Purpose |
|------|--------|---------|
| 1 | `01_trackmate_cellpose.py` | Segments and tracks nuclei (Cellpose + TrackMate), exports centroids, geminin intensity, and per-track ROIs |
| 2 | `02_classify_geminin.R` | Classifies each nucleus as G1 or S/G2 (GMM on geminin intensity), keeps only nuclei with a stable class across the whole timelapse |
| 2b | `02b_QC_Visualise_Classification.py` | QC check: overlays the classification result on the original timelapse |
| 3 | `03_crop_for_registration.py` | Crops a fixed-size region around each stable nucleus, masking out neighbouring nuclei |
| 4 | `04_register_crops.py` | Registers each nucleus crop over time (MultiStackReg, rigid body) |
| 5 | `05_extract_53bp1_for_ilastik.py` | Splits out the 53BP1 channel from the registered crops for Ilastik |

The pipeline then splits into two parallel branches that share the same crops but use different
Ilastik models.

**Foci branch:**

| Step | Script | Purpose |
|------|--------|---------|
| 6 | `06_run_ilastik_batch.bat` | Batch-runs the foci Ilastik model, exporting probability maps |
| 7 | `07_QC_review_foci_thresholds.py` | Interactive per-nucleus review of the foci probability threshold |
| 8 | `08_track_foci.py` | Segments and tracks foci (TrackMate), including split/merge events |
| 9 | `09_Foci_Tracks_properties.Rmd` | Plots foci count, area, intensity, and split/merge events by genotype x cell-cycle class |
| - | `Ensemble_MSD_genotype_raw_vs_exclusion.m` | Fits ensemble MSD (mobility, anomalous diffusion) per condition |

The nucleoli branch is the same idea applied to nucleoli instead of foci, as a reference/control
structure: `06n_run_ilastik_batch_nucleoli.bat`, `08n_track_nucleoli.py`,
`09n_Nucleoli_Tracks_properties.Rmd`, and `Ensemble_Nucleoli_MSD_genotype_raw_vs_exclusion.m` -
each numbered/suffixed with `n` to pair it with its foci-branch equivalent above.

`excluded_nuclei_MSD.csv` (optional, one nucleus_id per line) is shared between both MSD scripts
to drop nuclei with residual registration artifacts from the mobility analysis only; they're kept
in the tracks CSVs for count/area/intensity quantification.

The two `Ensemble_*_MSD_*.m` scripts have no leading step number, unlike every other script in
this pipeline - MATLAB throws an error if a script/function name starts with a digit, so they're
named without one.

## Requirements

- **Fiji**, with the **TrackMate**, **Cellpose-Appose**, and **MultiStackReg** plugins, for all
  `.py` scripts (run from the Fiji Script Editor, language = Python/Jython)
- **Ilastik**, with one trained pixel-classification project per branch (a 3-class model for
  foci; a 4-class model for nucleoli)
- **R / RStudio**, since `02_classify_geminin.R` uses `rstudioapi` for interactive file
  selection and will not run outside RStudio. Required packages: tidyverse, mclust, fs,
  rstudioapi. The `.Rmd` notebooks additionally need patchwork and svglite.
- **MATLAB**, for the ensemble MSD fitting scripts (Curve Fitting Toolbox)

Every script resolves its own paths interactively (folder/file chooser dialogs) or via an
environment variable (`PIPELINE_BASE`) if you'd rather not click through prompts — nothing needs
to be hardcoded or edited in the code itself. The two `.bat` scripts are Windows-only as written,
since they call `ilastik.exe` directly.

## Input

Raw data: a multi-timepoint, 3-channel timelapse (ch1 = 53BP1, ch2 = H2B, ch3 = geminin), open
in Fiji when running script 1. Everything downstream lives under one base folder (`<BASE>`).

### Folder structure

```
<BASE>/<genotype>/crops/<class>/...              genotype ∈ {WT, KO}, class ∈ {G1, S_G2}
<BASE>/<genotype>/crops/registered/<class>/...
<BASE>/<genotype>/crops/ilastik_input/<class>/...
<BASE>/<genotype>/crops/probability/...          foci probability maps (flat per genotype)
<BASE>/<genotype>/crops/probability_nucleolus/...  nucleoli probability maps (flat per genotype)
```

Nucleus crops are named `nucleus_<genotype>_<experiment>_<TrackID>_<class>.tif`, e.g.
`nucleus_WT_1_10_G1.tif`. Aggregate outputs (tracks/edges CSVs) live flat at `<BASE>/`, and every
row's `nucleus_id` encodes genotype/experiment/track/class, so downstream R/MATLAB scripts split
by genotype directly from that string.

### Specifying experiment parameters

Pixel size, frame interval, and total timepoint count depend on the acquisition and are not
read from the image metadata - they need to be set by hand in each script that uses them:

| Parameter | Scripts | Variable(s) |
|-----------|---------|--------------|
| Pixel size (µm/px) | `03_crop_for_registration.py`, `Ensemble_MSD_genotype_raw_vs_exclusion.m`, `Ensemble_Nucleoli_MSD_genotype_raw_vs_exclusion.m`, `09_Foci_Tracks_properties.Rmd`, `09n_Nucleoli_Tracks_properties.Rmd` | `PIXEL_SIZE` / `pixelSize` |
| Frame interval (s) | `03_crop_for_registration.py`, `Ensemble_MSD_genotype_raw_vs_exclusion.m`, `Ensemble_Nucleoli_MSD_genotype_raw_vs_exclusion.m` | `FRAME_INTERVAL` / `dt` |
| Total timepoints | `01_trackmate_cellpose.py` (read from the image itself), `02_classify_geminin.R`, `03_crop_for_registration.py`, `09_Foci_Tracks_properties.Rmd`, `09n_Nucleoli_Tracks_properties.Rmd` | `N_FRAMES` / `MIN_FRAMES` / `TOTAL_FRAMES` |

These are independent of the path configuration described above - a new experiment with a
different pixel size, frame rate, or timelapse length means updating these constants, not just
pointing the script at a new folder.

## Output

Final outputs for downstream statistical analysis:

- `foci_tracks.csv` / `foci_edges.csv` and `nucleoli_tracks.csv` / `nucleoli_edges.csv` - one row
  per spot / per tracking edge, with nucleus_id, cell_class, track_id, frame, position, area, and
  intensity
- `*_properties_frame_average.svg`, `*_frameN_snapshot.svg`, `*_split_merge_events.svg` -
  boxplots by WT/KO x G1/S-G2
- `MSD_ensemble_comparison_*.svg` - ensemble MSD curves ± SEM, with fitted diffusion coefficient
  (D) and anomalous exponent (α) per condition

Plus QC outputs at each stage (classification overlays, per-nucleus foci/nucleoli overlay TIFFs,
threshold-review CSV).

## Notes

- `TEST_MODE` / `TEST_N` are available in the batch-processing scripts (1, 3, 5, 7, 8, 8n) to run
  a quick check on a handful of files before committing to a full batch.
- Everything stays in pixel coordinates until the MSD step, where physical calibration is
  applied - this was a deliberate choice, since applying calibration earlier caused
  coordinate-system bugs.
- Registration (`04_register_crops.py`) uses rigid-body, intensity-based registration via
  MultiStackReg (StackReg). If registration fails or drifts on your data, other transformations
  (e.g. Affine) or other registration approaches (e.g. descriptor-/feature-based, rather than
  intensity-based) can be substituted for that step.
