# Area-seg

MATLAB scripts for computing receptive fields along Neuropixels recording sites, identifying depth-dependent visual-area boundaries, and assigning the resulting area labels to sorted units.

This repository is a personal working codebase for RF-based area segmentation along long Neuropixels probes. It is organized as a script-based workflow rather than a packaged MATLAB toolbox. In most cases, edit the user parameters near the top of each script, run `Recording_site_RF.m` first to determine the probe-level area segmentation, and then run `unit_RF_with_area_label.m` to transfer the final area labels to sorted units.

## Overview

The code supports the following analysis pipeline:

1. Load existing CatGT AP binary/meta files together with RF stimulus and event-marker information.
2. Map NIDQ marker times to each probe's AP clock with TPrime.
3. Detect threshold events independently at each AP recording site and compute trial-wise RF responses.
4. Compute 2-D RF maps and Gaussian fits for every recording site.
5. Visualize RF center and RF size as a function of probe depth.
6. Estimate continuous depth-region boundaries from changes in RF center and RF size using multivariable piecewise-linear fitting.
7. Interactively accept or adjust the estimated boundaries, then assign region names and colors.
8. Save the final probe-level RF results and area segmentation in `site_rf_results.mat`.
9. Compute RFs for sorted units from `bined_data_allruns.mat` and assign each unit an area label according to the final probe-level depth boundaries.
10. Save unit RF results and area labels in `all_unit_rf_results.mat` for downstream population analysis.

The current workflow is designed for SpikeGLX / CatGT / Kilosort style electrophysiology data, Expo RF stimulus files, TPrime-based clock alignment, and MATLAB-based RF analysis.

## Repository structure

```text
Area-seg/
├── Recording_site_RF.m
└── unit_RF_with_area_label.m
```
