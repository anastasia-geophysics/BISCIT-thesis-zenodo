# BISCIT Thesis Code Archive

This repository contains the processing, modelling, and inversion code accompanying the BISCIT research thesis. It is structured to accompany the written thesis chapters and is archived on Zenodo for citation and reproducibility.

## Contents

### `1D_BayesBay_Inversion/` — Chapter 3

1D Bayesian trans-dimensional inversion of surface wave dispersion curves.

- `dispersion_curves/` — raw and cleaned dispersion curve picks for each antenna (TG1A, TG2A, TG3A, TG3A_extension, TG4A), plus the cleaning notebook and supporting histogram images.
- `inversion/` — the BayesBay inversion script (`bbay_depth_FM.v2.py`) and its outputs for each antenna/wave type/mode combination.

See the folder's own `READ_ME.md` for usage details.

### `time_window_selection/` — Chapter 4

Scripts for preprocessing seismic traces, computing Green's functions via cross-correlation interferometry, selecting optimal time windows, and testing filter parameters.

- `biscit_preprocessing.py` — reads in raw station traces for a given antenna/date range and preprocesses them into a standard format.
- `biscit_interferometry.py` — computes Green's functions between station pairs from the preprocessed traces.
- `export_kmax_to_python.m` — MATLAB script that converts B3AM's beamforming output into the CSVs `biscit_time_window_selection.py` reads.
- `biscit_time_window_selection.py` — reads the converted B3AM outputs (wave/polarisation indices) and selects optimal time windows (e.g. by azimuth angle) before recomputing Green's functions over those windows.
- `biscit_filter_testing.py` — tests bandpass filter order and frequency width for decomposing/reconstructing the Green's function.

See the folder's own `README.md` for the full pipeline order and usage notes.

### `synthetic_modelling/` — Chapter 5

Synthetic modelling of wavefield (un)equipartition and its effect on cross-correlation stacks, based on a homogeneous model with analytically computable Green's functions.

- `noise_cc_equipartition/` — C++ simulation code (compiled via `Makefile`) and Python post-processing scripts to generate synthetic noise wavefields from different source distributions (rectangular, circular/pie) and analyze the resulting cross-correlation stacks. See the folder's own `README.md` for build/run instructions.

## Note on beamforming

The beamforming step that precedes time window selection (Chapter 4) is **not included** in this repository. It uses the B3AM beamforming package, which is maintained separately and available at:

https://github.com/katrinloer/B3AM

## Requirements

See `requirements.txt` for the Python packages needed to run these scripts. `export_kmax_to_python.m` additionally requires MATLAB (or Octave).

## License and citation

This repository is released under the MIT License (see `LICENSE`). If you use this code, please cite it as described in `CITATION.cff`.
