# Time Window Selection (Chapter 4)

Scripts for turning raw seismic array data into Green's functions between station pairs: preprocessing traces, computing Green's functions via cross-correlation interferometry, selecting optimal time windows from B3AM beamforming output, and testing filter parameters.

Beamforming (B3AM) is a prerequisite for `biscit_time_window_selection.py` but is not included in this repository — see the top-level README for a link to the B3AM package.

## Pipeline order

1. **`biscit_preprocessing.py`** — reads raw miniseed traces for a given antenna, station list, and date range, removes the instrument response, filters and decimates them, and saves each (station, date) pair as a `.npy` array in `processed_traces/`.
2. **`biscit_interferometry.py`** — loads the preprocessed traces for chosen station pairs, applies one-bit normalization, and cross-correlates them to compute Green's functions. Also provides the plotting/helper functions (`greens_function`, `bandpass_butter`, `measure_station_distance`, `load_and_concatenate`, etc.) that the other scripts import.
3. **`export_kmax_to_python.m`** — MATLAB script, run after B3AM beamforming, that converts B3AM's `kmax_*.mat` output files into the per-day, per-frequency CSVs (`wave_ind`, `pola_ind`, `kth_ind`, `a_all`) that `biscit_time_window_selection.py` reads.
4. **`biscit_time_window_selection.py`** — reads the `wave_ind`/`pola_ind`/`kth_ind`/`a_all` CSVs produced above, selects time windows meeting a chosen criterion (e.g. azimuth angle), then recomputes Green's functions restricted to those windows and saves result figures.
5. **`biscit_filter_testing.py`** — sweeps bandpass filter order and corner frequencies over a station pair's Green's function to help choose filter parameters for decomposition/reconstruction.

## Inputs and outputs

| Script | Reads | Writes |
|---|---|---|
| `biscit_preprocessing.py` | raw miniseed traces + station inventory | `processed_traces/*.npy`, optional spectra plots |
| `biscit_interferometry.py` | `processed_traces/*.npy`, station coordinates CSV | Green's functions, cross-correlation plots |
| `export_kmax_to_python.m` | B3AM `kmax_*.mat` files | `wave_ind`/`pola_ind`/`kth_ind`/`a_all` CSVs |
| `biscit_time_window_selection.py` | `wave_ind`/`pola_ind`/`kth_ind`/`a_all` CSVs, preprocessed traces | time-window-restricted Green's functions and figures |
| `biscit_filter_testing.py` | preprocessed traces for one station pair | filter comparison figures |

## Notes

- Filepaths and antenna/station/date parameters are set as constants near the top of each script and were configured for the author's working environment — update `OUTPUTS_FILEPATH`, `LOAD_TRACE_FILEPATH`, station names, and dates before running.
- `biscit_interferometry.py` is imported by both `biscit_time_window_selection.py` and `biscit_filter_testing.py`, so it must be importable (e.g. run scripts from within this folder, or add it to `PYTHONPATH`).
- `export_kmax_to_python.m` requires MATLAB (or Octave) and expects to be run from B3AM's `scripts/` folder relative to its `../outputs/` paths — adjust the input/output paths at the top of the script to match your B3AM run before use.
