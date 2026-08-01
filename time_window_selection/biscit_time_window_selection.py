#biscit_time_window_selection.py


## this code should:

#  1. read in inputs from b3am
#   2. select optimal time windows based off of criteria selected by user (azimuth angle) -> other ideas could also be by energy from the primary beam
#   3. compute green's functions for selected station pairs using the time windows selected in step 2. 
#   4. save figures displaying some results.

from __future__ import annotations
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os
from biscit_interferometry import COORDS_FILEPATH, check_and_preprocess, greens_function, one_bit_normalization, load_and_concatenate, plot_greens, bandpass_butter, measure_station_distance
from datetime import datetime, date, timedelta
from tqdm import tqdm
import cmcrameri.cm as cmc


# ── CONFIG ────────────────────────────────────────────────────────────────────
start           = date(2025, 3, 8)
end             = date(2025, 3, 14)
EXCLUDE = {}
DAYS = [
            (start + timedelta(days=i)).strftime('%m.%d')
            for i in range((end - start).days + 1)
            if (start + timedelta(days=i)).strftime('%m.%d') not in EXCLUDE
        ]

# time windows parameters
ANTENNA        = 'TG1A_clean_1000w'
# update this path for your own machine/environment before running
#BASE_PATH      = '/Users/anastasia/Desktop/BISCIT_local/BISCIT-Thesis/code/'  ## path to /code/ directory
BASE_PATH      = '/home/anastasia/'
#KMAX_PATH      = 'B3am_matlab/B3AM/outputs/kmax_csv/'  ## path to where all the kmax csv files are kept 
KMAX_PATH     = BASE_PATH + 'interferometry_exploration/kmax_csv/'

FREQUENCIES = [f'{f:.3f}' for f in np.arange(0.100, 1.020, 0.02)]
WAVE_TYPE     = 'retro'
BUCKET_SIZE   = 2160   # number of time windows in the matlab (usually 1053), limited by fmin.
N_WINDOWS     = 2160
BIN_EDGES     = np.linspace(0, 360, 9)
NUM_MAXIMA    = 9

STATION_PAIRS = [('1A12','1A18')]

ANGLE_TOLERANCE = 15

_pair_tag = f'{STATION_PAIRS[0][0]}_{STATION_PAIRS[0][1]}'
RUN_NAME = f'tg1a_2160_angle_tolerance_variation/{_pair_tag}/tolerance_{ANGLE_TOLERANCE}'

COMPUTE_UNMASKED = False  # set True to also compute/save the unmasked Green's functions

REJECTION_TOLERANCE = 1.0
AMP_THRESHOLD   = 1.01  # set >1.0 to disable amplitude filter (let all windows through)

LOVE_PERP_AMP_RATIO = 1.01  # set >1.0 to disable Love-wave perpendicular rejection entirely
LOVE_PERP_TOLERANCE = 35.0  # half-width of perpendicular rejection window (degrees)


# 'union'        → keep a sample if ANY covering window is accepted (generous)
# 'intersection' → keep a sample only if ALL covering windows are accepted (strict)
MASK_OVERLAP_MODE = 'intersection'

## green's funnction parameters
OUTPUTS_PATH = BASE_PATH + 'interferometry_exploration/outputs/'
TRACES_PATH    = OUTPUTS_PATH + 'processed_traces/'
COORDS_FILEPATH =  OUTPUTS_PATH + 'coordinates/all_nodes_lat_long_coords.csv'

# target angle (direction of arrival) taken from the station-pair geometry,
# with the perpendicular direction added as the rejection angle
_pair_angle = measure_station_distance(*STATION_PAIRS[0], COORDS_FILEPATH)[1]
TARGET_ANGLES = [_pair_angle]  # 0 for horizontal 90 for vertical

UNMASKED_GREENS_PATH = OUTPUTS_PATH + f'plotting_greens/{RUN_NAME}/unmasked/'
MASKED_GREENS_PATH   = OUTPUTS_PATH + f'plotting_greens/{RUN_NAME}/masked_'

PLOT_NAME   = RUN_NAME
PLOT_FOLDER = f'plotting_greens/{RUN_NAME}/'

# filtering green's functions
HIGHCUT = 1.02 #Hz
LOWCUT = 0.08 #Hz

HALF_BW = 0.02 #Hz

SAMPLE_RATE = 25 #Hz
GREENS_LOWCUT  = 0.1 #Hz
GREENS_HIGHCUT = 1.0 #Hz


# =============================================================================
# Functions
# =============================================================================
def load_data(base_path, antenna, day_cal, frequency, num_maxima):
    """
    Load and crop wave_ind and pola_ind CSVs from B3AM

    wave_ind -> defines the wave type
    pola_ind -> defines the polarisation

    day in number of the year format

    """
    # convert to number of the year format
    day = date_conversion([day_cal])[0]

    wave_path = base_path + f'wave_ind/{antenna}/d{day}/f{frequency}.csv'
    pola_path = base_path + f'pola_ind/{antenna}/d{day}/f{frequency}.csv'
    kth_path = base_path + f'kth_ind/{antenna}/d{day}/f{frequency}.csv'
    amp_path = base_path + f'a_all/{antenna}/d{day}/f{frequency}.csv'

    missing = [p for p in [wave_path, pola_path, kth_path] if not os.path.exists(p)]
    if missing:
        print(f"Day {day_cal} was skipped — missing files: {[os.path.basename(p) for p in missing]}")
        return None, None, None

    wave_ind = pd.read_csv(wave_path, header=None).iloc[:, :num_maxima]
    pola_ind = pd.read_csv(pola_path, header=None).iloc[:, :num_maxima]
    kth_all = pd.read_csv(kth_path, header=None).iloc[:, :num_maxima]
    amp_all = pd.read_csv(amp_path, header= None).iloc[:, :num_maxima]
    return wave_ind, pola_ind, kth_all, amp_all

def load_data_multi(base_path, antenna, days_cal, frequencies, num_maxima):
    """
    Load data for multiple days and frequencies.
    Returns a dict keyed by (day, frequency) -> (wave_ind, pola_ind, kth_all)
    """
    data = {}

    for day in days_cal:
        for frequency in frequencies:
            data[(day, frequency)] = load_data(base_path, antenna, day, frequency, num_maxima)
    return data

def p_wave_filter(wave_ind, pola_ind):
    """
    P-waves and no-arrivals are both indexed at 0 in wave_ind.
    Disambiguate by checking pola_ind: if pola_ind != 0, it's a real P-wave -> remap to 5.
    If pola_ind == 0 and wave_ind == 0, it's a no-arrival -> leave as 0.
    """
    filtered = wave_ind.copy()
    mask = (pola_ind.values != 0) & (wave_ind.values == 0)
    filtered[mask] = 5
    return filtered

def convert_kth_to_degrees(kth_all):
    """
    Convert kth values to degrees.
    input:  kth_all dataframe (1053, NUM_MAXIMA)
    output: doa_all dataframe in degrees
    """
    #doa_all = ((kth_all * 180 / np.pi)%360 ).round()
    doa_all = (kth_all * 180 / np.pi).round()
    return doa_all

def sort_doa(doa_all, wave_ind_filtered):
    """
    Sort DOA values by wave type using the first column only.
    input:  doa_all (degrees), wave_ind_filtered
    output: dictionary keyed by wave name, values are DOA angles where that wave type was detected
    """
    doa_first      = doa_all.iloc[:, 0]
    wave_first_col = wave_ind_filtered.iloc[:, 0]

    return {name: doa_first[wave_first_col == wave].reset_index(drop=True)
            for name, wave in WAVE_TYPES.items()}

def plot_doa(doa_all, wave_ind_filtered, day, frequency, ax):
    """
    Scatter plot of all DOA columns colour-coded by wave type.
    Each time window can have multiple dots (one per maximum).
    """
    for col in range(doa_all.shape[1]):
        doa_col  = doa_all.iloc[:, col]
        wave_col = wave_ind_filtered.iloc[:, col]

        for i, (doa, wave) in enumerate(zip(doa_col, wave_col)):
            if wave == 0:
                continue  # skip no-arrivals
            name  = next((n for n, w in WAVE_TYPES.items() if w == wave), None)
            color = WAVE_COLORS.get(name, 'grey')
            ax.scatter(i, doa, color=color, s=10)

    handles = [plt.Line2D([0], [0], marker='o', color='w', markerfacecolor=WAVE_COLORS[k],
                           markersize=6, label=k) for k in WAVE_TYPES]
    ax.legend(handles=handles)

    # =========== use this set for 0 - 360 ==========
    ax.set_ylim(0,360)
    ax.set_yticks([0,90,180,270,360])
    ax.set_yticklabels(['E (0°)', 'N (90°)', 'W (180°)', 'S (270°)', 'E(360°)'])

    #========= use this set for -180 to 180 degrees wrapping ======
    ax.set_ylim(-180, 180)
    ax.set_yticks([-180, -90, 0, 90, 180])
    ax.set_yticklabels(['W (−180°)', 'S (−90°)', 'E (0°)', 'N (90°)', 'W (180°)'])
    
    #ax.set_xlabel('Time window (row index)')
    #ax.set_ylabel('DOA (degrees)')
    #ax.set_title(f'Direction of arrival — Day: {day}, Frequency: {frequency} Hz')

def plot_doa_single_type(doa_all, wave_ind_filtered, target_wave, day, frequency, ax):
    """
    Scatter plot of all DOA columns for a single wave type.
    """
    for col in range(doa_all.shape[1]):
        doa_col  = doa_all.iloc[:, col]
        wave_col = wave_ind_filtered.iloc[:, col]

        mask = wave_col == WAVE_TYPES[target_wave]
        ax.scatter(doa_col[mask].index, doa_col[mask],
                   color=WAVE_COLORS[target_wave], s=10)

    ax.legend(handles=[plt.Line2D([0], [0], marker='o', color='w',
                                   markerfacecolor=WAVE_COLORS[target_wave],
                                   markersize=6, label=target_wave)])
    ax.set_xlabel('Time window (row index)')
    
    # =========== use this set for 0 - 360 ==========
    #ax.set_ylim(0,360)
    #ax.set_yticks([0,90,180,270,360])
    #ax.set_yticklabels(['E (0°)', 'N (90°)', 'W (180°)', 'S (270°)', 'E(360°)'])

    #========= use this set for -180 to 180 degrees wrapping ======
    ax.set_ylim(-180, 180)
    ax.set_yticks([-180, -90, 0, 90, 180])
    ax.set_yticklabels(['W (−180°)', 'S (−90°)', 'E (0°)', 'N (90°)', 'W (180°)'])
    
    ax.set_ylabel('DOA (degrees)')
    ax.set_title(f'DOA for {target_wave} waves — Day: {day}, Frequency: {frequency} Hz')

def extract_doa_for_wave(doa_all, wave_ind_filtered, target_wave):
    """
    Extract DOA values for a single wave type into a (n_time_windows, n_maxima)
    numpy array, with NaN wherever that maximum is a different wave type.
    """
    target_code = WAVE_TYPES[target_wave]
    
    # Boolean mask: True where the wave type matches
    mask = wave_ind_filtered == target_code  # (n_time_windows, n_maxima)
    
    # Copy DOA values, replace non-matching entries with NaN
    doa_array = doa_all.where(mask).to_numpy(dtype=float)  # NaN where mask is False

    return doa_array

def filter_by_doa(doa_array: np.ndarray,
                  target_angle: float,
                  tolerance: float,
                  rejection_tolerance: float ,
                  include_opposite: bool = True) -> np.ndarray:
    """
    Keep time windows where the strongest arrival (col 0) falls within ±tolerance
    of target_angle (or its opposite), AND the second arrival (col 1) is not
    perpendicular (±90°) to the target within ±rejection_tolerance.

    Parameters
    ----------
    doa_array           : (n_time_windows, n_maxima)  DOA in [-180, 180], NaN = absent
    target_angle        : centre angle in degrees, e.g. 0 for East
    tolerance           : half-width of acceptance window for first arrival (degrees)
    rejection_tolerance : half-width of rejection window for perpendicular check (degrees)
    include_opposite    : also accept/check arrivals from target_angle + 180 (default True)

    Returns
    -------
    good_mask : (n_time_windows,) bool
    """
    doa_array = doa_array.to_numpy().astype(float) if hasattr(doa_array, 'to_numpy') else doa_array.astype(float)
    if doa_array.ndim == 1:
        doa_array = doa_array.reshape(-1, 1)

    def within_tolerance(val, centre, tol):
        """Wraparound-safe angular distance check."""
        diff = (val - centre + 180) % 360 - 180
        return abs(diff) <= tol

    def is_perpendicular(val, centre, tol):
        """Check if val is within tol of either +90 or -90 from centre."""
        perp_pos = (centre + 90 + 180) % 360 - 180
        perp_neg = (centre - 90 + 180) % 360 - 180
        return within_tolerance(val, perp_pos, tol) or within_tolerance(val, perp_neg, tol)

    # Precompute opposite angle in [-180, 180]
    opposite = (target_angle + 180) % 360
    if opposite > 180:
        opposite -= 360

    good_mask = np.zeros(doa_array.shape[0], dtype=bool)

    for i, row in enumerate(doa_array):
        first = row[0]

        # Step 1: first arrival must pass the DOA acceptance check
        if np.isnan(first):
            continue

        passed = within_tolerance(first, target_angle, tolerance)
        if include_opposite and not passed:
            passed = within_tolerance(first, opposite, tolerance)

        if not passed:
            continue

        # Step 2: reject if the second arrival is perpendicular to the target
        second = row[1] if len(row) > 1 else np.nan
        if np.isnan(second):
            good_mask[i] = True
            continue

        perp = is_perpendicular(second, target_angle, rejection_tolerance)
        if include_opposite and not perp:
            perp = is_perpendicular(second, opposite, rejection_tolerance)

        if not perp:
            good_mask[i] = True

    return good_mask

def filter_by_amplitude(doa_array: np.ndarray, amp_array: np.ndarray, threshold: float = 0.8) -> np.ndarray:
    """
    Mask out rows where the second arrival's amplitude is between 80-100% of the first.
    NaN in the second column → row is kept.

    Parameters
    ----------
    doa_array  : (n_time_windows, n_maxima)
    amp_array  : (n_time_windows, n_maxima), same shape as doa_array
    threshold  : lower bound of the rejection ratio (default 0.8)

    Returns
    -------
    filtered_doa : doa_array with rejected rows set to NaN
    """
    amp_array = amp_array.to_numpy().astype(float) if hasattr(amp_array, 'to_numpy') else amp_array.astype(float)

    amp1 = amp_array[:, 0]
    amp2 = amp_array[:, 1] if amp_array.shape[1] > 1 else np.full(len(amp1), np.nan)

    has_second = ~np.isnan(amp2)  # only rows with a real second arrival

    reject = np.zeros(len(amp1), dtype=bool)
    if has_second.any():
        ratio = np.where(has_second, amp2 / np.where(amp1 != 0, amp1, np.nan), np.nan)
        reject = has_second & (ratio >= threshold) & (ratio <= 1.0)

    filtered_doa = doa_array.copy()
    filtered_doa[reject] = np.nan
    return filtered_doa

def reject_perpendicular_love(doa_all: np.ndarray,
                               wave_ind: np.ndarray,
                               amp_all: np.ndarray,
                               target_angle: float,
                               amp_ratio_threshold: float = 0.5,
                               perp_tolerance: float = 20.0,
                               include_opposite: bool = True) -> np.ndarray:
    """
    Reject time windows where any Love wave arrival is both perpendicular to the
    target direction AND has amplitude >= amp_ratio_threshold * primary amplitude.

    Parameters
    ----------
    doa_all             : (n_windows, n_maxima) DOA in degrees
    wave_ind            : (n_windows, n_maxima) wave type codes (Love = 2)
    amp_all             : (n_windows, n_maxima) beam amplitudes
    target_angle        : primary DOA target in degrees
    amp_ratio_threshold : reject if love_amp / primary_amp >= this value (e.g. 0.5 = 50%)
    perp_tolerance      : half-width of the perpendicular rejection window in degrees
    include_opposite    : also check the opposite of target_angle

    Returns
    -------
    good_mask : (n_windows,) bool — False where a strong perpendicular Love wave was found
    """
    doa_all  = doa_all.to_numpy().astype(float)  if hasattr(doa_all,  'to_numpy') else doa_all.astype(float)
    wave_ind = wave_ind.to_numpy().astype(float) if hasattr(wave_ind, 'to_numpy') else wave_ind.astype(float)
    amp_all  = amp_all.to_numpy().astype(float)  if hasattr(amp_all,  'to_numpy') else amp_all.astype(float)

    LOVE_CODE = 2

    def within_tolerance(val, centre, tol):
        diff = (val - centre + 180) % 360 - 180
        return abs(diff) <= tol

    def is_perpendicular(val, centre, tol):
        perp_pos = (centre + 90 + 180) % 360 - 180
        perp_neg = (centre - 90 + 180) % 360 - 180
        return within_tolerance(val, perp_pos, tol) or within_tolerance(val, perp_neg, tol)

    opposite = (target_angle + 180) % 360
    if opposite > 180:
        opposite -= 360

    n_windows = doa_all.shape[0]
    good_mask = np.ones(n_windows, dtype=bool)

    for i in range(n_windows):
        primary_amp = amp_all[i, 0]
        if np.isnan(primary_amp) or primary_amp == 0:
            continue

        for j in range(doa_all.shape[1]):
            if wave_ind[i, j] != LOVE_CODE:
                continue
            doa_val = doa_all[i, j]
            amp_val = amp_all[i, j]
            if np.isnan(doa_val) or np.isnan(amp_val):
                continue
            if amp_val / primary_amp < amp_ratio_threshold:
                continue
            if is_perpendicular(doa_val, target_angle, perp_tolerance):
                good_mask[i] = False
                break
            if include_opposite and is_perpendicular(doa_val, opposite, perp_tolerance):
                good_mask[i] = False
                break

    return good_mask

def plot_good_windows(doa_array: np.ndarray,
                       good_mask: np.ndarray,
                       day: str,
                       frequency: float,
                       wave_type: str,
                       bucket_size: int =10 ,
                       ax=None):
    """
    Plot bad windows (grey) under good windows (red).
    Bucket boundaries are drawn as vertical dashed lines.
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(14, 4))

    time_idx = np.arange(doa_array.shape[0])

    # ── one scatter call per window so alpha stacking looks clean ────────────
    for i in time_idx:
        vals = doa_array[i, :]
        valid = vals[~np.isnan(vals)]
        if len(valid) == 0:
            continue
        color = 'red' if good_mask[i] else 'lightgrey'
        zorder = 3 if good_mask[i] else 2
        ax.scatter(np.full_like(valid, i), valid,
                   color=color, s=20, zorder=zorder, linewidths=0)

    # ── bucket boundary lines ────────────────────────────────────────────────
    #n_windows = doa_array.shape[0]
    #for b in range(0, n_windows, bucket_size):
      #  ax.axvline(b, color='black', linewidth=0.4, linestyle='--', alpha=0.4)

    # ── cardinal direction labels on y-axis ──────────────────────────────────
    #ax.set_ylim(-180, 180)
    #ax.set_yticks([-180, -90, 0, 90, 180])
    #ax.set_yticklabels(['W (−180°)', 'S (−90°)', 'E (0°)', 'N (90°)', 'W (180°)'])

    #ax.set_ylim(0,360)
    #ax.set_yticks([0,90,180,270,360])
    #ax.set_yticklabels(['E (0°)', 'N (90°)', 'W (180°)', 'S (270°)', 'E(360°)'])
    #========= use this set for -180 to 180 degrees wrapping ======
    ax.set_ylim(-180, 180)
    ax.set_yticks([-180, -90, 0, 90, 180])
    ax.set_yticklabels(['W (−180°)', 'S (−90°)', 'E (0°)', 'N (90°)', 'W (180°)'])
    

    # ── 45° bin grid lines (faint) ───────────────────────────────────────────
    for edge in BIN_EDGES:
        ax.axhline(edge, color='grey', linewidth=0.3, linestyle=':', alpha=0.5)

    # ── legend + labels ──────────────────────────────────────────────────────
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor='red',
               markersize=10, label=f' (good)'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='lightgrey',
               markersize=10, label=' (bad)'),
    ]
    ax.legend(handles=legend_elements, loc='upper right', fontsize=8)

    n_good    = int(good_mask.sum())
    #n_buckets = int(np.ceil(n_windows / bucket_size))
    #good_buckets = sum(   is_equipartitioned(doa_array[s:min(s+bucket_size, n_windows), :].ravel())for s in range(0, n_windows, bucket_size) )

    ax.set_xlabel('Time window index')
    ax.set_ylabel('DOA (degrees)')
    ax.set_title(' ')

    return ax

# =============================================================================
# Constants
# =============================================================================
WAVE_TYPES  = {'p': 5, 'sv': 1, 'love': 2, 'retro': 3, 'pro': 4}
WAVE_COLORS = {'p': 'blue', 'sv': 'orange', 'love': 'green', 'retro': 'red', 'pro': 'purple'}


def plot_time_window_mask(
    all_doa_arrays: list[np.ndarray],
    all_masks: list[np.ndarray],
    frequencies: list[str],
    day: str,
    wave_type: str,
    bin_edges: np.ndarray,
) -> None:
    
    """

    Plot of good windows per-frequency, common-window bar, and overlay scatter.
    
    """
    freq_colors = plt.cm.tab10(np.linspace(0, 0.3, len(frequencies)))
    min_len     = min(len(m) for m in all_masks)
    common      = np.all([m[:min_len] for m in all_masks], axis=0).astype(int)
    union_mask  = np.any([m[:min_len] for m in all_masks], axis=0)

    fig, axes = plt.subplots(len(frequencies) + 2, 1, figsize=(14, 4 * (len(frequencies) + 2)))

    # ── per-frequency 'good' window panels ───────────────────────────────────
    for ax, doa_array, frequency, color in zip(axes, all_doa_arrays, frequencies, freq_colors):
        good_mask = all_masks[frequencies.index(frequency)]
        plot_good_windows(doa_array, good_mask, day=day, frequency=frequency, wave_type=wave_type, ax=ax)

    # ── common windows bar ────────────────────────────────────────────────────
    ax_common = axes[-2]
    ax_common.bar(np.arange(min_len), common, width=1.0, color='steelblue', linewidth=0)
    ax_common.set_yticks([0, 1])
    ax_common.set_xlabel('Time window index')
    ax_common.set_ylabel('Common')
    ax_common.set_title(
        f'Windows good across all frequencies ({", ".join(frequencies)} Hz) — Day: {day} | {wave_type}'
    )

    # ── overlay scatter ───────────────────────────────────────────────────────
    ax_overlay = axes[-1]
    for doa_array, frequency, color in zip(all_doa_arrays, frequencies, freq_colors):
        n = min(doa_array.shape[0], min_len)
        for i in range(n):
            vals  = doa_array[i, :]
            valid = vals[~np.isnan(vals)]
            if len(valid) == 0:
                continue
            scatter_kwargs = (
                dict(color=color,      s=15, zorder=3, linewidths=0, alpha=0.7) if union_mask[i]
                else dict(color='lightgrey', s=8,  zorder=2, linewidths=0, alpha=0.3)
            )
            ax_overlay.scatter(np.full_like(valid, i), valid, **scatter_kwargs)

    for edge in bin_edges:
        ax_overlay.axhline(edge, color='grey', linewidth=0.3, linestyle=':', alpha=0.5)

    ax_overlay.set_ylim(0, 360)
    ax_overlay.set_yticks([0, 90, 180, 270, 360])
    ax_overlay.set_yticklabels(['E (0°)', 'N (90°)', 'W (180°)', 'S (270°)', 'E (360°)'])
    ax_overlay.set_xlabel('Time window index')
    ax_overlay.set_ylabel('DOA (degrees)')
    ax_overlay.set_title(f'All frequencies overlaid — Day: {day} | {wave_type}')

    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor=c, markersize=8, label=f'{f} Hz')
        for f, c in zip(frequencies, freq_colors)
    ] + [Line2D([0], [0], marker='o', color='w', markerfacecolor='lightgrey', markersize=8, label='rejected')]
    ax_overlay.legend(handles=legend_elements, loc='upper right', fontsize=8)

    plt.tight_layout()
    plt.show()

def _expand_to_columns(arr, prefix):
    """
    Turn a per-time-window array into one or more flat DataFrame columns.

    - 1D array, shape (n,)      -> {prefix: arr}
    - 2D array, shape (n, k)    -> {prefix_0: arr[:,0], ..., prefix_{k-1}: arr[:,k-1]}
    - anything higher-dim       -> {prefix: [row, row, ...]}  (object column, fallback)
    """
    arr = np.asarray(arr)

    if arr.ndim == 1:
        return {prefix: arr}
    elif arr.ndim == 2:
        return {f"{prefix}_{i}": arr[:, i] for i in range(arr.shape[1])}
    else:
        return {prefix: [row for row in arr]}

def mask_to_dataframe(wave_ind, pola_ind, kth_all, amp_all, doa_all, mask, day=None):
    mask = np.asarray(mask, dtype=bool)
    n = len(mask)

    columns = {}
    if day is not None:
        columns["day"] = np.full(mask.sum(), day)
    columns["window_index"] = np.where(mask)[0]

    for arr, name in [
        (wave_ind, "wave_ind"),
        (pola_ind, "pola_ind"),
        (kth_all,  "kth"),
        (amp_all,  "amp"),
        (doa_all,  "doa"),
    ]:
        arr = np.asarray(arr)
        if len(arr) != n:
            raise ValueError(
                f"'{name}' has length {len(arr)}, expected {n} to match mask"
            )
        columns.update(_expand_to_columns(arr[mask], name))

    return pd.DataFrame(columns)

def get_time_window_mask(
    data,
    frequencies,
    wave_type,
    target_angle,
    angle_tolerance,
    amp_threshold = 0.8,
    bin_edges    = np.linspace(0, 360, 9),
    save_path    = None,
    plot         = False,
):
    """
    Compute per-frequency time-window masks for a given wave type and DOA filter.

    Parameters
    ----------
    data            : dict keyed by (day, frequency) -> (wave_ind, pola_ind, kth_all),
                      as returned by load_data_multi.
    frequencies     : List of frequency strings to process (e.g. ['0.120', '0.160']).
    wave_type       : Wave type key — one of 'p', 'sv', 'love', 'retro', 'pro'.
    target_angle    : Centre DOA angle to keep (degrees).
    angle_tolerance : Half-width of the acceptance window (degrees).
    amp_threshold   : Amplitude ratio threshold for filter_by_amplitude (default 0.8).
                      Set >1.0 to disable the amplitude filter entirely.
    bin_edges       : Bin edges for the overlay plot grid (default 0-360 in 8 bins).
    save_path       : If given, used as a base path — each frequency mask is saved as
                      {save_path}_{frequency}Hz_mask.npy
    plot            : If True, generates diagnostic plots.

    Returns
    -------
    freq_masks : dict keyed by frequency -> boolean mask array of shape (n_windows,)
                 True where the DOA filter passed for that frequency.
                 None if no valid data was found for any frequency.
    """
    freq_masks     = {}
    masked_data    = {}   # NEW: dict of frequency -> DataFrame (good windows only)
    all_doa_arrays = []

    for (day, frequency), (wave_ind, pola_ind, kth_all, amp_all) in data.items():
        if frequency not in frequencies:
            continue

        if wave_ind is None:
            continue

        wave_ind_filtered = p_wave_filter(wave_ind, pola_ind)
        doa_all           = convert_kth_to_degrees(kth_all)
        doa_all_filtered  = filter_by_amplitude(doa_all, amp_all, threshold=amp_threshold)

        if angle_tolerance >= 90:
            # full-circle acceptance — bypass DOA filter entirely so that
            # windows with no B3AM detection (NaN kth) are also included
            good_mask = np.ones(len(doa_all), dtype=bool)
        else:
            good_mask = filter_by_doa(
                doa_all_filtered,
                target_angle        = target_angle,
                tolerance            = angle_tolerance,
                rejection_tolerance  = REJECTION_TOLERANCE,
                include_opposite     = True
            )

        # reject windows with a strong perpendicular Love wave across any maximum
        love_mask = reject_perpendicular_love(
            doa_all, wave_ind_filtered, amp_all,
            target_angle        = target_angle,
            amp_ratio_threshold = LOVE_PERP_AMP_RATIO,
            perp_tolerance      = LOVE_PERP_TOLERANCE,
            include_opposite    = True,
        )
        good_mask = good_mask & love_mask

        freq_masks[frequency] = good_mask

        # NEW: build the "good time windows only" DataFrame for this frequency
        masked_data[frequency] = mask_to_dataframe(
            wave_ind_filtered, pola_ind, kth_all, amp_all, doa_all, good_mask, day=day
        )

        all_doa_arrays.append(doa_all)

    if not freq_masks:
        print(f"Day {day} was skipped — no valid frequencies found")
        return None, None

    if plot:
        plot_time_window_mask(
            all_doa_arrays, list(freq_masks.values()), frequencies,
            day=day, wave_type=wave_type, bin_edges=bin_edges,
        )

    if save_path is not None:
        for frequency, mask in freq_masks.items():
            np.save(f'{save_path}_{frequency}Hz_mask.npy', mask)

    return freq_masks, masked_data


def union_of_masks(freq_masks):
    """
    Compute a union mask across a dict of per-frequency masks.

    Parameters
    ----------
    freq_masks : dict keyed by frequency -> boolean mask array,
                 as returned by get_time_window_mask.

    Returns
    -------
    union_mask : boolean array — True where at least one frequency mask is True.
    """
    masks  = list(freq_masks.values())
    min_len = min(len(m) for m in masks)
    return np.any([m[:min_len] for m in masks], axis=0)

def mask_trace(trace, mask, overlap='union'):
    """
    Apply a per-window boolean mask to a seismic trace, respecting 50% overlapping windows.

    B3AM uses 50% overlapping windows of length W and hop W/2. With n_windows windows,
    the total trace length is hop * (n_windows + 1), which lets us derive window
    boundaries directly from len(trace) and len(mask) without needing the sample rate.

    Parameters
    ----------
    trace   : 1-D numpy array — the full day's (filtered) seismic trace
    mask    : 1-D bool array of length n_windows — True = keep this window
    overlap : how to handle samples shared between an accepted and a rejected window
              'union'        — keep a sample if ANY window covering it is accepted (generous)
              'intersection' — keep a sample only if ALL windows covering it are accepted (strict)

    Returns
    -------
    masked_trace : same shape as trace, with rejected samples zeroed out
    """
    n_samples  = len(trace)
    n_windows  = len(mask)
    hop        = round(n_samples / (n_windows + 1))   # 50% overlap → n_samples = hop*(n+1)
    win_len    = 2 * hop

    # accumulate how many windows cover each sample, and how many of those are accepted
    n_covering = np.zeros(n_samples, dtype=np.int32)
    n_accepted = np.zeros(n_samples, dtype=np.int32)

    for i, accepted in enumerate(mask):
        start = i * hop
        end   = min(start + win_len, n_samples)
        n_covering[start:end] += 1
        if accepted:
            n_accepted[start:end] += 1

    if overlap == 'union':
        # keep sample if at least one covering window is accepted
        keep = n_accepted > 0
    else:  # 'intersection'
        # keep sample only if every covering window is accepted (or sample is uncovered)
        keep = (n_accepted == n_covering) | (n_covering == 0)

    return trace * keep.astype(trace.dtype)

def date_conversion(dates):
    """
    Converts a list of "MM.DD" strings to zero-padded day-of-year strings.
    e.g. ["03.11"] -> ["070"]
    """
    return [
        str(datetime.strptime(f"{d}.2025", "%m.%d.%Y").timetuple().tm_yday).zfill(3)
        for d in dates
    ]

def count_mask_windows(masks_for_angle, dates):
    freq_good  = {}
    freq_total = {}

    for day in dates:
        if day not in masks_for_angle:
            continue
        for freq, mask in masks_for_angle[day].items():
            if freq not in freq_good:
                freq_good[freq]  = 0
                freq_total[freq] = 0
            freq_total[freq] += len(mask)
            freq_good[freq]  += int(np.sum(mask))

    total = sum(freq_total.values())
    good  = sum(freq_good.values())
    return good, total, freq_good, freq_total


def compute_doa_histograms(all_masked_data, n_doa_bins=72, normalize=True):
    """
    Compute DOA histograms for all angles, frequencies, and wave types.

    All arrival maxima columns (doa_0, doa_1, doa_2, ...) are pooled together,
    matched to their corresponding wave type column (wave_ind_0, wave_ind_1, ...).

    Parameters
    ----------
    all_masked_data : dict {angle: {frequency: DataFrame}}
                      as returned by time_windows_main()
    n_doa_bins      : number of bins (default 72, matching B3AM agrid -175:5:180)
    normalize       : if True, divide each (frequency, wavetype) count array by its
                      total count so each frequency row sums to 1 (relative proportion);
                      zero arrays are left as zeros

    Returns
    -------
    histograms : dict {angle: {frequency: {wavetype: counts array (n_doa_bins,)}}}
    bin_edges  : array of bin edges, shape (n_doa_bins+1,)
    """
    # Bin edges centred on agrid values, matching MATLAB's histcounts approach:
    #   agrid = -(180-astep):astep:180  (e.g. -175:5:180 for astep=5, 72 values)
    #   amin  = min(agrid) - floor(astep/2)
    #   amax  = max(agrid) + ceil(astep/2)
    # This gives a ring that closes exactly: amax ≡ amin (mod 360).
    astep = 360.0 / n_doa_bins
    amin  = -(180 - astep) - np.floor(astep / 2)   # e.g. -177 for astep=5
    amax  =  180            + np.ceil(astep / 2)    # e.g.  183 for astep=5
    bin_edges = np.arange(amin, amax + 1e-9, astep)
    histograms = {}

    for angle, freq_data in all_masked_data.items():
        histograms[angle] = {}
        for frequency, df in freq_data.items():
            histograms[angle][frequency] = {}

            # discover how many maxima columns are present
            col_indices = [
                i for i in range(df.shape[1])
                if f'wave_ind_{i}' in df.columns and f'doa_{i}' in df.columns
            ]

            for wavetype, wave_code in WAVE_TYPES.items():
                if df.empty or not col_indices:
                    histograms[angle][frequency][wavetype] = np.zeros(n_doa_bins, dtype=float)
                    continue

                # pool DOA values across all maxima columns
                doa_chunks = [
                    df.loc[df[f'wave_ind_{i}'] == wave_code, f'doa_{i}'].dropna().values
                    for i in col_indices
                ]
                all_doa = np.concatenate(doa_chunks) if doa_chunks else np.array([])
                counts, _ = np.histogram(all_doa, bins=bin_edges)

                if normalize:
                    total = counts.sum()
                    counts = counts / total if total > 0 else counts.astype(float)

                histograms[angle][frequency][wavetype] = counts

    return histograms, bin_edges


def plot_doa_polar_histograms(histograms, bin_edges, frequencies, cmap=cmc.batlow):
    """
    Plot polar DOA heatmaps: one figure per angle, one subplot per wave type.

    Polar layout:
      - Angular axis → DOA (0=East, 90=North, ±180=West, -90=South)
      - Radial axis  → frequency (inner=lowest, outer=highest)
      - Cell colour  → count in that (DOA bin, frequency) cell

    Parameters
    ----------
    histograms  : dict from compute_doa_histograms
    bin_edges   : DOA bin edges in degrees, shape (n_bins+1,)
    frequencies : ordered list of frequency strings, low → high
                  (e.g. FREQUENCIES from the config section)
    cmap        : matplotlib colormap name (default 'YlOrRd')
    """
    # 1D theta edge array (radians) — passed directly to pcolormesh like B3Am
    theta_edges = np.deg2rad(bin_edges)   # (n_bins+1,)

    # radial edges in real Hz: half-step beyond first and last frequency
    freqs_float = np.array([float(f) for f in frequencies])
    delta_f     = 0.5 * (freqs_float[1] - freqs_float[0])
    r_edges     = np.concatenate([
        [freqs_float[0] - delta_f],
        freqs_float[:-1] + np.diff(freqs_float) / 2,
        [freqs_float[-1] + delta_f],
    ])  # (n_freq+1,)

    cardinal_ticks  = [0, np.pi / 2, np.pi, 3 * np.pi / 2]
    cardinal_labels = ['E (0°)', 'N (90°)', 'W (±180°)', 'S (−90°)']

    n_freq     = len(frequencies)
    label_step = max(1, n_freq // 6)

    for angle, freq_hists in histograms.items():
        fig, axes = plt.subplots(
            1, len(WAVE_TYPES),
            figsize=(5 * len(WAVE_TYPES), 6),
            subplot_kw={'projection': 'polar'},
        )
        fig.suptitle(f'DOA polar histograms — target angle: {angle}° ± {ANGLE_TOLERANCE}', fontsize=13)

        for ax, wavetype in zip(axes, WAVE_TYPES):
            count_matrix = np.zeros((n_freq, len(bin_edges) - 1))
            for i, freq in enumerate(frequencies):
                if freq in freq_hists and wavetype in freq_hists[freq]:
                    count_matrix[i, :] = freq_hists[freq][wavetype]

            # The bin edges from compute_doa_histograms span exactly 360°
            # (last edge ≡ first edge mod 360°), so pcolormesh closes the ring
            # naturally — no duplicate column needed.
            im = ax.pcolormesh(theta_edges, r_edges, count_matrix, cmap=cmap, shading='auto')

            ax.set_theta_zero_location('E')
            ax.set_theta_direction('counterclockwise')
            ax.set_xticks(cardinal_ticks)
            ax.set_xticklabels(cardinal_labels, fontsize=8)

            ax.set_yticks(freqs_float[::label_step])
            ax.set_yticklabels(
                [f'{frequencies[i]} Hz' for i in range(0, n_freq, label_step)],
                fontsize=6,
            )

            ax.set_title(wavetype.upper(), color=WAVE_COLORS[wavetype], pad=15)
            plt.colorbar(im, ax=ax, label='proportion of counts', shrink=0.55, pad=0.1)

        plt.tight_layout()

        save_dir = '/home/anastasia/interferometry_exploration/outputs/filtered_doa/'
        os.makedirs(save_dir, exist_ok=True)
        filename = f'doa_polar_{angle}deg_{ANGLE_TOLERANCE}tolerance_{REJECTION_TOLERANCE}rejection.png'
        save_path = os.path.join(save_dir, filename)
        plt.savefig(save_path, dpi=150, bbox_inches='tight')
        plt.close()
        print(f"Saved → {save_path}")


def write_mask_log(all_masks, dates, log_path):
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    with open(log_path, 'w') as f:
        f.write("Time Window Report\n")
        f.write("=" * 50 + "\n")

        for angle in sorted(all_masks.keys()):
            good, total, freq_good, freq_total = count_mask_windows(all_masks[angle], dates)

            f.write(f"\nAngle: {angle}°\n")
            f.write("-" * 45 + "\n")
            f.write(f"{'Frequency':<15} {'Good':>8} {'Total':>8} {'Percentage':>12}\n")
            f.write("-" * 45 + "\n")

            for freq in sorted(freq_good.keys()):
                pct = 100 * freq_good[freq] / freq_total[freq] if freq_total[freq] > 0 else 0.0
                f.write(f"{freq:<15} {freq_good[freq]:>8} {freq_total[freq]:>8} {pct:>11.1f}%\n")

            f.write("-" * 45 + "\n")
            overall_pct = 100 * good / total if total > 0 else 0.0
            f.write(f"{'TOTAL':<15} {good:>8} {total:>8} {overall_pct:>11.1f}%\n")

# ────────────────────────────────────────────────────────────────────────────
# main functions
# ----------------------------------------------------------------------------
import pandas as pd

def time_windows_main():
    print(f'Days = {DAYS}')
    print(f'Antenna = {ANTENNA}')
    print(f'Frequencies = {FREQUENCIES}')
    print(f'Wave type = {WAVE_TYPE}')
    print(f'Target Angle = {TARGET_ANGLES}')
    print(f'Angle Tolerance = {ANGLE_TOLERANCE}')

    all_masks       = {angle: {} for angle in TARGET_ANGLES}
    all_masked_data = {angle: {freq: [] for freq in FREQUENCIES} for angle in TARGET_ANGLES}
    total_ops       = len(TARGET_ANGLES) * len(DAYS)

    with tqdm(total=total_ops, unit='day', desc='Extracting time windows') as pbar:
        for angle in TARGET_ANGLES:
            for day in DAYS:
                pbar.set_postfix({'angle': f'{angle}°', 'day': day})

                data = load_data_multi(KMAX_PATH, ANTENNA, [day], FREQUENCIES, NUM_MAXIMA)

                freq_masks, masked_data = get_time_window_mask(
                    data            = data,
                    frequencies     = FREQUENCIES,
                    wave_type       = WAVE_TYPE,
                    target_angle    = angle,
                    angle_tolerance = ANGLE_TOLERANCE,
                    amp_threshold   = AMP_THRESHOLD,
                    save_path       = OUTPUTS_PATH + f'time_window_masks/{day}_{ANTENNA}_{ANGLE_TOLERANCE}tolerance',
                    plot            = False,
                )

                if freq_masks is not None:
                    all_masks[angle][day] = freq_masks

                if masked_data is not None:
                    for frequency, df in masked_data.items():
                        all_masked_data[angle][frequency].append(df)

                pbar.update(1)

    # Collapse each frequency's list of per-day DataFrames into one DataFrame
    for angle in TARGET_ANGLES:
        for frequency in FREQUENCIES:
            frames = all_masked_data[angle][frequency]
            all_masked_data[angle][frequency] = (
                pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
            )

    return all_masks, all_masked_data

def greens_main(all_masks, traces_filepath=TRACES_PATH):
    dates = DAYS
    date_start, date_end = dates[0], dates[-1]

    all_stations = list({s for pair in STATION_PAIRS for s in pair[:2]})
    check_and_preprocess(all_stations, dates, outputs_filepath=traces_filepath)

    angle_configs = []
    if COMPUTE_UNMASKED:
        os.makedirs(UNMASKED_GREENS_PATH, exist_ok=True)
        angle_configs.append((None, UNMASKED_GREENS_PATH, 'unmasked'))
    for angle in TARGET_ANGLES:
        masked_path = MASKED_GREENS_PATH + f'angle_{angle}/'
        os.makedirs(masked_path, exist_ok=True)
        angle_configs.append((all_masks[angle], masked_path, f'{angle}°'))

    total_ops = len(STATION_PAIRS) * len(angle_configs) * len(dates)

    log_path = OUTPUTS_PATH + f'logs/time_window_report_{_pair_tag}_tolerance_{ANGLE_TOLERANCE}.txt'
    write_mask_log(all_masks, dates, log_path=log_path)
    print(f"Log written to {log_path}")

    reference_masks = all_masks[TARGET_ANGLES[0]]
    kmax_lengths = {
        len(mask)
        for day in dates if day in reference_masks
        for mask in reference_masks[day].values()
    }
    if len(kmax_lengths) <= 1:
        kmax_n_windows = next(iter(kmax_lengths), None)
        match = "matches" if kmax_n_windows == N_WINDOWS else "does NOT match"
        print(f"kmax time windows: {kmax_n_windows} (consistent across all days/frequencies) — {match} N_WINDOWS ({N_WINDOWS})")
    else:
        print(f"WARNING: kmax time window count is inconsistent across days/frequencies: {sorted(kmax_lengths)} — N_WINDOWS is {N_WINDOWS}")

    with tqdm(total=total_ops, unit='day', desc='Green\'s functions') as pbar:
        for pair in STATION_PAIRS:
            station_a, station_b = pair[0], pair[1]
            pair_name = f'{station_a}_{station_b}_{pair[2]}' if len(pair) == 3 else f'{station_a}_{station_b}'

            for masks, save_path, label in angle_configs:
                apply_mask = masks is not None
                greens_stack = []

                for day in dates:
                    pbar.set_postfix({'pair': pair_name, 'angle': label, 'day': day})

                    trace_a = load_and_concatenate(station_a, [day], traces_filepath=traces_filepath)
                    trace_b = load_and_concatenate(station_b, [day], traces_filepath=traces_filepath)

                    trace_a_normalized = one_bit_normalization(trace_a)
                    trace_b_normalized = one_bit_normalization(trace_b)

                    freq_greens = []
                    for freq in tqdm(FREQUENCIES, desc=f'    {pair_name} {day}', leave=False):
                        low  = float(freq) - HALF_BW
                        high = float(freq) + HALF_BW

                        ta_filtered = bandpass_butter(trace_a_normalized, low, high, order = 2 )
                        tb_filtered = bandpass_butter(trace_b_normalized, low, high, order = 2 )

                        n_good_windows = N_WINDOWS
                        if apply_mask and day in masks and freq in masks[day]:
                            kmax_n_windows = len(masks[day][freq])
                            if kmax_n_windows != N_WINDOWS:
                                raise ValueError(
                                    f"N_WINDOWS ({N_WINDOWS}) does not match the number of time "
                                    f"windows in the kmax input for day {day}, freq {freq} Hz "
                                    f"({kmax_n_windows}). Update N_WINDOWS to {kmax_n_windows}."
                                )
                            n_good_windows = int(masks[day][freq].sum())
                            ta_filtered = mask_trace(ta_filtered, masks[day][freq], overlap=MASK_OVERLAP_MODE)
                            tb_filtered = mask_trace(tb_filtered, masks[day][freq], overlap=MASK_OVERLAP_MODE)

                        greens_sum = greens_function(ta_filtered, tb_filtered, n_slices = N_WINDOWS , normed = False)

                        # normalize by the number of windows actually contributing so that
                        # frequencies with fewer surviving (unmasked) windows aren't underweighted
                        # relative to frequencies with more
                        if n_good_windows > 0:
                            freq_greens.append(greens_sum / n_good_windows)

                    greens_stack.append(np.sum(freq_greens, axis=0))
                    pbar.update(1)

                greens_stacked = np.mean(greens_stack, axis=0)

                # normalize
                greens_stacked /= max(greens_stacked)

                greens_save_filepath = f'{save_path}greens_{pair_name}_{date_start}_{date_end}.npy'
                np.save(greens_save_filepath, greens_stacked)



    def angle_label(angle, suffix=''):
        good, total, _, _ = count_mask_windows(all_masks[angle], dates)
        return f'DOA: {angle}°{suffix}  ({good}/{total} windows)'

    plot_name = PLOT_NAME
    title_suffix = f' — tolerance ±{ANGLE_TOLERANCE}°'

    # base plot always runs
    base_folders = [(UNMASKED_GREENS_PATH, '--', 'all time windows')] if COMPUTE_UNMASKED else []
    base_folders += [(MASKED_GREENS_PATH + f'angle_{angle}/', '-', angle_label(angle)) for angle in TARGET_ANGLES]

    plot_greens(station_pairs=STATION_PAIRS,
                dates=DAYS,
                lowcut=LOWCUT,
                highcut=HIGHCUT,
                plot_name='greens_multiangle' + plot_name,
                plot_folder=PLOT_FOLDER,
                folders= base_folders,
                folder_lightness=([1.0] if COMPUTE_UNMASKED else []) + [1.4, 0.6][:len(TARGET_ANGLES)],
                title_suffix=title_suffix)

    slowness_folders = [(UNMASKED_GREENS_PATH, '--', 'all data')] if COMPUTE_UNMASKED else []
    slowness_folders += [(MASKED_GREENS_PATH + f'angle_{angle}/', '-', angle_label(angle)) for angle in TARGET_ANGLES]


    plot_greens(station_pairs=STATION_PAIRS,
                dates=DAYS,
                lowcut=LOWCUT,
                highcut=HIGHCUT,
                plot_name='greens_multiangle' + plot_name + '_slowness',
                plot_folder=PLOT_FOLDER,
                folders=slowness_folders,
                folder_lightness=([1.0] if COMPUTE_UNMASKED else []) + [1.4, 0.6][:len(TARGET_ANGLES)],
                use_slowness=True,
                title_suffix=title_suffix)


if __name__ == '__main__':
    masks, masked_data = time_windows_main()
    histograms, bin_edges = compute_doa_histograms(masked_data, n_doa_bins=72)
    plot_doa_polar_histograms(histograms, bin_edges, frequencies=FREQUENCIES)
    greens_main(masks)