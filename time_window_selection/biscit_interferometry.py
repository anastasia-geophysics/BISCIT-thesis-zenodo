"""
    biscit_interferometry

    input: reads in station pairs from numpy converted traces from biscit_preprocessing.py

    output: saves greens functions 

"""

## makes it run on fewer threads to be nicer on the work stations
from locale import normalize
import os
os.environ['OMP_NUM_THREADS'] = '4'
os.environ['OPENBLAS_NUM_THREADS'] = '4'
os.environ['MKL_NUM_THREADS'] = '4'

## import packages
import matplotlib.pyplot as plt
import numpy as np
import time
import pandas as pd
from scipy import signal
from biscit_preprocessing import OUTPUTS_FILEPATH, preprocessing_main
from cmcrameri import cm
import matplotlib.colors as mc
import colorsys
from datetime import date, datetime, timedelta

#######
#  input
#######

  ## STATION_PAIRS format is ( '1AXX','1AXX','nickname')
STATION_PAIRS = [('1A11','1A18'),
			    	('1A09','1A18')]

   
#DATES = ['03.09','03.10','03.11','03.12','03.13','03.14','03.15','03.16','03.17','03.18','03.19']
#DATES = ['03.09','03.10']
start           = date(2025, 3, 11)
end             = date(2025, 3, 20)
DATES            = [(start + timedelta(days=i)).strftime('%m.%d') for i in range((end - start).days + 1)]
## define filters for plotting
LOWCUT = 0.08 #Hz
HIGHCUT = 1.02 #Hz

RUN_NAME = 'tg1a_1080_test'

N_WINDOWS = 2160

# update these paths for your own machine/environment before running
OUTPUTS_FILEPATH = '/home/anastasia/interferometry_exploration/outputs/'
COORDS_FILEPATH = '/home/anastasia/interferometry_exploration/outputs/coordinates/' ## this should point to a csv file with station name, lat , long

NORMALIZE_GREENS_PLOT = False

##########
# functions
#########

def load_and_concatenate(station, dates, traces_filepath = f'{OUTPUTS_FILEPATH}processed_traces/'):
    """
    Loads and concatenates traces across multiple days for a given station.
    Files are expected to be named: {station}_{date}_trace.npy
    """
    traces = []

    for date in dates:
        filepath = traces_filepath+f'{station}_{date}_trace.npy'
        traces.append(np.load(filepath))

    return np.concatenate(traces)

def measure_station_distance(station_a: str, station_b: str, csv_path: str):
    """
    Calculate the distance (m) and angle (degrees from E/W axis) between two stations.
 
    Parameters
    ----------
    station_a : str
        Name of the first station (must match first column of CSV).
    station_b : str
        Name of the second station (must match first column of CSV).
    csv_path : str
        Path to the CSV file with columns: station_name, lat, lon.
 
    Returns
    -------
    distance_m : float
        Great-circle distance between the two stations in metres.
    angle_deg : float
        Directional bearing from A to B, in degrees, range [-180, 180].
        0°   = B is due East of A
        +90° = B is due North of A
        -90° = B is due South of A
        ±180° = B is due West of A
        Swapping station_a and station_b flips the result by 180°.
    """
    df = pd.read_csv(csv_path, header=1)    ## change if needed 
    df.columns = ["station_name", "lat", "lon"]
 
    row_a = df[df["station_name"] == station_a]
    row_b = df[df["station_name"] == station_b]
 
    if row_a.empty:
        raise ValueError(f"Station '{station_a}' not found in CSV.")
    if row_b.empty:
        raise ValueError(f"Station '{station_b}' not found in CSV.")
 
    lat_a = np.radians(row_a["lat"].values[0])
    lon_a = np.radians(row_a["lon"].values[0])
    lat_b = np.radians(row_b["lat"].values[0])
    lon_b = np.radians(row_b["lon"].values[0])
 
    # --- Haversine distance ---
    R = 6_371_000  # Earth radius in metres
    dlat = lat_b - lat_a
    dlon = lon_b - lon_a
    a = np.sin(dlat / 2) ** 2 + np.cos(lat_a) * np.cos(lat_b) * np.sin(dlon / 2) ** 2
    distance_m = 2 * R * np.arcsin(np.sqrt(a))
 
    # --- Angle w.r.t. E/W axis ---
    # Project onto a local flat plane using the mean latitude for the lon axis.
    # dy = North/South component, dx = East/West component.
    mean_lat = (lat_a + lat_b) / 2
    dy = R * (lat_b - lat_a)                          # metres northward
    dx = R * np.cos(mean_lat) * (lon_b - lon_a)       # metres eastward
 
    # atan2(dy, dx) gives the directional bearing from A to B, in [-180, +180],
    # measured from East. Swapping A and B flips this by 180 degrees.
    angle_rad = np.arctan2(dy, dx)
    angle_deg = np.degrees(angle_rad)

    return distance_m, round(angle_deg,1)
 

def one_bit_normalization(trace, threshold = None):
    """
        applies one bit normalization 
    """
    if threshold is None:
        # default: use a fraction of the RMS as threshold
        threshold = 0.1 * np.std(trace)
    
    one_bit = np.sign(trace)
    one_bit[np.abs(trace) < threshold] = 0  # kill small values
    
    return one_bit

def greens_function(trace_a, trace_b, n_slices, stack_number=None, normed=True, return_slices=False):
    """
    Estimate the Green's function between two traces via stacked cross-correlation.

    Splits trace_a and trace_b into n_slices equal-length windows, computes the
    full cross-correlation of each window pair, and sums them into a single
    stacked result. Stacking suppresses incoherent noise while reinforcing the
    coherent signal shared between the two traces.

    Parameters
    ----------
    trace_a, trace_b : array_like
        Input traces of equal length.
    n_slices : int
        Number of equal-length windows to split each trace into before
        cross-correlating and stacking.
    stack_number : int, optional
        Alias for n_slices, kept for backward-compatible calls. Overrides
        n_slices if provided.
    normed : bool
        If return_slices=True, whether to peak-normalise each slice's
        correlation to its own max absolute value.
    return_slices : bool
        If True, also return the individual (un-stacked) per-slice
        cross-correlations.

    Returns
    -------
    stacked_causal : ndarray
        Sum (not average) of the per-slice cross-correlations, length
        2*slice_size - 1, covering both causal and acausal lags.
    slices_array : ndarray, optional
        Only returned if return_slices=True. Shape (n_slices, 2*slice_size-1).
    """
    # stack_number is an alias for n_slices kept for backward-compatible calls
    if stack_number is not None:
        n_slices = stack_number

    # split both traces into n_slices equal windows, dropping any leftover samples
    slice_size = len(trace_a) // n_slices
    trace_a = trace_a[:slice_size * n_slices]
    trace_b = trace_b[:slice_size * n_slices]

    # accumulator for the summed (not averaged) cross-correlation across all windows
    stacked_causal = np.zeros(2 * slice_size - 1)
    slices = [] if return_slices else None

    start_time = time.time()
    for i in range(n_slices):
        slice_start = i * slice_size
        slice_end   = slice_start + slice_size

        slice_a = trace_a[slice_start:slice_end]
        slice_b = trace_b[slice_start:slice_end]

        # full cross-correlation of this window (all lags, causal + acausal)
        xcorr = np.correlate(slice_a, slice_b, mode='full')
        stacked_causal += xcorr

        if return_slices:
            slices.append(xcorr.copy())

        # timing bookkeeping for the (currently disabled) progress print below
        elapsed   = time.time() - start_time
        time_per  = elapsed / (i + 1)
        remaining = time_per * (n_slices - (i + 1))
        #if slice_size > 5000:
            #print(f"  Slice {i+1:>4}/{n_slices} | Elapsed: {elapsed:5.1f}s | Remaining: {remaining:5.1f}s | Per slice: {time_per*1000:.1f}ms")

    total = time.time() - start_time

    if return_slices:
        slices_array = np.array(slices)
        if normed:
            # peak-normalize each slice's correlation to its own max abs value
            row_max = np.abs(slices_array).max(axis=1, keepdims=True)
            row_max[row_max == 0] = 1  # avoid divide-by-zero on all-silent slices
            slices_array = slices_array / row_max
        return stacked_causal, slices_array

    return stacked_causal

def bandpass_butter(data, lowcut, highcut, sample_rate=25, order=4):
    """
    Apply a zero-phase Butterworth bandpass filter to data.

    Parameters
    ----------
    data : array_like
        Input signal to filter.
    lowcut, highcut : float
        Lower and upper cutoff frequencies (Hz).
    sample_rate : float
        Sampling rate of data (Hz).
    order : int
        Filter order.

    Returns
    -------
    ndarray
        Filtered signal, same length as data.
    """
    nyq = sample_rate / 2
    b, a = signal.butter(order, [lowcut/nyq, highcut/nyq], btype='band')
    return signal.filtfilt(b, a, data)  # filtfilt = zero phase distortion

def adjust_lightness(color, factor):
    """factor > 1 lightens, factor < 1 darkens"""
    c = colorsys.rgb_to_hls(*mc.to_rgb(color))
    return colorsys.hls_to_rgb(c[0], max(0, min(1, factor * c[1])), c[2])

def plot_greens(station_pairs=STATION_PAIRS, dates=DATES, sample_rate=25,
                plot_name=None, lowcut=0.1, highcut=10,
                folders=[(f'{OUTPUTS_FILEPATH}greens_functions/', '-', '')],
                plot_folder='', use_slowness=False, display_distance=True,
                display_angle=True,
                folder_lightness=None,
                coords_filepath=f'{OUTPUTS_FILEPATH}coordinates/all_nodes_lat_long_coords.csv',
                normed = True, title_suffix=''):
    """
    Reads in the list of station pairs, loops over them to plot them all on the same axes,
    with the legend being the pair name nickname or else just the names of the station pairs
    if no nickname.

    Parameters
    ----------
    folders : list of tuples (folder_path, linestyle, label_suffix)
        Each tuple defines a set of greens functions to plot. The folder_path is the directory
        containing the greens function files, linestyle is the matplotlib linestyle string,
        and label_suffix is appended to the legend label (use '' for no suffix).
        e.g. [(original_path, '--', 'original'), (optimized_path, '-', 'optimized')]
    folder_lightness : list of floats, optional
        Per-folder lightness factors applied to the base color for each station pair.
        Values > 1 lighten, values < 1 darken. e.g. [1.0, 1.4, 0.6] keeps unmasked
        the same, makes 0° lighter, and 90° darker. If None, all folders use the same color.
    use_slowness : bool
        If True, plots slowness (s/m) on the x-axis instead of lag (s), and optionally
        displays distance and azimuth angle in the legend.
    display_distance : bool
        If use_slowness=True, whether to display the inter-station distance in the legend.
    display_angle : bool
        If use_slowness=True, whether to display the azimuth angle in the legend.
    coords_filepath : str
        Path to the coordinates CSV file. Only used when use_slowness=True.
    """
    plt.figure(figsize=(12, 4))

    cmap = cm.roma
    n = len(station_pairs)
    cmap_values = list(np.linspace(0.9, 0.3, n))

    lags = None

    for pair_idx, pair in enumerate(station_pairs):
        date_start, date_end = dates[0], dates[-1]
        station_a, station_b = pair[0], pair[1]
        pair_name = f'{station_a}_{station_b}_{pair[2]}' if len(pair) == 3 else f'{station_a}_{station_b}'

        if use_slowness:
            station_distance, station_angle = measure_station_distance(station_a, station_b, coords_filepath)
            station_distance_km = round(station_distance / 1000, 2)
            plot_label = pair_name
            if display_distance:
                plot_label += f' {station_distance_km} km'
            if display_angle:
                plot_label += f' {station_angle}°'
        else:
            plot_label = pair_name

        base_color = cmap(cmap_values[pair_idx])

        for i, (folder, linestyle, label_suffix) in enumerate(folders):
            greens_file_path = f'{folder}greens_{pair_name}_{date_start}_{date_end}.npy'
            greens = np.load(greens_file_path)

            if lags is None:
                slice_size = (len(greens) + 1) // 2
                lags = np.arange(-(slice_size - 1), slice_size) / sample_rate

            x = lags / station_distance if use_slowness else lags

            greens_filtered = bandpass_butter(greens, lowcut=lowcut, highcut=highcut)

            if normed == True:
                greens_filtered /= max(greens_filtered)

            full_label = f'{plot_label} {label_suffix}'.strip()

            if folder_lightness is not None and i < len(folder_lightness):
                line_color = adjust_lightness(base_color, folder_lightness[i])
            else:
                line_color = base_color

            plt.plot(x, greens_filtered, label=full_label, color=line_color, linestyle=linestyle)

    plt.axvline(0, color='k', linewidth=0.5, linestyle='--')
    plt.xlabel('Slowness (s/m)' if use_slowness else 'Lag (s)')
    plt.ylabel('Amplitude')
    plt.title(f'Greens functions for {len(dates)} days of data filtered from {lowcut} to {highcut}Hz{title_suffix}')
    plt.legend(loc='upper left', bbox_to_anchor=(1, 1))
    plt.xlim((-20 / 10000, 20 / 10000) if use_slowness else (-20, 20))
    plt.tight_layout()

    if plot_name is not None:
        figure_filepath = f'{OUTPUTS_FILEPATH}greens_functions/figures/{plot_folder}{plot_name}.jpg'
        os.makedirs(os.path.dirname(figure_filepath), exist_ok=True)
        plt.savefig(figure_filepath, dpi=300, bbox_inches='tight')
        print(f'Plots saved to {figure_filepath}')
    return None

def check_and_preprocess(stations, dates, outputs_filepath = f'{OUTPUTS_FILEPATH}processed_traces/'):
    """
    Check for missing processed traces, prompt user to preprocess if needed.
    """
    missing = []
    for station in stations:
        for date in dates:
            path = f'{outputs_filepath}{station}_{date}_trace.npy'
            if not os.path.exists(path):
                print(f"Missing file {path}")
                missing.append((station, date))

    if not missing:
        return  # all good, continue

    print(f"\n{len(missing)} processed trace file(s) not found at {outputs_filepath}")
    for station, date in missing:  # show a few examples
        print(f"  {station} {date}")

    response = input("\nRun preprocessing now? [y/n]: ").strip().lower()
    if response == 'y':
        preprocessing_main(stations, dates)  # your existing preprocessing function
    else:
        print("Skipping preprocessing — missing traces may cause errors.")

def plot_xcorr_slices(slices_array, sample_rate=25.0, pair_name="", cmap=cm.bam, lowcut = None, highcut = None):
    """
    slices_array : (n_slices, 2*slice_size-1)
    sample_rate  : samples per second, used to convert lag axis to seconds
    """
    n_slices, _ = slices_array.shape
    slice_size = (slices_array.shape[1]+1 ) // 2 
    lags = np.arange(-(slice_size - 1), slice_size) / sample_rate

    ## filter if desired 
    if lowcut is not None and highcut is not None:
        slices_array = np.array([bandpass_butter(row, lowcut, highcut, sample_rate) 
                                 for row in slices_array])

    fig, axes = plt.subplots(1, 2, figsize=(14, 7), gridspec_kw={"width_ratios": [3, 1]})

    # --- left: 2D image (time slice vs lag) ---
    ax = axes[0]
    vmax = np.percentile(np.abs(slices_array), 98)  # robust colour scale
    im = ax.imshow(
        slices_array,
        aspect="auto",
        cmap=cmap,
        vmin=-vmax, vmax=vmax,
        extent=[lags[0], lags[-1], n_slices, 0],  # [left, right, bottom, top]
        interpolation="nearest",
    )
    ax.set_xlabel("Lag (s)")
    ax.set_ylabel("Slice index (← time)")
    ax.set_title(f"Cross-correlation slices — {pair_name}")
    ax.axvline(0, color="k", lw=0.5, ls="--")
    plt.colorbar(im, ax=ax, label="Normalised amplitude")

    # --- right: stacked sum for reference ---
    stacked = slices_array.sum(axis=0)
    stacked /= np.abs(stacked).max()
    axes[1].plot(stacked, lags, color="steelblue", lw=1)
    axes[1].axhline(0, color="k", lw=0.5, ls="--")
    axes[1].set_xlabel("Amplitude")
    axes[1].set_title("Stack")
    axes[1].set_ylim(lags[-1], lags[0])  # match image orientation
    axes[1].yaxis.tick_right()

    plt.tight_layout()
    return fig

########
#  main
########

def main(outputs_filepath = OUTPUTS_FILEPATH):
    """
    Run the full Green's function workflow for all configured station pairs.

    Checks that processed traces exist for every station/date (prompting to
    preprocess if not), then loops over STATION_PAIRS computing and saving
    plots to {outputs_filepath}plotting_greens/{RUN_NAME}/.
    """
    dates = DATES
    date_start, date_end = dates[0], dates[-1]

    save_dir = f'{outputs_filepath}plotting_greens/{RUN_NAME}/'
    os.makedirs(save_dir, exist_ok=True)

    all_stations = list({s for pair in STATION_PAIRS for s in pair[:2]})
    check_and_preprocess(all_stations, dates)

    print("-" * 50)
    print(f" Beginning Green's main script — saving to {save_dir}")
    print("-" * 50)

    for pair in STATION_PAIRS:
        station_a, station_b = pair[0], pair[1]
        pair_name = f'{station_a}_{station_b}_{pair[2]}' if len(pair) == 3 else f'{station_a}_{station_b}'

        print(f"Loading traces from {station_a} and {station_b}")
        trace_a = load_and_concatenate(station_a, dates)
        trace_b = load_and_concatenate(station_b, dates)
        print("Traces loaded")

        trace_a_processed = one_bit_normalization(trace_a)
        trace_b_processed = one_bit_normalization(trace_b)

        print("Computing greens functions")
        greens = greens_function(trace_a_processed, trace_b_processed, n_slices=N_WINDOWS * len(dates))

        greens_bandpassed = bandpass_butter(greens, 0.1,1.0)

        save_path = f'{save_dir}greens_{pair_name}_{date_start}_{date_end}.npy'
        np.save(save_path, greens_bandpassed)
        print(f"Green's function saved to {save_path}")

    return None

## execute main   
if __name__ == '__main__':
    main()
