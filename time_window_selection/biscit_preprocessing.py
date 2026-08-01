"""
 biscit_preprocessing.py

 input: antenna name, an array of station names, an array of dates

 output: preprocessed traces into folder called preprocessed_traces

"""

## import required packages

## makes it run on fewer threads to be nicer on the work stations
import os
os.environ['OMP_NUM_THREADS'] = '4'
os.environ['OPENBLAS_NUM_THREADS'] = '4'
os.environ['MKL_NUM_THREADS'] = '4'

from obspy import read
from obspy import read_inventory
import matplotlib.pyplot as plt
import glob
import numpy as np
import time
from cmcrameri import cm


#########
# Input parameters
#########

STATION_NAMES = ['3A15','3A16','3A10','3A17','3A12','3A18','3A11','3A13','3A19','3A14','3A07']
DATES = ['03.09','03.10','03.11','03.12','03.13']
 
PLOTTING = True
PLOTTING_NICKNAME = 'test'
# update these paths for your own machine/environment before running
OUTPUTS_FILEPATH = '/home/anastasia/interferometry_exploration/outputs/'
LOAD_TRACE_FILEPATH = '/mnt/GeoHeat/DATA_TG_mseed/'

############
# functions
############

def check_traces_exist(station_names, dates, outputs_filepath = OUTPUTS_FILEPATH):
    """
    Checks which (station, date) pairs still need processing.
    Returns filtered lists of stations and dates to process.
    """
    stations_to_process = []
    dates_to_process = []

    for station_name in station_names:
        for date in dates:
            save_filepath = outputs_filepath + f'processed_traces/{station_name}_{date}_trace.npy'
            if os.path.exists(save_filepath):
                print(f"Trace {station_name} {date} exists already, skipping")
            else:
                stations_to_process.append(station_name)
                dates_to_process.append(date)

    print(f"\n{len(stations_to_process)} trace(s) to process, "
          f"{len(station_names) * len(dates) - len(stations_to_process)} already exist\n")

    return stations_to_process, dates_to_process


def load_and_preprocess_trace(station_name, date):
    """
    Loads a single mseed trace and its inventory, removes the instrument
    response, filters, and decimates. Returns the processed ObsPy trace.
    """
    matches = glob.glob(
        '/mnt/GeoHeat/DATA_TG_mseed/' + station_name +
        '/DPZ.D/TG.' + station_name +
        '.SW.DPZ.D.2025.' + date + '.00.00.00.*.miniseed'
    )

    if not matches:
        raise FileNotFoundError(f"No miniseed file found for station {station_name} on date {date}")

    filename_station = matches[0]
    invname_station = '/mnt/GeoHeat/stationxml/resp/TG.' + station_name + '.xml'

    st = read(filename_station)
    inv = read_inventory(invname_station)

    print(st)
    print(st[0].stats)

    tr = st[0].copy()
    tr.detrend('linear')
    tr.detrend('demean')
    tr.remove_response(inventory=inv, output="VEL", water_level=20)
    tr.filter('bandpass', freqmin=0.1, freqmax=10, zerophase=True)
    tr.decimate(factor=10, no_filter=True)

    return tr


def convert_mseed_to_numpy(stations_to_process, dates_to_process, outputs_filepath):
    """
    Runs the trace conversion from mseed to npy for all
    (station, date) pairs that still need processing.
    """
    total_iterations = len(stations_to_process)
    start_time = time.time()

    for iteration, (station_name, date) in enumerate(zip(stations_to_process, dates_to_process), start=1):

        # --- Progress & time estimate ---
        elapsed = time.time() - start_time
        avg_time = elapsed / iteration if iteration > 1 else 0
        remaining = avg_time * (total_iterations - iteration)
        mins, secs = divmod(int(remaining), 60)

        print(f"[{iteration}/{total_iterations}] "
              f"Station {station_name} | Date {date} | "
              f"Elapsed: {elapsed:.1f}s | "
              f"Est. remaining: {mins}m {secs}s")
        # ---------------------------------

        tr = load_and_preprocess_trace(station_name, date)

        save_filepath = outputs_filepath + f'processed_traces/{station_name}_{date}_trace.npy'
        np.save(save_filepath, tr.data)
        print(f"Trace saved to {save_filepath}")


def fourier_transform(trace, sample_rate=25):
    """
    Returns the power spectrum and frequency values for a trace.
    """
    n = len(trace)
    fft_vals = np.fft.rfft(trace)
    freqs = np.fft.rfftfreq(n, d=1/sample_rate)
    power = np.abs(fft_vals) ** 2

    return power, freqs


def plot_spectra(station_names, dates, outputs_filepath, plotting_nickname = 'test',highcut= 2):
    """
    Plots the power spectra for each station.
    If more than 2 dates are provided, plots the average spectrum across all dates.
    Each station gets its own subplot within a single figure.
    """
    n_stations = len(station_names)
    fig, axes = plt.subplots(n_stations, 1, figsize=(10, 4 * n_stations), sharex=True)

    # ensure axes is always iterable even for a single station
    if n_stations == 1:
        axes = [axes]

    for ax, station_name in zip(axes, station_names):

        power, freqs = None, None # initialise to avoid UnboundLocalError
        n = len(dates)
        cmap = cm.batlow
        colors = [cmap(v) for v in np.linspace(0.9, 0.3, n)]


        for color, date in zip(colors, dates):
            filepath = outputs_filepath + f'processed_traces/{station_name}_{date}_trace.npy'
            if not os.path.exists(filepath):
                print(f"Trace {station_name} {date} not found, skipping")
                continue

            trace = np.load(filepath)
            power, freqs = fourier_transform(trace)
            ax.plot(freqs, power, color=color, alpha=0.7, label=date)

            # set axis limits if we got any data
            if freqs is not None and power is not None:
                mask = (freqs >= 0) & (freqs <= highcut)
                ax.set_ylim(0, max(power[mask]))
                ax.set_xlim(0, highcut)

                ax.set_title(f'Station {station_name}')
                ax.set_ylabel('Power')
                ax.set_xlim(0,highcut)
                ax.legend(loc='upper left')
                ax.grid(True, which='both', alpha=0.3)
                print(f"Finished plotting {station_name}")

    axes[-1].set_xlabel('Frequency (Hz)')
    fig.suptitle('Noise Power Spectra', fontsize=14)
    plt.tight_layout()
    plot_file = outputs_filepath+f'figures/frequency_spectra_{plotting_nickname}.jpg'
    plt.savefig(plot_file,dpi=300)
    plt.show()
    print(f" Plot saved to {plot_file}")

    return fig

##########
#  main  #
##########

def preprocessing_main(station_names, dates, plotting=False, output_filepath = OUTPUTS_FILEPATH, plotting_nickname = PLOTTING_NICKNAME):
    print("-" * 50)
    print("Preprocessing script starting!")
    print("-" * 50)

    stations_to_process, dates_to_process = check_traces_exist(station_names, dates)

    print("Starting conversion")
    convert_mseed_to_numpy(stations_to_process, dates_to_process, OUTPUTS_FILEPATH)
    print(f"Done converting {len(stations_to_process)} trace(s)")

    if plotting:
        print("Beginning plotting")
        fig = plot_spectra(station_names, dates, output_filepath, plotting_nickname)
    else:
        print("No plotting chosen")
     
    print("-" * 50)
    print("Preprocessing script completed")
    print("-" * 50)

if __name__ == '__main__':
    preprocessing_main(STATION_NAMES, DATES, PLOTTING, OUTPUTS_FILEPATH, PLOTTING_NICKNAME)
