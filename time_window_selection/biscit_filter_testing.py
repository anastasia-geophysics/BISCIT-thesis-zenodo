## biscit_filter_testing.py

"""
 This code is designed to allow us to test which filter will be best for decomposing and reconstructing the greens function. tests order, freq width.
"""

from biscit_interferometry import load_and_concatenate, one_bit_normalization, greens_function, bandpass_butter
import numpy as np 
import matplotlib.pyplot as plt
from datetime import date, timedelta
from tqdm import tqdm


start           = date(2025, 3,11)
end             = date(2025, 3, 16)
DAYS            = [(start + timedelta(days=i)).strftime('%m.%d') for i in range((end - start).days + 1)]

STATION_A = '1A11'
STATION_B = '1A16'

FREQUENCIES = [f'{f:.3f}' for f in np.arange(0.10, 0.8, 0.02)]
SAMPLE_RATE = 25.0
# update this path for your own machine/environment before running
BASE_PATH = '/home/anastasia/'
OUTPUTS_PATH = BASE_PATH + 'interferometry_exploration/outputs/'
TRACES_PATH    = OUTPUTS_PATH + 'processed_traces/'

LOWCUT = 0.08
HIGHCUT = 0.82

PLOT_FOLDER = 'filter_testing/'
PLOT_NAME = 'bandpass_param_comparison'

HALF_BW_multi = [0.02]
ORDER_multi = [2]

def compare_bandpass_params(
    station_a, station_b, dates,
    orders=ORDER_multi,
    half_bws=HALF_BW_multi,
    traces_filepath= TRACES_PATH,
    lowcut=LOWCUT,
    highcut=HIGHCUT,
    plot_folder= OUTPUTS_PATH + PLOT_FOLDER,
    plot_name=PLOT_NAME
):
    print("will save to:",plot_folder)
    """
    Compares the normal Green's function against decomposed+reconstructed
    versions with varying bandpass filter orders and half-bandwidths.
    """
    date_start, date_end = dates[0], dates[-1]
    pair_name = f'{station_a}_{station_b}'

    # --- Load and normalize traces once ---
    trace_a = load_and_concatenate(station_a, dates, traces_filepath=traces_filepath)
    trace_b = load_and_concatenate(station_b, dates, traces_filepath=traces_filepath)
    trace_a_norm = one_bit_normalization(trace_a)
    trace_b_norm = one_bit_normalization(trace_b)

    # --- Compute the baseline (non-decomposed) Green's function ---
    baseline_stack = []
    for day in dates:
        ta = load_and_concatenate(station_a, [day], traces_filepath=traces_filepath)
        tb = load_and_concatenate(station_b, [day], traces_filepath=traces_filepath)
        ta_norm = one_bit_normalization(ta)
        tb_norm = one_bit_normalization(tb)
        baseline_stack.append(greens_function(ta_norm, tb_norm, n_slices=1053))

    greens_baseline = np.mean(baseline_stack, axis=0)
    greens_baseline_filtered = bandpass_butter(greens_baseline, lowcut, highcut)
    greens_baseline = greens_baseline_filtered / np.max(np.abs(greens_baseline_filtered)) 

    # --- Compute decomposed Green's functions for each param combo ---
    results = {}  # key: (order, half_bw) -> greens array
    total_ops = len(orders) * len(half_bws) * len(FREQUENCIES) * len(dates)

    with tqdm(total=total_ops, unit='freq', desc='Param sweep') as pbar:
        for order in orders:
            for half_bw in half_bws:
                pbar.set_postfix({'order': order, 'half_bw': half_bw})
                greens_stack = []

                for day in dates:
                    pbar.set_postfix({'order':order,'half_bw':half_bw, 'day': day})
                    trace_a = load_and_concatenate(station_a, [day], traces_filepath=traces_filepath)
                    trace_b = load_and_concatenate(station_b, [day], traces_filepath=traces_filepath)
                    trace_a_norm = one_bit_normalization(trace_a)
                    trace_b_norm = one_bit_normalization(trace_b)

                    freq_greens = []
                    for freq in FREQUENCIES:
                        low  = float(freq) - half_bw
                        high = float(freq) + half_bw

                        ta_f = bandpass_butter(trace_a_norm, low, high, order=order)
                        tb_f = bandpass_butter(trace_b_norm, low, high, order=order)

                        freq_greens.append(greens_function(ta_f, tb_f, n_slices =1053 ,normed = False))
                        pbar.update(1)

                    greens_stack.append(np.sum(freq_greens, axis = 0))


                greens_decomp = np.mean(greens_stack, axis = 0 )
                greens_decomp = greens_decomp / np.max(np.abs(greens_decomp))
                results[(order, half_bw)] = greens_decomp

    # --- Build time axis ---
    n = len(greens_baseline)
    sample_rate = 25.0  # e.g. 25.0
    t = np.linspace(-n // 2, n // 2, n) / sample_rate

     # --- Plot ---
    colors = plt.cm.tab10.colors

    fig, ax = plt.subplots(figsize=(10, 5))

    ax.plot(t, greens_baseline,
            color='black', lw=1.5, ls='--',
            label='Baseline (no decomp)', zorder=3)

    for idx, (order, half_bw) in enumerate(results):
        ax.plot(t, results[(order, half_bw)],
                color=colors[idx % len(colors)], lw=1.0, alpha=0.85,
                label=f'order={order}, Δf={half_bw}', zorder=2)

    ax.set_xlim(-20, 20)
    ax.axvline(0, color='gray', lw=0.5, ls=':')
    ax.set_xlabel('Lag (s)', fontsize=10)
    ax.set_ylabel('Amplitude (norm.)', fontsize=10)
    ax.legend(fontsize=8, loc='upper right')

    fig.suptitle(
        f"Bandpass param comparison — {pair_name}\n{date_start} → {date_end}",
        fontsize=11
    )
    plt.tight_layout()

    save_path = f'{plot_folder}bandpass_param_comparison_{pair_name}_{date_start}_{date_end}.png'
    fig.savefig(save_path, dpi=150, bbox_inches='tight')
    print(f"Saved comparison plot to {save_path}")
    plt.close(fig)
    return fig




if __name__ == '__main__':
    compare_bandpass_params(STATION_A, STATION_B, DAYS)

