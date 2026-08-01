#!/usr/bin/env python3
import os
from scipy.signal import butter, filtfilt, correlate
import matplotlib.pyplot as plt
import numpy as np
def butter_bandpass(lowcut, highcut, fs, order=5):
    nyq = 0.5 * fs
    low = lowcut / nyq
    high = highcut / nyq
    b, a = butter(order, [low, high], btype='band')
    return b, a
def butter_bandpass_filter(data, lowcut, highcut, fs, order=2):
    b, a = butter_bandpass(lowcut, highcut, fs, order=order)
    y = filtfilt(b, a, data)
    return y


def compute_cc(sx, f1, f2, lowcut=2, highcut=15):
    dt = 0.01
    fs = 1.0/dt
    cc = correlate(f1, f2, 'full', 'fft')
    cc = np.roll(cc, f1.size-1)
    nt = cc.size
    ts = np.linspace(-nt/2*dt, nt/2*dt, nt)
    cc = np.concatenate( (cc[nt//2:], cc[:nt//2]) )
    cc = butter_bandpass_filter(cc, lowcut, highcut, fs, 2)
    cc *= (1.0/9000/len(sx) ) #1.0/np.max(cc)
    return ts, cc


def plot_cc(sx, sz, f1, f2, fignm, lowcut=2, highcut=15, vel=3000, half_offset=6000, tmax=None, angle_deg=0, center=(0.0, 0.0)):
    ts, cc = compute_cc(sx, f1, f2, lowcut=lowcut, highcut=highcut)
    ###
    fig, (ax0, ax1) = plt.subplots(2, 1, figsize=(5, 6.2), gridspec_kw={'height_ratios': [5, 1]} )
    #
    #Fresnel zone, built in the receiver-pair's local frame (local x-axis
    #along the receiver-receiver line), then rotated by angle_deg so it
    #still lines up when receivers aren't aligned with the global x-axis.
    #zs  = np.linspace(-15000, 15000, 100)
    #xs1 = zs*zs*0.0003+ 2500
    #xs2 = -xs1
    c, l = (3.9*vel), half_offset
    x    = np.linspace(-30000, -half_offset, 20)
    tmp1 = 16*x*x*l*l + c**4 + 8*x*l*c*c
    tmp2 = tmp1/4/c/c-(x+l)*(x+l)
    z    = np.sqrt(tmp2)
    theta = np.deg2rad(angle_deg)
    cos_t, sin_t = np.cos(theta), np.sin(theta)
    def rot(xl, zl):
        return xl*cos_t - zl*sin_t, xl*sin_t + zl*cos_t
    ###
    cx, cz = center

    def rot_shift(xl, zl):
        xr, zr = rot(xl, zl)
        return xr + cx, zr + cz

    ax0.plot(sx, sz, '.', color='k', alpha= 0.5, markersize= 1)
    for ax in [ax0]:
        ax.plot(*rot_shift(x, z),   '--', color='w', linewidth= 2)
        ax.plot(*rot_shift(x, -z),  '--', color='w', linewidth= 2)
        ax.plot(*rot_shift(-x, z),  '--', color='w', linewidth= 2)
        ax.plot(*rot_shift(-x, -z), '--', color='w', linewidth= 2)
    rx, rz = rot_shift(np.array([-half_offset, half_offset]), np.array([0.0, 0.0]))
    ax0.plot(rx, rz, '^', color='C3', markersize= 8)
    ax0.set_xlim([-30000, 30000])
    ax0.set_ylim([-30000, 30000])
    ax0.set_aspect('equal')
    ax0.set_xlabel('X (m)')
    ax0.set_ylabel('Y (m)')
    ax0.xaxis.tick_top()
    ax0.xaxis.set_label_position('top')
    #ax0.text(-28000, 26000, r'$V$ = 3000m/s', fontsize= 16, color='C3')
    #
    #
    #ax1.plot()
    #ax1.set_yticks([])
    #ax1.set_ylim([-1, 1])
    ax1.plot(ts, cc, color='k', linewidth= 0.6)
    if tmax is None:
        tmax = 1.2 * (2*half_offset/vel)
    ax1.set_xlim([-tmax, tmax])
    ax1.set_xlabel('Time (s)')
    #
    plt.tight_layout()
    plt.savefig(fignm, bbox_inches = 'tight', pad_inches = 0)
    plt.close(fig)
    return fignm


def run(folder, appendx, lowcut=2, highcut=15, vel=3000, half_offset=6000, tmax=None, angle_deg=0, center=(0.0, 0.0)):
    fnm1 =            '%s/f1_%s.bin' % (folder, appendx)
    fnm2 =            '%s/f2_%s.bin' % (folder, appendx)
    fnm3 =            '%s/sx_%s.bin' % (folder, appendx)
    fnm4 =            '%s/sz_%s.bin' % (folder, appendx)
    plots_dir = '%s/plots' % folder
    os.makedirs(plots_dir, exist_ok=True)
    fignm = '%s/fig_cc_noise_%s.png' % (plots_dir, appendx)
    print(fignm)
    f1 = np.fromfile(fnm1, dtype='float32')
    f2 = np.fromfile(fnm2, dtype='float32')
    sx = np.fromfile(fnm3, dtype='float32')
    sz = np.fromfile(fnm4, dtype='float32')
    return plot_cc(sx, sz, f1, f2, fignm, lowcut=lowcut, highcut=highcut, vel=vel, half_offset=half_offset, tmax=tmax, angle_deg=angle_deg, center=center)


def run_composite(folder, components, out_appendx, lowcut=2, highcut=15, vel=3000, half_offset=6000, tmax=None, angle_deg=0, center=(0.0, 0.0)):
    plots_dir = '%s/plots' % folder
    os.makedirs(plots_dir, exist_ok=True)
    fignm = '%s/fig_cc_noise_%s.png' % (plots_dir, out_appendx)
    print(fignm)
    f1 = f2 = None
    sx_list, sz_list = [], []
    for comp in components:
        c_f1 = np.fromfile('%s/f1_%s.bin' % (folder, comp), dtype='float32')
        c_f2 = np.fromfile('%s/f2_%s.bin' % (folder, comp), dtype='float32')
        sx_list.append(np.fromfile('%s/sx_%s.bin' % (folder, comp), dtype='float32'))
        sz_list.append(np.fromfile('%s/sz_%s.bin' % (folder, comp), dtype='float32'))
        f1 = c_f1 if f1 is None else f1 + c_f1
        f2 = c_f2 if f2 is None else f2 + c_f2
    sx = np.concatenate(sx_list)
    sz = np.concatenate(sz_list)
    return plot_cc(sx, sz, f1, f2, fignm, lowcut=lowcut, highcut=highcut, vel=vel, half_offset=half_offset, tmax=tmax, angle_deg=angle_deg, center=center)


def plot_cc_stack(traces, labels, fignm, tmax=10, vel=2000, half_offset=2500):
    n = len(traces)
    fig, axes = plt.subplots(n, 1, figsize=(6, 1.4*n), sharex=True)
    axes = np.atleast_1d(axes)
    fig.suptitle('Cross correlated Green\'s Functions from Synthetic Data')
    ymax = max(np.max(np.abs(cc)) for _, cc in traces)
    for ax, (ts, cc), label in zip(axes, traces, labels):
        ax.plot(ts, cc, color='k', linewidth=0.6)
        ax.set_xlim([-tmax, tmax])
        ax.set_ylim([-ymax, ymax])
        ax.set_yticks([])
        ax.set_ylabel(label, rotation=0, ha='right', va='center', fontsize=9)
    axes[-1].set_xlabel('Time (s)')
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(fignm, bbox_inches='tight', pad_inches=0)
    plt.close(fig)
    return fignm


def combine_pngs(fignms, labels, out_path, ncols=5):
    nrows = int(np.ceil(len(fignms) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(3*ncols, 3.5*nrows))
    axes = np.atleast_1d(axes).ravel()
    for ax, fignm, label in zip(axes, fignms, labels):
        img = plt.imread(fignm)
        ax.imshow(img)
        ax.set_title(label, fontsize=9)
        ax.axis('off')
    for ax in axes[len(fignms):]:
        ax.axis('off')
    plt.tight_layout()
    plt.savefig(out_path, bbox_inches='tight', pad_inches=0)
    plt.close(fig)


if __name__ == "__main__":
    folder = 'waveform_circle_eqs'
    for appendx in ['all', '03'] :
        run(folder, appendx)
    ####
    #folder = 'waveform_rect_eqs'
    #for appendx in ['all'] :
    #    run(folder, appendx)
    ####
    folder = 'b3am_circle_eqs'
    appendx_list = ['all'] + ['%02d' % i for i in range(3, 19)]
    fignms = []
    for appendx in appendx_list:
        fignm = run(folder, appendx, lowcut=0.1, highcut=1, vel=2000, half_offset=2500, tmax=6)
        fignms.append(fignm)
    combine_pngs(fignms, appendx_list, '%s/plots/fig_cc_noise_combined.png' % folder)
    ####
    folder = 'ricker_circle_eqs'
    appendx_list = ['all'] + ['%02d' % i for i in range(3, 19)]
    fignms = []
    for appendx in appendx_list:
        fignm = run(folder, appendx, lowcut=0.1, highcut=1, vel=2000, half_offset=2500, tmax=6)
        fignms.append(fignm)
    combine_pngs(fignms, appendx_list, '%s/plots/fig_cc_noise_combined.png' % folder)
    ####
    folder = 'gaussian_circle_eqs'
    appendx_list = ['all'] + ['%02d' % i for i in range(3, 19)]
    fignms = []
    for appendx in appendx_list:
        fignm = run(folder, appendx, lowcut=0.1, highcut=1, vel=2000, half_offset=2500, tmax=6)
        fignms.append(fignm)
    combine_pngs(fignms, appendx_list, '%s/plots/fig_cc_noise_combined.png' % folder)
    ####
    folder = 'composite_circle_eqs'
    run_composite(folder, ['base'], 'base_only',
                  lowcut=0.1, highcut=1, vel=2000, half_offset=2500, tmax=6, angle_deg=90)
    run_composite(folder, ['base', 'endfireUp', 'endfireDown', 'perpLeft'], 'full_composite',
                  lowcut=0.1, highcut=1, vel=2000, half_offset=2500, tmax=6, angle_deg=90)
    run_composite(folder, ['base', 'leftHalf'], 'left_half_composite',
                  lowcut=0.1, highcut=1, vel=2000, half_offset=2500, tmax=6, angle_deg=90)
    run_composite(folder, ['base', 'bottomHalf'], 'bottom_half_composite',
                  lowcut=0.1, highcut=1, vel=2000, half_offset=2500, tmax=6, angle_deg=90)
    run_composite(folder, ['base', 'segLeft', 'segTop', 'segBottom'], 'left_strongest_composite',
                  lowcut=0.1, highcut=1, vel=2000, half_offset=2500, tmax=6, angle_deg=90)
    ####
    folder = 'west_stronger_sweep'
    # receivers at (0,-2500)/(0,2500), same geometry as composite_circle_eqs
    # west wedge density multiplier vs. the 5 src/deg baseline, linear 1x-6x
    west_steps = ['step%02d' % i for i in range(6)]
    west_multipliers = [i + 1 for i in range(6)]
    fignms, labels, traces = [], [], []
    for step, mult in zip(west_steps, west_multipliers):
        components = ['base'] if step == 'step00' else ['base', 'west_%s' % step]
        fignm = run_composite(folder, components, step,
                               lowcut=0.1, highcut=1, vel=2000, half_offset=2500, tmax=6, angle_deg=90)
        fignms.append(fignm)
        labels.append('west %dx' % mult)
        f1 = f2 = None
        sx_list = []
        for comp in components:
            c_f1 = np.fromfile('%s/f1_%s.bin' % (folder, comp), dtype='float32')
            c_f2 = np.fromfile('%s/f2_%s.bin' % (folder, comp), dtype='float32')
            sx_list.append(np.fromfile('%s/sx_%s.bin' % (folder, comp), dtype='float32'))
            f1 = c_f1 if f1 is None else f1 + c_f1
            f2 = c_f2 if f2 is None else f2 + c_f2
        sx = np.concatenate(sx_list)
        traces.append(compute_cc(sx, f1, f2, lowcut=0.1, highcut=1))
    combine_pngs(fignms, labels, '%s/plots/fig_cc_noise_combined.png' % folder)
    plot_cc_stack(traces, labels, '%s/plots/fig_cc_noise_stack.png' % folder,
                  tmax=10, vel=2000, half_offset=2500)
    ####
    folder = 'south_west_sweep'
    # receivers at (0,-2500)/(0,2500), same geometry as west_stronger_sweep,
    # but north (90 deg) and south (270 deg) wedges are fixed at 3x baseline
    # throughout, while the west wedge (180 deg) density multiplier is
    # swept in factor-of-2 steps: 1x, 2x, 4x, 6x, 8x, 10x.
    west_steps = ['step%02d' % i for i in range(6)]
    west_multipliers = [1, 2, 4, 6, 8, 10]
    fignms, labels, traces = [], [], []
    for step, mult in zip(west_steps, west_multipliers):
        base_components = ['base', 'north_fixed', 'south_fixed']
        components = base_components if step == 'step00' else base_components + ['west_%s' % step]
        fignm = run_composite(folder, components, step,
                               lowcut=0.1, highcut=1, vel=2000, half_offset=2500, tmax=6, angle_deg=90)
        fignms.append(fignm)
        labels.append('north/south 3x, west %dx' % mult)
        f1 = f2 = None
        sx_list = []
        for comp in components:
            c_f1 = np.fromfile('%s/f1_%s.bin' % (folder, comp), dtype='float32')
            c_f2 = np.fromfile('%s/f2_%s.bin' % (folder, comp), dtype='float32')
            sx_list.append(np.fromfile('%s/sx_%s.bin' % (folder, comp), dtype='float32'))
            f1 = c_f1 if f1 is None else f1 + c_f1
            f2 = c_f2 if f2 is None else f2 + c_f2
        sx = np.concatenate(sx_list)
        traces.append(compute_cc(sx, f1, f2, lowcut=0.1, highcut=1))
    combine_pngs(fignms, labels, '%s/plots/fig_cc_noise_combined.png' % folder)
    plot_cc_stack(traces, labels, '%s/plots/fig_cc_noise_stack.png' % folder,
                  tmax=10, vel=2000, half_offset=2500)
    ####
    folder = 'south3x_west_sweep'
    # receivers at (0,-2500)/(0,2500), same geometry as south_west_sweep,
    # but south (270 deg) is fixed at 4x baseline and north (90 deg) is
    # fixed at 2x baseline (1x more than background), while the west wedge
    # (180 deg) density multiplier is swept in factor-of-2 steps: 1x, 2x,
    # 4x, 6x, 8x, 10x.
    west_steps = ['step%02d' % i for i in range(6)]
    west_multipliers = [1, 2, 4, 6, 8, 10]
    fignms, labels, traces = [], [], []
    for step, mult in zip(west_steps, west_multipliers):
        base_components = ['base', 'south_fixed', 'north_fixed']
        components = base_components if step == 'step00' else base_components + ['west_%s' % step]
        fignm = run_composite(folder, components, step,
                               lowcut=0.1, highcut=1, vel=2000, half_offset=2500, tmax=6, angle_deg=90)
        fignms.append(fignm)
        labels.append('south 4x, north 2x, west %dx' % mult)
        f1 = f2 = None
        sx_list = []
        for comp in components:
            c_f1 = np.fromfile('%s/f1_%s.bin' % (folder, comp), dtype='float32')
            c_f2 = np.fromfile('%s/f2_%s.bin' % (folder, comp), dtype='float32')
            sx_list.append(np.fromfile('%s/sx_%s.bin' % (folder, comp), dtype='float32'))
            f1 = c_f1 if f1 is None else f1 + c_f1
            f2 = c_f2 if f2 is None else f2 + c_f2
        sx = np.concatenate(sx_list)
        traces.append(compute_cc(sx, f1, f2, lowcut=0.1, highcut=1))
    combine_pngs(fignms, labels, '%s/plots/fig_cc_noise_combined.png' % folder)
    plot_cc_stack(traces, labels, '%s/plots/fig_cc_noise_stack.png' % folder,
                  tmax=10, vel=2000, half_offset=2500)
    ####
    folder = 'far_source_station_sweep'
    # station1 fixed at (0, 15000); station2 z-coordinate per separation
    sweep = [('sep05', 10000), ('sep10', 5000), ('sep15', 0),
             ('sep20', -5000), ('sep25', -10000), ('sep30', -15000)]
    for appendx, z2 in sweep:
        half_offset = (15000 - z2) / 2.0
        center = (0.0, (15000 + z2) / 2.0)
        run(folder, appendx, lowcut=0.1, highcut=1, vel=2000, half_offset=half_offset, angle_deg=90, center=center)
