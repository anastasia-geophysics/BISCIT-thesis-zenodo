#!/usr/bin/env python3
from scipy.signal import butter, filtfilt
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


def dt(sx, sz, x1=-6000, z1= 0, x2= 6000, z2= 0, c = 3000 ):
    t1 = np.sqrt( (sx-x1)*(sx-x1) + (sz-z1)*(sz-z1) ) / c
    t2 = np.sqrt( (sx-x2)*(sx-x2) + (sz-z2)*(sz-z2) ) / c
    return t2-t1

    
def run_dt():
    fignm = 'dt_contour.png'
    print(fignm)
    
    xmin, xmax = -30000, 30000
    zmin, zmax = -30000, 30000
    nx, nz = 301, 301
    xs = np.linspace(xmin, xmax, nx)
    zs = np.linspace(zmin, zmax, nx)
    mat = np.zeros((nz, nx), dtype=np.float32 )
    for ix, x in enumerate(xs):
        for iz, z in enumerate(zs):
            mat[iz, ix] = -dt(x, z)

    ###
    fig, (ax0, ax1) = plt.subplots(2, 1, figsize=(5, 6.2), gridspec_kw={'height_ratios': [30, 1]} )
    #
    im = ax0.imshow(mat, extent= [xmin, xmax, zmin, zmax], aspect='auto' )
    cs = ax0.contour(xs, zs, mat, levels= [-3.9, -3., -2, -1, 0, 1, 2, 3, 3.9], colors='w', linestyles='-', linewidths= 0.5)
    ax0.clabel(cs, inline=1, fontsize=6, fmt='%.1f s', manual=True, colors='w')
    ax0.plot([-6000, 6000], [0,0], '^', color='C3', markersize= 8)
    ax0.set_xlim([-30000, 30000])
    ax0.set_ylim([-30000, 30000])
    ax0.set_aspect('equal')
    ax0.set_xlabel('X (m)')
    ax0.set_ylabel('Y (m)')
    ax0.xaxis.tick_top()
    ax0.xaxis.set_label_position('top')
    #ax0.text(-28000, 26000, r'$V$ = 3000m/s', fontsize= 16, color='C3')
    #
    #Fresnel zone
    #zs  = np.linspace(-15000, 15000, 100)
    #xs1 = zs*zs*0.0003+ 2500
    #xs2 = -xs1
    #for ax in [ax0]:
    #    ax.plot(xs1, zs, 'k--')
    #    ax.plot(xs2, zs, 'k--')
    #
    #ax1.plot()
    cbar = plt.colorbar(im, cax= ax1, orientation= 'horizontal')
    cbar.set_label('Time difference (s)')
    #cbar.minorticks_on()
    #
    plt.tight_layout()
    plt.savefig(fignm, bbox_inches = 'tight', pad_inches = 0)


if __name__ == "__main__":
    run_dt()
