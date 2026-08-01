
**usage**
To run the inversion:

1. activate environment:

    activate baybay_env

2. Set parameters in bbay_depth_FM.v2.py
    wave type, wave mode etc. 

3. run python script with dispersion curve input

    python bbay_depth_FM.v2.py /path_to_dispersion_curve

    ex:

    python bbay_depth_FM.v2.py ../dispersion_curves/dispersion_curves_cleaned/TG1A/disp_retro.txt

**contents**

# baybay_env.yml



# dispersion_curves/
contains all details relevant to cleaning the dispersion curves
## cleaning_scripts/

### dispersion_curve_cleaning.ipynb 
script that displays the original dispersion curve and provides steps for removing outliers, cropping the curves to usable sections, and manually picking the primary wave mode.

## matlab_histograms/
contains images of histograms for all antennas to use for comparison in dispersion_curve_cleaning.ipynb

## dispersion_curves_raw/

Format: frequency [Hz], wave_number [1/m], error_bar [1/m]
Source: direct output from picks on histograms in matlab. pictures of the dispersion curves are found in folder matlab_histograms/

TG1A/ 
contains dispersion curves from 28 days of data from 0.2 to 2 Hz with a frequency spacing of 0.02 Hz 

TG2A/
contains dispersion curves from 7 days of data from 0.2 to 2 Hz with a frequency spacing of 0.02 Hz

TG3A/ 
contains dispersion curves from 28 days of data from 0.2 to 2Hz with a frequency spacing of 0.02 Hz

TG3A_extension/
contains dispersion curves from artificially extended TG3A antenna (38 stations) from 0.01 to 0.5Hz with a frequency spacing of 0.01 Hz

TG4A/ 
contains dispersion curves from 28 days of data from 0.2 to 2Hz with a frequency spacing of 0.02Hz


## dispersion_curves_cleaned/

cleaned means:  - outliers removed (big spikes / jumps in the dispersion curves)
                - low and high frequency cut-offs where the dispersion curves are too noisy
                - manually picked primary wave mode (when the dispersion curves showed higher order wave modes the primary mode is manually picked)

format: period [s] , velocity [km/s]

TG1A/ 

TG2A/

TG3A/ 

TG3A_extension/
these curves were cropped based on where the TG3A original dispersion curves were cropped. (no overlap, the curves seemed to align quite well)

TG3A_original_extended/
contains a combination of TG3A/ and TG3A_extension/ first the TG3A and TG3A_extended were cleaned using the provided script and log, then the resulting cleaned dispersion curves were simply compiled into the same document.

TG4A/ 


# inversion/
contains the script used for bayes bay analysis and outputs from dispersion curves in dispersion_curves_cleaned/ provided 

**important:**

for Love waves, must change the setting to "Love" in bbay_depth_FM.v2.py

for prograde, must change mode = 0 to mode = 1 

## outputs/

contains all the models, dispersion curves, for all antennas using the same parameters for all except changing the wavemode and wavetype accordingly.