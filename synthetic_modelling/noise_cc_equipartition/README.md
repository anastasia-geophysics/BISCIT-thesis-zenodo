Toy-problem example demonstrating the role of wavefield (un)equipartition in cross-correlation stack construction ( Fig. 1 of [Review paper](https://doi.org/10.1016/j.earscirev.2020.103285) )


This example show how noise source distribution and wavefield equipartition (or lack thereof) affect the construction of cross-correlation stacks.
The example is based on a simple homogeneous model, where we can analytically compute the Green's functions and the resulting cross-correlations.

To run, follow:

1. Pre-requisites:
   - libfftw3
     On Linux, you can install it via your package manager, e.g., `sudo apt-get install libfftw3-dev` for Ubuntu.
     
     On macOS, you can use Homebrew: `brew install fftw`
   - Python3 with the following packages installed.
     - numpy
     - matplotlib
     - scipy
  
2. How to run:
    - Compile.
        ```
        make all
        # you will find two executable files: `cross_stack_all_eqs_fast` and `cross_stack_all_eqs_fast_circle` after make
        ```
    - Simulate records of a wavefield with different noise source distributions.
        - Manually run the executable files. The executables are designed to run with different noise source distributions. You can run them as follows:
            ```
            ./cross_stack_all_eqs_fast
            ./cross_stack_all_eqs_fast_circle
            ```
        The first executable simulates a scenario with a noise source distributed in a rectangular area, while the second one simulates a scenario with a circular/pie noise source distribution.

        Both the executable files run with prompts, follow which to set your running parameters.
        - **OR**, you can run the executables with command-line arguments to avoid prompts. Examples are in two bash files: `01a_run_circle_eqs.sh` and  `01b_run_rect_eqs.sh`.
    - Cross-correlation stack and plot.
  
      The  running is in `02a_cc_and_plot.py`
    - Additional contour plot of travel-time difference w.r.t. noise source location.
      The running is in `02b_plot_dt_contour.py`

3. Example Overview:

   ![](dt_contour.png)
   ![](waveform_rect_eqs/fig_cc_noise_all.png)
   ![](waveform_circle_eqs/fig_cc_noise_all.png)
   ![](waveform_circle_eqs/fig_cc_noise_03.png)
