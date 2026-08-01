#!/usr/bin/env bash
# Equipartitioned noise field around 2 receivers, with a western wedge
# (broadside/perpendicular to the N-S station line, centered at 180 deg)
# that grows progressively stronger across iterations.
#
# Purpose: track how the cross-correlation Green's function changes as the
# western (perpendicular) source density increases, and identify the point
# at which the zero-lag peak driven by the perpendicular wavefield exceeds
# the true Green's function peaks (which come from the endfire/in-line
# directions at 90/270 deg).
#
# Geometry matches 01f_run_composite_eqs.sh: receivers at (0,-2500)/(0,2500)
# (N-S line), shell 22-26 km, baseline density 5 src/deg over full 360 deg
# (1800 sources). "West" = 180 deg wedge, 30 deg wide (165 to 195 deg).
#
# Each step's total field = base.bin (always) + west_stepN.bin (extra
# density added on top of the baseline in the west wedge only; step00 has
# no extra file, i.e. pure equipartition). Combine base + west_stepN
# downstream when building the full source distribution for that step.
#
# West wedge density ramp (multiplier over the 5 src/deg baseline already
# present in that wedge from base.bin), linear 1x to 6x:
#   step00: 1x extra   0 sources
#   step01: 2x extra 150 sources
#   step02: 3x extra 300 sources
#   step03: 4x extra 450 sources
#   step04: 5x extra 600 sources
#   step05: 6x extra 750 sources

# baseline: 5 src/deg over full 360 deg -> 1800 sources (used for every step)
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
0 360
1800
0.01 10000
2
0.22 0.1
west_stronger_sweep/f1_base.bin
west_stronger_sweep/f2_base.bin
west_stronger_sweep/sx_base.bin
west_stronger_sweep/sz_base.bin
EOF

# step01 west: +150 extra sources over 30 deg (165 to 195) -> west wedge now 2x baseline
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
165 195
150
0.01 10000
2
0.22 0.1
west_stronger_sweep/f1_west_step01.bin
west_stronger_sweep/f2_west_step01.bin
west_stronger_sweep/sx_west_step01.bin
west_stronger_sweep/sz_west_step01.bin
EOF

# step02 west: +300 extra sources over 30 deg (165 to 195) -> west wedge now 3x baseline
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
165 195
300
0.01 10000
2
0.22 0.1
west_stronger_sweep/f1_west_step02.bin
west_stronger_sweep/f2_west_step02.bin
west_stronger_sweep/sx_west_step02.bin
west_stronger_sweep/sz_west_step02.bin
EOF

# step03 west: +450 extra sources over 30 deg (165 to 195) -> west wedge now 4x baseline
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
165 195
450
0.01 10000
2
0.22 0.1
west_stronger_sweep/f1_west_step03.bin
west_stronger_sweep/f2_west_step03.bin
west_stronger_sweep/sx_west_step03.bin
west_stronger_sweep/sz_west_step03.bin
EOF

# step04 west: +600 extra sources over 30 deg (165 to 195) -> west wedge now 5x baseline
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
165 195
600
0.01 10000
2
0.22 0.1
west_stronger_sweep/f1_west_step04.bin
west_stronger_sweep/f2_west_step04.bin
west_stronger_sweep/sx_west_step04.bin
west_stronger_sweep/sz_west_step04.bin
EOF

# step05 west: +750 extra sources over 30 deg (165 to 195) -> west wedge now 6x baseline
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
165 195
750
0.01 10000
2
0.22 0.1
west_stronger_sweep/f1_west_step05.bin
west_stronger_sweep/f2_west_step05.bin
west_stronger_sweep/sx_west_step05.bin
west_stronger_sweep/sz_west_step05.bin
EOF


