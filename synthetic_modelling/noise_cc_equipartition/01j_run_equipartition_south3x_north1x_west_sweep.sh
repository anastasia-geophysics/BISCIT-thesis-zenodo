#!/usr/bin/env bash
# Equipartitioned noise field around 2 receivers, with FIXED strong southern
# and (lightly enhanced) northern wedges (endfire/in-line direction), plus a
# western wedge (broadside/perpendicular, centered at 180 deg) that grows
# progressively stronger across iterations, as in
# 01i_run_equipartition_south_west_sweep.sh (which has both north and south
# fixed at 3x).
#
# Purpose: isolate the effect of a strong in-line south source region and a
# mildly enhanced north source region (1x more than background, i.e. 2x
# total) combined with a growing broadside (west) contribution.
#
# Geometry matches 01f/01h/01i: receivers at (0,-2500)/(0,2500) (N-S line),
# shell 22-26 km, baseline density 5 src/deg over full 360 deg (1800 sources).
# "South" = 270 deg wedge, 30 deg wide (255 to 285), fixed at 4x baseline.
# "North" = 90 deg wedge, 30 deg wide (75 to 105), fixed at 1x more than
# background (2x total baseline).
# "West" = 180 deg wedge, 30 deg wide (165 to 195), swept in factor-of-2
# steps (2x, 4x, 6x, 8x, 10x baseline), as in 01i.
#
# Each step's total field = base.bin (always) + south_fixed.bin (always,
# 3x south) + north_fixed.bin (always, 2x north) + west_stepN.bin (extra
# density added on top of the baseline in the west wedge only; step00 has
# no extra file, i.e. no west enhancement). Combine base + south_fixed +
# north_fixed + west_stepN downstream when building the full source
# distribution for that step.
#
# South wedge: fixed 4x baseline (3x extra over the 5 src/deg baseline
# already present in that wedge from base.bin):
#   south_fixed: 3x extra 450 sources over 255-285 deg
#
# North wedge: fixed 1x more than background (1x extra = 2x total baseline):
#   north_fixed: 1x extra 150 sources over 75-105 deg
#
# West wedge density ramp (multiplier over the 5 src/deg baseline already
# present in that wedge from base.bin), factor-of-2 steps 2x to 10x:
#   step00: 1x  extra    0 sources
#   step01: 2x  extra  150 sources
#   step02: 4x  extra  450 sources
#   step03: 6x  extra  750 sources
#   step04: 8x  extra 1050 sources
#   step05: 10x extra 1350 sources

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
south3x_west_sweep/f1_base.bin
south3x_west_sweep/f2_base.bin
south3x_west_sweep/sx_base.bin
south3x_west_sweep/sz_base.bin
EOF

# south fixed: +450 extra sources over 30 deg (255 to 285) -> south wedge fixed at 4x baseline
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
255 285
450
0.01 10000
2
0.22 0.1
south3x_west_sweep/f1_south_fixed.bin
south3x_west_sweep/f2_south_fixed.bin
south3x_west_sweep/sx_south_fixed.bin
south3x_west_sweep/sz_south_fixed.bin
EOF

# north fixed: +150 extra sources over 30 deg (75 to 105) -> north wedge fixed at 2x baseline (1x more than background)
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
75 105
150
0.01 10000
2
0.22 0.1
south3x_west_sweep/f1_north_fixed.bin
south3x_west_sweep/f2_north_fixed.bin
south3x_west_sweep/sx_north_fixed.bin
south3x_west_sweep/sz_north_fixed.bin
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
south3x_west_sweep/f1_west_step01.bin
south3x_west_sweep/f2_west_step01.bin
south3x_west_sweep/sx_west_step01.bin
south3x_west_sweep/sz_west_step01.bin
EOF

# step02 west: +450 extra sources over 30 deg (165 to 195) -> west wedge now 4x baseline
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
165 195
450
0.01 10000
2
0.22 0.1
south3x_west_sweep/f1_west_step02.bin
south3x_west_sweep/f2_west_step02.bin
south3x_west_sweep/sx_west_step02.bin
south3x_west_sweep/sz_west_step02.bin
EOF

# step03 west: +750 extra sources over 30 deg (165 to 195) -> west wedge now 6x baseline
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
165 195
750
0.01 10000
2
0.22 0.1
south3x_west_sweep/f1_west_step03.bin
south3x_west_sweep/f2_west_step03.bin
south3x_west_sweep/sx_west_step03.bin
south3x_west_sweep/sz_west_step03.bin
EOF

# step04 west: +1050 extra sources over 30 deg (165 to 195) -> west wedge now 8x baseline
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
165 195
1050
0.01 10000
2
0.22 0.1
south3x_west_sweep/f1_west_step04.bin
south3x_west_sweep/f2_west_step04.bin
south3x_west_sweep/sx_west_step04.bin
south3x_west_sweep/sz_west_step04.bin
EOF

# step05 west: +1350 extra sources over 30 deg (165 to 195) -> west wedge now 10x baseline
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
165 195
1350
0.01 10000
2
0.22 0.1
south3x_west_sweep/f1_west_step05.bin
south3x_west_sweep/f2_west_step05.bin
south3x_west_sweep/sx_west_step05.bin
south3x_west_sweep/sz_west_step05.bin
EOF
