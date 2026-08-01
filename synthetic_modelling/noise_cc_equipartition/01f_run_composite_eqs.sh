#!/usr/bin/env bash
# Composite source distribution: sparse full-ring baseline + denser endfire
# slices (in line with the receiver pair, now vertical -> along 90/270 deg,
# i.e. up/down) + one perpendicular slice (broadside, along 180 deg, i.e.
# left) at 50% of the endfire extra density. Receivers rotated 90 deg to
# (0,-2500)/(0,2500), so all wedge angles are shifted +90 deg from the
# original horizontal-receiver layout to keep the same physical meaning.

# baseline: 5 src/deg over full 360 deg -> 1800 sources
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
0 360
1800
0.01 10000
2
0.22 0.1
composite_circle_eqs/f1_base.bin
composite_circle_eqs/f2_base.bin
composite_circle_eqs/sx_base.bin
composite_circle_eqs/sz_base.bin
EOF

# endfire up: +40 src/deg extra over 30 deg (75 to 105) -> 1200 sources
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
75 105
1200
0.01 10000
2
0.22 0.1
composite_circle_eqs/f1_endfireUp.bin
composite_circle_eqs/f2_endfireUp.bin
composite_circle_eqs/sx_endfireUp.bin
composite_circle_eqs/sz_endfireUp.bin
EOF

# endfire down: +40 src/deg extra over 30 deg (255 to 285) -> 1200 sources
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
255 285
1200
0.01 10000
2
0.22 0.1
composite_circle_eqs/f1_endfireDown.bin
composite_circle_eqs/f2_endfireDown.bin
composite_circle_eqs/sx_endfireDown.bin
composite_circle_eqs/sz_endfireDown.bin
EOF

# perpendicular left: +20 src/deg extra over 30 deg (165 to 195) -> 600 sources
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
165 195
600
0.01 10000
2
0.22 0.1
composite_circle_eqs/f1_perpLeft.bin
composite_circle_eqs/f2_perpLeft.bin
composite_circle_eqs/sx_perpLeft.bin
composite_circle_eqs/sz_perpLeft.bin
EOF

# left half illumination: 5x total density over the left half of the circle
# (90 to 270 deg, i.e. x<0). Base already provides 5 src/deg there, so this
# adds +20 src/deg extra over 180 deg -> 3600 sources, bringing that half to
# 25 src/deg (5x the 5 src/deg baseline).
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
90 270
3600
0.01 10000
2
0.22 0.1
composite_circle_eqs/f1_leftHalf.bin
composite_circle_eqs/f2_leftHalf.bin
composite_circle_eqs/sx_leftHalf.bin
composite_circle_eqs/sz_leftHalf.bin
EOF

# bottom half illumination: 5x total density over the bottom half of the circle
# (180 to 360 deg, i.e. z<0). Base already provides 5 src/deg there, so this
# adds +20 src/deg extra over 180 deg -> 3600 sources, bringing that half to
# 25 src/deg (5x the 5 src/deg baseline).
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
180 360
3600
0.01 10000
2
0.22 0.1
composite_circle_eqs/f1_bottomHalf.bin
composite_circle_eqs/f2_bottomHalf.bin
composite_circle_eqs/sx_bottomHalf.bin
composite_circle_eqs/sz_bottomHalf.bin
EOF

# left segment (strongest): +40 src/deg extra over 30 deg (165 to 195) -> 1200 sources
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
165 195
1200
0.01 10000
2
0.22 0.1
composite_circle_eqs/f1_segLeft.bin
composite_circle_eqs/f2_segLeft.bin
composite_circle_eqs/sx_segLeft.bin
composite_circle_eqs/sz_segLeft.bin
EOF

# top segment (50% of left's extra): +20 src/deg extra over 30 deg (75 to 105) -> 600 sources
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
75 105
600
0.01 10000
2
0.22 0.1
composite_circle_eqs/f1_segTop.bin
composite_circle_eqs/f2_segTop.bin
composite_circle_eqs/sx_segTop.bin
composite_circle_eqs/sz_segTop.bin
EOF

# bottom segment (50% of left's extra): +20 src/deg extra over 30 deg (255 to 285) -> 600 sources
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 -2500 0 2500
22000 26000
255 285
600
0.01 10000
2
0.22 0.1
composite_circle_eqs/f1_segBottom.bin
composite_circle_eqs/f2_segBottom.bin
composite_circle_eqs/sx_segBottom.bin
composite_circle_eqs/sz_segBottom.bin
EOF
