#!/usr/bin/env bash
# Equipartitioned (full 0-360 deg) noise sources on a thin shell far from the
# receivers (100-104 km), station 1 fixed at (0, 15 km), station 2 stepped
# down the y-axis so the station separation goes 5, 10, 15, 20, 25, 30 km.

# separation 5 km: station2 at (0, 10 km)
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 15000 0 10000
100000 104000
0 360
16200
0.01 10000
2
0.22 0.1
far_source_station_sweep/f1_sep05.bin
far_source_station_sweep/f2_sep05.bin
far_source_station_sweep/sx_sep05.bin
far_source_station_sweep/sz_sep05.bin
EOF

# separation 10 km: station2 at (0, 5 km)
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 15000 0 5000
100000 104000
0 360
16200
0.01 10000
2
0.22 0.1
far_source_station_sweep/f1_sep10.bin
far_source_station_sweep/f2_sep10.bin
far_source_station_sweep/sx_sep10.bin
far_source_station_sweep/sz_sep10.bin
EOF

# separation 15 km: station2 at (0, 0)
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 15000 0 0
100000 104000
0 360
16200
0.01 10000
2
0.22 0.1
far_source_station_sweep/f1_sep15.bin
far_source_station_sweep/f2_sep15.bin
far_source_station_sweep/sx_sep15.bin
far_source_station_sweep/sz_sep15.bin
EOF

# separation 20 km: station2 at (0, -5 km)
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 15000 0 -5000
100000 104000
0 360
16200
0.01 10000
2
0.22 0.1
far_source_station_sweep/f1_sep20.bin
far_source_station_sweep/f2_sep20.bin
far_source_station_sweep/sx_sep20.bin
far_source_station_sweep/sz_sep20.bin
EOF

# separation 25 km: station2 at (0, -10 km)
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 15000 0 -10000
100000 104000
0 360
16200
0.01 10000
2
0.22 0.1
far_source_station_sweep/f1_sep25.bin
far_source_station_sweep/f2_sep25.bin
far_source_station_sweep/sx_sep25.bin
far_source_station_sweep/sz_sep25.bin
EOF

# separation 30 km: station2 at (0, -15 km)
./cross_stack_all_eqs_fast_circle <<EOF
2000
0 15000 0 -15000
100000 104000
0 360
16200
0.01 10000
2
0.22 0.1
far_source_station_sweep/f1_sep30.bin
far_source_station_sweep/f2_sep30.bin
far_source_station_sweep/sx_sep30.bin
far_source_station_sweep/sz_sep30.bin
EOF
