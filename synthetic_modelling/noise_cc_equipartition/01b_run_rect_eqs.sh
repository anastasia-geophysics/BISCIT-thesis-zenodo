#!/usr/bin/env bash


./cross_stack_all_eqs_fast << EOF
3000
-6000 0 6000 0
-30000 30000
-30000 30000
500
0.01 10000
waveform_rect_eqs/f1_all.bin
waveform_rect_eqs/f2_all.bin
waveform_rect_eqs/sx_all.bin
waveform_rect_eqs/sz_all.bin
EOF