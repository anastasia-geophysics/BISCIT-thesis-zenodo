
all: cross_stack_all_eqs_fast_circle cross_stack_all_eqs_fast

FFTW_PREFIX := $(shell brew --prefix fftw 2>/dev/null)

cross_stack_all_eqs_fast_circle: cross_stack_all_eqs_fast_circle.cc
	gcc -O3 -I$(FFTW_PREFIX)/include -L$(FFTW_PREFIX)/lib -o cross_stack_all_eqs_fast_circle cross_stack_all_eqs_fast_circle.cc -lfftw3f -lm

cross_stack_all_eqs_fast: cross_stack_all_eqs_fast.cc
	gcc -O3 -I$(FFTW_PREFIX)/include -L$(FFTW_PREFIX)/lib -o cross_stack_all_eqs_fast cross_stack_all_eqs_fast.cc -lfftw3 -lm

readme:
	pandoc --pdf-engine=xelatex  README.md -o README.pdf

clean:
	rm -f cross_stack_all_eqs_fast_circle cross_stack_all_eqs_fast