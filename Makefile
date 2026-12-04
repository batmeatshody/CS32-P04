#-*- makefile -*-
# You can pick a different compiler here
# and also choose different options

CC = gcc -g -Wall -O3
AR = ar

all: libfilter.a band_scan

libfilter.a : filter.o signal.o timing.o
	$(AR) ruv libfilter.a filter.o signal.o timing.o

filter.o : filter.c filter.h
	$(CC) -c filter.c

signal.o : signal.c signal.h
	$(CC) -c signal.c

timing.o : timing.c timing.h
	$(CC) -c timing.c

band_scan: band_scan.c filter.h signal.h timing.h libfilter.a
	$(CC) band_scan.c -L. -lfilter -lm -o band_scan

p_band_scan: p_band_scan.c filter.h signal.h timing.h libfilter.a
	$(CC) -march=native -pthread p_band_scan.c -L. -lfilter -lm -o p_band_scan

clean-filter:
	-rm filter.o signal.o timing.o libfilter.a band_scan p_band_scan 2>/dev/null || true

.PHONY: clean-filter

clean: clean-filter

