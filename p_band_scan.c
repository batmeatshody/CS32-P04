/*
 * band_scan: split a signal's frequency range into bands, measure the power
 * in each band, and report whether any band in the range where aliens might
 * transmit has unusually high power.
 *
 * usage: band_scan text|bin|mmap signal_file Fs filter_order num_bands
 */

#define _GNU_SOURCE

#include <stdlib.h>
#include <stdio.h>
#include <ctype.h>
#include <assert.h>
#include <pthread.h>
#include <sched.h>

#include "filter.h"
#include "signal.h"
#include "timing.h"

#define MAXWIDTH 40            // width of the longest * bar in the output
#define THRESHOLD 2.0          // a band is "WOW" if its power is more than
                               // THRESHOLD times the average band power
#define ALIENS_LOW  50000.0    // aliens transmit between these frequencies (Hz)
#define ALIENS_HIGH 150000.0

typedef struct {
  signal* sig;
  int filter_order;
  int num_bands;
  double bandwidth;
  double* band_power;
  int first_band;
  int last_band;
  int num_processors;
  int thread_number;
} scan_worker;

void usage() {
  printf("usage: p_band_scan text|bin|mmap signal_file Fs filter_order num_bands num_threads num_processors\n");
}

// Average power of a signal: the mean of the squares of its samples.
double avg_power(double* data, int num) {

  double ss = 0;
  for (int i = 0; i < num; i++) {
    ss += data[i] * data[i];
  }

  return ss / num;
}

// Largest value in data[0..num-1].
double max_of(double* data, int num) {

  double m = data[0];
  for (int i = 1; i < num; i++) {
    if (data[i] > m) {
      m = data[i];
    }
  }
  return m;
}

// Average of data[0..num-1].
double avg_of(double* data, int num) {

  double s = 0;
  for (int i = 0; i < num; i++) {
    s += data[i];
  }
  return s / num;
}

// Subtract the signal's average from every sample, so it is centered on 0.
void remove_dc(double* data, int num) {

  double dc = avg_of(data,num);

  printf("Removing DC component of %lf\n",dc);

  for (int i = 0; i < num; i++) {
    data[i] -= dc;
  }
}

void* scan_bands_worker(void* arg) {
  scan_worker* worker = (scan_worker*)arg;

  cpu_set_t cpuset;
  CPU_ZERO(&cpuset);
  CPU_SET(worker->thread_number % worker->num_processors, &cpuset);
  pthread_setaffinity_np(pthread_self(), sizeof(cpuset), &cpuset);

  double filter_coeffs[worker->filter_order + 1];
  for (int band = worker->first_band; band < worker->last_band; band++) {
    generate_band_pass(worker->sig->Fs,
                       band * worker->bandwidth + 0.0001,
                       (band + 1) * worker->bandwidth - 0.0001,
                       worker->filter_order,
                       filter_coeffs);
    hamming_window(worker->filter_order, filter_coeffs);

    convolve_and_compute_power(worker->sig->num_samples,
                               worker->sig->data,
                               worker->filter_order,
                               filter_coeffs,
                               &(worker->band_power[band]));
  }

  return NULL;
}

// Split 0 to Fs/2 into num_bands equal bands and measure the signal's power in
// each one, by filtering the signal with a band-pass filter for that band.
// Prints each band's power and how long the scan took.
// Returns 1 if a band between ALIENS_LOW and ALIENS_HIGH has unusually high
// power, and sets *lb and *ub to the lowest and highest frequency of those
// bands; returns 0 otherwise.
int scan_bands(signal* sig, int filter_order, int num_bands, int num_threads,
               int num_processors, double* lb, double* ub) {

  double Fc        = (sig->Fs) / 2;     // highest frequency in the signal
  double bandwidth = Fc / num_bands;    // width of each band (Hz)

  remove_dc(sig->data,sig->num_samples);

  double signal_power = avg_power(sig->data,sig->num_samples);

  printf("signal average power:     %lf\n", signal_power);

  // Start the timers
  resources rstart;
  get_resources(&rstart,THIS_PROCESS);
  double start = get_seconds();
  unsigned long long tstart = get_cycle_count();

  // Measure the power in each band
  double band_power[num_bands];
  pthread_t threads[num_threads];
  scan_worker workers[num_threads];

  for (int thread = 0; thread < num_threads; thread++) {
    workers[thread].sig = sig;
    workers[thread].filter_order = filter_order;
    workers[thread].num_bands = num_bands;
    workers[thread].bandwidth = bandwidth;
    workers[thread].band_power = band_power;
    workers[thread].first_band = thread * num_bands / num_threads;
    workers[thread].last_band = (thread + 1) * num_bands / num_threads;
    workers[thread].num_processors = num_processors;
    workers[thread].thread_number = thread;

    pthread_create(&threads[thread], NULL, scan_bands_worker, &workers[thread]);
  }

  for (int thread = 0; thread < num_threads; thread++) {
    pthread_join(threads[thread], NULL);
  }

  // Stop the timers
  unsigned long long tend = get_cycle_count();
  double end = get_seconds();

  resources rend;
  get_resources(&rend,THIS_PROCESS);

  resources rdiff;
  get_resources_diff(&rstart, &rend, &rdiff);

  // Print each band's power, and mark the high-power bands in the aliens'
  // frequency range
  double max_band_power = max_of(band_power,num_bands);
  double avg_band_power = avg_of(band_power,num_bands);
  int wow = 0;
  *lb = -1;
  *ub = -1;

  for (int band = 0; band < num_bands; band++) {
    double band_low  = band * bandwidth + 0.0001;
    double band_high = (band + 1) * bandwidth - 0.0001;

    printf("%5d %20lf to %20lf Hz: %20lf ",
           band, band_low, band_high, band_power[band]);

    for (int i = 0; i < MAXWIDTH * (band_power[band] / max_band_power); i++) {
      printf("*");
    }

    if ((band_low >= ALIENS_LOW && band_low <= ALIENS_HIGH) ||
        (band_high >= ALIENS_LOW && band_high <= ALIENS_HIGH)) {

      // band of interest
      if (band_power[band] > THRESHOLD * avg_band_power) {
        printf("(WOW)");
        wow = 1;
        if (*lb < 0) {
          *lb = band * bandwidth + 0.0001;
        }
        *ub = (band + 1) * bandwidth - 0.0001;
      } else {
        printf("(meh)");
      }
    } else {
      printf("(meh)");
    }

    printf("\n");
  }

  // Print how long the scan took
  printf("Resource usages:\n\
User time        %lf seconds\n\
System time      %lf seconds\n\
Page faults      %ld\n\
Page swaps       %ld\n\
Blocks of I/O    %ld\n\
Signals caught   %ld\n\
Context switches %ld\n",
         rdiff.usertime,
         rdiff.systime,
         rdiff.pagefaults,
         rdiff.pageswaps,
         rdiff.ioblocks,
         rdiff.sigs,
         rdiff.contextswitches);

  printf("Analysis took %llu cycles (%lf seconds) by cycle count, timing overhead=%llu cycles\n"
         "Note that cycle count only makes sense if the thread stayed on one core\n",
         tend - tstart, cycles_to_seconds(tend - tstart), timing_overhead());
  printf("Analysis took %lf seconds by basic timing\n", end - start);

  return wow;
}

int main(int argc, char* argv[]) {

  if (argc != 8) {
    usage();
    return -1;
  }

  // Parse the arguments
  char sig_type    = toupper(argv[1][0]);
  char* sig_file   = argv[2];
  double Fs        = atof(argv[3]);
  int filter_order = atoi(argv[4]);
  int num_bands    = atoi(argv[5]);
  int num_threads  = atoi(argv[6]);
  int num_processors = atoi(argv[7]);

  assert(Fs > 0.0);
  assert(filter_order > 0 && !(filter_order & 0x1));
  assert(num_bands > 0);
  assert(num_threads > 0);
  assert(num_processors > 0);

  printf("type:     %s\n\
file:     %s\n\
Fs:       %lf Hz\n\
order:    %d\n\
bands:    %d\n\
threads:  %d\n\
processors: %d\n",
         sig_type == 'T' ? "Text" : (sig_type == 'B' ? "Binary" : (sig_type == 'M' ? "Mapped Binary" : "UNKNOWN TYPE")),
         sig_file,
         Fs,
         filter_order,
         num_bands,
         num_threads,
         num_processors);

  // Load the signal file
  printf("Load or map file\n");

  signal* sig;
  switch (sig_type) {
    case 'T':
      sig = load_text_format_signal(sig_file);
      break;

    case 'B':
      sig = load_binary_format_signal(sig_file);
      break;

    case 'M':
      sig = map_binary_format_signal(sig_file);
      break;

    default:
      printf("Unknown signal type\n");
      return -1;
  }

  if (!sig) {
    printf("Unable to load or map file\n");
    return -1;
  }

  sig->Fs = Fs;

  // Scan the bands and print the decision
  double start = 0;
  double end   = 0;
  if (scan_bands(sig, filter_order, num_bands, num_threads, num_processors,
                 &start, &end)) {
    printf("POSSIBLE ALIENS %lf-%lf HZ (CENTER %lf HZ)\n", start, end, (end + start) / 2.0);
  } else {
    printf("no aliens\n");
  }

  free_signal(sig);

  return 0;
}

