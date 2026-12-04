# P04: SETI

The full instructions are in the P04 writeup. Create `p_band_scan.c` (start from a
copy of `band_scan.c`) and uncomment the `p_band_scan` rule in the `Makefile`.

## Build and run

```bash
make
./siggen                                         # your signals: sig-0.bin to sig-3.bin
./band_scan bin sig-0.bin 400000 32 16
make p_band_scan
./p_band_scan bin sig-0.bin 400000 32 16 4 4     # the VM has 4 cores; the compute node has 8
```

## Submitting

```bash
./scripts/seti-run --test          # build, check, and time your code on the compute node
./scripts/seti-run --eval -a N     # submit: N is the number of the signal with the alien
```

Results go to `seti-run-output/`. Leaderboard: https://seti.cmpsc32.com

Then upload `p_band_scan.c`, your `Makefile`, and any other `.c` or `.h` files you
changed to Gradescope.
