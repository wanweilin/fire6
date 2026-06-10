# Prime-mode scaling work

This branch carries performance work on FIRE's prime mode (`FIRE6p`):
~10–16× lower single-integral latency vs. stock 6.5.2 at matched core
counts, near-linear multi-integral throughput scaling, **byte-identical
reduction tables** (SHA-256-verified against the stock binary across a
13-topology benchmark suite).

| metric (heaviest benchmark: 9-propagator 2-loop, ~120k-step Laporta) | stock 6.5.2 | this branch | factor |
|---|---|---|---|
| single integral, 1 core | 8.98 s | 0.91 s | 9.9× |
| single integral, 8 cores | 4.93 s | 0.38 s | 13.0× |
| concurrent independent integrals, 96 cores | ~1.8 /s | 53.8 /s | ~29× |
| same-topology batch, 2000 targets in one run | 163 /s | 1754 /s | 10.8× |

Contents:

- [`TECHNICAL.md`](TECHNICAL.md) — mechanisms, measurements, negative
  results, validation methodology.
- [`USAGE.md`](USAGE.md) — build steps, recommended config, runtime
  switches (`FIRE_NO_ZYGOTE`, `FIRE_NO_WARM_ZYGOTE`, `FIRE_PROFILE`,
  `FIRE_MEMTABLE`), batch mode.
- [`reports/`](reports/) — self-contained HTML reports with the full
  scaling curves and head-to-head plots (download and open locally).

## Build (short version)

The fuel patch (`extra/fuel-flint-prime-fixes.patch`) is **required** for
`#calc flint` to be correct in prime mode, and must be applied before
`make dep`:

```bash
git submodule update --init FIRE6/extra/fuel
git -C FIRE6/extra/fuel apply ../fuel-flint-prime-fixes.patch
cd FIRE6
./configure --enable-zstd --enable-debug --enable-flint
make dep && make
```

Recommended config deltas: `#calc flint`, `#database /dev/shm/<dir>`,
leave `#fthreads` unset. See `USAGE.md`.
