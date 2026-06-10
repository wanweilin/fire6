# Usage

## 1. Build

From the repository root (the fuel patch must be applied **before**
`make dep`, which is what compiles the fuel library):

```bash
git submodule update --init FIRE6/extra/fuel
git -C FIRE6/extra/fuel apply ../fuel-flint-prime-fixes.patch
cd FIRE6
./configure --enable-zstd --enable-debug --enable-flint
make dep        # builds GMP, MPFR, FLINT, fuel, kyotocabinet, zstd from source
make
```

Requirements: `git`, `gcc/g++` with C++17, GNU `make`, `autoconf`,
`automake`, `libtool`, `m4`. The first build takes a while (FLINT is the
long pole). If you already have system FLINT/GMP/MPFR dev packages, see
`extra/fuel/configure` help for `--no-install-flint` / `--prebuilt-gmp` /
`--prebuilt-mpfr`; the self-contained default is what we tested.

`--enable-debug` only adds `-g` (symbols for the crash handler's
backtraces); it does not change optimization and costs no performance.

## 2. Recommended config (the deltas that matter)

```
#compressor        none
#calc              flint            <- in-process modular backend (the big one)
#database          /dev/shm/firedb  <- sector DBs on tmpfs
#threads           8                <- sector workers; >8-16 rarely helps one integral
#prime             0
#start
#problem           0 path/to/problem.sbases
#lbases            path/to/problem.lbases
#integrals         problem_integral.m
#output            problem.tables
```

Notes:

- **`#calc flint`** requires this kit's fuel patch — stock FLINT mode
  produces wrong reductions in prime mode (see `TECHNICAL.md` §2.1).
- **`#database` on tmpfs**: FIRE creates and removes a per-PID subdirectory
  itself. Make sure `/dev/shm` is large enough for your problem's sector
  databases (tens of MB for typical 2-loop problems; large Laporta jobs can
  reach GBs — size accordingly or point at another tmpfs mount).
- **`#fthreads`**: leave it out. The patched prime build defaults to 1
  (the evaluator pool is unused in prime mode). An explicit value is honored.
- **`#threads`**: single-integral speedup is structurally capped by sector
  width (~3× on our heaviest case, reached around 8 cores). Spend extra cores
  on *concurrent* FIRE instances or batch mode (§4), not on one integral.
- Pin concurrent instances with `taskset -c` to disjoint core sets; that is
  how all numbers in the reports were measured.

## 3. Runtime switches (env vars)

| variable | effect | default |
|---|---|---|
| `FIRE_NO_ZYGOTE=1` | disable the zygote fork-server, use legacy per-sector `fork+execv` | zygote on |
| `FIRE_NO_WARM_ZYGOTE=1` | zygote still serves forks but does not pre-parse; workers parse their own config | warm on |
| `FIRE_MEMTABLE=1` | opt-in in-memory sector table (measured **neutral**; kept for experimentation) | off |
| `FIRE_PROFILE=1` | print per-sector phase timings and parent-side breakdowns | off |

The two `FIRE_NO_*` switches exist so you can A/B the wins on your own
problems and fall back instantly if you hit an environment we did not test.
Output tables are byte-identical with the switches on or off.

## 4. Batch mode: thousands of integrals of one topology in one run

If you need many integrals of the *same topology at the same parameter
point*, do **not** loop over single-target runs. Put them all in one
`#integrals` file:

```mathematica
{{0,{1,1,1,1,1,1,1,1,1}},
 {0,{1,1,1,1,1,1,1,1,2}},
 ...
 {0,{2,1,3,1,1,1,1,1,1}}}
```

One run shares every sector elimination across all targets. Measured on our
heaviest topology: 1 target = 0.43 s, 2000 targets = 1.17 s (×2.7 for ×2000
work; ~0.6 ms marginal per integral). All 2000 decompositions validated
against ground truth.

Practical guidance:

- A single batched run saturates at ~8–16 `#threads`; more threads do not
  help (sector-width ceiling, see TECHNICAL.md §4).
- On a big machine, shard very large target lists across concurrent batched
  runs (each pinned to its own ~16 cores). Sharding duplicates the shared
  elimination cost, so prefer fewer, bigger shards; it pays off increasingly
  as N grows past a few thousand.
- Distinct parameter points (`#variables` substitutions) still need separate
  runs — batching shares work only within one (topology, parameters) pair.

## 5. Profiling (`FIRE_PROFILE=1`)

Per finished sector, `[prof] sector S` lines report nanosecond totals for the
forward-elimination phases: `sort`, `apply`, `elim`, `fwd`, `split`, `bksub`,
plus `pget`/`addto` (point-table access inside the forward pass) and
`feeds=...` (which sectors consume this sector's output — reconstructs the
dependency DAG). The parent prints `barrier=`/`levelser=` (time the parent
spends waiting at level barriers vs. its own serial work) and FLAME workers
print parse/task-wait costs. This instrumentation is what produced the
breakdowns in TECHNICAL.md; it is cheap but not free — leave it off for
production timing.

## 6. Verifying on your own problems (recommended)

Before trusting any modified FIRE on new physics, run one reduction twice —
stock binary vs. patched — and compare the tables:

```bash
sha256sum stock.tables patched.tables
```

They must be identical. This gate is what caught every wrong-result trap
during development (TECHNICAL.md §5); it costs one stock-speed run and buys
certainty.

## 7. Scope / caveats

- Linux only (fork semantics, `SOCK_SEQPACKET`, `SCM_RIGHTS`, `/dev/shm`).
- Optimized and validated for **prime mode** (`FIRE6p`). Non-prime `FIRE6`
  builds and runs but was not the optimization target; the zygote serves it
  too, the FLINT prime fix simply never triggers there.
- MPI mode untouched and untested with these patches.
- Numbers in the reports are from a dual-socket Xeon Platinum 8468; your
  ceilings (sector width, memory bandwidth) will differ in detail, not in
  kind.
