# Technical notes — what was changed, why, and what we measured

Audience: people who work on FIRE-class IBP reducers and want the mechanisms,
not just the speedup table. Everything below was measured in prime mode
(`FIRE6p`) on Linux (dual-socket Xeon Platinum 8468), on a 13-topology suite of
one- and two-loop families with 2–9 propagators; the workhorse numbers quote the
heaviest case (9-propagator two-loop, ~120 590-step Laporta reduction) and the
second-heaviest (7-propagator). The HTML reports in `reports/` carry the
full curves and plots; this file is the engineer's summary.

Throughout, "stock" = upstream FIRE 6.5.2 (`51bd31a`) built with
`--enable-zstd --enable-debug`, same machine, same configs (fermat backend, as
shipped). "Patched" = this branch plus the fuel patch
(`extra/fuel-flint-prime-fixes.patch`).

---

## 1. Where a stock prime-mode reduction actually spends its time

Profiling a 0.9-second-scale problem end to end shows the *algebra is not the
bottleneck* in stock FIRE prime mode — process and parse overhead is:

| cost | mechanism | share (1 core, heaviest topo) |
|---|---|---|
| `fer64` evaluator processes | prime mode forks `#fthreads` fermat processes *per FLAME invocation*, then never sends them work (modular arithmetic is inline in `COEFF`) | dominates short reductions; causes the >8-core regression and the ~1.8/s concurrency wall |
| per-sector `fork+execv(FLAME6p)` | ~10 ms each: ~8 ms C++ static initialization spread over all translation units + ~5.5 ms config re-parse; ~40 sectors ⇒ ~half the 1-core wall | ~45 % |
| parent's serial DB shuttle | level prefill + substitution copying through kyotocabinet on NVMe | ~26 % at 8 cores |
| actual elimination kernel | forward elimination, substitution, sorting | the part worth keeping |

The five changes attack exactly these, in order of leverage.

## 2. The changes

### 2.1 FLINT in-process backend, made *correct* in prime mode (fuel patch)

`#calc flint` makes fuel evaluate coefficients in-process (FLINT `nmod`),
eliminating every external `fer64` fork. Stock FLINT mode, however, produces
**wrong reductions** in prime mode, which is presumably why it wasn't usable.
Two latent bugs:

1. `flint::evaluateInternal` honored the caller's `modular` flag; FIRE's
   prime-mode `simplify` calls pass `modular=false` for parse-stage strings, so
   FLINT evaluated them over **Q** while fermat (which ignores the flag) worked
   mod p. Different coefficient values ⇒ different pivots ⇒ wrong masters.
   Fix: if a prime modulus was set at init, *always* take the modular path.
2. FIRE writes products/powers by **juxtaposition** — `(7115)(1)` means
   `7115·1`, `(x)(x)(x)` means `x³`. fuel's generic parser had no implicit
   multiplication rule and silently *dropped the base* (`-2(1)` → `-1`).
   Fix: insert an explicit `*` when `(` follows an operand.

Effect: ~5× single-thread on the heaviest topology, and — because no processes
are forked — concurrent invocations stop destroying each other (stock walls at
~1.8 integrals/s on 96 cores from fork storms; patched reaches 53.8/s,
93–99 % parallel efficiency up to 32 concurrent).

### 2.2 Prime-mode default `#fthreads = 1` (`#ifdef PRIME`)

Even with fermat, the prime-mode evaluator pool is *idle* (`fuel_time == 0` on
every run we profiled). Stock defaults `#fthreads` to `#threads`, forking N
idle `fer64`s per invocation with O(N) serial startup. The patched default is
1 in prime builds only; an explicit `#fthreads` is honored unchanged.

### 2.3 Zygote fork-server (`FIRE_NO_ZYGOTE=1` reverts)

FIRE forks+execs a fresh `FLAME6p` per sector. execv re-pays dynamic-linker
relocation (negligible, ~0.2 ms) and **C++ static initialization (~8 ms,
spread across all TUs — not attributable to any one constructor)**, plus
config re-parse (~5.5 ms). The patch forks a *single-threaded* zygote at main
entry (before threads exist ⇒ fork is async-signal-safe); the parent sends
sector requests over a `SOCK_SEQPACKET` socketpair with an `SCM_RIGHTS`
done-pipe; the zygote forks workers that call `flame_main()` directly — no
execv, no static init, no parse. Workers run in **standalone mode**
(`--thread -1`, evaluate locally) because the parse stage *does* use the
parent pipe in piped mode — "the pipe is unused in prime mode" is true only of
the reduction stage (we learned this the hard way; see §5).

The zygote explicitly `waitpid`s workers and the parent reaps the zygote at
exit, so external children-max-RSS accounting (e.g. `/usr/bin/time -v`)
remains truthful.

### 2.4 Warm zygote (`FIRE_NO_WARM_ZYGOTE=1` reverts)

The remaining per-worker cost was parse: each worker re-read the
sector-independent IBP templates. The zygote now runs the template part of
`parse_config` **once** before its fork loop; workers inherit the parsed image
and perform only a per-sector fixup (notably loading *their own sector's*
`#lbases`). Semantic constraint discovered by our byte-identical gate: a
worker must **not** see other sectors' `lbases/dbases/ibases` — preloading all
of them changes which rules fire and alters the reduction path (steps
120 562 ≠ 120 590, different tables). Sector-own loading preserves
byte-identical output.

### 2.5 tmpfs sector databases (config-level: `#database /dev/shm/...`)

The parent's two serial phases (level prefill, substitution copying) shuttle
sector databases through kyotocabinet + fdatasync. On tmpfs the fsync is free:
−35 % at 8 cores, −21 % at 1 core on the heaviest topology. FIRE creates and
cleans a per-PID subdirectory; size the tmpfs for your problem (tens of MB for
our suite; multi-GB Laporta jobs need care).

### Cumulative effect (heaviest topology, seconds)

| stage | 1 core | 8 cores |
|---|---|---|
| stock (fermat) | 8.98 | 4.93 |
| + FLINT backend | 1.67 | 0.78 |
| + zygote | 1.12 | 0.56 |
| + tmpfs DB | 0.97 | 0.44 |
| + warm zygote | **0.91** | **0.38** |

## 3. Two latent upstream deadlocks (fixed; independently useful)

1. **`fthreads /= threads → 0`.** A FLAME child divides the evaluator count by
   the worker count. If `fthreads < threads` the result is 0 — a *standalone*
   child then waits forever on an `f_result` no worker will produce. Stock
   defaults made this unreachable; any config/default change exposes it.
   Fixed with a ≥1 clamp at both division sites.
2. **Lost wakeup in f-worker teardown.** Shutdown set `f_stop = true` and
   called `notify_all()` **without holding the predicate mutex**. A worker
   that had just checked the predicate (under the lock) but not yet blocked
   misses the notification ⇒ `join()` hangs. Making the flag atomic is *not*
   sufficient (we reproduced the hang with an atomic flag). The fix is the
   classic fence: take and drop the predicate mutex (empty critical section)
   between writing the flag and notifying — applied at all three teardown
   sites. 240/240 stress runs clean afterwards.

   Debugging trick that found it: send `SIGSEGV` to the *specific stuck tid*
   via `tgkill` so FIRE's debug handler prints that thread's backtrace, then
   `addr2line -fC` the offsets.

## 4. Why the speedup curve flattens: the sector-width ceiling

Prime-mode FIRE parallelizes across sectors with hard level-by-level barriers.
For the heaviest topology the total sector work is ~1.0 s against a critical
path of ~0.34 s ⇒ a structural speedup ceiling of **2.95×** no matter how many
cores you add. The patched binary reaches 81–96 % of that ceiling (2.39× at
8 cores); the remaining loss is the parent's serial residue. Two verified
facts about the ceiling:

- A dependency-DAG scheduler (start a sector as soon as its inputs are ready,
  ignoring levels) is worth only **~2 %**: the real dependency chain runs
  through every level's heaviest sector. Verified negative — don't re-derive.
- More cores per *single* integral beyond ~8 are wasted by structure, not by
  implementation. The productive way to spend a big machine is concurrency
  (independent integrals: near-linear to 32-way) or batch mode (§6).

## 5. Negative results & traps (read before hacking FIRE yourself)

| idea | verdict | why |
|---|---|---|
| DAG/eager sector scheduling | ~2 % | critical path passes through every level's heaviest sector |
| in-memory sector table (bypass kyotocabinet) | neutral | CacheDB is already in-memory; cost is list construction, not the DB. Left in as opt-in `FIRE_MEMTABLE=1` |
| preloading **all** sectors' lbases/dbases/ibases into the warm zygote | **WRONG RESULTS** | other sectors' rules become visible and change the reduction path. Caught only by a byte-identical-tables gate — *run one* |
| "the parent↔child pipe is vestigial in prime mode" | half-true | true for the reduction stage, false for the parse stage (`calc_wrapper` writes sbases coefficients to the parent). Cost us a SIGSEGV |

## 6. Same-topology batch reduction (the biggest lever for production use)

Laporta cost is set by the touched sector cone + seed set, **not** by the
target count: one run with N targets in `#integrals` shares every sector
elimination. Measured (heaviest topology, patched binary):

| N targets | one batched run | vs N × single |
|---|---|---|
| 1 | 0.43 s | 1× |
| 100 | 0.71 s | 61× |
| 2000 | 1.17 s | **746×** (0.6 ms/integral marginal) |

2000/2000 master decompositions validated coefficient-by-coefficient. A single
batched run saturates at ~8–16 threads (sector-width again), so on big
machines shard targets across concurrent batched runs; sharding duplicates the
shared elimination, so it pays off increasingly as N grows. Throughput ladder
on the same 2000-integral workload: stock serial 0.7/s → stock concurrent wall
1.8/s → patched concurrent 53.8/s → stock batch 163/s → **patched batch
1754/s**.

## 7. Validation methodology (how we kept ourselves honest)

1. **Validity first**: every candidate change must keep every reduction
   correct vs. independent ground truth — a faster wrong answer is worthless.
   Two of our own "wins" died at this gate before shipping.
2. **Byte-identical tables**: with fixed inputs, patched output must equal
   stock output bit-for-bit (SHA-256). This is what caught the §5 semantic
   trap; we recommend it to anyone modifying FIRE internals.
3. **Confirm at depth**: speedups measured on a handful of targets evaporate;
   confirm on ≥15 % of the full target set before believing them.
4. Time with `taskset` pinning + `/usr/bin/time -v` (wall + children-max-RSS),
   medians of repeated runs, on an otherwise idle machine.

## 8. Remaining headroom (open to whoever picks this up)

At 1 core on the heaviest topology the patched profile is now ~⅔ elimination
kernel: forward 0.31 s (point-get 0.125, add-to 0.082, iteration misc 0.10),
apply/substitute 0.135 s, sort 0.075 s, split 0.089 s. The open levers, in
order of our estimate of value:

1. cache-friendly data structures in the hot merge (`list`→vector/flat),
2. batch sharding × concurrency for very large N (engineering, no C++),
3. speculative parallelism *inside* a sector's level — the only path that
   raises the 2.95× ceiling itself,
4. the parent's serial residue, which binds at ≥16 cores.
