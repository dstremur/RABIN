# Ball Arithmetic in RABIN (`rb_t`)

Rigorous midpoint–radius ball arithmetic over the reals, built on top of the
exact bignum integer layer (`rz_t`). A ball carries a value **together with a
proof of its own accuracy**: every result provably contains the exact
mathematical value, no matter how long a computation runs.

This is Phase 8 of `PLAN.md`. The public API is `include/rb.h`; the
implementation lives in `src/ball/`.

---

## 1. Why balls?

Floating point computes *a number*. Interval arithmetic computes *a set that
contains the number*. Ball arithmetic (midpoint–radius, as popularized by
Arb) takes the pragmatic middle: a central approximation plus a radius bound.
It is dramatically simpler to use correctly than sign/endpoint interval
arithmetic — there is no interval explosion, no directed-rounding-mode
bookkeeping — yet every bit it reports is trustworthy.

Classic failure modes that naive arithmetic gets *confidently wrong* — Rump's
polynomial, Muller's recurrence, `sqrt(0)` domain handling, `1 + tiny - 1`
catastrophic absorption — are all exercised in `tests/test_rump.c`, and the
ball layer either encloses the true value or refuses to answer. It never
confabulates.

The two design pillars of this implementation:

1. **The exactness comes from `rz_t`.** All midpoint arithmetic is done with
   arbitrary-precision *exact* integer operations, then rounded once with an
   accounted-for charge. Nothing relies on hardware rounding modes, and no
   hardware float appears anywhere in the rigor path.
2. **A radius, once charged, is never trusted to shrink by luck.** Rounding
   of the radius is always upward, and every lossy step adds its own
   conservative charge.

---

## 2. Representation

```c
typedef struct {
  rz_t    m;   // midpoint mantissa (arbitrary precision, sign-magnitude)
  int64_t e;   // midpoint binary exponent
  uint64_t rm; // radius mantissa, always rounded up; 0 means exact
  int64_t re;  // radius binary exponent
} rb_t;
```

The ball represents the set of reals

```
{ x ∈ ℝ : |x − m·2^e| ≤ rm·2^re }
```

Invariants maintained by the library:

| Invariant | Meaning |
|---|---|
| `rm` normalized (`bit 63 set`) or `rm == 0` | the radius always carries full 64-bit significance; `rm == 0` means the ball is **exact** |
| `m == 0` implies `e == 0` | a single canonical form for the zero midpoint |
| radius always rounded **up** | the enclosure is never optimistic |
| exponents within `[RB_EXP_MIN, RB_EXP_MAX]` (±2⁵³) | exponent overflow is reported as `RABIN_ERR_OVERFLOW`, never wrapped silently |

The midpoint mantissa is a full `rz_t`, so midpoint *precision* is
unbounded — what bounds it is your chosen working precision `prec`, below.

### Working precision

Every lossy operation takes `u64 prec` as its last argument: the target
number of significant bits for the *midpoint*. The radius is a separate
quantity and is not capped by `prec` — if cancellation destroys accuracy,
the radius grows to honestly reflect it, rather than the result silently
losing digits.

---

## 3. The rigor model

Every operation follows the same recipe:

```
exact rz/rm integer computation  →  one truncation to prec midpoint bits
                                 →  ulp/sticky charge into the radius
                                 →  input radii propagated (scaled, rounded up)
```

- **`ball_truncate()` is the only lossy primitive** (internal; `rb_round()`
  is its public wrapper). Every arithmetic operation truncates its exact
  midpoint through it, charging every discarded bit (rounded up) into the
  radius, so the output interval always contains the input interval.
- **Truncation charges are exact powers of two.** Because the pre-rounding
  computation is done exactly on integers, the size of what was thrown away
  is known exactly — no statistical hand-waving, no "one ulp maybe".
- **Domain errors are loud.** Division by a non-provably-nonzero divisor
  returns `RABIN_ERR_DIV_BY_ZERO`; `sqrt` of a provably negative band
  returns `RABIN_ERR_INVALID_ARG`. In every error path the result ball is
  *poisoned* to the exact `0 ± 0` so an ignored error code cannot smuggle
  garbage into downstream math.
- **Predicates answer only what is provable.** `rb_cmp()` returns the
  tri-state `rb_cmp_t`; overlapping balls yield `RB_CMP_UNKNOWN` — a result,
  not an error. `RB_CMP_EQUAL` only ever means two *exact* equal balls.

---

## 4. Quick start

```c
#include <stdio.h>
#include "rb.h"

int main(void) {
  rb_t x, y, s;
  rb_init_multi(&x, &y, &s, NULL);

  rb_set_str(&x, "1.25");                 // exact (dyadic decimal)
  rb_set_i64(&y, 3);                      // exact
  rb_add(&x, &x, &y, 256);                // x = 4.25, still exact
  rb_sqrt(&s, &x, 256);                   // sqrt(4.25) to 256 midpoint bits

  rb_print(&s);   // "2.06155281280883027491...1731687 +/- <1e-75"
  printf("accuracy: %lld bits\n", (long long)rb_rel_accuracy_bits(&s));

  rb_clear_multi(&x, &y, &s, NULL);
  return 0;
}
```

Compile: `cc -I include app.c build/libbignum.a -lm`.

---

## 5. API tour

All functions return `rabin_err_t`, take results first, and allow aliasing
(`r == a` is always safe).

### Lifecycle

| Function | Notes |
|---|---|
| `rb_init`, `rb_init_multi` | `rb_init_multi(&a, &b, ..., NULL)` for variadic init |
| `rb_clear`, `rb_clear_multi` | release midpoint storage |
| `rb_swap` | O(1) |

### Construction and conversion

| Function | Notes |
|---|---|
| `rb_set`, `rb_set_rz`, `rb_set_i64`, `rb_set_u64` | exact |
| `rb_round(r, a, prec)` | **the only explicitly lossy primitive** (public wrapper over `ball_truncate()`); charges all dropped bits upward into the radius |
| `rb_set_str` | terminating decimals, stored *exactly* — only those that are exactly dyadic (`0.5`, `1.25`, `255e-2`); `0.1` is rejected with `RABIN_ERR_INVALID_ARG` (see `rb_set_interval` below) |
| `rb_set_interval(r, lo, hi, prec)` | smallest ball (within 1 ulp at `prec`) covering `[lo, hi]`; the way to enclose an arbitrary decimal like `0.1` |

### Arithmetic (midpoint rounded to `prec` bits; radius rigorous)

| Function | Radius behavior |
|---|---|
| `rb_add`, `rb_sub` | ρ = α + β (+1 ulp, +sticky); absorption folds the whole negligible addend's magnitude (and its radius) into ρ |
| `rb_mul`, `rb_sqr` | ρ = β·\|a\| + α·\|b\| + α·β + charge |
| `rb_div`, `rb_inv` | **requires** `rb_excludes_zero(b)`; ρ scaled by the worst case inside the divisor band |
| `rb_sqrt` | **requires** `rb_is_nonneg(a)`; cancellation at zero handled (`sqrt(0) = 0`) |
| `rb_pow_u64` | exact powers of two fast path; general case via radius-growth bound, exponent bounded (≤ 2²⁴) |

### Exact operations (no `prec`, no rounding, no growth beyond input radii)

`rb_neg`, `rb_abs`, `rb_mul_2exp`, `rb_div_2exp`.

### Predicates and relations

| Function | Question answered |
|---|---|
| `rb_is_exact`, `rb_is_exact_zero` | is the radius zero? |
| `rb_contains_zero`, `rb_excludes_zero` | sign of the band w.r.t. 0 |
| `rb_is_pos`, `rb_is_nonneg`, `rb_is_neg`, `rb_is_nonpos` | provable sign |
| `rb_contains(a, b)`, `rb_intersects(a, b)` | interval relations, exact dyadic bound arithmetic |
| `rb_equal(a, b)` | identical representation-level value |
| `rb_cmp(&out, a, b)` | `rb_cmp_t`: LESS / GREATER / EQUAL (exact) / **UNKNOWN** |
| `rb_rel_accuracy_bits` | certified relative accuracy in bits (diagnostics, thresholds) |

### Output (the only printing APIs)

| Function | Output |
|---|---|
| `rb_get_decimal(a, out, cap)` | certified decimal: midpoint rounded **down** to `d` fractional digits, `d` derived from certified accuracy (capped at 4096), plus a proven error bound ` +/- <1e-k` computed by exact integer arithmetic. Exact balls print their complete finite expansion (no `0.999…` artifacts). |
| `rb_print` | same to stdout; falls back to the debug form `m*2^e ± rm*2^re` for magnitudes beyond the render caps |
| `rb_to_string` | raw, nothing-rounded debug form into a caller buffer |

The printed `± <1e-k` bound holds for the *strict* `<` as printed, because
the rounded-down midpoint plus the radius are both folded into it.

### Constants (cached)

| Function | Method |
|---|---|
| `rb_set_pi` | BBP series, positive-term tail bound |
| `rb_set_ln2` | `ln 2 = Σ 2⁻ᵏ/k`, fixed-point with rigorous tail |
| `rb_set_e` | `e = A/N! + R` with exact Horner `A = Σ N!/k!`, `N` minimal with `N! ≥ 2^w` |
| `rb_set_gamma` | Euler–Maclaurin at N = 2¹³ through B₁₆; the remainder bound caps rigorous accuracy at ≈ 230 bits — the returned ball *states* the achieved accuracy |

All constants are computed by fixed-point integer series with the floor bias
and tail bound accounted in the same units — no floating point anywhere.

Constants live in a lazily-initialized global cache: requests at or below
cached precision are served from it, higher precision recomputes. Call
`rb_clear_constants()` before your program exits if you want the cache
itself leak-clean (valgrind/ASan). The `static __thread` scratch objects
are deliberately never freed — warm-limb reuse beats free-and-realloc —
so valgrind's default leak classes stay quiet while
`--show-leak-kinds=all` lists them as still-reachable.

### Transcendentals

All series stop only when the rigorous remainder bound drops below the guard
target; guard bits scale with `prec` internally.

| Function | Method |
|---|---|
| `rb_exp` | binary reduction `x = k·ln2 + y`, `|y| < 1`, Taylor series with ratio-test tail bound; `2^k` applied exactly. The input radius must be small enough that `y` is provably in (−1, 1) — otherwise `RABIN_ERR_INVALID_ARG`, never a guess. |
| `rb_ln` | `x = 2^k·p`, `p ∈ [1,2)`, then `ln p = 2·atanh((p−1)/(p+1))`; input band must be multiplicatively narrow (`|z| < 3/4`), else error. |
| `rb_agm` | Brent–Salamin AGM; returns the certified enclosure `[bₙ, aₙ]` of the iteration, so the two-sided convergence of Gauss's AGM *is* the error bound. |

`rb_ei` / `rb_li` and GRH-bound helpers are planned (Phase 8, **B8**) and not
yet implemented.

---

## 6. Error semantics at a glance

| Condition | Result |
|---|---|
| NULL pointer anywhere | `RABIN_ERR_NULL_PTR` |
| `prec == 0`, bad arguments | `RABIN_ERR_INVALID_ARG` |
| divisor not provably nonzero (`rb_div`, `rb_inv`) | `RABIN_ERR_DIV_BY_ZERO` |
| `rb_sqrt` of provably negative band | `RABIN_ERR_INVALID_ARG` |
| exponent or series magnitude out of range | `RABIN_ERR_OVERFLOW` |
| allocation failure | `RABIN_ERR_OUT_OF_MEMORY` |
| any error from a result-producing function | result ball poisoned to exact `0 ± 0` |

Printing is confined to `rb_print()` / `rb_get_decimal()` /
`rb_to_string()` — errors never leak to stdout.

---

## 7. Performance notes

Design goal from the spec: *"as simple as possible without losing
performance."* There are deliberately no clever fast paths that could
jeopardize rigor — the rigor model **is** the performance model:

- **Steady state is allocation-free.** The core operations (add/sub/mul and
  their radius algebra) do not call `malloc` in steady state: `rz_t` grows
  geometrically (size/capacity), and the ball layer reuses `static __thread`
  scratch objects (in `rb.c`/`rb_arith.c`) whose warm limbs survive across
  calls instead of per-op temporaries.
- **Measured cost** (exact 64-bit operands, release build, stress sweep
  32–2048 bits): `rb_add` ≈ 30 ns, `rb_mul` ≈ 35–40 ns, `rb_div` ≈ 440 ns
  at 32 bits growing to ≈ 1.4 µs at 2048 bits — division is inherently
  ~700–900× a hardware double op (three bignum divisions per `rb_div`).
- Exact operands stay exact with no radius work at all (`rm == 0` fast
  paths), which covers integer-heavy workflows.

### Thread safety

- Individual balls are per-object: different threads on different balls are
  safe.
- Scratch state is `static __thread` — per-thread by construction, so no
  locking and no cross-thread interference; each thread pays its own small
  one-time scratch setup.
- The **constants cache is not thread-safe**. Serialize constant requests or
  warm the cache (`rb_set_pi` etc.) before forking threads. Note that
  `rb_exp`/`rb_ln` internally request `rb_set_ln2` at their working
  precision, so concurrent transcendental calls touch the cache too:
  warming ln2 at a precision ≥ every planned request makes those cache
  hits read-only and safe; a request above the warmed precision
  recomputes and races.

---

## 8. Testing and verification

The rigor claims are tested, not asserted. Ten suites cover the module:

| Suite | What it proves |
|---|---|
| `test_ball_mag` (B0) | radius-magnitude algebra: sticky/ceil shifts vs brute-force oracle |
| `test_ball_core` (B1–B2) | lifecycle, construction, exact ops, containment relations |
| `test_ball_arith` (B3) | mul/div/sqrt/pow radius bounds vs exact arithmetic |
| `test_ball_fuzz` (B4) | randomized inclusion fuzz against exact `rq_t` rationals |
| `test_ball_constants` (B5) | digit-window containment vs published decimals |
| `test_ball_trsc` (B6) | `exp`/`ln`/`agm` against oracles in both directions |
| `test_ball_print` (B7) | certified decimal output (rounding direction, `<1e−k` bounds) |
| `test_ball_stress` (B7) | performance + no-allocation steady state (internal) |
| `test_ball_showcase` (B7) | `pi`, `e`, `e^pi` pinned to 10000 independently verified digits at prec 34000 (nightly only, not in `test_quick`) |
| `test_rump` (B7) | torture suite: Rump polynomial, exponent-gap absorption, Ramanujan near-integer, aliasing, zero-straddling domains, Muller's recurrence — all judged against exact `rz_t`/`rq_t` oracles |

Run:

```sh
make test_quick        # everything, including all ball suites
make test_rump         # just the torture suite
make test-san TEST=test_ball_fuzz     # ASan+UBSan
make test-valgrind TEST=test_ball_stress
```

The fuzz and rump suites check the one property that matters:
**the exact rational value is inside every returned ball, or the library
refused with an error.** `test_rump` also documents (with output) *why*
plain double arithmetic fails these cases, as a teaching artifact.

---

## 9. File map

```
include/rb.h                    public API (Doxygen)
src/ball/
  rb.c                          lifecycle, construction, rounding, predicates
  rb_arith.c                    add/sub/mul/sqr/div/inv/sqrt/pow
  rb_internal.h                 shared internal helpers (raw radius ops)
  rb_constants.c                pi, ln2, e, gamma, agm + lazy cache registry
  rb_transcendental.c           exp, ln
  rb_util.{c,h}                 radius-magnitude (rb_mag) algebra, clamped i64 helpers
tests/test_ball_*.c tests/test_rump.c   suites above
```

---

## 10. Limitations & roadmap

- **Not constant-time, not cryptographic.** Radii and runtimes depend on
  values. This is a numerical-verification tool.
- **Magnitude caps**: exponents ±2⁵³; `exp`/`ln` inputs beyond 2²⁴ scale
  report overflow rather than grinding for days, and their `prec` is
  capped at 2¹⁶ so a single call can never run for hours.
- `rb_set_gamma` caps at ≈ 230 rigorous bits (Euler–Maclaurin remainder
  cost); the ball states its achieved accuracy rather than lying.
- Trig functions, `pow` with ball exponents, arbitrary-decimal parsing
  (`rb_set_str` is dyadic-exact only) are out of scope for Phase 8.
- **B8** (next): `rb_ei` / `rb_li` and GRH-bound helpers.

@see `include/rb.h` (authoritative API), `PLAN.md` Phase 8.
