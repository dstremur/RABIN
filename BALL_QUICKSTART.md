# Ball Arithmetic Quickstart (`rb_t`)

A ball is a real number **together with a proof of its own accuracy**: a
midpoint approximation plus a radius that is always rounded *up*. Every
RABIN ball operation is rigorous — the exact mathematical value provably
stays inside the returned ball, or the call fails with an error. No
hardware floats and no rounding-mode bookkeeping: rigor rides on the
exact `rz_t` integer layer.

This is the basic-usage guide. Full documentation (rigor model,
performance, thread safety, testing) is in `BALL.md`; the authoritative
API is `include/rb.h`.

## What a ball means

A ball is an interval written as *midpoint ± radius*:

```text
1.41421356237309504880168872420969807856 +/- <1e-37
```

Read it as: "the true value is within `1e-37` of the printed midpoint,
and that bound is proven, not estimated." The printed decimal is the
midpoint rounded *down* to the shown digits, and the bound covers both
the radius and the discarded fraction — so the true value is strictly
inside the stated bound.

A ball with radius 0 is **exact**: `89 exact` means the value is exactly
89, with no uncertainty at all. Exact inputs stay exact through
arithmetic until a rounding step is forced (see `prec` below).

## Build and link

```sh
make                                        # -> build/libbignum.a
cc -I include app.c build/libbignum.a -lm   # -lm is required
```

## Your first program

This program is complete and compilable as-is. It computes `sqrt(2)`
twice: once at a fixed precision, then with a doubling loop that keeps
raising `prec` until the ball itself certifies 300 bits of accuracy.

```c
#include <stdio.h>

#include "rb.h"

int main(void)
{
  rb_t two, root;
  rb_init_multi(&two, &root, NULL);

  rb_set_u64(&two, 2);       /* exact input: radius 0 */
  rb_sqrt(&root, &two, 128); /* sqrt(2), 128 midpoint bits */

  rb_print(&root); /* midpoint + provably-correct error bound */
  printf("certified accuracy: %lld bits\n",
         (long long)rb_rel_accuracy_bits(&root));

  /* Target a bit budget instead: double prec until the ball certifies
     enough accuracy (the pattern used in cmd/main.c). */
  u64 prec = 128;
  rabin_err_t err = rb_sqrt(&root, &two, prec);
  while (err == RABIN_SUCCESS && rb_rel_accuracy_bits(&root) < 300) {
    prec *= 2;
    err = rb_sqrt(&root, &two, prec);
  }
  printf("loop target 300 bits -> %lld bits (prec=%llu)\n",
         (long long)rb_rel_accuracy_bits(&root), (unsigned long long)prec);

  rb_clear_multi(&two, &root, NULL);
  return 0;
}
```

Actual output:

```text
1.41421356237309504880168872420969807856 +/- <1e-37
certified accuracy: 127 bits
loop target 300 bits -> 511 bits (prec=512)
```

Note the overshoot: `prec` is a *request* for midpoint bits, and the
achieved accuracy is whatever the ball certifies afterwards. Always
read `rb_rel_accuracy_bits()` after the call — never assume `prec`
bits of accuracy.

## `prec`: midpoint bits, not accuracy

Every lossy operation takes `u64 prec` as its last argument: the target
number of significant bits for the *midpoint*. The radius is a separate
quantity and is never capped by `prec`. If cancellation destroys
accuracy, the radius grows to honestly reflect it instead of the result
silently losing digits.

```c
rb_t a, b, r;
rb_init_multi(&a, &b, &r, NULL);
rb_set_i64(&a, 123456789);
rb_set_i64(&b, -123456700);
rb_add(&r, &a, &b, 64);
rb_print(&r); /* 89 exact — exact inputs, no truncation needed */
```

```text
89 exact
```

## Arithmetic and error checking

Result argument first, inputs after. Aliasing (`r == a`) is always
safe. Check every return code: on error the result ball is poisoned to
exact `0 ± 0`, so downstream math cannot consume garbage — but the
answer is lost, so check early.

```c
rb_t one, ten, r;
rb_init_multi(&one, &ten, &r, NULL);
rb_set_i64(&one, 1);
rb_set_i64(&ten, 10);
if (rb_div(&r, &one, &ten, 64) == RABIN_SUCCESS) {
  rb_print(&r); /* 0.099999999999999999 +/- <1e-17 */
}
```

```text
0.099999999999999999 +/- <1e-17
```

Division by a divisor that does not provably exclude zero returns
`RABIN_ERR_DIV_BY_ZERO`; `rb_sqrt` of a provably negative ball returns
`RABIN_ERR_INVALID_ARG`. Guard with the predicates when the input is
computed rather than known:

```c
if (rb_excludes_zero(&b)) rb_div(&r, &a, &b, 64); /* else DIV_BY_ZERO */
if (rb_is_nonneg(&a))     rb_sqrt(&r, &a, 64);    /* else INVALID_ARG */
```

## Inputs: exact, dyadic, and everything else

- **Integers** are exact: `rb_set_i64`, `rb_set_u64`, `rb_set_rz`.
- **`rb_set_str` accepts only exactly dyadic decimals** (`"0.5"`,
  `"1.25"` work; `"0.1"` is rejected with `RABIN_ERR_INVALID_ARG`).
  Midpoints are dyadic rationals, so a non-dyadic decimal has no exact
  representation.
- **Non-dyadic rationals**: compute them. `1/10` above is a certified
  ball containing the true value.
- **Arbitrary decimals**: bracket them with `rb_set_interval(lo, hi,
  prec)`, which returns the smallest ball (within 1 ulp at `prec`)
  covering `[lo, hi]`. Tighter brackets give more digits:

```c
rb_t lo, hi, x;
rb_init_multi(&lo, &hi, &x, NULL);
rb_set_i64(&lo, 999);
rb_set_i64(&hi, 10000);
rb_div(&lo, &lo, &hi, 64); /* 0.0999 */
rb_set_i64(&hi, 1001);
rb_set_i64(&x, 10000);
rb_div(&hi, &hi, &x, 64); /* 0.1001 */
rb_set_interval(&x, &lo, &hi, 64);
rb_print(&x); /* 0.099 +/- <1e-2 — contains 0.1 */
```

## Cancellation: the radius tells the truth

`1 + 2^-53 - 1` at `prec` 53 is the classic trap: the tiny addend is
below the working precision, so the intermediate rounds to `1` with a
radius of `2^-53`. Subtracting 1 then gives a ball with midpoint 0 and
radius `2^-53` — it *contains* 0, but it does not *prove* the result is
0. The ball says so instead of confabulating:

```c
rb_t a, b, r;
rb_init_multi(&a, &b, &r, NULL);
rb_set_i64(&a, 1);
rb_set_i64(&b, 1);
rb_div_2exp(&b, &b, 53); /* 2^-53 */
rb_add(&r, &a, &b, 53);  /* 1 +/- 2^-53 */
rb_sub(&r, &r, &a, 53);  /* 0 +/- 2^-53 */
printf("contains 0? %d\n", rb_contains_zero(&r)); /* 1 */
```

`rb_rel_accuracy_bits()` is *relative* to the midpoint, so it is
meaningless for a zero midpoint (it reports 0). For near-zero results,
ask `rb_contains_zero()` / `rb_contains()` instead of reading accuracy.

## Constants and transcendentals

Constants are computed on demand, cached, and certified. `rb_exp` and
`rb_ln` cap `prec` at 2^16; `rb_set_gamma` caps rigorous accuracy at
about 230 bits and states what it achieved.

```c
rb_t pi, one, e1, ln2;
rb_init_multi(&pi, &one, &e1, &ln2, NULL);
rb_set_pi(&pi, 64);
rb_print(&pi); /* 3.141592653589793238 +/- <1e-17 */
rb_set_i64(&one, 1);
rb_exp(&e1, &one, 64);
rb_print(&e1); /* 2.718281828459045235 +/- <1e-17 */
rb_set_ln2(&ln2, 64);
rb_print(&ln2); /* 0.693147180559945309 +/- <1e-17 */
rb_clear_constants(); /* free the cache before exit */
rb_clear_multi(&pi, &one, &e1, &ln2, NULL);
```

Domain preconditions are checked, not assumed: `rb_excludes_zero(b)`
before `rb_div`/`rb_inv`; `rb_is_nonneg(a)` before `rb_sqrt`;
`rb_is_pos(a)` with a multiplicatively narrow band before `rb_ln`; a
modest-radius input before `rb_exp`. Violations return an error rather
than guessing.

## Comparing and testing balls

Comparison is tri-state: overlapping balls are a result, not an error.

```c
rb_cmp_t c;
rb_cmp(&c, &a, &b);
/* RB_CMP_LESS / RB_CMP_GREATER / RB_CMP_EQUAL (exact balls only) /
   RB_CMP_UNKNOWN */
```

Useful predicates: `rb_is_exact`, `rb_is_exact_zero`, `rb_contains`,
`rb_intersects`, `rb_contains_zero`, `rb_excludes_zero`, `rb_is_pos`,
`rb_is_nonneg`, `rb_is_neg`, `rb_is_nonpos`. For human-readable output
use `rb_print` / `rb_get_decimal`; `rb_to_string` gives the exact raw
form `m*2^e +/- rm*2^re` for debugging.

## Lifecycle and thread safety

Pair `rb_init_multi(&a, &b, ..., NULL)` with
`rb_clear_multi(&a, &b, ..., NULL)`. If you used constants or
`rb_exp`/`rb_ln`, call `rb_clear_constants()` before exit for
leak-clean runs. Individual balls are per-object, so different threads
on different balls are safe; the constants cache is not thread-safe —
serialize requests or warm the cache before forking threads.

## The rules that matter

1. **Check every return code.** On error the result is poisoned to
   exact `0 ± 0`.
2. **`prec` is a request, not a guarantee.** Read
   `rb_rel_accuracy_bits()` afterwards; double `prec` until the ball
   certifies what you need.
3. **Exact stays exact.** Integer setters and exact arithmetic produce
   radius-0 balls; `rb_round()` is the only explicitly lossy primitive.
4. **The radius is never capped.** Cancellation grows it honestly.
5. **Guard domain-restricted ops** with the predicates above.
6. **`rb_set_str` is dyadic-only.** Compute or bracket other decimals.

## Where next

- `BALL.md` — full documentation: rigor model, API tour, error
  semantics, performance notes, thread safety, testing.
- `include/rb.h` — authoritative Doxygen API for every function.
- `tests/test_ball_*.c`, `tests/test_rump.c` — executable examples
  (run the individual suites, e.g. `make test_ball_arith`); `cmd/main.c`
  — the `sqrt(2)` demo.
