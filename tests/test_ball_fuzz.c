/*
 * test_ball_fuzz.c
 *
 * B4 randomized inclusion fuzz for rb ball arithmetic against the exact
 * rational layer (rq_t) as oracle. Inputs are dyadic balls (exact dyadic
 * midpoint plus a power-of-two radius), so every interval endpoint is a
 * rational number and the exact Minkowski image of each operation can be
 * computed with rq_t. For thousands of random cases the suite checks:
 *
 *   INCLUSION: the computed ball contains the exact image interval.
 *   ACCURACY:  well-conditioned results keep close to the requested
 *              precision (no silent degradation).
 *
 * Containment of an oracle rational in a ball is decided with exact
 * integer arithmetic by materializing the ball endpoints (mid -/+ rad)
 * as rationals -- no floating point anywhere.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../include/rabin_errors.h"
#include "../include/rb.h"
#include "../include/rq.h"
#include "../include/rz.h"
#include "test_util.h"

/* --- rng ------------------------------------------------------------------ */

static uint64_t rng_state = 0xDE00000000000001ull;

static uint64_t rng_u64(void)
{
  rng_state ^= rng_state << 13;
  rng_state ^= rng_state >> 7;
  rng_state ^= rng_state << 17;
  return rng_state;
}

static int rng_range(int lo_incl, int hi_incl)
{
  return lo_incl + (int)(rng_u64() % (uint64_t)(hi_incl - lo_incl + 1));
}

/* --- helpers -------------------------------------------------------------- */

/* x *= 2^sh for |sh| < 2^31, exact (callers only shift so no bits drop). */
static void rz_scale(rz_t* x, int64_t sh)
{
  if (sh == 0 || rz_is_zero(x)) return;
  if (sh > 0) {
    rz_lshift(x, x, (int)sh);
  } else {
    rz_rshift(x, x, (int)(-sh));
  }
}

/* rz = 1 << k, k >= 0. */
static void rz_pow2(rz_t* r, int k)
{
  rz_set_u64(r, 1);
  if (k > 0) rz_lshift(r, r, k);
}

/* rq *= 2^sh exactly. */
static void rq_scale(rq_t* x, int64_t sh)
{
  rz_t t;
  rz_init(&t);
  if (sh >= 0) {
    rz_scale(&x->num, sh);
  } else {
    rz_pow2(&t, (int)(-sh));
    rz_mul(&x->den, &x->den, &t);
  }
  rq_normalize(x);
  rz_clear(&t);
}

/*
 * Materialize one endpoint mid + side*rad of a as an exact rational
 * (side = -1 lower, +1 upper), scaled to a common denominator.
 */
static void ball_bound_rq(rq_t* out, const rb_t* a, int side)
{
  i64 s = 0;
  if (a->e < 0 && -a->e > s) s = -a->e;
  if (a->rm != 0 && a->re < 0 && -a->re > s) s = -a->re;

  rz_t n, d, rad;
  rz_init_multi(&n, &d, &rad, NULL);
  rz_copy(&n, &a->m);
  rz_scale(&n, s + a->e);
  rz_set_u64(&rad, a->rm);
  rz_scale(&rad, s + a->re);
  if (side < 0) rz_sub(&n, &n, &rad);
  if (side > 0) rz_add(&n, &n, &rad);
  rz_pow2(&d, (int)s);
  rz_clear(&rad);

  rz_copy(&out->num, &n);
  rz_copy(&out->den, &d);
  rq_normalize(out);
  rz_clear_multi(&n, &d, NULL);
}

/* Exact predicate: does ball b contain rational x? */
static int ball_contains_rq(const rb_t* b, const rq_t* x)
{
  rq_t lo, hi;
  rq_init_multi(&lo, &hi, NULL);
  ball_bound_rq(&lo, b, -1);
  ball_bound_rq(&hi, b, +1);
  int ok = rq_cmp(x, &lo) >= 0 && rq_cmp(x, &hi) <= 0;
  rq_clear_multi(&lo, &hi, NULL);
  return ok;
}

/* Midpoint of a as an exact rational. */
static void ball_mid_rq(rq_t* out, const rb_t* a)
{
  rq_set(out, &a->m);
  rq_scale(out, a->e);
}

/* Radius of a as an exact rational (0 when exact). Value = rm * 2^re. */
static void ball_rad_rq(rq_t* out, const rb_t* a)
{
  if (a->rm == 0) {
    rq_set_u64(out, 0);
    return;
  }
  rz_set_u64(&out->num, a->rm);
  rz_set_u64(&out->den, 1);
  rq_scale(out, a->re);
}

/* Sets [out_lo, out_hi] = [mid - r, mid + r] exactly. */
static void ball_endpoints_rq(rq_t* out_lo, rq_t* out_hi, const rb_t* a)
{
  rq_t rad;
  rq_init(&rad);
  ball_mid_rq(out_lo, a);
  ball_rad_rq(&rad, a);
  rq_copy(out_hi, out_lo);
  rq_add(out_hi, out_hi, &rad);
  rq_sub(out_lo, out_lo, &rad);
  rq_clear(&rad);
}

/*
 * Random dyadic ball with at most 40-bit signed mantissa, exponent in
 * [e_lo, e_hi], and radius either zero or an exact power of two at
 * scale e + k with k in [k_lo, k_hi]. When mid_rq != NULL it receives
 * the exact midpoint.
 */
static void rand_ball(rb_t* a, rq_t* mid_rq, int e_lo, int e_hi, int k_lo,
                      int k_hi)
{
  uint64_t mm = rng_u64() & ((1ull << 40) - 1);
  if (rng_u64() & 1)
    rz_set_i64(&a->m, -(i64)mm);
  else
    rz_set_u64(&a->m, mm);
  if (rz_is_zero(&a->m)) rz_set_u64(&a->m, 1);
  a->e = rng_range(e_lo, e_hi);
  if (rng_u64() & 3) { /* 3/4 exact balls */
    a->rm = 0;
    a->re = 0;
  } else {
    a->rm = UINT64_C(0x8000000000000000); /* exact 2^(e + k) */
    a->re = a->e + rng_range(k_lo, k_hi) - 63;
  }
  if (mid_rq != NULL) ball_mid_rq(mid_rq, a);
}

static u64 rand_prec(void) { return (u64)rng_range(30, 120); }

/* assert: ball res contains the rational interval [lo, hi] */
#define ASSERT_CONTAINS_RANGE(res, lo, hi, tag)        \
  do {                                                 \
    TEST_ASSERT(ball_contains_rq((res), (lo)), (tag)); \
    TEST_ASSERT(ball_contains_rq((res), (hi)), (tag)); \
  } while (0)

/* --- fuzz cases ----------------------------------------------------------- */

TEST(fuzz_add_sub)
{
  rb_t a, b, r;
  rb_init_multi(&a, &b, &r, NULL);

  for (int i = 0; i < 400; i++) {
    rq_t alo, ahi, blo, bhi, lo, hi;
    rq_init_multi(&alo, &ahi, &blo, &bhi, &lo, &hi, NULL);

    rand_ball(&a, NULL, -70, 70, -100, -40);
    rand_ball(&b, NULL, -70, 70, -100, -40);
    ball_endpoints_rq(&alo, &ahi, &a);
    ball_endpoints_rq(&blo, &bhi, &b);

    u64 p = rand_prec();

    TEST_ASSERT(rb_add(&r, &a, &b, p) == RABIN_SUCCESS, "fuzz add ok");
    rq_add(&lo, &alo, &blo);
    rq_add(&hi, &ahi, &bhi);
    ASSERT_CONTAINS_RANGE(&r, &lo, &hi, "fuzz add inclusion");
    if (a.rm == 0 && b.rm == 0 && !rz_is_zero(&r.m)) {
      TEST_ASSERT(rb_rel_accuracy_bits(&r) >= (i64)p - 12, "fuzz add accuracy");
    }

    TEST_ASSERT(rb_sub(&r, &a, &b, p) == RABIN_SUCCESS, "fuzz sub ok");
    rq_sub(&lo, &alo, &bhi);
    rq_sub(&hi, &ahi, &blo);
    ASSERT_CONTAINS_RANGE(&r, &lo, &hi, "fuzz sub inclusion");

    rq_clear_multi(&alo, &ahi, &blo, &bhi, &lo, &hi, NULL);
  }

  rb_clear_multi(&a, &b, &r, NULL);
}

TEST(fuzz_mul)
{
  rb_t a, b, r;
  rb_init_multi(&a, &b, &r, NULL);

  for (int i = 0; i < 400; i++) {
    rq_t alo, ahi, blo, bhi, lo, hi, c0, c1, c2, c3;
    rq_init_multi(&alo, &ahi, &blo, &bhi, &lo, &hi, &c0, &c1, &c2, &c3, NULL);

    rand_ball(&a, NULL, -50, 50, -80, -20);
    rand_ball(&b, NULL, -50, 50, -80, -20);
    ball_endpoints_rq(&alo, &ahi, &a);
    ball_endpoints_rq(&blo, &bhi, &b);

    u64 p = rand_prec();
    TEST_ASSERT(rb_mul(&r, &a, &b, p) == RABIN_SUCCESS, "fuzz mul ok");

    /* Image of a box under (x,y) -> xy is spanned by the 4 corners. */
    rq_mul(&c0, &alo, &blo);
    rq_mul(&c1, &alo, &bhi);
    rq_mul(&c2, &ahi, &blo);
    rq_mul(&c3, &ahi, &bhi);
    const rq_t* c[4] = {&c0, &c1, &c2, &c3};
    const rq_t* mn = c[0];
    const rq_t* mx = c[0];
    for (int j = 1; j < 4; j++) {
      if (rq_cmp(c[j], mn) < 0) mn = c[j];
      if (rq_cmp(c[j], mx) > 0) mx = c[j];
    }
    rq_copy(&lo, mn);
    rq_copy(&hi, mx);
    ASSERT_CONTAINS_RANGE(&r, &lo, &hi, "fuzz mul inclusion");
    if (a.rm == 0 && b.rm == 0 && !rz_is_zero(&r.m)) {
      TEST_ASSERT(rb_rel_accuracy_bits(&r) >= (i64)p - 12, "fuzz mul accuracy");
    }

    rq_clear_multi(&alo, &ahi, &blo, &bhi, &lo, &hi, &c0, &c1, &c2, &c3, NULL);
  }

  rb_clear_multi(&a, &b, &r, NULL);
}

/* Positive-mantissa ball with radius well below one ulp: the lower
 * endpoint is then strictly positive (needed by div/inv domains). */
static void rand_ball_pos(rb_t* a)
{
  uint64_t mm = (rng_u64() & ((1ull << 30) - 1)) | 1;
  rz_set_u64(&a->m, mm);
  a->e = rng_range(-60, 60);
  if (rng_u64() & 1) {
    a->rm = UINT64_C(0x8000000000000000);
    a->re = a->e - 4 - rng_range(0, 30) - 63;
  } else {
    a->rm = 0;
    a->re = 0;
  }
}

TEST(fuzz_div_inv)
{
  rb_t a, b, r;
  rb_init_multi(&a, &b, &r, NULL);

  for (int i = 0; i < 400; i++) {
    rq_t alo, ahi, blo, bhi, lo, hi;
    rq_init_multi(&alo, &ahi, &blo, &bhi, &lo, &hi, NULL);

    rand_ball(&a, NULL, -50, 50, -80, -20);
    rand_ball_pos(&b);
    ball_endpoints_rq(&alo, &ahi, &a);
    ball_endpoints_rq(&blo, &bhi, &b); /* blo > 0 by construction */

    u64 p = rand_prec();

    TEST_ASSERT(rb_div(&r, &a, &b, p) == RABIN_SUCCESS, "fuzz div ok");
    /* x/y over the box with y strictly positive: min at xlo/yhi. */
    rq_div(&lo, &alo, &bhi);
    rq_div(&hi, &ahi, &blo);
    ASSERT_CONTAINS_RANGE(&r, &lo, &hi, "fuzz div inclusion");

    /* Accuracy guard: relative error of a/b is (rel_a + rel_b +
     * truncation), so the output cannot beat the WORSE input. */
    {
      i64 acc_a = a.rm != 0 ? rz_bit_length(&a.m) + a.e - a.re - 65 : (i64)p;
      i64 acc_b = b.rm != 0 ? rz_bit_length(&b.m) + b.e - b.re - 65 : (i64)p;
      i64 want = acc_a < acc_b ? acc_a : acc_b;
      if (want > (i64)p) want = (i64)p;
      TEST_ASSERT(rb_rel_accuracy_bits(&r) >= want - 12, "fuzz div accuracy");
    }

    TEST_ASSERT(rb_inv(&r, &b, p) == RABIN_SUCCESS, "fuzz inv ok");
    rq_inv(&lo, &bhi);
    rq_inv(&hi, &blo);
    ASSERT_CONTAINS_RANGE(&r, &lo, &hi, "fuzz inv inclusion");

    /* Accuracy guard: the output cannot be more accurate than the
     * input allows; require no meaningful loss beyond that bound. */
    if (b.rm != 0) {
      i64 in_acc = rz_bit_length(&b.m) + b.e - b.re - 65; /* log2(|mid|/rad) */
      i64 want = (in_acc < (i64)p) ? in_acc : (i64)p;
      i64 acc = rb_rel_accuracy_bits(&r);
      TEST_ASSERT(acc >= want - 12, "fuzz inv accuracy");
    }

    rq_clear_multi(&alo, &ahi, &blo, &bhi, &lo, &hi, NULL);
  }

  rb_clear_multi(&a, &b, &r, NULL);
}

/*
 * sqrt inclusion via squaring with lo >= 0: the true image
 * [sqrt(lo), sqrt(hi)] lies inside result [A, B] iff
 * A <= sqrt(lo)  <=>  A <= 0 or A*A <= lo, and
 * sqrt(hi) <= B  <=>  B >= 0 and B*B >= hi.
 * All comparisons stay exact over rq.
 */
TEST(fuzz_sqrt)
{
  rb_t a, r;
  rb_init_multi(&a, &r, NULL);

  for (int i = 0; i < 300; i++) {
    rq_t alo, ahi, A, B, AA, BB, zero;
    rq_init_multi(&alo, &ahi, &A, &B, &AA, &BB, &zero, NULL);
    rq_set_u64(&zero, 0);

    uint64_t mm = (rng_u64() & ((1ull << 40) - 1)) | 1;
    rz_set_u64(&a.m, mm);
    a.e = rng_range(-60, 60);
    if (rng_u64() & 1) {
      a.rm = UINT64_C(0x8000000000000000);
      a.re = a.e - 4 - rng_range(0, 30) - 63; /* radius < 1 ulp */
    } else {
      a.rm = 0;
      a.re = 0;
    }
    ball_endpoints_rq(&alo, &ahi, &a); /* alo >= 0 by construction */

    u64 p = rand_prec();
    TEST_ASSERT(rb_sqrt(&r, &a, p) == RABIN_SUCCESS, "fuzz sqrt ok");

    ball_bound_rq(&A, &r, -1);
    ball_bound_rq(&B, &r, +1);
    rq_mul(&AA, &A, &A);
    rq_mul(&BB, &B, &B);
    int lower_ok = rq_cmp(&A, &zero) <= 0 || rq_cmp(&AA, &alo) <= 0;
    int upper_ok = rq_cmp(&B, &zero) >= 0 && rq_cmp(&BB, &ahi) >= 0;
    TEST_ASSERT(lower_ok, "fuzz sqrt lower bound");
    TEST_ASSERT(upper_ok, "fuzz sqrt upper bound");

    /* Accuracy guard: sqrt halves relative error, so min(prec,
     * input accuracy) - slack is a safe bound. */
    {
      i64 in_acc = a.rm != 0 ? rz_bit_length(&a.m) + a.e - a.re - 65 : (i64)p;
      i64 want = (in_acc < (i64)p) ? in_acc : (i64)p;
      TEST_ASSERT(rb_rel_accuracy_bits(&r) >= want - 12, "fuzz sqrt accuracy");
    }

    rq_clear_multi(&alo, &ahi, &A, &B, &AA, &BB, &zero, NULL);
  }

  rb_clear_multi(&a, &r, NULL);
}

TEST(fuzz_pow)
{
  rb_t a, r;
  rb_init_multi(&a, &r, NULL);

  for (int i = 0; i < 250; i++) {
    rq_t alo, ahi, lo, hi, t, zero;
    rq_init_multi(&alo, &ahi, &lo, &hi, &t, &zero, NULL);
    rq_set_u64(&zero, 0);

    rand_ball(&a, NULL, -30, 30, -60, -20);
    ball_endpoints_rq(&alo, &ahi, &a);

    unsigned k = (unsigned)rng_range(0, 6);
    u64 p = rand_prec();
    TEST_ASSERT(rb_pow_u64(&r, &a, k, p) == RABIN_SUCCESS, "fuzz pow ok");

    /* Corners alo^k, ahi^k bound the image; order them. */
    rq_set_u64(&lo, 1);
    for (unsigned j = 0; j < k; j++) rq_mul(&lo, &lo, &alo);
    rq_set_u64(&hi, 1);
    for (unsigned j = 0; j < k; j++) rq_mul(&hi, &hi, &ahi);
    if (rq_cmp(&hi, &lo) < 0) {
      rq_copy(&t, &lo);
      rq_copy(&lo, &hi);
      rq_copy(&hi, &t);
    }
    /* For even k with 0 inside [alo, ahi], the true min is 0. */
    if ((k & 1) == 0 && rq_cmp(&alo, &zero) < 0 && rq_cmp(&ahi, &zero) > 0 &&
        rq_cmp(&zero, &lo) < 0) {
      rq_copy(&lo, &zero);
    }
    ASSERT_CONTAINS_RANGE(&r, &lo, &hi, "fuzz pow inclusion");
    if (a.rm == 0 && !rz_is_zero(&r.m)) {
      /* Condition number of x^k is k <= 6: a few extra bits of slack. */
      TEST_ASSERT(rb_rel_accuracy_bits(&r) >= (i64)p - 15, "fuzz pow accuracy");
    }

    rq_clear_multi(&alo, &ahi, &lo, &hi, &t, &zero, NULL);
  }

  rb_clear_multi(&a, &r, NULL);
}

/* --- entry point -----------------------------------------------------------
 */

int main(void)
{
  RUN_TEST(fuzz_add_sub);
  RUN_TEST(fuzz_mul);
  RUN_TEST(fuzz_div_inv);
  RUN_TEST(fuzz_sqrt);
  RUN_TEST(fuzz_pow);
  TEST_REPORT();
  return 0;
}
