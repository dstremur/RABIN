/*
 * test_ball_arith.c
 *
 * B2/B3 tests for rb ball arithmetic: rigor of add/sub/mul/sqr/inv/div/
 * sqrt/pow_u64. For every operation the tests check (a) INCLUSION: the
 * known exact value (or the Minkowski enclosure of the exact input
 * intervals) stays inside the computed ball, and (b) TIGHTNESS: the
 * radius is only a few ulps beyond the analytically expected
 * propagation, so results do not silently degrade. Domain-error paths
 * must poison the result to the exact zero ball.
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
#include "../include/rz.h"
#include "test_util.h"

/* --- helpers -------------------------------------------------------------- */

static uint64_t rng_state = 0x9E3779B97F4A7C15ull;

static uint64_t rng_u64(void)
{
  rng_state ^= rng_state << 13;
  rng_state ^= rng_state >> 7;
  rng_state ^= rng_state << 17;
  return rng_state;
}

/* Attach exact power-of-two radius 2^k (normalized: 2^63 * 2^(k-63)). */
static void set_pow2_radius(rb_t* a, int64_t k)
{
  a->rm = UINT64_C(0x8000000000000000);
  a->re = k - 63;
}

/* Set radius exactly to m * 2^s (m < 2^63, aligned to bit 63). */
static void set_radius_bits(rb_t* a, uint64_t m, int64_t s)
{
  if (m == 0) {
    a->rm = 0;
    a->re = 0;
    return;
  }
  int bl = 64;
  while (bl > 1 && !(m & (UINT64_C(1) << (bl - 1)))) bl--;
  int sh = 64 - bl;
  a->rm = m << sh;
  a->re = s - sh;
}

/* Build the exact ball with value m * 2^e (mantissa copied). */
static void set_ball_exact(rb_t* r, const rz_t* m, int64_t e)
{
  rz_copy(&r->m, m);
  r->e = e;
  r->rm = 0;
  r->re = 0;
}

/* rz = 1 << k for k >= 0. */
static void rz_pow2(rz_t* r, int k)
{
  rz_set_u64(r, 1);
  if (k > 0) rz_lshift(r, r, k);
}

/* Weight of the top radius bit: bitlen(rm) + re; INT64_MIN if exact. */
static int64_t rad_top_exp(const rb_t* a)
{
  if (a->rm == 0) return INT64_MIN;
  int bl = 0;
  uint64_t v = a->rm;
  while (v) {
    bl++;
    v >>= 1;
  }
  return (int64_t)bl + a->re;
}

/* Poison check: exact zero ball. */
static int is_poison(const rb_t* a)
{
  return rb_is_exact_zero(a) && a->rm == 0;
}

/* Assert that res contains the exact point m * 2^e. */
#define ASSERT_CONTAINS_EXACT(res, m_rz, e_val, tag) \
  do {                                               \
    rb_t _x;                                         \
    rb_init(&_x);                                    \
    set_ball_exact(&_x, (m_rz), (e_val));            \
    TEST_ASSERT(rb_contains((res), &_x), (tag));     \
    rb_clear(&_x);                                   \
  } while (0)

/* Assert lo*2^-K and (lo+1)*2^-K are both inside res: the true value is
 * trapped between them and res is an interval, so it must be inside. */
#define ASSERT_TRAPPED(res, lo_rz, K, tag)              \
  do {                                                  \
    ASSERT_CONTAINS_EXACT((res), (lo_rz), -(K), (tag)); \
    rz_t _hi;                                           \
    rz_init(&_hi);                                      \
    rz_add_u64(&_hi, (lo_rz), 1);                       \
    ASSERT_CONTAINS_EXACT((res), &_hi, -(K), (tag));    \
    rz_clear(&_hi);                                     \
  } while (0)

/* floor(2^K * p / q) for u64 p, q into rz out. */
static void rational_scaled_floor(rz_t* out, u64 p, u64 q, int K)
{
  rz_t num, rp, den, rem;
  rz_init_multi(&num, &rp, &den, &rem, NULL);
  rz_pow2(&num, K);
  rz_set_u64(&rp, p);
  rz_mul(&num, &num, &rp);
  rz_set_u64(&den, q);
  rz_divmod(out, &rem, &num, &den);
  rz_clear_multi(&num, &rp, &den, &rem, NULL);
}

/* --- tests ---------------------------------------------------------------- */

TEST(add_exact)
{
  rb_t a, b, r, want;
  rb_init_multi(&a, &b, &r, &want, NULL);

  rb_set_i64(&a, 123456789);
  rb_set_i64(&b, -123456700);
  TEST_ASSERT(rb_add(&r, &a, &b, 64) == RABIN_SUCCESS, "add ok");
  rb_set_i64(&want, 89);
  TEST_ASSERT(rb_is_exact(&r), "add exact stays exact");
  TEST_ASSERT(rb_contains(&r, &want) && rb_contains(&want, &r), "add value");

  rb_set_i64(&a, 1);
  rb_set_i64(&b, -1);
  TEST_ASSERT(rb_add(&r, &a, &b, 64) == RABIN_SUCCESS, "cancel ok");
  TEST_ASSERT(rb_is_exact_zero(&r), "a + (-a) == 0 exact");

  rb_set_i64(&a, 1000001);
  rb_set_i64(&b, 999999);
  TEST_ASSERT(rb_sub(&r, &a, &b, 64) == RABIN_SUCCESS, "sub ok");
  rb_set_i64(&want, 2);
  TEST_ASSERT(rb_contains(&r, &want) && rb_contains(&want, &r), "sub exact");

  /* Lossy prec: exact result must still be contained, radius nonzero. */
  rb_set_i64(&a, 0x7FFFFFFF);
  rb_set_i64(&b, 0x7FFFFFFF);
  TEST_ASSERT(rb_add(&r, &a, &b, 10) == RABIN_SUCCESS, "add lossy ok");
  rb_set_i64(&want, 0xFFFFFFFEll);
  TEST_ASSERT(rb_contains(&r, &want), "lossy add contains exact");
  TEST_ASSERT(!rb_is_exact(&r), "lossy add has radius");

  rb_clear_multi(&a, &b, &r, &want, NULL);
}

TEST(add_inclusion)
{
  /* (1 +/- 2^-40) + (2 +/- 2^-41) contains 3 +/- (2^-40 + 2^-41). */
  rb_t a, b, r, want;
  rb_init_multi(&a, &b, &r, &want, NULL);

  rb_set_i64(&a, 1);
  set_pow2_radius(&a, -40);
  rb_set_i64(&b, 2);
  set_pow2_radius(&b, -41);

  TEST_ASSERT(rb_add(&r, &a, &b, 64) == RABIN_SUCCESS, "add ok");
  rb_set_i64(&want, 3);
  set_radius_bits(&want, 3, -41); /* ra + rb = 3 * 2^-41 */
  TEST_ASSERT(rb_contains(&r, &want), "add covers ra+rb");
  TEST_ASSERT(!rb_is_exact(&r), "add radius nonzero");
  TEST_ASSERT(rad_top_exp(&r) < -30, "add radius tiny");

  /* Far addend: (2^100 + 7) + 2^-200 at prec 64 still contains the
   * exact sum; absorption must show up as a nonzero radius. */
  {
    rz_t big;
    rz_init(&big);
    rz_pow2(&big, 100);
    rz_add_u64(&big, &big, 7);
    rb_t far, tiny;
    rb_init_multi(&far, &tiny, NULL);
    set_ball_exact(&far, &big, 0);
    rb_set_u64(&tiny, 1);
    TEST_ASSERT(rb_div_2exp(&tiny, &tiny, 200) == RABIN_SUCCESS, "tiny ok");

    TEST_ASSERT(rb_add(&r, &far, &tiny, 64) == RABIN_SUCCESS, "absorb add");
    rz_t sum, sh;
    rz_init_multi(&sum, &sh, NULL);
    rz_pow2(&sh, 200);
    rz_mul(&sum, &big, &sh);
    rz_add_u64(&sum, &sum, 1);
    ASSERT_CONTAINS_EXACT(&r, &sum, -200, "absorb contains exact sum");
    TEST_ASSERT(!rb_is_exact(&r), "absorb grew radius");
    rz_clear_multi(&sum, &sh, NULL);
    rb_clear_multi(&far, &tiny, NULL);
    rz_clear(&big);
  }

  rb_clear_multi(&a, &b, &r, &want, NULL);
}

TEST(mul_inclusion)
{
  /* Exact random mantissas: the result contains the exact product and
   * its radius is at most a couple of ulps (single truncation charge). */
  rb_t a, b, r;
  rb_init_multi(&a, &b, &r, NULL);

  for (int i = 0; i < 200; i++) {
    rz_t ma, mb, prod;
    rz_init_multi(&ma, &mb, &prod, NULL);
    rz_set_u64(&ma, rng_u64() >> 20);
    rz_set_u64(&mb, rng_u64() >> 20);
    if (rng_u64() & 1) ma.is_neg = true;
    if (rng_u64() & 1) mb.is_neg = true;
    rz_mul(&prod, &ma, &mb);

    int64_t ea = (int64_t)(rng_u64() % 41) - 20;
    int64_t eb = (int64_t)(rng_u64() % 41) - 20;
    set_ball_exact(&a, &ma, ea);
    set_ball_exact(&b, &mb, eb);
    u64 prec = 53 + (u64)(rng_u64() % 40);

    TEST_ASSERT(rb_mul(&r, &a, &b, prec) == RABIN_SUCCESS, "mul ok");
    ASSERT_CONTAINS_EXACT(&r, &prod, a.e + b.e, "mul contains exact product");
    if (!rb_is_exact(&r)) {
      TEST_ASSERT(rad_top_exp(&r) - r.e <= 2, "mul radius at most few ulps");
    }
    rz_clear_multi(&ma, &mb, &prod, NULL);
  }

  rb_clear_multi(&a, &b, &r, NULL);
}

TEST(mul_radius)
{
  /* a = 5 +/- 2^-50, b = 3 +/- 2^-51: propagation |a|rb + |b|ra + ra*rb
   * >= 5*2^-51 + 3*2^-50 = 11*2^-51 must be covered around center 15. */
  rb_t a, b, r, want;
  rb_init_multi(&a, &b, &r, &want, NULL);

  rb_set_i64(&a, 5);
  set_pow2_radius(&a, -50);
  rb_set_i64(&b, 3);
  set_pow2_radius(&b, -51);
  TEST_ASSERT(rb_mul(&r, &a, &b, 64) == RABIN_SUCCESS, "mul ok");

  rb_set_i64(&want, 15);
  set_radius_bits(&want, 11, -51);
  TEST_ASSERT(rb_contains(&r, &want), "mul covers linear bound");
  TEST_ASSERT(rad_top_exp(&r) < -30, "mul radius bounded");

  /* sqr: a^2 = 25 +/- (2*5*2^-50 + 2^-100) >= 25 +/- 5*2^-49. */
  TEST_ASSERT(rb_sqr(&r, &a, 64) == RABIN_SUCCESS, "sqr ok");
  rb_set_i64(&want, 25);
  TEST_ASSERT(rb_contains(&r, &want), "sqr contains exact center square");
  rb_set_i64(&want, 25);
  set_radius_bits(&want, 5, -49);
  TEST_ASSERT(rb_contains(&r, &want), "sqr covers linear bound");

  rb_clear_multi(&a, &b, &r, &want, NULL);
}

TEST(inv_basic)
{
  rb_t a, r;
  rb_init_multi(&a, &r, NULL);

  /* 1/3 at prec 53 trapped by dyadic neighbors at scale 2^-110. */
  rb_set_i64(&a, 3);
  TEST_ASSERT(rb_inv(&r, &a, 53) == RABIN_SUCCESS, "inv 3 ok");
  {
    rz_t lo;
    rz_init(&lo);
    rational_scaled_floor(&lo, 1, 3, 110);
    ASSERT_TRAPPED(&r, &lo, 110, "inv(3) trapped");
    rz_clear(&lo);
  }
  TEST_ASSERT(rad_top_exp(&r) - r.e <= 4, "inv radius few ulps");

  /* 1/(-4): must contain the exact point -1/4 = (-1) * 2^-2. */
  rb_set_i64(&a, -4);
  TEST_ASSERT(rb_inv(&r, &a, 53) == RABIN_SUCCESS, "inv -4 ok");
  {
    rz_t m1;
    rz_init(&m1);
    rz_set_i64(&m1, -1);
    ASSERT_CONTAINS_EXACT(&r, &m1, -2, "inv(-4) contains -1/4");
    rz_clear(&m1);
  }

  /* Inexact divisor away from zero: a = 2 +/- 2^-10. 1/a spreads to
   * about +/- 2^-12 around 1/2; a radius below ulp would miss it. */
  rb_set_i64(&a, 2);
  set_pow2_radius(&a, -10);
  TEST_ASSERT(rb_inv(&r, &a, 53) == RABIN_SUCCESS, "inv spread ok");
  {
    rb_t hi, lo;
    rb_init_multi(&hi, &lo, NULL);
    rb_set_i64(&hi, 1);
    set_pow2_radius(&hi, -1); /* exact 1/2 */
    ASSERT_CONTAINS_EXACT(&r, &hi.m, -1, "inv covers center");
    /* interior points of the true image interval:
     * 1/(2 - 2^-10) > 1/2 + 2^-12 and 1/(2 + 2^-10) < 1/2 - 2^-13. */
    rb_set_i64(&hi, 4097); /* 1/2 + 2^-12 = 4097 * 2^-13 */
    hi.e = -13;
    hi.rm = 0;
    rb_set_i64(&lo, 4095); /* 1/2 - 2^-13 = 4095 * 2^-13 */
    lo.e = -13;
    lo.rm = 0;
    TEST_ASSERT(rb_contains(&r, &hi), "inv covers upper spread");
    TEST_ASSERT(rb_contains(&r, &lo), "inv covers lower spread");
    rb_clear_multi(&hi, &lo, NULL);
  }

  rb_clear_multi(&a, &r, NULL);
}

TEST(div_zero_errors)
{
  rb_t a, b, r;
  rb_init_multi(&a, &b, &r, NULL);

  /* Exact zero divisor. */
  rb_set_i64(&a, 1);
  rb_set_i64(&b, 0);
  TEST_ASSERT(rb_div(&r, &a, &b, 53) == RABIN_ERR_DIV_BY_ZERO, "div 0");
  TEST_ASSERT(is_poison(&r), "div 0 poisons");

  /* Divisor straddling zero. */
  rb_set_i64(&b, 1);
  set_pow2_radius(&b, 2); /* [-3, 5] */
  TEST_ASSERT(rb_div(&r, &a, &b, 53) == RABIN_ERR_DIV_BY_ZERO, "div straddle");
  TEST_ASSERT(is_poison(&r), "div straddle poisons");

  /* Weakly nonzero ball around zero. */
  rb_set_i64(&b, 0);
  set_pow2_radius(&b, -100);
  TEST_ASSERT(rb_inv(&r, &b, 53) == RABIN_ERR_DIV_BY_ZERO, "inv zero ball");
  TEST_ASSERT(is_poison(&r), "inv zero ball poisons");

  /* Exact zero reciprocal. */
  rb_set_i64(&a, 0);
  TEST_ASSERT(rb_inv(&r, &a, 53) == RABIN_ERR_DIV_BY_ZERO, "inv exact 0");
  TEST_ASSERT(is_poison(&r), "inv exact 0 poisons");

  rb_clear_multi(&a, &b, &r, NULL);
}

TEST(div_basic)
{
  rb_t a, b, r;
  rb_init_multi(&a, &b, &r, NULL);

  /* 22/7 at prec 100 trapped at scale 2^-140. */
  rb_set_i64(&a, 22);
  rb_set_i64(&b, 7);
  TEST_ASSERT(rb_div(&r, &a, &b, 100) == RABIN_SUCCESS, "div 22/7 ok");
  {
    rz_t lo;
    rz_init(&lo);
    rational_scaled_floor(&lo, 22, 7, 140);
    ASSERT_TRAPPED(&r, &lo, 140, "22/7 trapped");
    rz_clear(&lo);
  }

  /* Exact division stays accurate: 6/3 contains 2 with tiny radius. */
  rb_set_i64(&a, 6);
  rb_set_i64(&b, 3);
  TEST_ASSERT(rb_div(&r, &a, &b, 53) == RABIN_SUCCESS, "div 6/3 ok");
  {
    rb_t want;
    rb_init(&want);
    rb_set_i64(&want, 2);
    TEST_ASSERT(rb_contains(&r, &want), "div 6/3 contains 2");
    rb_clear(&want);
  }

  /* Sign combinations: (-22)/7 and 22/(-7) both contain the same
   * negative point as -(22/7). */
  rb_set_i64(&a, -22);
  rb_set_i64(&b, 7);
  TEST_ASSERT(rb_div(&r, &a, &b, 100) == RABIN_SUCCESS, "div -22/7 ok");
  {
    rz_t lo, neg;
    rz_init_multi(&lo, &neg, NULL);
    rational_scaled_floor(&lo, 22, 7, 140);
    rz_neg(&neg, &lo);
    ASSERT_CONTAINS_EXACT(&r, &neg, -140, "-22/7 contains -floor");
    rz_add_u64(&neg, &neg, 1);
    ASSERT_CONTAINS_EXACT(&r, &neg, -140, "-22/7 contains -ceil");
    rz_clear_multi(&lo, &neg, NULL);
  }
  rb_set_i64(&a, 22);
  rb_set_i64(&b, -7);
  TEST_ASSERT(rb_div(&r, &a, &b, 100) == RABIN_SUCCESS, "div 22/-7 ok");
  {
    rz_t lo, neg;
    rz_init_multi(&lo, &neg, NULL);
    rational_scaled_floor(&lo, 22, 7, 140);
    rz_neg(&neg, &lo);
    ASSERT_CONTAINS_EXACT(&r, &neg, -140, "22/-7 contains -floor");
    rz_clear_multi(&lo, &neg, NULL);
  }

  /* Large exponent gap: (2^80) / (2^-80) = 2^160. */
  rb_set_u64(&a, 1);
  TEST_ASSERT(rb_mul_2exp(&a, &a, 80) == RABIN_SUCCESS, "a scale");
  rb_set_u64(&b, 1);
  TEST_ASSERT(rb_div_2exp(&b, &b, 80) == RABIN_SUCCESS, "b scale");
  TEST_ASSERT(rb_div(&r, &a, &b, 53) == RABIN_SUCCESS, "div gap ok");
  {
    rb_t want;
    rb_init(&want);
    rz_set_u64(&want.m, 1);
    want.e = 160;
    want.rm = 0;
    TEST_ASSERT(rb_contains(&r, &want), "gap div contains 2^160");
    rb_clear(&want);
  }

  rb_clear_multi(&a, &b, &r, NULL);
}

TEST(sqrt_basic)
{
  rb_t a, r;
  rb_init_multi(&a, &r, NULL);

  /* sqrt(4) contains exact 2. */
  rb_set_i64(&a, 4);
  TEST_ASSERT(rb_sqrt(&r, &a, 64) == RABIN_SUCCESS, "sqrt 4 ok");
  {
    rb_t want;
    rb_init(&want);
    rb_set_i64(&want, 2);
    TEST_ASSERT(rb_contains(&r, &want), "sqrt(4) contains 2");
    rb_clear(&want);
  }
  TEST_ASSERT(rad_top_exp(&r) - r.e <= 3, "sqrt radius few ulps");

  /* sqrt(2) at prec 80 trapped via exact isqrt floor at scale 2^80. */
  rb_set_i64(&a, 2);
  TEST_ASSERT(rb_sqrt(&r, &a, 80) == RABIN_SUCCESS, "sqrt 2 ok");
  {
    rz_t two, arg, lo;
    rz_init_multi(&two, &arg, &lo, NULL);
    rz_set_u64(&two, 2);
    rz_pow2(&arg, 160);
    rz_mul(&arg, &arg, &two); /* 2 * 2^160 */
    rz_isqrt(&lo, &arg);      /* floor(sqrt(2) * 2^80) */
    ASSERT_TRAPPED(&r, &lo, 80, "sqrt(2) trapped");
    rz_clear_multi(&two, &arg, &lo, NULL);
  }

  /* sqrt of exact zero. */
  rb_set_i64(&a, 0);
  TEST_ASSERT(rb_sqrt(&r, &a, 64) == RABIN_SUCCESS, "sqrt 0 ok");
  TEST_ASSERT(rb_contains(&r, &a) || rb_is_exact_zero(&r), "sqrt(0) ~ 0");

  /* Negative input: hard error + poison. */
  rb_set_i64(&a, -1);
  TEST_ASSERT(rb_sqrt(&r, &a, 64) == RABIN_ERR_INVALID_ARG, "sqrt neg");
  TEST_ASSERT(is_poison(&r), "sqrt neg poisons");

  /* Ball straddling zero: not provably nonnegative. */
  rb_set_i64(&a, 0);
  set_pow2_radius(&a, -50);
  TEST_ASSERT(rb_sqrt(&r, &a, 64) == RABIN_ERR_INVALID_ARG, "sqrt straddle");
  TEST_ASSERT(is_poison(&r), "sqrt straddle poisons");

  rb_clear_multi(&a, &r, NULL);
}

TEST(pow_u64_basic)
{
  rb_t a, r;
  rb_init_multi(&a, &r, NULL);

  /* x^0 == 1, x^1 contains x's endpoints. */
  rb_set_i64(&a, 3);
  TEST_ASSERT(rb_pow_u64(&r, &a, 0, 64) == RABIN_SUCCESS, "pow k0");
  {
    rb_t one;
    rb_init(&one);
    rb_set_i64(&one, 1);
    TEST_ASSERT(rb_contains(&r, &one), "pow k0 == 1");
    rb_clear(&one);
  }
  TEST_ASSERT(rb_pow_u64(&r, &a, 1, 64) == RABIN_SUCCESS, "pow k1");
  TEST_ASSERT(rb_contains(&r, &a), "pow k1 contains x");

  /* Exact: 3^5 = 243 with ample prec stays exact. */
  TEST_ASSERT(rb_pow_u64(&r, &a, 5, 200) == RABIN_SUCCESS, "pow 3^5");
  {
    rb_t want;
    rb_init(&want);
    rb_set_i64(&want, 243);
    TEST_ASSERT(rb_contains(&r, &want) && rb_contains(&want, &r), "3^5 == 243");
    rb_clear(&want);
  }

  /* (1 + 2^-40)^3 at prec 64 must contain the exact dyadic cube. */
  {
    rz_t x;
    rz_init(&x);
    rz_pow2(&x, 40);
    rz_add_u64(&x, &x, 1);
    set_ball_exact(&a, &x, -40);
    TEST_ASSERT(rb_pow_u64(&r, &a, 3, 64) == RABIN_SUCCESS, "pow cube");
    rz_t x2, x3;
    rz_init_multi(&x2, &x3, NULL);
    rz_mul(&x2, &x, &x);
    rz_mul(&x3, &x2, &x);
    ASSERT_CONTAINS_EXACT(&r, &x3, -120, "cube exact contained");
    if (!rb_is_exact(&r))
      TEST_ASSERT(rad_top_exp(&r) - r.e <= 4, "pow radius few ulps");
    rz_clear_multi(&x, &x2, &x3, NULL);
  }

  /* Inexact base, k=2: (2 +/- 2^-10)^2 covers 2^2 +/- 2*2*2^-10 (+). */
  rb_set_i64(&a, 2);
  set_pow2_radius(&a, -10);
  TEST_ASSERT(rb_pow_u64(&r, &a, 2, 64) == RABIN_SUCCESS, "pow sq");
  {
    rb_t want;
    rb_init(&want);
    rb_set_i64(&want, 4);
    set_radius_bits(&want, 4, -10); /* linear bound 2*|m|*ra = 4*2^-10 */
    TEST_ASSERT(rb_contains(&r, &want), "pow covers linear bound");
    rb_clear(&want);
  }

  rb_clear_multi(&a, &r, NULL);
}

TEST(alias_ops)
{
  /* r == a, r == b and r == a == b must give results that mutually
   * contain the non-aliased result (identical algorithms). */
  rb_t a, b, c, d;
  rb_init_multi(&a, &b, &c, &d, NULL);

  rb_set_i64(&a, 355);
  rb_set_i64(&b, 113);
  set_pow2_radius(&a, -30);
  set_pow2_radius(&b, -20);

  TEST_ASSERT(rb_mul(&c, &a, &b, 53) == RABIN_SUCCESS, "mul plain");
  {
    rb_t x;
    rb_init(&x);
    rb_set(&x, &a);
    TEST_ASSERT(rb_mul(&x, &x, &b, 53) == RABIN_SUCCESS, "mul alias a");
    TEST_ASSERT(rb_contains(&c, &x) && rb_contains(&x, &c), "alias a == plain");
    rb_clear(&x);
  }
  {
    rb_t x;
    rb_init(&x);
    rb_set(&x, &b);
    TEST_ASSERT(rb_mul(&a, &a, &x, 53) == RABIN_SUCCESS, "mul alias b");
    TEST_ASSERT(rb_contains(&c, &a), "alias b contains");
    TEST_ASSERT(rb_contains(&a, &c), "plain contains alias b");
    rb_clear(&x);
  }

  /* add/sub/div/sqrt aliases. */
  rb_set_i64(&a, 355);
  rb_set_i64(&b, 113);
  set_pow2_radius(&a, -30);
  set_pow2_radius(&b, -20);
  TEST_ASSERT(rb_add(&c, &a, &b, 53) == RABIN_SUCCESS, "add plain");
  rb_set(&d, &a);
  TEST_ASSERT(rb_add(&d, &d, &b, 53) == RABIN_SUCCESS, "add alias a");
  TEST_ASSERT(rb_contains(&c, &d) && rb_contains(&d, &c), "add alias == plain");
  rb_set(&d, &b);
  TEST_ASSERT(rb_add(&d, &a, &d, 53) == RABIN_SUCCESS, "add alias b");
  TEST_ASSERT(rb_contains(&c, &d) && rb_contains(&d, &c),
              "add alias b == plain");

  TEST_ASSERT(rb_sub(&c, &a, &b, 53) == RABIN_SUCCESS, "sub plain");
  rb_set(&d, &b);
  TEST_ASSERT(rb_sub(&a, &a, &d, 53) == RABIN_SUCCESS, "sub alias a");
  TEST_ASSERT(rb_contains(&c, &a) && rb_contains(&a, &c),
              "sub alias a == plain");
  /* Restore the original operands (a was overwritten above). */
  rb_set_i64(&a, 355);
  set_pow2_radius(&a, -30);
  rb_set_i64(&b, 113);
  set_pow2_radius(&b, -20);
  rb_set(&d, &b);
  TEST_ASSERT(rb_sub(&d, &a, &d, 53) == RABIN_SUCCESS, "sub alias b");
  TEST_ASSERT(rb_contains(&c, &d) && rb_contains(&d, &c),
              "sub alias b == plain");

  rb_set_i64(&a, 1);
  set_pow2_radius(&a, -5);
  rb_set_i64(&b, 7);
  TEST_ASSERT(rb_div(&c, &a, &b, 53) == RABIN_SUCCESS, "div plain");
  rb_set(&d, &b);
  TEST_ASSERT(rb_div(&d, &a, &d, 53) == RABIN_SUCCESS, "div alias b");
  TEST_ASSERT(rb_contains(&c, &d) && rb_contains(&d, &c), "div alias == plain");

  rb_set_i64(&a, 5);
  set_pow2_radius(&a, -40);
  TEST_ASSERT(rb_sqrt(&c, &a, 53) == RABIN_SUCCESS, "sqrt plain");
  rb_set(&d, &a);
  TEST_ASSERT(rb_sqrt(&d, &d, 53) == RABIN_SUCCESS, "sqrt alias");
  TEST_ASSERT(rb_contains(&c, &d) && rb_contains(&d, &c),
              "sqrt alias == plain");

  rb_clear_multi(&a, &b, &c, &d, NULL);
}

TEST(prec_zero)
{
  rb_t a, b, r;
  rb_init_multi(&a, &b, &r, NULL);
  rb_set_i64(&a, 1);
  rb_set_i64(&b, 2);
  /* Every error path must poison r (sentinel 42) to the exact zero ball. */
  rb_set_i64(&r, 42);
  TEST_ASSERT(rb_add(&r, &a, &b, 0) == RABIN_ERR_INVALID_ARG, "add prec0");
  TEST_ASSERT(is_poison(&r), "add prec0 poisons");
  rb_set_i64(&r, 42);
  TEST_ASSERT(rb_sub(&r, &a, &b, 0) == RABIN_ERR_INVALID_ARG, "sub prec0");
  TEST_ASSERT(is_poison(&r), "sub prec0 poisons");
  rb_set_i64(&r, 42);
  TEST_ASSERT(rb_mul(&r, &a, &b, 0) == RABIN_ERR_INVALID_ARG, "mul prec0");
  TEST_ASSERT(is_poison(&r), "mul prec0 poisons");
  rb_set_i64(&r, 42);
  TEST_ASSERT(rb_sqr(&r, &a, 0) == RABIN_ERR_INVALID_ARG, "sqr prec0");
  TEST_ASSERT(is_poison(&r), "sqr prec0 poisons");
  rb_set_i64(&r, 42);
  TEST_ASSERT(rb_round(&r, &a, 0) == RABIN_ERR_INVALID_ARG, "round prec0");
  TEST_ASSERT(is_poison(&r), "round prec0 poisons");
  rb_set_i64(&r, 42);
  TEST_ASSERT(rb_inv(&r, &a, 0) == RABIN_ERR_INVALID_ARG, "inv prec0");
  TEST_ASSERT(is_poison(&r), "inv prec0 poisons");
  rb_set_i64(&r, 42);
  TEST_ASSERT(rb_div(&r, &a, &b, 0) == RABIN_ERR_INVALID_ARG, "div prec0");
  TEST_ASSERT(is_poison(&r), "div prec0 poisons");
  rb_set_i64(&r, 42);
  TEST_ASSERT(rb_sqrt(&r, &a, 0) == RABIN_ERR_INVALID_ARG, "sqrt prec0");
  TEST_ASSERT(is_poison(&r), "sqrt prec0 poisons");
  rb_set_i64(&r, 42);
  TEST_ASSERT(rb_pow_u64(&r, &a, 2, 0) == RABIN_ERR_INVALID_ARG, "pow prec0");
  TEST_ASSERT(is_poison(&r), "pow prec0 poisons");
  rb_clear_multi(&a, &b, &r, NULL);
}

TEST(add_huge_gap)
{
  rb_t a, b, r, want;
  rb_init_multi(&a, &b, &r, &want, NULL);
  rb_set_i64(&a, 1);
  rb_set_i64(&b, 1);

  /* Gap 2^25 with prec 2^25: absorption does not trigger, so the exact
   * branch would need a 2^25-bit alignment shift, past the 2^24 cap.
   * Must refuse with OVERFLOW + poison, never truncate the shift. */
  TEST_ASSERT(rb_mul_2exp(&b, &b, UINT64_C(1) << 25) == RABIN_SUCCESS,
              "huge gap b ok");
  rb_set_i64(&r, 42);
  TEST_ASSERT(rb_add(&r, &a, &b, UINT64_C(1) << 25) == RABIN_ERR_OVERFLOW,
              "huge gap add overflows");
  TEST_ASSERT(is_poison(&r), "huge gap add poisons");

  /* Same gap at prec 64: absorption folds the tiny addend into the
   * radius and succeeds, still containing the dominant operand. */
  TEST_ASSERT(rb_add(&r, &a, &b, 64) == RABIN_SUCCESS, "huge gap absorb ok");
  TEST_ASSERT(rb_contains(&r, &b), "absorb contains dominant operand");
  TEST_ASSERT(!rb_is_exact(&r), "absorb grew radius");

  /* Boundary: shift exactly 2^24 is allowed and stays exact. */
  rb_set_i64(&b, 1);
  TEST_ASSERT(rb_mul_2exp(&b, &b, UINT64_C(1) << 24) == RABIN_SUCCESS,
              "boundary b ok");
  TEST_ASSERT(rb_add(&r, &a, &b, (UINT64_C(1) << 24) + 1) == RABIN_SUCCESS,
              "boundary shift ok");
  TEST_ASSERT(rb_is_exact(&r), "boundary add exact");

  /* prec beyond INT64_MAX must not overflow the absorb threshold:
   * small mantissas absorb and the result still contains the exact sum. */
  rb_set_i64(&a, 1);
  rb_set_i64(&b, 2);
  TEST_ASSERT(rb_add(&r, &a, &b, (u64)INT64_MAX + 1) == RABIN_SUCCESS,
              "prec > INT64_MAX ok");
  rb_set_i64(&want, 3);
  TEST_ASSERT(rb_contains(&r, &want), "prec > INT64_MAX contains sum");
  rb_clear_multi(&a, &b, &r, &want, NULL);
}

/* --- entry point -----------------------------------------------------------
 */

int main(void)
{
  RUN_TEST(add_exact);
  RUN_TEST(add_inclusion);
  RUN_TEST(mul_inclusion);
  RUN_TEST(mul_radius);
  RUN_TEST(inv_basic);
  RUN_TEST(div_zero_errors);
  RUN_TEST(div_basic);
  RUN_TEST(sqrt_basic);
  RUN_TEST(pow_u64_basic);
  RUN_TEST(alias_ops);
  RUN_TEST(prec_zero);
  RUN_TEST(add_huge_gap);
  TEST_REPORT();
  return 0;
}
