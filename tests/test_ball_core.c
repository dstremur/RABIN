/*
 * test_ball_core.c
 *
 * M1 tests for the rb (ball) module: lifecycle, construction, exact
 * operations, rb_round inclusion, predicates, containment relations and
 * output. All inclusion properties are checked with the exact dyadic
 * bound arithmetic exposed through the public relations API.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../include/rb.h"
#include "../include/rz.h"
#include "test_util.h"

/* --- deterministic RNG ---------------------------------------------------- */

static uint64_t rng_state = 0xDE4E6C8D12345678ull;

static uint64_t rng_u64(void)
{
  rng_state ^= rng_state << 13;
  rng_state ^= rng_state >> 7;
  rng_state ^= rng_state << 17;
  return rng_state;
}

/* Attach an exact power-of-two radius 2^k to an exact ball. A nonzero
 * radius mantissa must be normalized, so 2^k = 2^63 * 2^(k-63). */
static void set_pow2_radius(rb_t* a, int64_t k)
{
  a->rm = UINT64_C(0x8000000000000000);
  a->re = k - 63;
}

/* --- lifecycle -------------------------------------------------------------
 */

TEST(lifecycle)
{
  rb_t a, b, c;
  TEST_ASSERT(rb_init(&a) == RABIN_SUCCESS, "init");
  TEST_ASSERT(rb_is_exact_zero(&a), "init is exact zero");

  rb_cmp_t cr;
  TEST_ASSERT(rb_init(&b) == RABIN_SUCCESS, "init b");
  TEST_ASSERT(rb_init(&c) == RABIN_SUCCESS, "init c");

  rb_set_i64(&b, 7);
  TEST_ASSERT(rb_set(&c, &b) == RABIN_SUCCESS, "set");
  TEST_ASSERT(rb_equal(&b, &c), "set copies exactly");

  rb_set_i64(&a, 1);
  rb_set_i64(&b, 2);
  rb_swap(&a, &b);
  TEST_ASSERT(rb_cmp(&cr, &a, &b) == RABIN_SUCCESS && cr == RB_CMP_GREATER,
              "swap");

  /* Self-assignment via rb_set must keep the value and stay usable. */
  rb_set_i64(&a, -3);
  TEST_ASSERT(rb_set(&a, &a) == RABIN_SUCCESS, "self set");
  TEST_ASSERT(rb_cmp(&cr, &a, &b) == RABIN_SUCCESS && cr == RB_CMP_LESS,
              "value after self set");

  /* Aliasing through swap. */
  rb_swap(&a, &a);
  TEST_ASSERT(rb_cmp(&cr, &a, &b) == RABIN_SUCCESS && cr == RB_CMP_LESS,
              "self swap");

  /* Re-initialization through init_multi (must be clear-before-reinit,
   * matching the rz lifecycle). */
  rb_clear_multi(&a, &b, &c, NULL);
  TEST_ASSERT(rb_init_multi(&a, &b, &c, NULL) == RABIN_SUCCESS, "init_multi");
  rb_set_i64(&a, 1);
  TEST_ASSERT(rb_clear_multi(&a, &b, &c, NULL) == RABIN_SUCCESS, "clear_multi");

  /* NULL guards. */
  TEST_ASSERT(rb_init(NULL) == RABIN_ERR_NULL_PTR, "init NULL");
  TEST_ASSERT(rb_set(NULL, &c) == RABIN_ERR_NULL_PTR, "set NULL dst");
  TEST_ASSERT(rb_set(&c, NULL) == RABIN_ERR_NULL_PTR, "set NULL src");
  TEST_ASSERT(rb_swap(NULL, &c) == RABIN_ERR_NULL_PTR, "swap NULL");
}

/* --- construction ----------------------------------------------------------
 */

TEST(construction)
{
  rb_t a;
  rb_init(&a);

  rz_t x;
  rz_init(&x);
  rz_set_i64(&x, -12345678901234567ll);
  TEST_ASSERT(rb_set_rz(&a, &x) == RABIN_SUCCESS, "set_rz");
  TEST_ASSERT(rb_is_exact(&a), "set_rz exact");
  TEST_ASSERT(a.e == 0, "set_rz exp");
  {
    char* s = rz_to_string(&a.m);
    char* xs = rz_to_string(&x);
    TEST_ASSERT(s && xs && strcmp(s, xs) == 0, "set_rz value");
    free(s);
    free(xs);
  }
  rz_clear(&x);

  rb_set_i64(&a, 0);
  TEST_ASSERT(rb_is_exact_zero(&a), "zero");
  rb_set_i64(&a, INT64_MIN);
  {
    rz_t t;
    rz_init(&t);
    rz_set_i64(&t, INT64_MIN);
    TEST_ASSERT(rz_cmp(&a.m, &t) == 0 && a.e == 0 && a.rm == 0, "INT64_MIN");
    rz_clear(&t);
  }
  rb_set_u64(&a, UINT64_MAX);
  {
    rz_t t;
    rz_init(&t);
    rz_set_u64(&t, UINT64_MAX);
    TEST_ASSERT(rz_cmp(&a.m, &t) == 0, "UINT64_MAX");
    rz_clear(&t);
  }

  /* Strings: exact dyadic decimals. */
  const char* ok[] = {"0",      "-0",   "123",    "-1.5",     "0.25", "1.25",
                      "125e-2", "1e10", "-100e2", "0.0078125" /* 2^-7 */};
  for (size_t i = 0; i < sizeof(ok) / sizeof(ok[0]); i++) {
    TEST_ASSERT(rb_set_str(&a, ok[i]) == RABIN_SUCCESS, "str ok");
    TEST_ASSERT(rb_is_exact(&a), "str exact");
  }
  /* Value spot-checks. */
  rb_set_str(&a, "1.25");
  {
    rb_t t;
    rb_init(&t);
    rb_set_i64(&t, 5);
    rb_div_2exp(&t, &t, 2); /* t = 5 * 2^-2 (exact) */
    TEST_ASSERT(rb_equal(&a, &t), "1.25 value");
    rb_clear(&t);
  }
  rb_set_str(&a, "-1.5");
  {
    rb_t t;
    rb_init(&t);
    rb_set_i64(&t, -3);
    rb_div_2exp(&t, &t, 1);
    TEST_ASSERT(rb_equal(&a, &t), "-1.5 value");
    rb_clear(&t);
  }

  /* Non-dyadic terminating decimals are rejected (no exact midpoint). */
  const char* bad_val[] = {"0.1", "3.14159", "-2.75e-1"};
  for (size_t i = 0; i < sizeof(bad_val) / sizeof(bad_val[0]); i++) {
    TEST_ASSERT(rb_set_str(&a, bad_val[i]) == RABIN_ERR_INVALID_ARG,
                "str non-dyadic");
  }
  /* Malformed strings. */
  const char* bad[] = {"",  "abc", "1.2.3", "1e", "1e+", "+",
                       ".", "1 2", "1e5x",  "-",  "12x"};
  for (size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); i++) {
    TEST_ASSERT(rb_set_str(&a, bad[i]) == RABIN_ERR_INVALID_ARG, "str bad");
  }
  /* NULL guard. */
  TEST_ASSERT(rb_set_str(NULL, "1") == RABIN_ERR_NULL_PTR, "str NULL");

  rb_clear(&a);
}

/* --- exact operations ------------------------------------------------------
 */

TEST(exact_ops)
{
  rb_t a, b, c;
  rb_cmp_t cr;
  rb_init_multi(&a, &b, &c, NULL);

  /* neg / abs. */
  rb_set_i64(&a, -5);
  TEST_ASSERT(rb_neg(&b, &a) == RABIN_SUCCESS, "neg");
  TEST_ASSERT(rb_cmp(&cr, &b, &a) == RABIN_SUCCESS && cr == RB_CMP_GREATER,
              "neg flips");
  rb_neg(&c, &b);
  TEST_ASSERT(rb_equal(&a, &c), "neg involutive");
  rb_abs(&c, &a);
  TEST_ASSERT(rb_cmp(&cr, &c, &b) == RABIN_SUCCESS && cr == RB_CMP_EQUAL,
              "abs");
  rb_set_i64(&a, 0);
  rb_neg(&b, &a);
  TEST_ASSERT(rb_is_exact_zero(&b), "neg zero");

  /* neg on an inexact ball keeps the radius. */
  rb_set_i64(&a, 7);
  set_pow2_radius(&a, -40);
  rb_neg(&b, &a);
  TEST_ASSERT(b.rm == a.rm && b.re == a.re, "neg keeps radius");
  TEST_ASSERT(rz_cmp_abs(&b.m, &a.m) == 0 && b.m.is_neg != a.m.is_neg,
              "neg flips midpoint");

  /* mul_2exp / div_2exp exactness: 5 * 2^4 == 80. */
  rb_set_i64(&a, 5);
  TEST_ASSERT(rb_mul_2exp(&b, &a, 4) == RABIN_SUCCESS, "mul_2exp");
  rb_set_i64(&c, 80);
  TEST_ASSERT(rb_equal(&b, &c), "mul_2exp exact");
  TEST_ASSERT(rb_div_2exp(&b, &b, 4) == RABIN_SUCCESS, "div_2exp");
  TEST_ASSERT(rb_equal(&b, &a), "div_2exp round trip");
  /* Aliasing. */
  rb_mul_2exp(&a, &a, 3);
  rb_set_i64(&c, 40);
  TEST_ASSERT(rb_equal(&a, &c), "mul_2exp alias");

  /* Radius scales with the exponent. */
  rb_set_i64(&a, 1);
  set_pow2_radius(&a, -40);
  rb_mul_2exp(&b, &a, 10);
  TEST_ASSERT(b.re == a.re + 10, "radius scales");

  /* Exponent range limits. */
  rb_set_i64(&a, 1);
  TEST_ASSERT(rb_mul_2exp(&b, &a, (u64)RB_EXP_MAX + 1) == RABIN_ERR_OVERFLOW,
              "mul_2exp overflow");
  TEST_ASSERT(rb_div_2exp(&b, &a, (u64)(-RB_EXP_MIN) + 1) == RABIN_ERR_OVERFLOW,
              "div_2exp overflow");

  rb_clear_multi(&a, &b, &c, NULL);
}

/* --- rb_round --------------------------------------------------------------
 */

TEST(ball_round)
{
  rb_t a, r;
  rb_init_multi(&a, &r, NULL);

  /* Already-fine values are copied unchanged (including aliasing). */
  rb_set_i64(&a, 12345);
  TEST_ASSERT(rb_round(&r, &a, 64) == RABIN_SUCCESS, "round small");
  TEST_ASSERT(rb_equal(&r, &a), "round small exact");
  TEST_ASSERT(rb_round(&a, &a, 53) == RABIN_SUCCESS, "round alias small");

  /* Big midpoint: r must contain a and have mantissa <= prec bits. */
  for (int i = 0; i < 300; i++) {
    size_t nl = 1 + (size_t)(rng_u64() % 6);
    uint64_t v[6];
    for (size_t j = 0; j < nl; j++) v[j] = rng_u64();
    v[0] |= UINT64_C(0x8000000000000000);
    rz_set_u64(&a.m, v[0]);
    for (size_t j = 1; j < nl; j++) {
      rz_t t;
      rz_init(&t);
      rz_lshift(&a.m, &a.m, 64);
      rz_set_u64(&t, v[j]);
      rz_add(&a.m, &a.m, &t);
      rz_clear(&t);
    }
    if (rng_u64() & 1) a.m.is_neg = true;
    a.e = (i64)(rng_u64() % 2000) - 1000;
    a.rm = 0;
    if (i % 3 == 0) set_pow2_radius(&a, a.e - 100);

    u64 prec = 1 + (u64)(rng_u64() % 120);
    TEST_ASSERT(rb_round(&r, &a, prec) == RABIN_SUCCESS, "round big");
    TEST_ASSERT(rb_contains(&r, &a), "round contains");
    TEST_ASSERT((u64)rz_bit_length(&r.m) <= prec, "round precision");
    /* Aliasing r == a. */
    TEST_ASSERT(rb_round(&a, &a, prec) == RABIN_SUCCESS, "round alias big");
    TEST_ASSERT((u64)rz_bit_length(&a.m) <= prec, "alias precision");
    rz_set_u64(&a.m, 0); /* reset for the next build below */
  }

  TEST_ASSERT(rb_round(&r, &a, 0) == RABIN_ERR_INVALID_ARG, "round prec 0");
  rb_clear_multi(&a, &r, NULL);
}

/* --- predicates ------------------------------------------------------------
 */

TEST(predicates)
{
  rb_t a;
  rb_init(&a);

  rb_set_i64(&a, 0);
  TEST_ASSERT(rb_contains_zero(&a), "0 contains 0");
  TEST_ASSERT(!rb_excludes_zero(&a), "0 not excluded");
  TEST_ASSERT(!rb_is_pos(&a) && rb_is_nonneg(&a), "0 nonneg");
  TEST_ASSERT(!rb_is_neg(&a) && rb_is_nonpos(&a), "0 nonpos");

  rb_set_i64(&a, 3);
  TEST_ASSERT(rb_is_pos(&a) && rb_is_nonneg(&a), "3 pos");
  TEST_ASSERT(rb_excludes_zero(&a), "3 excludes 0");
  TEST_ASSERT(!rb_contains_zero(&a), "3 !contains 0");

  rb_set_i64(&a, -3);
  TEST_ASSERT(rb_is_neg(&a) && rb_is_nonpos(&a), "-3 neg");

  /* 1 +/- 2: contains zero, proves nothing about sign. */
  rb_set_i64(&a, 1);
  set_pow2_radius(&a, 1);
  TEST_ASSERT(rb_contains_zero(&a), "1+-2 contains 0");
  TEST_ASSERT(!rb_excludes_zero(&a), "1+-2 not excl");
  TEST_ASSERT(!rb_is_pos(&a) && !rb_is_nonneg(&a), "1+-2 sign unknown");
  TEST_ASSERT(!rb_is_neg(&a) && !rb_is_nonpos(&a), "1+-2 sign unknown 2");

  /* 1 +/- 2^-3: strictly positive. */
  rb_set_i64(&a, 1);
  set_pow2_radius(&a, -3);
  TEST_ASSERT(rb_is_pos(&a) && rb_is_nonneg(&a), "1+-1/8 pos");
  TEST_ASSERT(rb_excludes_zero(&a), "1+-1/8 excl 0");

  /* Exact-boundary: 1 +/- 1 -> nonneg but not pos. */
  rb_set_i64(&a, 1);
  set_pow2_radius(&a, 0);
  TEST_ASSERT(rb_is_nonneg(&a), "1+-1 nonneg");
  TEST_ASSERT(!rb_is_pos(&a), "1+-1 not strictly pos");
  TEST_ASSERT(rb_contains_zero(&a), "1+-1 touches 0");

  rb_clear(&a);
}

/* --- relations -------------------------------------------------------------
 */

TEST(relations)
{
  rb_t a, b;
  rb_cmp_t cr;
  rb_init_multi(&a, &b, NULL);

  /* Exact comparisons. */
  rb_set_i64(&a, 3);
  rb_set_i64(&b, 5);
  TEST_ASSERT(rb_cmp(&cr, &a, &b) == RABIN_SUCCESS && cr == RB_CMP_LESS,
              "3 < 5");
  TEST_ASSERT(rb_cmp(&cr, &b, &a) == RABIN_SUCCESS && cr == RB_CMP_GREATER,
              "5 > 3");
  rb_set_i64(&b, 3);
  TEST_ASSERT(rb_cmp(&cr, &a, &b) == RABIN_SUCCESS && cr == RB_CMP_EQUAL,
              "3 == 3");
  /* Same value, different representation: 3 == 6 * 2^-1. */
  rb_set_i64(&b, 6);
  rb_div_2exp(&b, &b, 1);
  TEST_ASSERT(rb_cmp(&cr, &a, &b) == RABIN_SUCCESS && cr == RB_CMP_EQUAL,
              "3 == 6*2^-1");

  /* 1 +/- 2^-3 is strictly below 2. */
  rb_set_i64(&a, 1);
  set_pow2_radius(&a, -3);
  rb_set_i64(&b, 2);
  TEST_ASSERT(rb_cmp(&cr, &a, &b) == RABIN_SUCCESS && cr == RB_CMP_LESS,
              "(1+-eps) < 2");
  {
    /* [7/8, 9/8] sits inside 1 +/- 1/2 = [1/2, 3/2] but is disjoint
     * from the exact ball 2. */
    rb_t wide;
    rb_init(&wide);
    rb_set_i64(&wide, 1);
    set_pow2_radius(&wide, -1);
    TEST_ASSERT(rb_contains(&wide, &a), "1+/-1/2 contains (1+-1/8)");
    rb_clear(&wide);
  }
  TEST_ASSERT(!rb_contains(&b, &a), "exact 2 does not contain (1+-eps)");
  TEST_ASSERT(!rb_contains(&a, &b), "not symmetric");
  TEST_ASSERT(!rb_intersects(&a, &b), "disjoint from exact 2");
  TEST_ASSERT(!rb_equal(&a, &b) && !rb_equal(&b, &a), "inexact != exact");

  /* Disjoint: 1 +/- 2^-3 below 1.5 exact. */
  rb_set_str(&b, "1.5");
  TEST_ASSERT(rb_cmp(&cr, &a, &b) == RABIN_SUCCESS && cr == RB_CMP_LESS,
              "(1+-1/8) < 1.5");
  TEST_ASSERT(!rb_intersects(&a, &b), "disjoint");
  TEST_ASSERT(!rb_intersects(&b, &a), "disjoint rev");

  /* Overlap: 1 +/- 2^-3 vs 1.0625 (= 1 + 1/16) exact -> cmp UNKNOWN
   * because 1.0625 - (1 + 1/8) < 0 < gap. */
  rb_set_str(&b, "1.0625");
  TEST_ASSERT(rb_intersects(&a, &b), "overlap");
  TEST_ASSERT(rb_cmp(&cr, &a, &b) == RABIN_SUCCESS && cr == RB_CMP_UNKNOWN,
              "overlap unknown order");

  /* Equal balls with radius are not provably equal. */
  rb_set_i64(&b, 1);
  set_pow2_radius(&b, -3);
  TEST_ASSERT(rb_cmp(&cr, &a, &b) == RABIN_SUCCESS && cr == RB_CMP_UNKNOWN,
              "same inexact unknown");
  TEST_ASSERT(!rb_equal(&a, &b), "inexact equal false");

  /* a ball contains itself. */
  TEST_ASSERT(rb_contains(&a, &a), "self contain");

  rb_clear_multi(&a, &b, NULL);
}

/* --- set_interval ----------------------------------------------------------
 */

TEST(set_interval)
{
  rb_t lo, hi, r;
  rb_init_multi(&lo, &hi, &r, NULL);

  /* [1, 3] with tiny endpoint radii: result must contain both endpoints
   * (as balls) and the exact 2. */
  rb_set_i64(&lo, 1);
  set_pow2_radius(&lo, -40);
  rb_set_i64(&hi, 3);
  set_pow2_radius(&hi, -40);
  TEST_ASSERT(rb_set_interval(&r, &lo, &hi, 53) == RABIN_SUCCESS, "interval");
  TEST_ASSERT(rb_contains(&r, &lo), "covers lo");
  TEST_ASSERT(rb_contains(&r, &hi), "covers hi");
  {
    rb_t two;
    rb_init(&two);
    rb_set_i64(&two, 2);
    TEST_ASSERT(rb_contains(&r, &two), "covers 2");
    rb_clear(&two);
  }
  /* Width of r must be about 2 (not wildly more): relative accuracy
   * of the midpoint with radius ~1 is ~0 bits, but the radius must not
   * exceed the width plus one ulp: check via containment in 2 +/- 1.1. */
  {
    rb_t big;
    rb_init(&big);
    rb_set_i64(&big, 2);
    set_pow2_radius(&big, -3); /* radius 1/8 -> ball [1.875, 2.125] */
    TEST_ASSERT(!rb_contains(&big, &r), "r is wider than 1/8");
    rb_set_i64(&big, 2);
    /* radius 2 + ulp: [~0, ~4] must contain r (midpoint error at most
     * a few ulps). */
    rb_set_str(&big, "0");
    /* Build 2 +/- 1.5 exactly? 1.5 = 3*2^-1; radius mantissa must be
     * normalized u64: 1.5 * 2^63 = 3 * 2^62. */
    big.rm = 3ull << 62;
    big.re = -63;
    big.m.is_neg = false;
    rz_set_u64(&big.m, 2);
    big.e = 0;
    TEST_ASSERT(rb_contains(&big, &r), "r within 2 +/- 1.5");
    rb_clear(&big);
  }

  /* Empty interval is rejected. */
  rb_set_i64(&lo, 5);
  rb_set_i64(&hi, 1);
  TEST_ASSERT(rb_set_interval(&r, &lo, &hi, 53) == RABIN_ERR_INVALID_ARG,
              "empty interval");

  /* Exact points: [2, 2] -> exact 2. */
  rb_set_i64(&lo, 2);
  rb_set_i64(&hi, 2);
  TEST_ASSERT(rb_set_interval(&r, &lo, &hi, 53) == RABIN_SUCCESS, "degenerate");
  TEST_ASSERT(rb_is_exact(&r) && rb_is_pos(&r), "degenerate exact 2");
  {
    rb_t two;
    rb_init(&two);
    rb_set_i64(&two, 2);
    TEST_ASSERT(rb_equal(&r, &two), "degenerate value");
    rb_clear(&two);
  }

  /* Aliasing. */
  rb_set_i64(&lo, 1);
  TEST_ASSERT(rb_set_interval(&lo, &lo, &hi, 53) == RABIN_SUCCESS,
              "interval alias");
  TEST_ASSERT(rb_is_exact_zero(&lo) == false, "alias result");

  TEST_ASSERT(rb_set_interval(&r, &lo, &hi, 0) == RABIN_ERR_INVALID_ARG,
              "interval prec 0");
  rb_clear_multi(&lo, &hi, &r, NULL);
}

/* --- accuracy and output ----------------------------------------------------
 */

TEST(accuracy_output)
{
  rb_t a;
  rb_init(&a);

  rb_set_i64(&a, 123);
  TEST_ASSERT(rb_rel_accuracy_bits(&a) == INT64_MAX, "exact infinite acc");

  /* 1 +/- 2^-40: certified accuracy around 40 bits. */
  rb_set_i64(&a, 1);
  set_pow2_radius(&a, -40);
  i64 acc = rb_rel_accuracy_bits(&a);
  TEST_ASSERT(acc >= 38 && acc <= 41, "acc ~ 40");

  /* Radius larger than midpoint: accuracy 0. */
  rb_set_i64(&a, 1);
  set_pow2_radius(&a, 5);
  TEST_ASSERT(rb_rel_accuracy_bits(&a) == 0, "acc floored at 0");

  /* String output (debug format). */
  char buf[128];
  rb_set_i64(&a, 5);
  rb_mul_2exp(&a, &a, 3);
  TEST_ASSERT(rb_to_string(&a, 0, buf, sizeof(buf)) == RABIN_SUCCESS, "to_str");
  TEST_ASSERT(strstr(buf, "40") != NULL || strstr(buf, "5*") != NULL,
              "to_str content");
  TEST_ASSERT(strstr(buf, "exact") != NULL, "exact marker");

  a.rm = UINT64_C(0x8000000000000000);
  a.re = -100;
  TEST_ASSERT(rb_to_string(&a, 0, buf, sizeof(buf)) == RABIN_SUCCESS,
              "to_str inexact");
  TEST_ASSERT(strstr(buf, "+/-") != NULL, "radius marker");

  /* Too-small buffer is an error, not a truncation. */
  char tiny[4];
  TEST_ASSERT(rb_to_string(&a, 0, tiny, sizeof(tiny)) == RABIN_ERR_INVALID_ARG,
              "to_str small buf");
  TEST_ASSERT(rb_to_string(NULL, 0, buf, sizeof(buf)) == RABIN_ERR_NULL_PTR,
              "to_str NULL");

  rb_clear(&a);
}

int main(void)
{
  RUN_TEST(lifecycle);
  RUN_TEST(construction);
  RUN_TEST(exact_ops);
  RUN_TEST(ball_round);
  RUN_TEST(predicates);
  RUN_TEST(relations);
  RUN_TEST(set_interval);
  RUN_TEST(accuracy_output);
  return TEST_REPORT();
}
