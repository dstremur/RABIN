/*
 * test_ball_trsc.c
 *
 * B6 tests for rb_exp and rb_ln. Oracles are <math.h> doubles: at low
 * precision the computed ball must contain the nearest double of the true
 * value; at high precision a multiplicative window around the double must
 * contain the (tighter) computed ball. Exact round-trip identities
 * (exp(ln a) contains a, ln(exp x) contains x for exact dyadic inputs),
 * the homomorphism exp(a)exp(b) vs exp(a+b), ln(x*2^k) vs ln x + k ln2,
 * monotonicity, accuracy floors, in-place aliasing, and every documented
 * domain error with result poisoning.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include "../include/rabin_errors.h"
#include "../include/rb.h"
#include "../include/rz.h"
#include "test_util.h"

/* --- helpers -------------------------------------------------------------- */

static int is_poison(const rb_t* a)
{
  return rb_is_exact_zero(a) && a->rm == 0;
}

/* Exact ball for the nearest double to x (frexp decomposition). */
static void ball_of_double(rb_t* b, double x)
{
  int e10 = 0;
  double f = frexp(x, &e10);
  bool neg = x < 0.0;
  uint64_t m = (uint64_t)(fabs(f) * 9007199254740992.0); /* 2^53 */
  i64 sh = (i64)e10 - 53;
  rz_t M = {0};
  TEST_ASSERT(rz_init(&M) == RABIN_SUCCESS, "init");
  TEST_ASSERT(rz_set_u64(&M, m) == RABIN_SUCCESS, "set");
  M.is_neg = neg && !rz_is_zero(&M);
  TEST_ASSERT(rb_set_rz(b, &M) == RABIN_SUCCESS, "set_rz");
  if (sh > 0) {
    TEST_ASSERT(rb_mul_2exp(b, b, (u64)sh) == RABIN_SUCCESS, "sh");
  } else if (sh < 0) {
    TEST_ASSERT(rb_div_2exp(b, b, (u64)(-sh)) == RABIN_SUCCESS, "sh");
  }
  rz_clear(&M);
}

/* Window ball [d*(1 - 2^-k), d*(1 + 2^-k)] built with exact steps.
 * For d == 0 this is the exact zero ball. */
static void window_double(rb_t* w, double d, u64 k)
{
  rb_t dd = {{0}, 0, 0, 0}, dlt = {{0}, 0, 0, 0};
  rb_t lower = {{0}, 0, 0, 0}, upper = {{0}, 0, 0, 0};
  rb_init_multi(&dd, &dlt, &lower, &upper, NULL);
  ball_of_double(&dd, d);
  rb_set_u64(&dlt, 1);
  rb_div_2exp(&dlt, &dlt, k);
  rb_mul(&dlt, &dd, &dlt, 200); /* |d| * 2^-k, exact at prec 200 */
  rb_abs(&dlt, &dlt);
  rb_sub(&lower, &dd, &dlt, 200);
  rb_add(&upper, &dd, &dlt, 200);
  TEST_ASSERT(rb_set_interval(w, &lower, &upper, 200) == RABIN_SUCCESS,
              "interval");
  rb_clear_multi(&dd, &dlt, &lower, &upper, NULL);
}

/* --- exp vs double oracle --------------------------------------------------
 * Low prec (radius wider than the ~2^-52 double error): the ball contains
 * the double exp(x). High prec: the window around the double contains the
 * library ball. */
static void exp_vs_double_one(double x, u64 prec)
{
  rb_t xb = {{0}, 0, 0, 0}, r = {{0}, 0, 0, 0};
  rb_init_multi(&xb, &r, NULL);
  ball_of_double(&xb, x);
  TEST_ASSERT(rb_exp(&r, &xb, prec) == RABIN_SUCCESS, "exp ok");
  double want = exp(x);
  char msg[96];
  if (prec <= 24) {
    rb_t dbl = {{0}, 0, 0, 0};
    rb_init(&dbl);
    ball_of_double(&dbl, want);
    snprintf(msg, sizeof(msg), "exp(%g) p=%" PRIu64 " contains dbl", x, prec);
    TEST_ASSERT(rb_contains(&r, &dbl), msg);
    rb_clear(&dbl);
  } else {
    rb_t win = {{0}, 0, 0, 0};
    rb_init(&win);
    window_double(&win, want, 40);
    snprintf(msg, sizeof(msg), "exp(%g) p=%" PRIu64 " in window", x, prec);
    TEST_ASSERT(rb_contains(&win, &r), msg);
    rb_clear(&win);
  }
  rb_clear_multi(&xb, &r, NULL);
}

static void test_exp_vs_double(void)
{
  double xs[] = {0.0,  0.5,   -0.5,  1.0,    -1.0, 3.0, -3.0,
                 10.0, -10.0, 100.0, -100.0, 0.1,  -0.7};
  u64 precs[] = {4, 8, 16, 24, 53, 64};
  for (size_t i = 0; i < sizeof(xs) / sizeof(xs[0]); i++) {
    for (size_t j = 0; j < sizeof(precs) / sizeof(precs[0]); j++) {
      exp_vs_double_one(xs[i], precs[j]);
    }
  }
}

/* --- ln vs double oracle -------------------------------------------------- */
static void ln_vs_double_one(double a, u64 prec)
{
  rb_t ab = {{0}, 0, 0, 0}, r = {{0}, 0, 0, 0};
  rb_init_multi(&ab, &r, NULL);
  ball_of_double(&ab, a);
  TEST_ASSERT(rb_ln(&r, &ab, prec) == RABIN_SUCCESS, "ln ok");
  double want = log(a);
  char msg[96];
  if (prec <= 24) {
    rb_t dbl = {{0}, 0, 0, 0};
    rb_init(&dbl);
    ball_of_double(&dbl, want);
    snprintf(msg, sizeof(msg), "ln(%g) p=%" PRIu64 " contains dbl", a, prec);
    TEST_ASSERT(rb_contains(&r, &dbl), msg);
    rb_clear(&dbl);
  } else {
    rb_t win = {{0}, 0, 0, 0};
    rb_init(&win);
    window_double(&win, want, 40);
    snprintf(msg, sizeof(msg), "ln(%g) p=%" PRIu64 " in window", a, prec);
    TEST_ASSERT(rb_contains(&win, &r), msg);
    rb_clear(&win);
  }
  rb_clear_multi(&ab, &r, NULL);
}

static void test_ln_vs_double(void)
{
  double as[] = {0.5,
                 2.0,
                 10.0,
                 100.0,
                 0.1,
                 1e-6,
                 0.001,
                 3.14159265358979,
                 2.718281828459045,
                 1.0000076293945312 /* 1 + 2^-17 */};
  u64 precs[] = {4, 8, 16, 24, 53, 64};
  for (size_t i = 0; i < sizeof(as) / sizeof(as[0]); i++) {
    for (size_t j = 0; j < sizeof(precs) / sizeof(precs[0]); j++) {
      ln_vs_double_one(as[i], precs[j]);
    }
  }
  /* ln(1) must be the exact zero ball. */
  rb_t one = {{0}, 0, 0, 0}, r = {{0}, 0, 0, 0};
  rb_init_multi(&one, &r, NULL);
  rb_set_u64(&one, 1);
  TEST_ASSERT(rb_ln(&r, &one, 64) == RABIN_SUCCESS, "ln 1 ok");
  TEST_ASSERT(rb_is_exact_zero(&r) && r.rm == 0, "ln(1) exact zero");
  rb_clear_multi(&one, &r, NULL);
}

/* --- exact identities ------------------------------------------------------
 * exp(ln(a)) and ln(exp(x)) enclose the exact input for exact dyadic a > 0
 * resp. exact integer x. */
static void test_exp_ln_roundtrip(void)
{
  /* a: numerator, shift (value = num * 2^-shift) */
  struct {
    u64 num;
    u64 shift;
  } vals[] = {{2, 0}, {3, 0}, {10, 0}, {1, 1}, {3, 2}, {1, 10}, {1023, 0}};
  for (size_t i = 0; i < sizeof(vals) / sizeof(vals[0]); i++) {
    rb_t a = {{0}, 0, 0, 0}, L = {{0}, 0, 0, 0}, E = {{0}, 0, 0, 0};
    rb_init_multi(&a, &L, &E, NULL);
    rb_set_u64(&a, vals[i].num);
    if (vals[i].shift) rb_div_2exp(&a, &a, vals[i].shift);
    TEST_ASSERT(rb_ln(&L, &a, 80) == RABIN_SUCCESS, "ln rt");
    TEST_ASSERT(rb_exp(&E, &L, 80) == RABIN_SUCCESS, "exp rt");
    char msg[96];
    snprintf(msg, sizeof(msg),
             "exp(ln a) contains a (%" PRIu64 "/2^%" PRIu64 ")", vals[i].num,
             vals[i].shift);
    TEST_ASSERT(rb_contains(&E, &a), msg);
    rb_clear_multi(&a, &L, &E, NULL);
  }
  {
    i64 xs[] = {-3, -1, 0, 1, 2, 5};
    for (size_t i = 0; i < sizeof(xs) / sizeof(xs[0]); i++) {
      rb_t x = {{0}, 0, 0, 0}, E = {{0}, 0, 0, 0}, L = {{0}, 0, 0, 0};
      rb_init_multi(&x, &E, &L, NULL);
      rb_set_i64(&x, xs[i]);
      TEST_ASSERT(rb_exp(&E, &x, 80) == RABIN_SUCCESS, "exp rt2");
      TEST_ASSERT(rb_ln(&L, &E, 80) == RABIN_SUCCESS, "ln rt2");
      char msg[96];
      snprintf(msg, sizeof(msg), "ln(exp x) contains x (%lld)",
               (long long)xs[i]);
      TEST_ASSERT(rb_contains(&L, &x), msg);
      rb_clear_multi(&x, &E, &L, NULL);
    }
  }
}

/* exp(a)*exp(b) and exp(a+b) are two enclosures of e^{a+b}: they must
 * intersect. */
static void test_exp_homomorphism(void)
{
  struct {
    i64 an; /* a = an * 2^-sh */
    i64 sh;
    i64 b;
  } cases[] = {{12, 3, -7}, {20, 3, 5}, {-9, 3, 2}, {8, 3, 8}};
  for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
    rb_t a = {{0}, 0, 0, 0}, b = {{0}, 0, 0, 0};
    rb_t s = {{0}, 0, 0, 0}, ea = {{0}, 0, 0, 0}, eb = {{0}, 0, 0, 0};
    rb_t prod = {{0}, 0, 0, 0}, es = {{0}, 0, 0, 0};
    rb_init_multi(&a, &b, &s, &ea, &eb, &prod, &es, NULL);
    rb_set_i64(&a, cases[i].an);
    rb_div_2exp(&a, &a, (u64)cases[i].sh);
    rb_set_i64(&b, cases[i].b);
    rb_add(&s, &a, &b, 100);
    TEST_ASSERT(rb_exp(&ea, &a, 100) == RABIN_SUCCESS, "exp a");
    TEST_ASSERT(rb_exp(&eb, &b, 100) == RABIN_SUCCESS, "exp b");
    TEST_ASSERT(rb_exp(&es, &s, 100) == RABIN_SUCCESS, "exp s");
    rb_mul(&prod, &ea, &eb, 100);
    TEST_ASSERT(rb_intersects(&prod, &es), "exp(a+b) ~ exp a * exp b");
    rb_clear_multi(&a, &b, &s, &ea, &eb, &prod, &es, NULL);
  }
}

/* ln(x * 2^k) ~ ln(x) + k ln 2 must intersect for exact x, k. */
static void test_ln_2exp(void)
{
  struct {
    u64 x;
    i64 k;
  } cases[] = {{3, 9}, {7, -11}, {10, 30}, {1, 3}, {5, -3}};
  for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
    rb_t x = {{0}, 0, 0, 0}, y = {{0}, 0, 0, 0};
    rb_t l1 = {{0}, 0, 0, 0}, l2 = {{0}, 0, 0, 0}, kln2 = {{0}, 0, 0, 0};
    rb_t sum = {{0}, 0, 0, 0}, kb = {{0}, 0, 0, 0}, ln2 = {{0}, 0, 0, 0};
    rb_init_multi(&x, &y, &l1, &l2, &kln2, &sum, &kb, &ln2, NULL);
    rb_set_u64(&x, cases[i].x);
    rb_set(&y, &x);
    if (cases[i].k >= 0) {
      rb_mul_2exp(&y, &y, (u64)cases[i].k);
    } else {
      rb_div_2exp(&y, &y, (u64)(-(cases[i].k + 1)) + 1u);
    }
    TEST_ASSERT(rb_ln(&l1, &y, 100) == RABIN_SUCCESS, "ln y");
    TEST_ASSERT(rb_ln(&l2, &x, 100) == RABIN_SUCCESS, "ln x");
    TEST_ASSERT(rb_set_ln2(&ln2, 100) == RABIN_SUCCESS, "ln2");
    rb_set_i64(&kb, cases[i].k);
    rb_mul(&kln2, &kb, &ln2, 100);
    rb_add(&sum, &l2, &kln2, 100);
    char msg[96];
    snprintf(msg, sizeof(msg), "ln(%" PRIu64 "*2^%" PRId64 ") ~ ln + kln2",
             cases[i].x, cases[i].k);
    TEST_ASSERT(rb_intersects(&l1, &sum), msg);
    rb_clear_multi(&x, &y, &l1, &l2, &kln2, &sum, &kb, &ln2, NULL);
  }
}

/* Monotonicity: for provably ordered exact inputs the results compare. */
static void test_monotone(void)
{
  rb_t a = {{0}, 0, 0, 0}, b = {{0}, 0, 0, 0};
  rb_t ea = {{0}, 0, 0, 0}, eb = {{0}, 0, 0, 0};
  rb_t la = {{0}, 0, 0, 0}, lb = {{0}, 0, 0, 0};
  rb_init_multi(&a, &b, &ea, &eb, &la, &lb, NULL);
  rb_cmp_t c;
  rb_set_u64(&a, 2);
  rb_set_u64(&b, 3);
  TEST_ASSERT(rb_exp(&ea, &a, 64) == RABIN_SUCCESS, "exp a");
  TEST_ASSERT(rb_exp(&eb, &b, 64) == RABIN_SUCCESS, "exp b");
  TEST_ASSERT(rb_cmp(&c, &ea, &eb) == RABIN_SUCCESS, "cmp exp");
  TEST_ASSERT(c == RB_CMP_LESS, "exp monotone");
  TEST_ASSERT(rb_ln(&la, &a, 64) == RABIN_SUCCESS, "ln a");
  TEST_ASSERT(rb_ln(&lb, &b, 64) == RABIN_SUCCESS, "ln b");
  TEST_ASSERT(rb_cmp(&c, &la, &lb) == RABIN_SUCCESS, "cmp ln");
  TEST_ASSERT(c == RB_CMP_LESS, "ln monotone");
  rb_clear_multi(&a, &b, &ea, &eb, &la, &lb, NULL);
}

/* Accuracy floors at working precisions well above double error. */
static void test_accuracy(void)
{
  u64 precs[] = {64, 100, 150};
  for (size_t j = 0; j < sizeof(precs) / sizeof(precs[0]); j++) {
    rb_t x = {{0}, 0, 0, 0}, r = {{0}, 0, 0, 0};
    rb_init_multi(&x, &r, NULL);
    rb_set_u64(&x, 1);
    TEST_ASSERT(rb_exp(&r, &x, precs[j]) == RABIN_SUCCESS, "exp acc");
    i64 acc = rb_rel_accuracy_bits(&r);
    TEST_ASSERT(acc >= (i64)precs[j] - 8, "exp acc >= prec-8");
    rb_set_u64(&x, 10);
    TEST_ASSERT(rb_ln(&r, &x, precs[j]) == RABIN_SUCCESS, "ln acc");
    acc = rb_rel_accuracy_bits(&r);
    TEST_ASSERT(acc >= (i64)precs[j] - 8, "ln acc >= prec-8");
    rb_clear_multi(&x, &r, NULL);
  }
}

/* In-place aliasing r == x and r == a. */
static void test_aliasing(void)
{
  rb_t r = {{0}, 0, 0, 0}, win = {{0}, 0, 0, 0};
  rb_init_multi(&r, &win, NULL);
  ball_of_double(&r, 2.0);
  TEST_ASSERT(rb_exp(&r, &r, 64) == RABIN_SUCCESS, "exp alias");
  window_double(&win, exp(2.0), 40);
  TEST_ASSERT(rb_contains(&win, &r), "exp alias window");

  ball_of_double(&r, 7.0);
  TEST_ASSERT(rb_ln(&r, &r, 64) == RABIN_SUCCESS, "ln alias");
  window_double(&win, log(7.0), 40);
  TEST_ASSERT(rb_contains(&win, &r), "ln alias window");
  rb_clear_multi(&r, &win, NULL);
}

/* Domain errors and poisoning. */
static void test_domain_poison(void)
{
  rb_t a = {{0}, 0, 0, 0}, r = {{0}, 0, 0, 0};
  rb_init_multi(&a, &r, NULL);

  /* ln of a strictly negative value. */
  rb_set_i64(&a, -5);
  rb_set_u64(&r, 9);
  TEST_ASSERT(rb_ln(&r, &a, 64) == RABIN_ERR_INVALID_ARG, "ln(-5)");
  TEST_ASSERT(is_poison(&r), "ln(-5) poison");

  /* ln of exact zero. */
  rb_set_u64(&a, 0);
  rb_set_i64(&r, 9);
  TEST_ASSERT(rb_ln(&r, &a, 64) == RABIN_ERR_INVALID_ARG, "ln(0)");
  TEST_ASSERT(is_poison(&r), "ln(0) poison");

  /* ln of -1 +/- 1 (normalized radius: rm = 2^63, re = -63). */
  rb_set_i64(&a, -1);
  a.rm = UINT64_C(0x8000000000000000);
  a.re = -63;
  rb_set_i64(&r, 9);
  TEST_ASSERT(rb_ln(&r, &a, 64) == RABIN_ERR_INVALID_ARG, "ln(-1+-1)");
  TEST_ASSERT(is_poison(&r), "ln(-1+-1) poison");

  /* ln of a ball enclosing zero: 1 +/- 4 (rm = 2^63, re = -61). */
  rb_set_u64(&a, 1);
  a.rm = UINT64_C(0x8000000000000000);
  a.re = -61;
  rb_set_i64(&r, 9);
  TEST_ASSERT(rb_ln(&r, &a, 64) == RABIN_ERR_INVALID_ARG, "ln(1+-4)");
  TEST_ASSERT(is_poison(&r), "ln(1+-4) poison");

  /* ln of a strictly positive but multiplicatively wide band:
   * 1000 +/- 960 -> min 40, z below -3/4. */
  rb_set_u64(&a, 1000);
  a.rm = UINT64_C(960) << 54; /* 960 * 2^54, top bit at 2^63 */
  a.re = -54;                 /* radius = 960 */
  rb_set_i64(&r, 9);
  TEST_ASSERT(rb_ln(&r, &a, 64) == RABIN_ERR_INVALID_ARG, "ln(wide)");
  TEST_ASSERT(is_poison(&r), "ln(wide) poison");

  /* prec == 0 on both routines. */
  rb_set_u64(&a, 2);
  rb_set_i64(&r, 9);
  TEST_ASSERT(rb_ln(&r, &a, 0) == RABIN_ERR_INVALID_ARG, "ln prec0");
  TEST_ASSERT(is_poison(&r), "ln prec0 poison");
  rb_set_i64(&r, 9);
  TEST_ASSERT(rb_exp(&r, &a, 0) == RABIN_ERR_INVALID_ARG, "exp prec0");
  TEST_ASSERT(is_poison(&r), "exp prec0 poison");

  /* prec over the 2^16 cap on both routines (series is superlinear;
   * the cap keeps every accepted call bounded to seconds). */
  rb_set_i64(&r, 9);
  TEST_ASSERT(rb_ln(&r, &a, (UINT64_C(1) << 16) + 1) == RABIN_ERR_INVALID_ARG,
              "ln prec over cap");
  TEST_ASSERT(is_poison(&r), "ln prec over cap poison");
  rb_set_i64(&r, 9);
  TEST_ASSERT(rb_exp(&r, &a, (UINT64_C(1) << 16) + 1) == RABIN_ERR_INVALID_ARG,
              "exp prec over cap");
  TEST_ASSERT(is_poison(&r), "exp prec over cap poison");

  /* exp of a ball too loose to reduce (0 +/- 2). */
  rb_set_u64(&a, 0);
  a.rm = UINT64_C(0x8000000000000000);
  a.re = -62; /* radius = 2 */
  rb_set_i64(&r, 9);
  TEST_ASSERT(rb_exp(&r, &a, 64) == RABIN_ERR_INVALID_ARG, "exp(0+-2)");
  TEST_ASSERT(is_poison(&r), "exp(0+-2) poison");

  /* exp overflow for |x| beyond 2^24. */
  rb_set_u64(&a, 1);
  rb_mul_2exp(&a, &a, 26);
  rb_set_i64(&r, 9);
  TEST_ASSERT(rb_exp(&r, &a, 64) == RABIN_ERR_OVERFLOW, "exp overflow");
  TEST_ASSERT(is_poison(&r), "exp overflow poison");

  /* ln overflow for exponent beyond 2^24. */
  rb_set_u64(&a, 1);
  rb_mul_2exp(&a, &a, 1u << 25); /* exponent 2^25 > 2^24 */
  rb_set_i64(&r, 9);
  TEST_ASSERT(rb_ln(&r, &a, 64) == RABIN_ERR_OVERFLOW, "ln overflow");
  TEST_ASSERT(is_poison(&r), "ln overflow poison");

  rb_clear_multi(&a, &r, NULL);
}

int main(void)
{
  RUN_TEST(test_exp_vs_double);
  RUN_TEST(test_ln_vs_double);
  RUN_TEST(test_exp_ln_roundtrip);
  RUN_TEST(test_exp_homomorphism);
  RUN_TEST(test_ln_2exp);
  RUN_TEST(test_monotone);
  RUN_TEST(test_accuracy);
  RUN_TEST(test_aliasing);
  RUN_TEST(test_domain_poison);
  rb_clear_constants();
  TEST_REPORT();
  return 0;
}
