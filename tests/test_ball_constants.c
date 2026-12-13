/*
 * test_ball_constants.c
 *
 * B5 tests for rb constants (pi, ln2, e, gamma) and rb_agm. Each constant
 * is checked against a rigorous dyadic enclosure built from published
 * decimal digits: the window [L*2^-K, (L+2)*2^-K] provably contains the
 * true constant (truncation error is far below one grid step), so the
 * computed ball must intersect it and must not be absurdly loose. Lower
 * precisions are checked by exact containment of the nearest double.
 * Domain errors (prec == 0, prec over cap, non-positive AGM inputs) must
 * report the documented code and poison the result to the exact zero ball.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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
  uint64_t m = (uint64_t)(f * 9007199254740992.0); /* 2^53 */
  i64 sh = (i64)e10 - 53;
  rz_t M = {0};
  TEST_ASSERT(rz_init(&M) == RABIN_SUCCESS, "init");
  TEST_ASSERT(rz_set_u64(&M, m) == RABIN_SUCCESS, "set");
  TEST_ASSERT(rb_set_rz(b, &M) == RABIN_SUCCESS, "set_rz");
  if (sh > 0) {
    TEST_ASSERT(rb_mul_2exp(b, b, (u64)sh) == RABIN_SUCCESS, "sh");
  } else if (sh < 0) {
    TEST_ASSERT(rb_div_2exp(b, b, (u64)(-sh)) == RABIN_SUCCESS, "sh");
  }
  rz_clear(&M);
}

/* Window ball [d*(1 - 2^-k), d*(1 + 2^-k)] built with exact steps. */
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

/*
 * Exact enclosure of the constant whose decimal digits (f places after the
 * radix point, integer part included) are `digits`, into iv:
 * with L = floor(D * 2^K / 10^f) and 10^-f * 2^K < 1,
 * the true value lies in [L * 2^-K, (L+2) * 2^-K].
 */
static void window_digits(rb_t* iv, const char* digits, u64 f, u64 K)
{
  rz_t D = {0}, num = {0}, den = {0}, two = {0}, hi_m = {0};
  rz_t rem = {0}, tmp = {0}, ten = {0};
  rz_init_multi(&D, &num, &den, &two, &hi_m, &rem, &tmp, &ten, NULL);
  TEST_ASSERT(rz_init_val(&D, digits) == RABIN_SUCCESS, "parse digits");
  rz_set_u64(&num, 1);
  TEST_ASSERT(rz_lshift(&num, &num, (int)K) == RABIN_SUCCESS, "lshift");
  TEST_ASSERT(rz_mul(&num, &D, &num) == RABIN_SUCCESS, "scale");
  rz_set_u64(&den, 1);
  rz_set_u64(&ten, 10);
  for (u64 i = 0; i < f; i++) {
    TEST_ASSERT(rz_mul(&tmp, &den, &ten) == RABIN_SUCCESS, "10^f");
    rz_swap(&den, &tmp);
  }
  TEST_ASSERT(rz_divmod(&two, &rem, &num, &den) == RABIN_SUCCESS, "div");
  /* two = L now; hi_m = L + 2. */
  rz_set_u64(&tmp, 2);
  TEST_ASSERT(rz_add(&hi_m, &two, &tmp) == RABIN_SUCCESS, "L+2");

  rb_t lo = {{0}, 0, 0, 0}, hi = {{0}, 0, 0, 0};
  rb_init_multi(&lo, &hi, NULL);
  TEST_ASSERT(rb_set_rz(&lo, &two) == RABIN_SUCCESS, "lo");
  TEST_ASSERT(rb_set_rz(&hi, &hi_m) == RABIN_SUCCESS, "hi");
  TEST_ASSERT(rb_div_2exp(&lo, &lo, K) == RABIN_SUCCESS, "lo scale");
  TEST_ASSERT(rb_div_2exp(&hi, &hi, K) == RABIN_SUCCESS, "hi scale");
  TEST_ASSERT(rb_set_interval(iv, &lo, &hi, K + 16) == RABIN_SUCCESS, "iv");
  rb_clear_multi(&lo, &hi, NULL);
  rz_clear_multi(&D, &num, &den, &two, &hi_m, &rem, &tmp, &ten, NULL);
}

/* Check ball b against the digit window: intersection + loose-radius cap.
 * When the ball is provably finer than the grid (prec > K + 8) containment
 * is checked too: the ball must sit inside the rigorous digit window. */
static void check_window_acc(const rb_t* b, const char* digits, u64 f, u64 K,
                             u64 prec, const char* tag)
{
  rb_t iv = {{0}, 0, 0, 0};
  rb_init(&iv);
  window_digits(&iv, digits, f, K);
  TEST_ASSERT(rb_intersects(b, &iv), tag);
  if (prec > K + 8) {
    char msg[96];
    snprintf(msg, sizeof(msg), "%s in window", tag);
    TEST_ASSERT(rb_contains(&iv, b), msg);
  }
  i64 acc = rb_rel_accuracy_bits(b);
  char msg[96];
  snprintf(msg, sizeof(msg), "%s acc>=%llu", tag, (unsigned long long)prec);
  TEST_ASSERT(acc >= (i64)prec - 6, msg);
  rb_clear(&iv);
}

/* --- constants ------------------------------------------------------------ */

/* pi through 60 decimals, K = 110 grid. */
static const char* PI_DIGITS =
    "3.14159265358979323846264338327950288419"
    "7169399375105820974944";

TEST(pi_window)
{
  rb_t b = {{0}, 0, 0, 0};
  rb_init(&b);
  u64 precs[] = {64, 120};
  for (size_t i = 0; i < 2; i++) {
    TEST_ASSERT(rb_set_pi(&b, precs[i]) == RABIN_SUCCESS, "pi set");
    TEST_ASSERT(rb_is_pos(&b), "pi pos");
    check_window_acc(&b, PI_DIGITS, 60, 110, precs[i], "pi");
  }
  rb_clear(&b);
}

static const char* LN2_DIGITS =
    "0.69314718055994530941723212145817656807"
    "5500134360255254120680";

TEST(ln2_window)
{
  rb_t b = {{0}, 0, 0, 0};
  rb_init(&b);
  u64 precs[] = {64, 120};
  for (size_t i = 0; i < 2; i++) {
    TEST_ASSERT(rb_set_ln2(&b, precs[i]) == RABIN_SUCCESS, "ln2 set");
    TEST_ASSERT(rb_is_pos(&b), "ln2 pos");
    check_window_acc(&b, LN2_DIGITS, 60, 110, precs[i], "ln2");
  }
  rb_clear(&b);
}

static const char* E_DIGITS =
    "2.7182818284590452353602874713526624977572"
    "47093699959574966967";

TEST(e_window)
{
  rb_t b = {{0}, 0, 0, 0};
  rb_init(&b);
  u64 precs[] = {64, 120};
  for (size_t i = 0; i < 2; i++) {
    TEST_ASSERT(rb_set_e(&b, precs[i]) == RABIN_SUCCESS, "e set");
    TEST_ASSERT(rb_is_pos(&b), "e pos");
    check_window_acc(&b, E_DIGITS, 60, 110, precs[i], "e");
  }
  rb_clear(&b);
}

/*
 * gamma through 34 decimals (validated to 35 digits by Euler-Maclaurin
 * cross-checks); rigorous accuracy of the library series is capped near
 * 230 bits, so a 300-bit request must still succeed, just looser.
 */
static const char* GAMMA_DIGITS = "0.5772156649015328606065120900824024";

TEST(gamma_window)
{
  rb_t b = {{0}, 0, 0, 0};
  rb_init(&b);
  u64 precs[] = {64, 120};
  for (size_t i = 0; i < 2; i++) {
    TEST_ASSERT(rb_set_gamma(&b, precs[i]) == RABIN_SUCCESS, "gamma set");
    TEST_ASSERT(rb_is_pos(&b), "gamma pos");
    check_window_acc(&b, GAMMA_DIGITS, 34, 110, precs[i], "gamma");
  }
  /* Beyond the EM cap: still a valid (capped) ball, no error. */
  TEST_ASSERT(rb_set_gamma(&b, 300) == RABIN_SUCCESS, "gamma 300");
  rb_t iv = {{0}, 0, 0, 0};
  rb_init(&iv);
  window_digits(&iv, GAMMA_DIGITS, 34, 110);
  TEST_ASSERT(rb_intersects(&b, &iv), "gamma 300 window");
  TEST_ASSERT(rb_rel_accuracy_bits(&b) >= 150, "gamma 300 acc");
  rb_clear(&iv);
  rb_clear(&b);
}

/*
 * 95 decimal digits of gamma, verified by an independent exact-rational
 * Euler-Maclaurin computation (truncation < 1e-100).
 */
static const char* GAMMA95_DIGITS =
    "0.5772156649015328606065120900824024"
    "3104215933593992359880576723488486"
    "778924685319532892959617651";

/*
 * Rigor at high precisions, above the range the low-prec tests reach.
 * The EM partial sum truncates BELOW gamma by R ~ 4.78 * 2^-234, and
 * the radius charge covers that from below, so the ball's top edge
 * clears gamma by only the pack slack (~2^-256 at prec 280). The K=260
 * digit window (rigorous since 2^260 < 10^95) spans at most 2 * 2^-260
 * = 2^-259 above gamma, so the window fits strictly inside the ball at
 * every prec up to the w=280 cap: window inside ball + window contains
 * gamma => ball contains gamma. A too-small remainder charge breaks
 * this containment at these precisions first.
 */
TEST(gamma_high_prec_rigor)
{
  rb_t b = {{0}, 0, 0, 0};
  rb_init(&b);
  u64 precs[] = {232, 250, 280};
  for (size_t i = 0; i < 3; i++) {
    TEST_ASSERT(rb_set_gamma(&b, precs[i]) == RABIN_SUCCESS, "gamma set");
    rb_t iv = {{0}, 0, 0, 0};
    rb_init(&iv);
    window_digits(&iv, GAMMA95_DIGITS, 95, 260);
    char msg[64];
    snprintf(msg, sizeof(msg), "gamma p=%llu contains window",
             (unsigned long long)precs[i]);
    TEST_ASSERT(rb_contains(&b, &iv), msg);
    rb_clear(&iv);
  }
  rb_clear(&b);
}

TEST(const_contains_double)
{
  struct {
    rabin_err_t (*fn)(rb_t*, u64);
    double d;
    const char* tag;
  } tab[] = {
      {rb_set_pi, M_PI, "pi"},
      {rb_set_ln2, M_LN2, "ln2"},
      {rb_set_e, M_E, "e"},
      {rb_set_gamma, 0.5772156649015328606, "gamma"},
  };
  rb_t b = {{0}, 0, 0, 0};
  rb_init(&b);
  for (size_t i = 0; i < 4; i++) {
    rb_t d = {{0}, 0, 0, 0};
    rb_init(&d);
    ball_of_double(&d, tab[i].d);
    for (u64 prec = 1; prec <= 21; prec *= 2) {
      TEST_ASSERT(tab[i].fn(&b, prec) == RABIN_SUCCESS, "const set");
      char msg[64];
      snprintf(msg, sizeof(msg), "%s p=%llu contains double", tab[i].tag,
               (unsigned long long)prec);
      TEST_ASSERT(rb_contains(&b, &d), msg);
    }
    rb_clear(&d);
  }
  rb_clear(&b);
}

TEST(const_bad_prec_poisons)
{
  rb_t b = {{0}, 0, 0, 0};
  rb_init(&b);
  rb_set_pi(&b, 64); /* dirty the slot first */
  TEST_ASSERT(rb_set_pi(&b, 0) == RABIN_ERR_INVALID_ARG, "pi p0");
  TEST_ASSERT(is_poison(&b), "pi p0 poison");
  rb_set_ln2(&b, 64);
  TEST_ASSERT(rb_set_ln2(&b, 0) == RABIN_ERR_INVALID_ARG, "ln2 p0");
  TEST_ASSERT(is_poison(&b), "ln2 p0 poison");
  rb_set_e(&b, 64);
  TEST_ASSERT(rb_set_e(&b, (UINT64_C(1) << 40) + 1) == RABIN_ERR_INVALID_ARG,
              "e over cap");
  TEST_ASSERT(is_poison(&b), "e cap poison");
  rb_set_gamma(&b, 64);
  TEST_ASSERT(
      rb_set_gamma(&b, (UINT64_C(1) << 40) + 1) == RABIN_ERR_INVALID_ARG,
      "gamma over cap");
  TEST_ASSERT(is_poison(&b), "gamma cap poison");
  rb_clear(&b);
}

TEST(const_cache_and_clear)
{
  rb_t b = {{0}, 0, 0, 0};
  rb_init(&b);
  /* 50 caches, 80 recomputes, 60 then serves from the 80 slot. */
  TEST_ASSERT(rb_set_pi(&b, 50) == RABIN_SUCCESS, "pi 50");
  check_window_acc(&b, PI_DIGITS, 60, 110, 50, "pi50");
  TEST_ASSERT(rb_set_pi(&b, 80) == RABIN_SUCCESS, "pi 80");
  check_window_acc(&b, PI_DIGITS, 60, 110, 80, "pi80");
  TEST_ASSERT(rb_set_pi(&b, 60) == RABIN_SUCCESS, "pi 60 cached");
  check_window_acc(&b, PI_DIGITS, 60, 110, 60, "pi60");
  TEST_ASSERT(rb_clear_constants() == RABIN_SUCCESS, "clear");
  /* Recompute after clearing still works. */
  TEST_ASSERT(rb_set_pi(&b, 40) == RABIN_SUCCESS, "pi after clear");
  rb_set_e(&b, 40);
  TEST_ASSERT(rb_clear_constants() == RABIN_SUCCESS, "clear twice");
  rb_clear(&b);
}

/* --- AGM ------------------------------------------------------------------ */

static double d_agm(double a, double b)
{
  for (int i = 0; i < 600; i++) {
    double na = (a + b) * 0.5;
    b = sqrt(a * b);
    a = na;
    if (a == b) break;
  }
  return (a + b) * 0.5;
}

TEST(agm_windows)
{
  struct {
    double a, b;
  } pairs[] = {
      {1.0, 1.0},  {1.0, 2.0},        {1.0, 1.4142135623730951},
      {2.0, 0.5},  {3.75, 3.7500001}, {1.0, 1e-8},
      {1e6, 1e-6}, {0.25, 4.0},
  };
  for (size_t i = 0; i < sizeof(pairs) / sizeof(pairs[0]); i++) {
    rb_t a = {{0}, 0, 0, 0}, b = {{0}, 0, 0, 0}, r = {{0}, 0, 0, 0};
    rb_t win = {{0}, 0, 0, 0};
    rb_init_multi(&a, &b, &r, &win, NULL);
    ball_of_double(&a, pairs[i].a);
    ball_of_double(&b, pairs[i].b);
    window_double(&win, d_agm(pairs[i].a, pairs[i].b), 30);
    TEST_ASSERT(rb_agm(&r, &a, &b, 120) == RABIN_SUCCESS, "agm");
    TEST_ASSERT(rb_contains(&win, &r), "agm in window");
    if (pairs[i].a != pairs[i].b) {
      /* min <= agm <= max must be provable via rb_cmp with exact ends;
       * for a == b the interval comparison is legitimately undecided. */
      rb_cmp_t c;
      const rb_t* mn = pairs[i].a <= pairs[i].b ? &a : &b;
      const rb_t* mx = pairs[i].a <= pairs[i].b ? &b : &a;
      TEST_ASSERT(rb_cmp(&c, mn, &r) == RABIN_SUCCESS, "cmp lo");
      TEST_ASSERT(c == RB_CMP_LESS || c == RB_CMP_EQUAL, "agm >= min");
      TEST_ASSERT(rb_cmp(&c, &r, mx) == RABIN_SUCCESS, "cmp hi");
      TEST_ASSERT(c == RB_CMP_LESS || c == RB_CMP_EQUAL, "agm <= max");
    }
    rb_clear_multi(&a, &b, &r, &win, NULL);
  }
}

TEST(agm_exact_and_alias)
{
  rb_t a = {{0}, 0, 0, 0}, r = {{0}, 0, 0, 0}, b = {{0}, 0, 0, 0};
  rb_init_multi(&a, &r, &b, NULL);
  /* agm(a, a) is a: the result ball must contain the exact point. */
  rb_set_u64(&a, 7);
  rb_mul_2exp(&a, &a, 33);
  TEST_ASSERT(rb_agm(&r, &a, &a, 100) == RABIN_SUCCESS, "agm(a,a)");
  TEST_ASSERT(rb_contains(&r, &a), "agm(a,a) contains a");
  TEST_ASSERT(rb_rel_accuracy_bits(&r) >= 94, "agm(a,a) acc");
  /* Alias r == a: same enclosure must come out. */
  rb_set_u64(&a, 2);
  rb_set_u64(&b, 8);
  rb_set(&r, &a);
  TEST_ASSERT(rb_agm(&r, &r, &b, 120) == RABIN_SUCCESS, "agm alias");
  rb_t win = {{0}, 0, 0, 0};
  rb_init(&win);
  window_double(&win, d_agm(2.0, 8.0), 30);
  TEST_ASSERT(rb_contains(&win, &r), "agm alias in window");
  rb_clear_multi(&a, &r, &b, &win, NULL);
}

TEST(agm_domain_poisons)
{
  rb_t a = {{0}, 0, 0, 0}, b = {{0}, 0, 0, 0}, r = {{0}, 0, 0, 0};
  rb_init_multi(&a, &b, &r, NULL);
  rb_set_u64(&b, 3);

  rb_set_u64(&a, 5);
  TEST_ASSERT(rb_agm(&r, &a, &b, 0) == RABIN_ERR_INVALID_ARG, "agm p0");

  rb_set_u64(&r, 1); /* dirty the slot first */
  rb_set_u64(&a, 0);
  TEST_ASSERT(rb_agm(&r, &a, &b, 64) == RABIN_ERR_INVALID_ARG, "agm zero");
  TEST_ASSERT(is_poison(&r), "agm zero poison");

  rb_set_i64(&a, -4);
  TEST_ASSERT(rb_agm(&r, &a, &b, 64) == RABIN_ERR_INVALID_ARG, "agm neg");
  TEST_ASSERT(is_poison(&r), "agm neg poison");

  /* Ball straddling zero: not provably positive. */
  rb_set_i64(&a, -1);
  a.rm = UINT64_C(0x8000000000000000);
  a.re = -1; /* -1 +/- 1 */
  TEST_ASSERT(rb_agm(&r, &a, &b, 64) == RABIN_ERR_INVALID_ARG, "agm straddle");
  TEST_ASSERT(is_poison(&r), "agm straddle poison");

  rb_clear_multi(&a, &b, &r, NULL);
}

/* --- entry point ----------------------------------------------------------
 */

int main(void)
{
  RUN_TEST(pi_window);
  RUN_TEST(ln2_window);
  RUN_TEST(e_window);
  RUN_TEST(gamma_window);
  RUN_TEST(gamma_high_prec_rigor);
  RUN_TEST(const_contains_double);
  RUN_TEST(const_bad_prec_poisons);
  RUN_TEST(const_cache_and_clear);
  RUN_TEST(agm_windows);
  RUN_TEST(agm_exact_and_alias);
  RUN_TEST(agm_domain_poisons);
  TEST_REPORT();
  return 0;
}
