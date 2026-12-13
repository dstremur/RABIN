/*
 * test_ball_showcase.c
 *
 * High-accuracy showcase for the ball layer: pi, e, and Gelfond's
 * constant e^pi pinned to verified decimal digits at a 1200-digit rung
 * (prec 4096) and a 10000-digit rung (prec 34000, ~10235 digits), plus
 * a performance summary with wall-clock timings and bench charts.
 *
 * Digit provenance (see showcase_digits.h; computed independently of
 * this library, all methods agree on the first 10000 fractional digits).
 *
 * Window geometry (as in test_ball_constants): f fractional digits and a
 * grid K with 2^K < 10^f put the true value provably in the two-cell
 * window [L*2^-K, (L+2)*2^-K]. 1200-digit rung: K = 3980
 * (2^3980 < 10^1198.1); 10000-digit rung: K = 33200 (2^33200 <
 * 10^9998.2). At prec > K + 8 the computed ball must sit inside the
 * window (containment, not mere intersection).
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#include "../include/rabin_errors.h"
#include "../include/rb.h"
#include "../include/rz.h"
#include "bench_plot.h"
#include "showcase_digits.h"
#include "test_util.h"

/* --- helpers -------------------------------------------------------------- */

static double now_sec(void)
{
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/*
 * First f fractional digits of `s` as a digit-only NUL-terminated string
 * (rz_init_val skips non-digit characters). Buffer must hold 10016 bytes.
 */
static void digits_truncated(const char* s, u64 f, char* out)
{
  char* o = out;
  int seen_dot = 0;
  u64 frac = 0;
  for (; *s != '\0'; s++) {
    char c = *s;
    if (c == '.') {
      seen_dot = 1;
      continue;
    }
    if (seen_dot) {
      if (frac >= f) break;
      frac++;
    }
    *o++ = c;
  }
  *o = '\0';
}

/*
 * Exact enclosure of the constant whose decimal digits (f places after the
 * radix point, integer part included) are `digits`, into iv: with
 * L = floor(D * 2^K / 10^f) and 10^-f * 2^K < 1, the true value lies in
 * [L * 2^-K, (L+2) * 2^-K].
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

/*
 * Window check + accuracy floor for one (ball, constant) pair: the ball
 * must intersect the rigorous digit window, sit inside it whenever the
 * prec out-resolves the grid (prec > K + 8), and state at least prec - 6
 * achieved bits.
 */
static void check_showcase(const rb_t* b, const char* digits, u64 f, u64 K,
                           u64 prec, const char* tag)
{
  char trunc[10016];
  digits_truncated(digits, f, trunc);
  rb_t iv = {{0}, 0, 0, 0};
  rb_init(&iv);
  window_digits(&iv, trunc, f, K);
  char msg[96];
  snprintf(msg, sizeof(msg), "%s intersects window", tag);
  TEST_ASSERT(rb_intersects(b, &iv), msg);
  if (prec > K + 8) {
    snprintf(msg, sizeof(msg), "%s inside window", tag);
    TEST_ASSERT(rb_contains(&iv, b), msg);
  }
  i64 acc = rb_rel_accuracy_bits(b);
  snprintf(msg, sizeof(msg), "%s acc >= %llu", tag, (unsigned long long)prec);
  TEST_ASSERT(acc >= (i64)prec - 6, msg);
  rb_clear(&iv);
}

/* Print the certified decimal rendering, truncated for readability. */
static void show(const rb_t* a, const char* tag)
{
  static char buf[4400]; /* render is capped at 4096 fractional digits */
  if (rb_get_decimal(a, buf, sizeof(buf)) == RABIN_SUCCESS)
    printf("  %-6s = %.90s ...\n", tag, buf);
}

/* --- 1200-digit rung -------------------------------------------------------
 */

TEST(pi_e_1200_digits)
{
  rb_t b = {{0}, 0, 0, 0};
  rb_init(&b);
  u64 precs[] = {256, 1024, 4096};
  for (size_t i = 0; i < 3; i++) {
    TEST_ASSERT(rb_set_pi(&b, precs[i]) == RABIN_SUCCESS, "pi set");
    check_showcase(&b, PI_SHOWCASE_DIGITS, 1200, 3980, precs[i], "pi");
    TEST_ASSERT(rb_set_e(&b, precs[i]) == RABIN_SUCCESS, "e set");
    check_showcase(&b, E_SHOWCASE_DIGITS, 1200, 3980, precs[i], "e");
  }
  show(&b, "e");
  rb_clear(&b);
}

TEST(gelfond_1200_digits)
{
  rb_t p = {{0}, 0, 0, 0}, x = {{0}, 0, 0, 0}, l = {{0}, 0, 0, 0};
  rb_init_multi(&p, &x, &l, NULL);
  TEST_ASSERT(rb_set_pi(&p, 4096) == RABIN_SUCCESS, "pi 4096");
  TEST_ASSERT(rb_exp(&x, &p, 4096) == RABIN_SUCCESS, "exp 4096");
  check_showcase(&x, EPI_SHOWCASE_DIGITS, 1200, 3980, 4096, "e^pi");
  show(&x, "e^pi");

  /* Round trip: the ln(e^pi) ball must land inside the rigorous pi digit
   * window (the window is two grid cells wide, so containment is checked
   * window-contains-ball, as in check_showcase). */
  TEST_ASSERT(rb_ln(&l, &x, 4096) == RABIN_SUCCESS, "ln 4096");
  check_showcase(&l, PI_SHOWCASE_DIGITS, 1200, 3980, 4096, "ln(e^pi)");
  rb_clear_multi(&p, &x, &l, NULL);
}

/* --- 10000-digit rung ------------------------------------------------------
 */

TEST(high_acc_10000_digits)
{
  const u64 PREC = 34000; /* ~10235 decimal digits */
  const u64 K = 33200;    /* 2^33200 < 10^9998.2 < 10^10000 */
  rb_t p = {{0}, 0, 0, 0}, x = {{0}, 0, 0, 0};
  rb_t l = {{0}, 0, 0, 0}, b = {{0}, 0, 0, 0};
  rb_init_multi(&p, &x, &l, &b, NULL);

  TEST_ASSERT(rb_set_pi(&b, PREC) == RABIN_SUCCESS, "pi 34000");
  check_showcase(&b, PI_SHOWCASE_DIGITS, 10000, K, PREC, "pi");
  show(&b, "pi");

  TEST_ASSERT(rb_set_e(&b, PREC) == RABIN_SUCCESS, "e 34000");
  check_showcase(&b, E_SHOWCASE_DIGITS, 10000, K, PREC, "e");
  show(&b, "e");

  TEST_ASSERT(rb_set_pi(&p, PREC) == RABIN_SUCCESS, "pi for exp");
  TEST_ASSERT(rb_exp(&x, &p, PREC) == RABIN_SUCCESS, "exp 34000");
  check_showcase(&x, EPI_SHOWCASE_DIGITS, 10000, K, PREC, "e^pi");
  show(&x, "e^pi");

  /* Round trip at full scale: ln(e^pi) lands inside the rigorous pi
   * digit window. */
  TEST_ASSERT(rb_ln(&l, &x, PREC) == RABIN_SUCCESS, "ln 34000");
  check_showcase(&l, PI_SHOWCASE_DIGITS, 10000, K, PREC, "ln(e^pi)");

  rb_clear_multi(&p, &x, &l, &b, NULL);
}

/* --- performance summary ----------------------------------------------------
 */

TEST(perf_summary)
{
  const u64 precs[] = {4096, 34000};
  rb_t p = {{0}, 0, 0, 0}, x = {{0}, 0, 0, 0};
  rb_t l = {{0}, 0, 0, 0}, e = {{0}, 0, 0, 0};
  rb_init_multi(&p, &x, &l, &e, NULL);

  printf("  op                 prec    achieved bits   wall time\n");
  for (size_t i = 0; i < 2; i++) {
    u64 prec = precs[i];
    double t0 = now_sec();
    rb_clear_constants(); /* cold: every timed call recomputes */
    TEST_ASSERT(rb_set_pi(&p, prec) == RABIN_SUCCESS, "pi set");
    double t_pi = now_sec() - t0;

    t0 = now_sec();
    rb_clear_constants();
    TEST_ASSERT(rb_set_e(&e, prec) == RABIN_SUCCESS, "e set");
    double t_e = now_sec() - t0;

    t0 = now_sec();
    TEST_ASSERT(rb_exp(&x, &p, prec) == RABIN_SUCCESS, "exp set");
    double t_exp = now_sec() - t0; /* includes the internal ln2 constant */

    t0 = now_sec();
    TEST_ASSERT(rb_ln(&l, &x, prec) == RABIN_SUCCESS, "ln set");
    double t_ln = now_sec() - t0;

    printf("  rb_set_pi        %6llu  %10lld  %8.3f s\n",
           (unsigned long long)prec, (long long)rb_rel_accuracy_bits(&p), t_pi);
    printf("  rb_set_e         %6llu  %10lld  %8.3f s\n",
           (unsigned long long)prec, (long long)rb_rel_accuracy_bits(&e), t_e);
    printf("  rb_exp(pi)       %6llu  %10lld  %8.3f s\n",
           (unsigned long long)prec, (long long)rb_rel_accuracy_bits(&x),
           t_exp);
    printf("  rb_ln(exp(pi))   %6llu  %10lld  %8.3f s\n",
           (unsigned long long)prec, (long long)rb_rel_accuracy_bits(&l), t_ln);
  }
  rb_clear_multi(&p, &x, &l, &e, NULL);
}

/* Bench chart: cold constant construction and the exp chain vs precision. */

typedef struct {
  u64 prec;
  rb_t* p;
} sc_ctx_t;

static uint64_t bench_set_pi(void* ctx, size_t iters)
{
  sc_ctx_t* c = (sc_ctx_t*)ctx;
  uint64_t acc = 0;
  for (size_t i = 0; i < iters; i++) {
    rb_clear_constants(); /* cold every rep */
    rb_set_pi(c->p, c->prec);
    acc ^= (uint64_t)(uintptr_t)c->p->e;
  }
  return acc;
}

static uint64_t bench_set_e(void* ctx, size_t iters)
{
  sc_ctx_t* c = (sc_ctx_t*)ctx;
  rb_t e = {{0}, 0, 0, 0};
  rb_init(&e);
  uint64_t acc = 0;
  for (size_t i = 0; i < iters; i++) {
    rb_clear_constants();
    rb_set_e(&e, c->prec);
    acc ^= (uint64_t)(uintptr_t)e.e;
  }
  rb_clear(&e);
  return acc;
}

static uint64_t bench_exp_pi(void* ctx, size_t iters)
{
  sc_ctx_t* c = (sc_ctx_t*)ctx;
  rb_t x = {{0}, 0, 0, 0};
  rb_init(&x);
  uint64_t acc = 0;
  for (size_t i = 0; i < iters; i++) {
    rb_clear_constants();
    rb_set_pi(c->p, c->prec);
    rb_exp(&x, c->p, c->prec);
    acc ^= (uint64_t)(uintptr_t)x.e;
  }
  rb_clear(&x);
  return acc;
}

TEST(bench_transcendentals)
{
  const u64 PRECS[] = {4096, 34000};
  rb_t p0 = {{0}, 0, 0, 0};
  rb_t p1 = {{0}, 0, 0, 0};
  rb_init_multi(&p0, &p1, NULL);

  sc_ctx_t ctxs[2] = {{PRECS[0], &p0}, {PRECS[1], &p1}};
  bench_case_t cases[2] = {{.bits = (int)PRECS[0], .ctx = &ctxs[0]},
                           {.bits = (int)PRECS[1], .ctx = &ctxs[1]}};
  bench_algo_t algos[] = {{"set_pi", NULL, bench_set_pi},
                          {"set_e", NULL, bench_set_e},
                          {"exp(pi)", NULL, bench_exp_pi}};
  bench_run_and_plot("Showcase transcendentals (cold)", algos, 3, cases, 2, 3);

  rb_clear_multi(&p0, &p1, NULL);
}

int main(void)
{
  RUN_TEST(pi_e_1200_digits);
  RUN_TEST(gelfond_1200_digits);
  RUN_TEST(high_acc_10000_digits);
  RUN_TEST(perf_summary);
  RUN_TEST(bench_transcendentals);
  rb_clear_constants();
  return TEST_REPORT();
}