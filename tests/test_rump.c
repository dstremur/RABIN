/*
 * test_rump.c
 *
 * Torture & rigor suite for the rb (ball) module: Rump's royal-road
 * polynomial, extreme exponent-gap absorption, the Ramanujan near-integer,
 * in-place aliasing, zero-straddling domain errors, and Muller's chaotic
 * recurrence. Every verdict is taken against exact arithmetic (rz_t/rq_t
 * oracles) — no float decides whether the ball is right.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../include/rb.h"
#include "../include/rq.h"

static int failures = 0;

#define CHECK(cond, msg)                                        \
  do {                                                          \
    if (!(cond)) {                                              \
      fprintf(stderr, "[FAIL] Line %d: %s\n", __LINE__, (msg)); \
      failures++;                                               \
    } else {                                                    \
      printf("  [PASS] %s\n", (msg));                           \
    }                                                           \
  } while (0)

static void section(const char* title)
{
  static int n = 0;
  printf("\n--- %d. %s\n", ++n, title);
}

/* Render `ball` as its certified decimal; fall back to the raw debug form. */
static void ball_decimal(const rb_t* ball, char* buf, size_t cap)
{
  if (rb_get_decimal(ball, buf, cap) != RABIN_SUCCESS &&
      rb_to_string(ball, 0, buf, cap) != RABIN_SUCCESS) {
    snprintf(buf, cap, "(unrenderable)");
  }
}

/*
 * Evaluate Rump's polynomial in ball arithmetic at `prec`:
 *   f(a,b) = 333.75 b^6 + a^2 (11 a^2 b^2 - b^6 - 121 b^4 - 2) + 5.5 b^8 +
 * a/(2b) Grouped in s = b^2 with a common denominator (fewest roundings): P =
 * 22 s^4 + 1335 s^3 + 4 a^2 ( s (11 a^2 - s^2 - 121 s) - 2 ) f = (P b + 2 a) /
 * (4 b)
 */
static void rump_eval(rb_t* out, const rb_t* a, const rb_t* b, u64 prec)
{
  rb_t s, q, t1, t2, p;
  rb_init_multi(&s, &q, &t1, &t2, &p, NULL);

  rb_mul(&s, b, b, prec);    /* s = b^2   */
  rb_mul(&q, a, a, prec);    /* q = a^2   */
  rb_mul(&t1, &s, &s, prec); /* t1 = b^4  */

  /* p = s * (11 q - t1 - 121 s) - 2  =  11 a^2 b^2 - b^6 - 121 b^4 - 2 */
  rb_set_u64(&p, 11);
  rb_mul(&p, &p, &q, prec);
  rb_sub(&p, &p, &t1, prec);
  rb_set_u64(&t2, 121);
  rb_mul(&t2, &t2, &s, prec);
  rb_sub(&p, &p, &t2, prec);
  rb_mul(&p, &p, &s, prec);
  rb_set_u64(&t2, 2);
  rb_sub(&p, &p, &t2, prec);

  /* p = 4 q p + 1335 s^3 + 22 s^4   (q is scratch for small constants now) */
  rb_mul(&p, &p, &q, prec);
  rb_set_u64(&q, 4);
  rb_mul(&p, &p, &q, prec);
  rb_mul(&t2, &t1, &s, prec); /* s^3 */
  rb_set_u64(&q, 1335);
  rb_mul(&t2, &t2, &q, prec);
  rb_add(&p, &p, &t2, prec);
  rb_mul(&t2, &t1, &t1, prec); /* s^4 */
  rb_set_u64(&q, 22);
  rb_mul(&t2, &t2, &q, prec);
  rb_add(&p, &p, &t2, prec);

  /* out = (p b + 2 a) / (4 b) */
  rb_mul(out, &p, b, prec);
  rb_set_u64(&t2, 2);
  rb_mul(&t2, &t2, a, prec);
  rb_add(out, out, &t2, prec);
  rb_set_u64(&t2, 4);
  rb_mul(&t2, &t2, b, prec);
  rb_div(out, out, &t2, prec);

  rb_clear_multi(&s, &q, &t1, &t2, &p, NULL);
}

/*
 * 1. RUMP'S ROYAL ROAD POLYNOMIAL (Ill-Conditioned Cancellation)
 * At (a, b) = (77617, 33096) the exact value is -54767/66192 ~ -0.82739...,
 * terms cancel from ~1e36 down to ~1, and plain IEEE-754 double returns a
 * value with the WRONG SIGN (+1.1726...). A rigorous ball must enclose the
 * exact rational at every precision, blowing the radius up instead of
 * silently lying. A second known-hard input pair is checked as well.
 * Both oracle fractions below were computed independently with exact integer
 * arithmetic in `bc` (two algebraic forms agreeing digit-for-digit).
 */
static void test_rump_polynomial(void)
{
  static const struct {
    int64_t a, b;
    const char *num, *den; /* exact value f(a,b) = num / den */
    const char* approx;
  } cases[] = {
      {77617, 33096, "-54767", "66192",
       "-0.8273960599468213681411650954798162919990331157843848"},
      {10757474, 314159,
       "-139150615587852652737021692053885885776113905593257017", "1256636",
       "-110732635057289981137753249193788723047974039891.6289339"},
  };
  static const int64_t precs[] = {32, 64, 128, 256};

  rb_t a, b, exact, acc;
  rb_init_multi(&a, &b, &exact, &acc, NULL);

  for (size_t c = 0; c < sizeof cases / sizeof cases[0]; c++) {
    /* Certified enclosure of the exact rational oracle (radius ~ 2^-1024
       relative): if our ball contains THIS, it contains the true value. */
    rb_t num, den;
    rb_init_multi(&num, &den, NULL);
    rb_set_str(&num, cases[c].num);
    rb_set_str(&den, cases[c].den);
    rb_div(&exact, &num, &den, 1024);

    printf("   f(%" PRId64 ", %" PRId64 ") = %s...\n", cases[c].a, cases[c].b,
           cases[c].approx);

    /* Textbook IEEE-754 double evaluation of the original expression. */
    double da = (double)cases[c].a, db = (double)cases[c].b;
    double b2 = db * db, b4 = b2 * b2, b6 = b4 * b2, b8 = b4 * b4;
    double dval = 333.75 * b6 +
                  da * da * (11.0 * da * da * b2 - b6 - 121.0 * b4 - 2.0) +
                  5.5 * b8 + da / (2.0 * db);
    printf(
        "   IEEE double : %+.17g%s\n", dval,
        (dval < 0) != (cases[c].approx[0] == '-') ? "   <-- WRONG SIGN!" : "");

    printf("   %-6s %10s %7s  %s\n", "prec", "acc(bits)", "holds",
           "certified value +/- error bound");
    int all_hold = 1;
    for (size_t i = 0; i < sizeof precs / sizeof precs[0]; i++) {
      rb_set_i64(&a, cases[c].a);
      rb_set_i64(&b, cases[c].b);
      rump_eval(&acc, &a, &b, (u64)precs[i]);

      /* Even at prec=32 the ball MUST enclose the exact oracle. */
      int holds = rb_contains(&acc, &exact);
      all_hold = all_hold && holds;

      char dec[512];
      ball_decimal(&acc, dec, sizeof dec);
      printf("   %-6" PRId64 " %10" PRId64 " %7s  %s\n", precs[i],
             (int64_t)rb_rel_accuracy_bits(&acc), holds ? "YES" : "NO", dec);
    }

    char msg[160];
    snprintf(msg, sizeof msg,
             "Rump f(%" PRId64 ", %" PRId64
             "): ball encloses exact value at "
             "all precisions",
             cases[c].a, cases[c].b);
    CHECK(all_hold, msg);

    rb_clear_multi(&num, &den, NULL);
  }

  rb_clear_multi(&a, &b, &exact, &acc, NULL);
}

/*
 * 2. EXTREME EXPONENT GAP ABSORPTION (1 + 2^-10000 - 1)
 * Tests whether adding a microscopic value to 1 properly inflates the radius
 * instead of silently dropping the low-order bits without error tracking.
 */
static void test_exponent_gap_rigor(void)
{
  rb_t one, tiny, sum, diff, zero;
  rb_init_multi(&one, &tiny, &sum, &diff, &zero, NULL);

  rb_set_i64(&one, 1);
  rb_set_i64(&zero, 0);

  /* Construct tiny = 2^-5000 via repeated squaring of 1/2 */
  rb_set_i64(&tiny, 2);
  rb_div(&tiny, &one, &tiny, 64); /* 2^-1 */
  for (int i = 0; i < 13; i++) {  /* 2^-(2^13) = 2^-8192 */
    rb_mul(&tiny, &tiny, &tiny, 64);
  }

  /* Add 1 + 2^-8192 at low precision (53 bits), then subtract 1 */
  rb_add(&sum, &one, &tiny, 53);
  rb_sub(&diff, &sum, &one, 53);

  /* diff MUST enclose both 0 (since 1 was rounded) AND tiny (the true value) */
  CHECK(rb_contains(&diff, &tiny),
        "Extreme exponent gap (1 + 2^-8192 - 1) still encloses 2^-8192");
  CHECK(rb_contains(&diff, &zero),
        "Extreme exponent gap (1 + 2^-8192 - 1) encloses 0 due to rounding");

  rb_clear_multi(&one, &tiny, &sum, &diff, &zero, NULL);
}

/*
 * 3. RAMANUJAN CONSTANT NEAR-INTEGER SEPARATION
 * exp(pi * sqrt(163)) = 262537412640768743.999999999999250072597...
 * Tests whether pi, sqrt, mul, exp maintain enough rigor to distinguish
 * exp(pi * sqrt(163)) from the integer 262537412640768744 at high precision,
 * while enclosing it at low precision.
 */
static void test_ramanujan_separation(void)
{
  rb_t a, b, c, target_int;
  rb_init_multi(&a, &b, &c, &target_int, NULL);

  rb_set_i64(&target_int, 262537412640768744LL);

  /* Low precision (64 bits): rounding error > 7.5e-13, so ball MUST contain
   * integer */
  rb_set_i64(&a, 163);
  rb_sqrt(&b, &a, 64);
  rb_set_pi(&a, 64);
  rb_mul(&c, &a, &b, 64);
  rb_exp(&a, &c, 64);
  CHECK(rb_contains(&a, &target_int),
        "Ramanujan constant at 64-bit prec encloses 262537412640768744");

  /* High precision (256 bits): ~128 bits fractional needed; must NOT contain
   * integer */
  rb_set_i64(&a, 163);
  rb_sqrt(&b, &a, 256);
  rb_set_pi(&a, 256);
  rb_mul(&c, &a, &b, 256);
  rb_exp(&a, &c, 256);
  CHECK(!rb_contains(&a, &target_int),
        "Ramanujan constant at 256-bit prec strictly excludes "
        "262537412640768744");

  rb_clear_multi(&a, &b, &c, &target_int, NULL);
}

/*
 * 4. IN-PLACE ALIASING & SELF-OPERATION TORTURE
 * Passing the same rb_t pointer as output and one/both inputs often corrupts
 * mantissa/exponent/radius buffers if aliasing is not handled properly.
 */
static void test_aliasing_safety(void)
{
  rb_t x, ref, tmp;
  rb_init_multi(&x, &ref, &tmp, NULL);

  rb_set_i64(&x, 3);
  rb_sqrt(&x, &x, 128);    /* x = sqrt(3) in-place */
  rb_mul(&x, &x, &x, 128); /* x = x * x in-place -> should contain 3 */
  rb_set_i64(&ref, 3);
  CHECK(rb_contains(&x, &ref),
        "In-place sqrt(&x,&x) then mul(&x,&x,&x) contains 3");

  /* In-place sub(&x, &x, &x) on a NON-ZERO-RADIUS ball must NOT collapse to
     exact 0 if interval subtraction is used, or at minimum must contain 0! */
  rb_set_i64(&x, 2);
  rb_ln(&x, &x, 64);
  rb_sub(&x, &x, &x, 64);
  rb_set_i64(&ref, 0);
  CHECK(rb_contains(&x, &ref), "In-place sub(&x, &x, &x) contains 0");

  /* In-place div(&x, &x, &x) on a ball with nonzero radius must contain 1 */
  rb_set_i64(&x, 5);
  rb_sqrt(&x, &x, 64);
  rb_div(&x, &x, &x, 64);
  rb_set_i64(&ref, 1);
  CHECK(rb_contains(&x, &ref), "In-place div(&x, &x, &x) contains 1");

  rb_clear_multi(&x, &ref, &tmp, NULL);
}

/*
 * 5. DOMAIN BOUNDARY & ZERO-STRADDLING BALLS
 * A ball whose midpoint is positive (e.g., +0.001 +/- 0.01) straddles 0 and
 * contains negative numbers! sqrt(ball) and ln(ball) MUST reject it.
 */
static void test_straddling_domain_errors(void)
{
  rb_t tiny_pos, big_err, straddle, out, zero;
  rb_init_multi(&tiny_pos, &big_err, &straddle, &out, &zero, NULL);

  rb_set_i64(&zero, 0);

  /* Build a ball centered at +2^-50 with radius > 2^-10 (straddles zero) */
  rb_set_i64(&tiny_pos, 1);
  rb_set_i64(&big_err, 1024);
  rb_div(&straddle, &tiny_pos, &big_err, 4); /* low prec -> big radius */
  /* Add (1 - 1) at prec=4 to inflate radius further while keeping positive
   * center */
  rb_set_i64(&tiny_pos, 1);
  rb_add(&straddle, &straddle, &tiny_pos, 4);
  rb_sub(&straddle, &straddle, &tiny_pos, 4);

  if (rb_contains(&straddle, &zero)) {
    rabin_err_t err_sqrt = rb_sqrt(&out, &straddle, 64);
    CHECK(err_sqrt != RABIN_SUCCESS,
          "rb_sqrt rejects positive-midpoint ball whose radius straddles <= 0");

    rabin_err_t err_ln = rb_ln(&out, &straddle, 64);
    CHECK(err_ln != RABIN_SUCCESS,
          "rb_ln rejects positive-midpoint ball whose radius straddles <= 0");

    rabin_err_t err_div = rb_div(&out, &tiny_pos, &straddle, 64);
    CHECK(err_div != RABIN_SUCCESS,
          "rb_div rejects divisor ball whose radius straddles 0");
  }

  /* Exact 0 is valid for sqrt(0) = 0, but invalid for ln(0) */
  CHECK(rb_sqrt(&out, &zero, 64) == RABIN_SUCCESS && rb_contains(&out, &zero),
        "rb_sqrt(0) succeeds and contains 0");
  CHECK(rb_ln(&out, &zero, 64) != RABIN_SUCCESS,
        "rb_ln(0) returns domain error");

  rb_clear_multi(&tiny_pos, &big_err, &straddle, &out, &zero, NULL);
}

/*
 * 6. MULLER'S RECURRENCE (Chaotic Instability Amplification)
 * x_0 = 2, x_1 = -4;  x_{n+1} = 111 - 1130/x_n + 3000/(x_n x_{n-1})
 *
 * In exact rational arithmetic x_n -> 6, but only at the slow (5/6)^n rate
 * of the stable eigenvalue: the EXACT 30th value is
 *   x_30 = 6.0056486887714202678924919470870102815157161159353...
 * so x_30 is NOT 6 and a rigorous tight ball must enclose THAT. Plain
 * floating point meanwhile drifts to the spurious attractor 100 (the
 * unstable eigenvalue at 6 is 50/3 ~ 16.7 per step). Rigor here means:
 * every computed step encloses the exact rational x_n; if uncertainty ever
 * legitimately straddles a singularity, the ball must REFUSE (domain
 * error) instead of silently lying. Oracle trajectory computed exactly
 * (gcd-reduced rational recurrence in bc; num/den of x_30 are 83/80 bits).
 */

/* Advance the ball trajectory x_2 .. x_N at precision `prec`, checking every
 * intermediate against oracle[n] (an enclosure of exact x_n). bad[0] gets the
 * first step where containment fails (silent wrongness: rigor bug); bad[1]
 * the first step where an operation honestly reports a domain error. Final
 * computed ball (x_N or last good one) is copied into out_final. */
#define MULLER_N 30
static void muller_trace(u64 prec, const rb_t oracle[], int bad[2],
                         rb_t* out_final)
{
  rb_t x0, x1, x2, c111, c1130, c3000, t1, t2;
  rb_init_multi(&x0, &x1, &x2, &c111, &c1130, &c3000, &t1, &t2, NULL);

  rb_set_i64(&x0, 2);
  rb_set_i64(&x1, -4);
  rb_set_i64(&c111, 111);
  rb_set_i64(&c1130, 1130);
  rb_set_i64(&c3000, 3000);
  bad[0] = bad[1] = -1;

  for (int n = 1; n < MULLER_N; n++) {
    rabin_err_t err = rb_div(&t1, &c1130, &x1, prec); /* 1130/x_n  */
    err |= rb_mul(&t2, &x1, &x0, prec);               /* x_n x_n-1 */
    err |= rb_div(&t2, &c3000, &t2, prec);            /* 3000/(..) */
    err |= rb_sub(&x2, &c111, &t1, prec);
    err |= rb_add(&x2, &x2, &t2, prec); /* x_{n+1}   */

    if (err) { /* radius legitimately straddles 0 somewhere: honest refusal */
      bad[1] = n + 1;
      break;
    }
    if (!rb_contains(&x2, &oracle[n + 1])) { /* silent wrongness */
      bad[0] = n + 1;
      break;
    }

    rb_set(&x0, &x1);
    rb_set(&x1, &x2);
  }

  rb_set(out_final, &x1);
  rb_clear_multi(&x0, &x1, &x2, &c111, &c1130, &c3000, &t1, &t2, NULL);
}

static void test_muller_recurrence(void)
{
  static rq_t ex[MULLER_N + 1];
  static rb_t oracle[MULLER_N + 1];
  for (int n = 0; n <= MULLER_N; n++) {
    rq_init(&ex[n]);
    rb_init(&oracle[n]);
  }

  /* Exact rational oracle trajectory (the library's exact rational type:
     integer/rational machinery, fully independent of the ball code). */
  rq_t rx, ry, rz3, t1, t2;
  rq_init_multi(&rx, &ry, &rz3, &t1, &t2, NULL);
  rq_set_i64(&rx, 111);
  rq_set_i64(&ry, 1130);
  rq_set_i64(&rz3, 3000);
  rq_set_i64(&ex[0], 2);
  rq_set_i64(&ex[1], -4);
  for (int n = 1; n < MULLER_N; n++) {
    rq_div(&t1, &ry, &ex[n]); /* 1130 / x_n          */
    rq_mul(&t2, &ex[n], &ex[n - 1]);
    rq_div(&t2, &rz3, &t2); /* 3000 / (x_n x_n-1)  */
    rq_sub(&ex[n + 1], &rx, &t1);
    rq_add(&ex[n + 1], &ex[n + 1], &t2);
  }

  /* Ball enclosures of the exact rationals (radius ~ 2^-4096 relative):
     containment of THESE proves containment of the true rational value. */
  rz_t num, den;
  rz_init(&num);
  rz_init(&den);
  rb_t nb, db;
  rb_init_multi(&nb, &db, NULL);
  for (int n = 2; n <= MULLER_N; n++) {
    rq_get_num(&num, &ex[n]);
    rq_get_den(&den, &ex[n]);
    rb_set_rz(&nb, &num);
    rb_set_rz(&db, &den);
    rb_div(&oracle[n], &nb, &db, 4096);
  }

  printf("   exact x_30 = ");
  {
    /* Render at modest precision: the oracle ball itself carries a 4096-bit
       radius and would demand thousands of printable fractional digits. */
    rb_t show;
    rb_init(&show);
    rq_get_num(&num, &ex[MULLER_N]);
    rq_get_den(&den, &ex[MULLER_N]);
    rb_set_rz(&nb, &num);
    rb_set_rz(&db, &den);
    rb_div(&show, &nb, &db, 256);
    char dec[256];
    ball_decimal(&show, dec, sizeof dec);
    printf("%s\n", dec);
    rb_clear(&show);
  }
  printf(
      "   (exact limit 6 arrives only at the (5/6)^n rate; IEEE drifts to "
      "the\n    false attractor 100 -- a rigorous ball must enclose the "
      "exact x_n)\n\n");

  rb_t fin128, fin1024;
  rb_init_multi(&fin128, &fin1024, NULL);
  int bad128[2], bad1024[2];
  muller_trace(128, oracle, bad128, &fin128);
  muller_trace(1024, oracle, bad1024, &fin1024);

  char dec[512];
  const struct {
    u64 prec;
    int* bad;
    rb_t* fin;
  } runs[] = {{128, bad128, &fin128}, {1024, bad1024, &fin1024}};
  for (size_t i = 0; i < 2; i++) {
    char verdict[96];
    if (runs[i].bad[0] >= 0)
      snprintf(verdict, sizeof verdict,
               "SILENTLY WRONG (does not enclose exact x_%d)", runs[i].bad[0]);
    else if (runs[i].bad[1] >= 0)
      snprintf(verdict, sizeof verdict,
               "enclosed x_2..x_%d, then honestly refused (radius straddles 0)",
               runs[i].bad[1] - 1);
    else
      snprintf(verdict, sizeof verdict,
               "encloses exact x_n at all steps up to x_%d", MULLER_N);
    ball_decimal(runs[i].fin, dec, sizeof dec);
    printf("   prec=%-5" PRIu64 " %-62s acc %8" PRId64 " bits\n", runs[i].prec,
           verdict, (int64_t)rb_rel_accuracy_bits(runs[i].fin));
    if (strlen(dec) > 100) dec[100] = '\0'; /* keep the report compact */
    printf("                      final ball: %s\n", dec);
  }

  char msg[160];
  snprintf(msg, sizeof msg,
           "Muller: ball never silently drifts -- every successful step "
           "encloses the exact rational (128 & 1024 bit)");
  CHECK(bad128[0] < 0 && bad1024[0] < 0, msg);

  rb_t hundred;
  rb_init(&hundred);
  rb_set_i64(&hundred, 100);
  CHECK(!rb_contains(&fin1024, &hundred),
        "1024-bit result strictly excludes the false attractor 100");

  rb_clear_multi(&fin128, &fin1024, &hundred, &nb, &db, NULL);
  for (int n = 0; n <= MULLER_N; n++) {
    rq_clear(&ex[n]);
    rb_clear(&oracle[n]);
  }
  rq_clear_multi(&rx, &ry, &rz3, &t1, &t2, NULL);
  rz_clear(&num);
  rz_clear(&den);
}

int main(void)
{
  setvbuf(stdout, NULL, _IOLBF, 0);
  printf("====================================================\n");
  printf(" RABIN Ball Arithmetic Torture Suite\n");
  printf("====================================================\n");

  section("Rump's royal road polynomial (cancellation)");
  test_rump_polynomial();
  section("Extreme exponent gap absorption (1 + tiny - 1)");
  test_exponent_gap_rigor();
  section("Ramanujan constant near-integer separation");
  test_ramanujan_separation();
  section("In-place aliasing & self-operation");
  test_aliasing_safety();
  section("Domain boundaries & zero-straddling balls");
  test_straddling_domain_errors();
  section("Muller's recurrence (chaotic amplification)");
  test_muller_recurrence();

  rb_clear_constants();

  printf("\n====================================================\n");
  printf(" Summary: %d failure(s)\n", failures);
  printf("====================================================\n");
  return failures == 0 ? 0 : 1;
}