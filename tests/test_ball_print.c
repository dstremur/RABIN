/*
 * test_ball_print.c
 *
 * Decimal rendering tests for rb_get_decimal() and rb_print(). Every
 * rendered string is parsed back and verified with exact rz_t integer
 * arithmetic — no hand-typed digits are trusted for certification:
 *
 *   let D = printed decimal (A * 10^-d), E = printed exponent ("<1e-E");
 *   scaled by 2^t * 10^d with t = max(0, -e, -re):
 *     S      = m*2^(e+t)*10^d - A*2^t
 *     check  0 <= S < 2^t                          (D is the floored midpoint)
 *     check  S + rm*2^(re+t)*10^d < 10^(E+d) * 2^t (certified error bound)
 *   exact balls additionally require S == 0 and rm == 0 (complete finite
 *   expansion).
 *
 * Plus published-digit prefix checks (15 places) for pi, sqrt(2), e and
 * ln(2), exact/negative/zero/whole rendering, wide balls with a positive
 * printed exponent, and the documented API edge cases and render caps.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../include/rabin_errors.h"
#include "../include/rb.h"
#include "../include/rz.h"
#include "test_util.h"

/* --- verified rendering helper ---------------------------------------------
 */

/* Parse `out` (a fresh copy of the rendering; `a` untouched), then verify
 * the two certification relations above with exact integer arithmetic. */
static void verify_decimal(const rb_t* a)
{
  char out[16384];
  TEST_ASSERT(rb_get_decimal(a, out, sizeof(out)) == RABIN_SUCCESS,
              "get_decimal ok");
  if (out[0] == '\0') return;

  int exact = 0;
  long long E = 0;
  char* sp = strstr(out, " exact");
  if (sp != NULL && sp[6] == '\0') {
    exact = 1;
    *sp = '\0';
  } else {
    sp = strstr(out, " +/- <1e");
    TEST_ASSERT(sp != NULL && sp[8] != '\0', "bound suffix present");
    if (sp == NULL || sp[8] == '\0') return;
    E = strtoll(sp + 8, NULL, 10);
    *sp = '\0';
  }

  /* Numeric part: optional '-', integer digits, optional '.' + digits. */
  const char* p = out;
  bool neg = (*p == '-');
  if (neg) p++;
  const char* dot = strchr(p, '.');
  size_t ilen = dot ? (size_t)(dot - p) : strlen(p);
  size_t d = dot ? strlen(dot + 1) : 0;
  TEST_ASSERT(ilen > 0 || d > 0, "has digits");

  /* Concatenate all digits (point removed), strip leading zeros. */
  static char digs[16384];
  size_t nd = 0;
  for (const char* q = p; *q != '\0'; q++) {
    if (*q != '.') digs[nd++] = *q;
  }
  digs[nd] = '\0';
  size_t lead = 0;
  while (nd > 1 && digs[lead] == '0') lead++;
  const char* A = digs + lead;

  /* t = max(0, -e, -re); test inputs stay far inside int shift range. */
  i64 t = 0;
  if (a->e < 0) t = -a->e;
  if (!exact && a->re < 0 && -a->re > t) t = -a->re;
  TEST_ASSERT(t < (1LL << 22) && E + (long long)d < 200000, "test scale");
  if (t >= (1LL << 22)) return;

  rz_t P10, X, Y, Z, TW, T2, RHS, SUM, ONE;
  if (rz_init_multi(&P10, &X, &Y, &Z, &TW, &T2, &RHS, &SUM, &ONE, NULL) !=
      RABIN_SUCCESS) {
    TEST_ASSERT(0, "init rz temporaries");
    return;
  }
  rz_set_u64(&P10, 1);
  rz_set_u64(&ONE, 10);
  for (size_t i = 0; i < d; i++) rz_mul(&P10, &P10, &ONE);

  /* X = m * 10^d * 2^(e+t) */
  rz_mul(&X, &a->m, &P10);
  rz_lshift(&X, &X, (int)(a->e + t));

  /* Y = A * 2^t with the printed sign */
  if (rz_init_val(&Y, A) != RABIN_SUCCESS) {
    TEST_ASSERT(0, "parse printed digits");
    rz_clear_multi(&P10, &X, &Y, &Z, &TW, &T2, &RHS, &SUM, &ONE, NULL);
    return;
  }
  rz_lshift(&Y, &Y, (int)t);
  if (neg && !(Y.size <= 1 && Y.limbs[0] == 0)) Y.is_neg = true;

  /* S = X - Y must satisfy 0 <= S < 2^t (printed D floors the midpoint). */
  rz_sub(&Z, &X, &Y);
  bool z_zero = (Z.size <= 1 && Z.limbs[0] == 0);
  TEST_ASSERT(!Z.is_neg || z_zero, "S >= 0 (floored, not truncated)");
  rz_set_u64(&TW, 1);
  rz_lshift(&TW, &TW, (int)t);
  TEST_ASSERT(rz_cmp(&Z, &TW) < 0, "S < 10^-d scaled (d digits shown)");

  if (exact) {
    TEST_ASSERT(a->rm == 0, "exact ball has rm == 0");
    TEST_ASSERT(z_zero, "exact ball: full expansion (S == 0)");
  } else {
    /* T2 = rm * 10^d * 2^(re+t); certified bound: S + T2 < 10^(E+d) * 2^t. */
    rz_set_u64(&T2, a->rm);
    rz_mul(&T2, &T2, &P10);
    rz_lshift(&T2, &T2, (int)(a->re + t));
    rz_set_u64(&RHS, 1);
    for (long long i = 0; i < E + (long long)d; i++) rz_mul(&RHS, &RHS, &ONE);
    rz_lshift(&RHS, &RHS, (int)t);
    rz_add(&SUM, &Z, &T2);
    TEST_ASSERT(rz_cmp(&SUM, &RHS) < 0, "certified error bound holds");
  }

  rz_clear_multi(&P10, &X, &Y, &Z, &TW, &T2, &RHS, &SUM, &ONE, NULL);
}

/* Literal prefix check: the rendering must start with all of `want`
 * (which includes the integer part and enough digits to be meaningful). */
static int dec_prefix_ok(const rb_t* a, const char* want)
{
  char out[16384];
  if (rb_get_decimal(a, out, sizeof(out)) != RABIN_SUCCESS) return 0;
  size_t i = 0;
  while (want[i] != '\0' && out[i] == want[i]) i++;
  return want[i] == '\0';
}

/* --- tests ------------------------------------------------------------------
 */

TEST(dec_sqrt2)
{
  rb_t a, b;
  rb_init_multi(&a, &b, NULL);

  rb_set_i64(&a, 2);
  rb_sqrt(&b, &a, 200);
  verify_decimal(&b);
  TEST_ASSERT(dec_prefix_ok(&b, "1.414213562373095"), "sqrt2 15 digits");

  rb_clear_multi(&a, &b, NULL);
}

TEST(dec_constants)
{
  rb_t a;
  rb_init(&a);

  rb_set_pi(&a, 500);
  verify_decimal(&a);
  TEST_ASSERT(dec_prefix_ok(&a, "3.141592653589793"), "pi 15 digits");

  rb_set_e(&a, 200);
  verify_decimal(&a);
  TEST_ASSERT(dec_prefix_ok(&a, "2.718281828459045"), "e 15 digits");

  rb_set_ln2(&a, 200);
  verify_decimal(&a);
  TEST_ASSERT(dec_prefix_ok(&a, "0.693147180559945"), "ln2 15 digits");

  rb_clear(&a);
}

TEST(dec_exact)
{
  rb_t a;
  rb_init(&a);

  TEST_ASSERT(rb_set_str(&a, "1.25") == RABIN_SUCCESS, "set 1.25");
  char buf[256];
  TEST_ASSERT(rb_get_decimal(&a, buf, sizeof(buf)) == RABIN_SUCCESS, "1.25 ok");
  TEST_ASSERT(strcmp(buf, "1.25 exact") == 0, "1.25 text");
  verify_decimal(&a);

  TEST_ASSERT(rb_set_str(&a, "0.375") == RABIN_SUCCESS, "set 0.375");
  rb_get_decimal(&a, buf, sizeof(buf));
  TEST_ASSERT(strcmp(buf, "0.375 exact") == 0, "0.375 text");

  rb_set_i64(&a, 0);
  rb_get_decimal(&a, buf, sizeof(buf));
  TEST_ASSERT(strcmp(buf, "0 exact") == 0, "zero text");
  verify_decimal(&a);

  rb_set_i64(&a, -7);
  rb_get_decimal(&a, buf, sizeof(buf));
  TEST_ASSERT(strcmp(buf, "-7 exact") == 0, "neg int text");

  rb_set_i64(&a, 5);
  rb_mul_2exp(&a, &a, 3); /* 40 exact */
  rb_get_decimal(&a, buf, sizeof(buf));
  TEST_ASSERT(strcmp(buf, "40 exact") == 0, "whole text");
  verify_decimal(&a);

  rb_clear(&a);
}

TEST(dec_negative_floor)
{
  rb_t a, b;
  rb_init_multi(&a, &b, NULL);

  /* Negative inexact ball: rendering floors toward -infinity, so the shown
   * absolute digits are ceil(|mid|) scaled; verify_decimal enforces the
   * floor relation exactly. */
  rb_set_i64(&a, 2);
  rb_sqrt(&b, &a, 100);
  rb_neg(&b, &b);
  verify_decimal(&b);
  TEST_ASSERT(dec_prefix_ok(&b, "-1.41421356237309"), "-sqrt2 14 digits");

  rb_clear_multi(&a, &b, NULL);
}

TEST(dec_small_and_wide)
{
  rb_t a, b, c;
  rb_init_multi(&a, &b, &c, NULL);

  /* Tiny magnitude (e^-50): many leading fractional zeros still render. */
  rb_set_i64(&a, -50);
  rb_exp(&b, &a, 150);
  verify_decimal(&b);

  /* Wide ball: value ~2^400 with radius ~2^393 (prec 8): the printed
   * exponent E is positive and the bound must still certify. */
  rb_set_pi(&a, 50);
  rb_set_i64(&b, 1);
  rb_mul_2exp(&b, &b, 400);
  rb_add(&c, &a, &b, 8);
  verify_decimal(&c);

  /* Moderate radius: pi at 50 bits plus exact 2^40. */
  rb_set_pi(&a, 50);
  rb_set_i64(&b, 1);
  rb_mul_2exp(&b, &b, 40);
  rb_add(&c, &a, &b, 200);
  verify_decimal(&c);

  rb_clear_multi(&a, &b, &c, NULL);
}

TEST(dec_api_edges)
{
  rb_t a;
  rb_init(&a);
  char buf[256];

  /* NULL arguments. */
  TEST_ASSERT(rb_get_decimal(NULL, buf, sizeof(buf)) == RABIN_ERR_NULL_PTR,
              "null ball");
  rb_set_i64(&a, 3);
  TEST_ASSERT(rb_get_decimal(&a, NULL, sizeof(buf)) == RABIN_ERR_NULL_PTR,
              "null out");
  TEST_ASSERT(rb_get_decimal(&a, buf, 0) == RABIN_ERR_INVALID_ARG, "cap 0");

  /* Buffer too small: error, not truncation ("3 exact" needs 8 bytes). */
  char tiny[4];
  TEST_ASSERT(rb_get_decimal(&a, tiny, sizeof(tiny)) == RABIN_ERR_INVALID_ARG,
              "tiny cap");
  TEST_ASSERT(tiny[0] == '\0', "tiny untouched");

  /* Magnitude beyond the render cap: OVERFLOW from get_decimal, while
   * rb_print() succeeds via its raw debug fallback. */
  rb_set_i64(&a, 1);
  rb_mul_2exp(&a, &a, 1u << 25); /* exponent 2^25 > RB_DEC_MAX_BITS */
  TEST_ASSERT(rb_get_decimal(&a, buf, sizeof(buf)) == RABIN_ERR_OVERFLOW,
              "huge overflow");
  TEST_ASSERT(rb_print(&a) == RABIN_SUCCESS, "print fallback ok");

  /* Exact ball whose finite expansion exceeds the digit cap. */
  rb_set_i64(&a, 1);
  rb_div_2exp(&a, &a, 5000); /* exact 2^-5000: 5000 fractional digits */
  TEST_ASSERT(rb_get_decimal(&a, buf, sizeof(buf)) == RABIN_ERR_OVERFLOW,
              "exact digits overflow");

  TEST_ASSERT(rb_print(NULL) == RABIN_ERR_NULL_PTR, "print null");

  rb_clear(&a);
}

int main(void)
{
  RUN_TEST(dec_sqrt2);
  RUN_TEST(dec_constants);
  RUN_TEST(dec_exact);
  RUN_TEST(dec_negative_floor);
  RUN_TEST(dec_small_and_wide);
  RUN_TEST(dec_api_edges);
  rb_clear_constants();
  TEST_REPORT();
  return 0;
}
