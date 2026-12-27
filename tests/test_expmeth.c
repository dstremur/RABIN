/*
 * test_expmeth.c
 *
 * Test suite for the exponentiation variants (rzexp.h):
 *   - rz_recode_naf()           (Handbook of Applied Cryptography,
 *                               Algorithm 14.121)
 *   - rz_recode_sr()            (Algorithm 14.128)
 *   - rz_mod_exp_recode()       (Algorithm 14.130, generic digits)
 *   - rz_mod_exp_window()       (Algorithm 14.85)
 *   - rz_mod_exp_kary_mod()     (Algorithm 14.83)
 *   - rz_mod_exp_addchain()     (Algorithm 14.98)
 *   - rz_mod_exp_fixedwin()     (Algorithm 14.109)
 *   - rz_mod_exp_fixedeuclid()  (Algorithm 14.113)
 *   - rz_fixedcomb_precompute() + rz_mod_exp_fixedcomb()
 *                               (Algorithms 14.116 / 14.117)
 *
 * Coverage:
 *   1. Recoding properties: NAF digits in {-1,0,1}, no two adjacent
 *      nonzeros, value == e; SR(k) digits in {0} u {2^j-1 : j <= k},
 *      value == e. Handbook examples 14.121-style (e=3, e=7) and
 *      14.127 (e=987, k=3 -> "71003003") checked digit-exactly.
 *   2. Every method vs rz_mod_exp() on random inputs; edges e=0, e=1,
 *      k=1, k >= bitlen, m=1, even modulus, a=0 (SR only).
 *   3. Handbook examples 14.114 (fixed-base Euclidean, e=862) and
 *      14.118 (fixed-base comb, t=9, h=3, v=2) checked against
 *      rz_mod_exp.
 *   4. rz_mont_exp() itself (now the k=4 sliding-window wrapper for
 *      long exponents) on exponents >= 64 bits.
 *   5. Error paths: NULL pointers, invalid k/h/v, negative exponents,
 *      digit bounds, v > a, exponent beyond the precomputed range,
 *      addchain index violations.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <stdio.h>
#include <stdlib.h>

#include "../include/rabin.h"
#include "test_util.h"

// Evaluate a digit polynomial at x = 2 (Horner): sum coeff[i] * 2^i.
static void digits_value(rz_t* out, const rpol_t* d)
{
  rz_t acc;
  rz_init(&acc);
  rz_set_u64(&acc, 0);
  for (i64 i = (i64)d->deg; i >= 0; i--) {
    rz_add(&acc, &acc, &acc);  // acc *= 2 (rz_add is alias-safe)
    rz_add(&acc, &acc, &d->coeff[i]);
  }
  rz_copy(out, &acc);
  rz_clear(&acc);
}

// Random exponent in [0, 2^bits) (exclusive bound: bitlen <= bits).
static void rand_exp(rz_t* e, int bits)
{
  rz_t hi;
  rz_init(&hi);
  rz_set_u64(&hi, 1);
  for (int i = 0; i < bits; i++) rz_lshift1(&hi);
  rz_sub(&hi, &hi, &RZ_ONE);
  rz_gen_random_range(e, &RZ_ZERO, &hi);
  rz_clear(&hi);
}

// Check every digit of d is in [-1, 0, 1] and no two adjacent digits
// are both nonzero (NAF properties).
static void check_naf_props(const rpol_t* d, const char* ctx)
{
  for (u64 i = 0; i <= d->deg; i++) {
    const rz_t* c = &d->coeff[i];
    char detail[128];
    snprintf(detail, sizeof(detail), "NAF digit domain [%s]", ctx);
    bool ok = rz_is_zero(c) || rz_is_eq_i64(c, 1) || rz_is_eq_i64(c, -1);
    TEST_ASSERT(ok, detail);

    if (i + 1 <= d->deg && !rz_is_zero(c)) {
      snprintf(detail, sizeof(detail), "NAF non-adjacent [%s]", ctx);
      TEST_ASSERT(rz_is_zero(&d->coeff[i + 1]), detail);
    }
  }
}

// Check every digit of d is 0 or 2^j - 1 for some 1 <= j <= k.
static void check_sr_props(const rpol_t* d, u64 k, const char* ctx)
{
  for (u64 i = 0; i <= d->deg; i++) {
    const rz_t* c = &d->coeff[i];
    char detail[128];
    snprintf(detail, sizeof(detail), "SR digit domain [%s]", ctx);
    if (rz_is_zero(c)) continue;

    bool ok = false;
    for (u64 j = 1; j <= k; j++) {
      if (rz_is_eq_i64(c, (i64)((1ULL << j) - 1))) {
        ok = true;
        break;
      }
    }
    TEST_ASSERT(ok, detail);
  }
}

TEST(test_expmeth_naf_recode)
{
  rz_t e, val;
  rz_init_multi(&e, &val, NULL);
  rpol_t d = {0}, want = {0};
  rpol_init(&d);
  rpol_init(&want);

  // Exact cases: NAF(3) = -1 + 0*2 + 1*4, NAF(7) = -1 + 0*2 + 0*4 + 1*8
  // (Algorithm 14.121 worked by hand).
  struct {
    u64 ev;
    i64 wd[4];
    u64 wdeg;
  } cases[] = {{3, {-1, 0, 1}, 2}, {7, {-1, 0, 0, 1}, 3}};

  for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++) {
    rz_set_u64(&e, cases[c].ev);
    TEST_ASSERT(rz_recode_naf(&d, &e) == RABIN_SUCCESS, "naf recode ok");
    rpol_clear(&want);

    i64 warr[4];
    for (u64 j = 0; j <= cases[c].wdeg; j++) warr[j] = cases[c].wd[j];
    TEST_ASSERT(rpol_set_i64(&want, warr, cases[c].wdeg) == RABIN_SUCCESS,
                "want build");
    TEST_ASSERT(rpol_equal(&d, &want), "NAF digits exact");

    digits_value(&val, &d);
    TEST_ASSERT(rz_cmp(&val, &e) == 0, "NAF value == e");
    check_naf_props(&d, "exact");
    rpol_clear(&d);
  }

  // Random exponents up to 256 bits.
  for (int trial = 0; trial < 8; trial++) {
    rand_exp(&e, 256);
    TEST_ASSERT(rz_recode_naf(&d, &e) == RABIN_SUCCESS, "naf recode ok");
    digits_value(&val, &d);
    TEST_ASSERT(rz_cmp(&val, &e) == 0, "NAF value == e (random)");
    check_naf_props(&d, "random");
    rpol_clear(&d);
  }

  // e = 0: single zero digit.
  rz_set_u64(&e, 0);
  TEST_ASSERT(rz_recode_naf(&d, &e) == RABIN_SUCCESS, "naf recode e=0");
  digits_value(&val, &d);
  TEST_ASSERT(rz_is_zero(&val), "NAF(0) == 0");

  rpol_clear(&d);
  rpol_clear(&want);
  rz_clear_multi(&e, &val, NULL);
}

TEST(test_expmeth_sr_recode)
{
  rz_t e, val;
  rz_init_multi(&e, &val, NULL);
  rpol_t d = {0}, want = {0};
  rpol_init(&d);
  rpol_init(&want);

  // Handbook example 14.127: e = 987 = (1111011011)_2, k = 3: one
  // valid SR(3) representation is "71003003" (digits f_7..f_0).
  rz_set_u64(&e, 987);
  TEST_ASSERT(rz_recode_sr(&d, &e, 3) == RABIN_SUCCESS, "sr recode ok");
  i64 w987[8] = {3, 0, 0, 3, 0, 0, 1, 7};  // coeff[i] = f_i
  TEST_ASSERT(rpol_set_i64(&want, w987, 7) == RABIN_SUCCESS, "want build");
  TEST_ASSERT(rpol_equal(&d, &want), "SR(3) of 987 == 71003003");
  digits_value(&val, &d);
  TEST_ASSERT(rz_cmp(&val, &e) == 0, "SR value == e (987)");
  check_sr_props(&d, 3, "987");
  rpol_clear(&d);

  // e = 63 = 111111_2, k = 3: two chunks of three -> "7007" trimmed
  // (f_3 = 7, f_0 = 7).
  rz_set_u64(&e, 63);
  TEST_ASSERT(rz_recode_sr(&d, &e, 3) == RABIN_SUCCESS, "sr recode ok");
  i64 w63[4] = {7, 0, 0, 7};
  TEST_ASSERT(rpol_set_i64(&want, w63, 3) == RABIN_SUCCESS, "want build");
  TEST_ASSERT(rpol_equal(&d, &want), "SR(3) of 63 == 7007");
  digits_value(&val, &d);
  TEST_ASSERT(rz_cmp(&val, &e) == 0, "SR value == e (63)");
  rpol_clear(&d);

  // e = 15 = 1111_2, k = 3: one chunk + leftover bit -> "71" trimmed.
  rz_set_u64(&e, 15);
  TEST_ASSERT(rz_recode_sr(&d, &e, 3) == RABIN_SUCCESS, "sr recode ok");
  i64 w15[2] = {1, 7};
  TEST_ASSERT(rpol_set_i64(&want, w15, 1) == RABIN_SUCCESS, "want build");
  TEST_ASSERT(rpol_equal(&d, &want), "SR(3) of 15 == 71");
  rpol_clear(&d);

  // k = 1 is the binary representation: digits in {0, 1}, value == e.
  for (int trial = 0; trial < 6; trial++) {
    rand_exp(&e, 128);
    TEST_ASSERT(rz_recode_sr(&d, &e, 1) == RABIN_SUCCESS, "sr k=1 ok");
    digits_value(&val, &d);
    TEST_ASSERT(rz_cmp(&val, &e) == 0, "SR(1) value == e");
    check_sr_props(&d, 1, "k=1");
    rpol_clear(&d);
  }

  // Random exponents, k = 2..8: digit domain + value preservation.
  for (int trial = 0; trial < 6; trial++) {
    rand_exp(&e, 192);
    for (u64 k = 2; k <= 8; k++) {
      char ctx[64];
      snprintf(ctx, sizeof(ctx), "random k=%llu", (unsigned long long)k);
      TEST_ASSERT(rz_recode_sr(&d, &e, k) == RABIN_SUCCESS, "sr recode ok");
      digits_value(&val, &d);
      TEST_ASSERT(rz_cmp(&val, &e) == 0, "SR value == e (random)");
      check_sr_props(&d, k, ctx);
      rpol_clear(&d);
    }
  }

  // e = 0: single zero digit.
  rz_set_u64(&e, 0);
  TEST_ASSERT(rz_recode_sr(&d, &e, 4) == RABIN_SUCCESS, "sr recode e=0");
  digits_value(&val, &d);
  TEST_ASSERT(rz_is_zero(&val), "SR(0) == 0");

  rpol_clear(&d);
  rpol_clear(&want);
  rz_clear_multi(&e, &val, NULL);
}

TEST(test_expmeth_recode_exp)
{
  rz_t a, m, e, want, got, tmp;
  rz_init_multi(&a, &m, &e, &want, &got, &tmp, NULL);
  rpol_t d = {0};
  rpol_init(&d);

  // Prime modulus: NAF's negative digits need gcd(a, m) = 1.
  TEST_ASSERT(rz_gen_prime(&m, 128) == RABIN_SUCCESS, "gen prime");
  rz_sub(&tmp, &m, &RZ_ONE);
  TEST_ASSERT(rz_gen_random_range(&a, &RZ_TWO, &tmp) == RABIN_SUCCESS,
              "gen base");

  for (int trial = 0; trial < 5; trial++) {
    rand_exp(&e, 192);
    rz_mod_exp(&want, &a, &e, &m);

    rz_recode_naf(&d, &e);
    TEST_ASSERT(rz_mod_exp_recode(&got, &a, &d, &m) == RABIN_SUCCESS,
                "recode NAF exp");
    TEST_ASSERT(rz_cmp(&got, &want) == 0, "recode NAF == rz_mod_exp");

    for (u64 k = 2; k <= 8; k++) {
      rz_recode_sr(&d, &e, k);
      TEST_ASSERT(rz_mod_exp_recode(&got, &a, &d, &m) == RABIN_SUCCESS,
                  "recode SR exp");
      TEST_ASSERT(rz_cmp(&got, &want) == 0, "recode SR == rz_mod_exp");
    }
    rpol_clear(&d);
  }

  // Edges: e = 0 (result 1 mod m) and e = 1 (result a mod m).
  rz_set_u64(&e, 0);
  rz_recode_naf(&d, &e);
  rz_mod_exp(&want, &a, &e, &m);
  TEST_ASSERT(rz_mod_exp_recode(&got, &a, &d, &m) == RABIN_SUCCESS,
              "recode e=0");
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "recode e=0 == rz_mod_exp");

  rz_set_u64(&e, 1);
  rz_recode_sr(&d, &e, 3);
  rz_mod_exp(&want, &a, &e, &m);
  TEST_ASSERT(rz_mod_exp_recode(&got, &a, &d, &m) == RABIN_SUCCESS,
              "recode e=1");
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "recode e=1 == rz_mod_exp");
  rpol_clear(&d);

  // m = 1: every result is 0.
  rz_set_u64(&m, 1);
  rz_set_u64(&e, 12345);
  rz_recode_naf(&d, &e);
  TEST_ASSERT(rz_mod_exp_recode(&got, &a, &d, &m) == RABIN_SUCCESS,
              "recode m=1");
  rz_set_u64(&want, 0);
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "recode m=1 gives 0");
  rpol_clear(&d);

  // Even modulus with SR digits (no inverse needed): a odd keeps
  // gcd(a, 1024) = 1 anyway, but SR digits never invert.
  rz_set_u64(&m, 1024);
  rz_set_u64(&a, 777);
  rz_set_u64(&e, 987654321ULL);
  rz_recode_sr(&d, &e, 4);
  rz_mod_exp(&want, &a, &e, &m);
  TEST_ASSERT(rz_mod_exp_recode(&got, &a, &d, &m) == RABIN_SUCCESS,
              "recode even m");
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "recode even m == rz_mod_exp");
  rpol_clear(&d);

  // a = 0 with SR digits: 0^0 = 1 mod m, 0^e = 0 for e > 0.
  rz_set_u64(&m, 100);
  rz_set_u64(&a, 0);
  rz_set_u64(&e, 0);
  rz_recode_sr(&d, &e, 3);
  rz_mod_exp(&want, &a, &e, &m);
  TEST_ASSERT(rz_mod_exp_recode(&got, &a, &d, &m) == RABIN_SUCCESS,
              "recode a=0 e=0");
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "recode a=0 e=0 == rz_mod_exp");
  rz_set_u64(&e, 42);
  rz_recode_sr(&d, &e, 3);
  rz_mod_exp(&want, &a, &e, &m);
  TEST_ASSERT(rz_mod_exp_recode(&got, &a, &d, &m) == RABIN_SUCCESS,
              "recode a=0 e=42");
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "recode a=0 e=42 == rz_mod_exp");
  rpol_clear(&d);

  rpol_clear(&d);
  rz_clear_multi(&a, &m, &e, &want, &got, &tmp, NULL);
}

TEST(test_expmeth_window_kary)
{
  rz_t a, m, e, want, got, got_bar, tmp;
  rz_init_multi(&a, &m, &e, &want, &got, &got_bar, &tmp, NULL);

  TEST_ASSERT(rz_gen_prime(&m, 128) == RABIN_SUCCESS, "gen prime");
  rz_sub(&tmp, &m, &RZ_ONE);
  TEST_ASSERT(rz_gen_random_range(&a, &RZ_ONE, &tmp) == RABIN_SUCCESS,
              "gen base");

  rz_mont_ctx ctx;
  TEST_ASSERT(rz_mont_ctx_init(&ctx, &m) == RABIN_SUCCESS, "ctx init");
  TEST_ASSERT(rz_mont_in(&tmp, &a, &ctx) == RABIN_SUCCESS, "mont_in");
  // tmp holds a_bar (the Montgomery representative) from here on;
  // the original base stays in a for the rz_mod_exp cross-checks.

  for (int trial = 0; trial < 4; trial++) {
    rand_exp(&e, 200);
    rz_mod_exp(&want, &a, &e, &m);

    for (u64 k = 1; k <= 8; k++) {
      char ctxd[64];
      snprintf(ctxd, sizeof(ctxd), "window k=%llu", (unsigned long long)k);
      TEST_ASSERT(
          rz_mod_exp_window(&got_bar, &tmp, &e, &ctx, k) == RABIN_SUCCESS,
          ctxd);
      TEST_ASSERT(rz_mont_out(&got, &got_bar, &ctx) == RABIN_SUCCESS,
                  "mont_out");
      TEST_ASSERT(rz_cmp(&got, &want) == 0, ctxd);

      snprintf(ctxd, sizeof(ctxd), "kary k=%llu", (unsigned long long)k);
      TEST_ASSERT(
          rz_mod_exp_kary_mod(&got_bar, &tmp, &e, &ctx, k) == RABIN_SUCCESS,
          ctxd);
      TEST_ASSERT(rz_mont_out(&got, &got_bar, &ctx) == RABIN_SUCCESS,
                  "mont_out");
      TEST_ASSERT(rz_cmp(&got, &want) == 0, ctxd);
    }

    // k = 16 (table cap) and k >= bitlen (e is <= 201 bits here, so
    // k = 16 exercises the min(k, bitlen) table sizing at k = 16).
    rand_exp(&e, 12);  // small exponent: k >= bitlen territory
    rz_mod_exp(&want, &a, &e, &m);
    for (u64 k = 12; k <= 16; k++) {
      TEST_ASSERT(
          rz_mod_exp_window(&got_bar, &tmp, &e, &ctx, k) == RABIN_SUCCESS,
          "window k>=bitlen");
      TEST_ASSERT(rz_mont_out(&got, &got_bar, &ctx) == RABIN_SUCCESS,
                  "mont_out");
      TEST_ASSERT(rz_cmp(&got, &want) == 0, "window k>=bitlen");
      TEST_ASSERT(
          rz_mod_exp_kary_mod(&got_bar, &tmp, &e, &ctx, k) == RABIN_SUCCESS,
          "kary k>=bitlen");
      TEST_ASSERT(rz_mont_out(&got, &got_bar, &ctx) == RABIN_SUCCESS,
                  "mont_out");
      TEST_ASSERT(rz_cmp(&got, &want) == 0, "kary k>=bitlen");
    }
  }

  // Edges: e = 0 -> 1 mod m; e = 1 -> a mod m.
  rz_set_u64(&e, 0);
  TEST_ASSERT(rz_mod_exp_window(&got_bar, &tmp, &e, &ctx, 4) == RABIN_SUCCESS,
              "window e=0");
  TEST_ASSERT(rz_mont_out(&got, &got_bar, &ctx) == RABIN_SUCCESS, "mont_out");
  rz_set_u64(&want, 1);
  rz_mod(&want, &want, &m);
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "window e=0 gives 1");

  rz_set_u64(&e, 1);
  TEST_ASSERT(rz_mod_exp_kary_mod(&got_bar, &tmp, &e, &ctx, 3) == RABIN_SUCCESS,
              "kary e=1");
  TEST_ASSERT(rz_mont_out(&got, &got_bar, &ctx) == RABIN_SUCCESS, "mont_out");
  TEST_ASSERT(rz_cmp(&got, &a) == 0, "kary e=1 gives a");

  // rz_mont_exp itself: long exponents take the k=4 sliding-window
  // path (bits >= 64). Cross-checked against the binary rz_mod_exp_slow
  // (independent of the window code; rz_mod_exp() would be circular
  // because it dispatches into rz_mont_exp).
  rand_exp(&e, 160);
  rz_mod_exp_slow(&want, &a, &e, &m);
  TEST_ASSERT(rz_mont_exp(&got_bar, &tmp, &e, &ctx) == RABIN_SUCCESS,
              "mont_exp long");
  TEST_ASSERT(rz_mont_out(&got, &got_bar, &ctx) == RABIN_SUCCESS, "mont_out");
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "rz_mont_exp == rz_mod_exp_slow");

  // Invalid arguments.
  TEST_ASSERT(
      rz_mod_exp_window(&got_bar, &tmp, &e, &ctx, 0) == RABIN_ERR_INVALID_ARG,
      "window k=0");
  TEST_ASSERT(
      rz_mod_exp_window(&got_bar, &tmp, &e, &ctx, 17) == RABIN_ERR_INVALID_ARG,
      "window k=17");
  TEST_ASSERT(
      rz_mod_exp_kary_mod(&got_bar, &tmp, &e, &ctx, 0) == RABIN_ERR_INVALID_ARG,
      "kary k=0");
  TEST_ASSERT(rz_mod_exp_kary_mod(&got_bar, &tmp, &e, &ctx, 17) ==
                  RABIN_ERR_INVALID_ARG,
              "kary k=17");
  rz_t eneg;
  rz_init(&eneg);
  rz_set_u64(&eneg, 5);
  eneg.is_neg = true;
  TEST_ASSERT(rz_mod_exp_window(&got_bar, &tmp, &eneg, &ctx, 4) ==
                  RABIN_ERR_INVALID_ARG,
              "window negative e");
  TEST_ASSERT(rz_mod_exp_kary_mod(&got_bar, &tmp, &eneg, &ctx, 4) ==
                  RABIN_ERR_INVALID_ARG,
              "kary negative e");
  rz_clear(&eneg);

  rz_mont_ctx_clear(&ctx);
  rz_clear_multi(&a, &m, &e, &want, &got, &got_bar, &tmp, NULL);
}

TEST(test_expmeth_addchain)
{
  rz_t a, m, e, want, got;
  rz_init_multi(&a, &m, &e, &want, &got, NULL);

  TEST_ASSERT(rz_gen_prime(&m, 96) == RABIN_SUCCESS, "gen prime");
  rz_t tmp;
  rz_init(&tmp);
  rz_sub(&tmp, &m, &RZ_ONE);
  TEST_ASSERT(rz_gen_random_range(&a, &RZ_ONE, &tmp) == RABIN_SUCCESS,
              "gen base");

  // Binary addition chain: u_0 = 1; per bit below the MSB, double
  // (step (i,i)) and add 1 when the bit is set (step (i,0) using
  // u_0 = 1). The chain exponent equals e.
  for (int trial = 0; trial < 5; trial++) {
    rand_exp(&e, 40);  // keep chain values u64-safe
    if (rz_is_zero(&e)) continue;

    rz_chain_step_t steps[128];
    u64 s = 0;
    i64 bits = rz_bit_length(&e);
    for (i64 i = bits - 2; i >= 0; i--) {
      steps[s].i1 = s;
      steps[s].i2 = s;  // double: u <- 2u
      s++;
      if (rz_get_bit(&e, i)) {
        steps[s].i1 = s;  // u <- u + 1 = v_s * v_0
        steps[s].i2 = 0;
        s++;
      }
    }

    rz_mod_exp(&want, &a, &e, &m);
    char detail[128];
    snprintf(detail, sizeof(detail), "addchain s=%llu", (unsigned long long)s);
    TEST_ASSERT(rz_mod_exp_addchain(&got, &a, &m, steps, s) == RABIN_SUCCESS,
                detail);
    TEST_ASSERT(rz_cmp(&got, &want) == 0, detail);
  }

  // s = 0: the empty chain yields a mod m.
  TEST_ASSERT(rz_mod_exp_addchain(&got, &a, &m, NULL, 0) == RABIN_SUCCESS,
              "addchain s=0");
  rz_mod(&want, &a, &m);
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "addchain s=0 gives a mod m");

  // e = 1 is the empty chain (u_0 = 1).
  rz_set_u64(&e, 1);
  rz_mod_exp(&want, &a, &e, &m);
  TEST_ASSERT(rz_mod_exp_addchain(&got, &a, &m, NULL, 0) == RABIN_SUCCESS,
              "addchain e=1");
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "addchain e=1");

  // Index violation: a step referencing its own index or later.
  rz_chain_step_t bad[2] = {{0, 0}, {5, 0}};
  TEST_ASSERT(
      rz_mod_exp_addchain(&got, &a, &m, bad, 2) == RABIN_ERR_INVALID_ARG,
      "addchain bad index");
  bad[1].i1 = 1;
  bad[1].i2 = 1;
  TEST_ASSERT(rz_mod_exp_addchain(&got, &a, &m, bad, 2) == RABIN_SUCCESS,
              "addchain self-double ok");

  rz_clear(&tmp);
  rz_clear_multi(&a, &m, &e, &want, &got, NULL);
}

TEST(test_expmeth_fixedwin)
{
  rz_t a, m, e, want, got, tmp;
  rz_init_multi(&a, &m, &e, &want, &got, &tmp, NULL);

  TEST_ASSERT(rz_gen_prime(&m, 96) == RABIN_SUCCESS, "gen prime");
  rz_sub(&tmp, &m, &RZ_ONE);
  TEST_ASSERT(rz_gen_random_range(&a, &RZ_ONE, &tmp) == RABIN_SUCCESS,
              "gen base");

  // Base b_i = 4^i, t = 5, h = 4 (radix-4 digits).
  const u64 t = 5;
  const u64 h = 4;
  rz_t table[6];
  for (u64 i = 0; i <= t; i++) rz_init(&table[i]);
  for (u64 i = 0; i <= t; i++) {
    rz_t bi;
    rz_init(&bi);
    rz_set_u64(&bi, 1);
    for (u64 j = 0; j < i; j++) rz_mul_i64(&bi, &bi, 4);
    rz_mod_exp(&table[i], &a, &bi, &m);
    rz_clear(&bi);
  }

  for (int trial = 0; trial < 5; trial++) {
    u64 digits[6];
    // e = sum digits[i] * 4^i (Horner base 4, MSB first)
    rz_set_u64(&e, 0);
    for (i64 i = (i64)t; i >= 0; i--) {
      digits[i] = (u64)rand() % h;
      rz_add(&e, &e, &e);
      rz_add(&e, &e, &e);  // e *= 4
      rz_add_u64(&e, &e, digits[i]);
    }
    rz_mod_exp(&want, &a, &e, &m);
    TEST_ASSERT(
        rz_mod_exp_fixedwin(&got, table, t, digits, h, &m) == RABIN_SUCCESS,
        "fixedwin ok");
    TEST_ASSERT(rz_cmp(&got, &want) == 0, "fixedwin == rz_mod_exp");
  }

  // h = 1 forces all digits to 0: e = 0, result 1 mod m.
  u64 digits0[6] = {0, 0, 0, 0, 0, 0};
  TEST_ASSERT(
      rz_mod_exp_fixedwin(&got, table, t, digits0, 1, &m) == RABIN_SUCCESS,
      "fixedwin h=1");
  rz_set_u64(&want, 1);
  rz_mod(&want, &want, &m);
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "fixedwin h=1 gives 1");

  // Digit == h is rejected.
  u64 digits_bad[6] = {0, 0, 0, 0, 0, 4};
  TEST_ASSERT(rz_mod_exp_fixedwin(&got, table, t, digits_bad, 4, &m) ==
                  RABIN_ERR_INVALID_ARG,
              "fixedwin digit == h");

  // t = 0: single digit, b_0 = 1 -> result a^{e_0}.
  rz_t table0[1];
  rz_init(&table0[0]);
  rz_copy(&table0[0], &a);  // g^{b_0} = g^1
  rz_mod(&table0[0], &table0[0], &m);
  u64 d1[1] = {7};
  rz_set_u64(&e, 7);
  rz_mod_exp(&want, &a, &e, &m);
  TEST_ASSERT(rz_mod_exp_fixedwin(&got, table0, 0, d1, 8, &m) == RABIN_SUCCESS,
              "fixedwin t=0");
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "fixedwin t=0 == rz_mod_exp");

  for (u64 i = 0; i <= t; i++) rz_clear(&table[i]);
  rz_clear(&table0[0]);
  rz_clear_multi(&a, &m, &e, &want, &got, &tmp, NULL);
}

TEST(test_expmeth_fixedeuclid)
{
  rz_t a, m, e, want, got, tmp;
  rz_init_multi(&a, &m, &e, &want, &got, &tmp, NULL);

  TEST_ASSERT(rz_gen_prime(&m, 96) == RABIN_SUCCESS, "gen prime");
  rz_sub(&tmp, &m, &RZ_ONE);
  TEST_ASSERT(rz_gen_random_range(&a, &RZ_ONE, &tmp) == RABIN_SUCCESS,
              "gen base");

  // Handbook example 14.114: b = (1, 16, 256), e = 862 = 14*1 + 5*16
  // + 3*256, digits (14, 5, 3).
  rz_t tab[3];
  for (int i = 0; i < 3; i++) rz_init(&tab[i]);
  u64 pows[3] = {1, 16, 256};
  for (int i = 0; i < 3; i++) {
    rz_t pi;
    rz_init(&pi);
    rz_set_u64(&pi, pows[i]);
    rz_mod_exp(&tab[i], &a, &pi, &m);
    rz_clear(&pi);
  }
  u64 digits[3] = {14, 5, 3};
  rz_set_u64(&e, 862);
  rz_mod_exp(&want, &a, &e, &m);
  TEST_ASSERT(rz_mod_exp_fixedeuclid(&got, tab, 2, digits, &m) == RABIN_SUCCESS,
              "fixedeuclid handbook");
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "fixedeuclid 862 == rz_mod_exp");

  // Randomized: b_i = 256^i, t up to 6, digits < 2^20.
  for (int trial = 0; trial < 4; trial++) {
    u64 t = 1 + (u64)(rand() % 6);
    u64 dg[7];
    rz_set_u64(&e, 0);
    rz_t base256;
    rz_init(&base256);
    rz_set_u64(&base256, 256);
    rz_t term;
    rz_init(&term);
    rz_t acc;
    rz_init(&acc);
    rz_set_u64(&acc, 1);  // 256^i accumulator
    for (u64 i = 0; i <= t; i++) {
      dg[i] = (u64)rand() & 0xFFFFF;
      // e += dg[i] * 256^i
      rz_mul_i64(&term, &acc, (i64)dg[i]);
      rz_add(&e, &e, &term);
      rz_mul(&acc, &acc, &base256);
    }
    rz_clear_multi(&base256, &term, &acc, NULL);

    rz_t rt[7];
    for (u64 i = 0; i <= t; i++) rz_init(&rt[i]);
    rz_t pi;
    rz_init(&pi);
    rz_set_u64(&pi, 1);
    rz_t b256;
    rz_init(&b256);
    rz_set_u64(&b256, 256);
    rz_set_u64(&acc, 1);
    for (u64 i = 0; i <= t; i++) {
      rz_mod_exp(&rt[i], &a, &acc, &m);  // a^{256^i}
      rz_mul(&acc, &acc, &b256);
    }
    rz_clear_multi(&pi, &b256, &acc, NULL);

    rz_mod_exp(&want, &a, &e, &m);
    TEST_ASSERT(rz_mod_exp_fixedeuclid(&got, rt, t, dg, &m) == RABIN_SUCCESS,
                "fixedeuclid random");
    TEST_ASSERT(rz_cmp(&got, &want) == 0, "fixedeuclid random == rz_mod_exp");

    for (u64 i = 0; i <= t; i++) rz_clear(&rt[i]);
  }

  // t = 0: single digit.
  rz_t tab0[1];
  rz_init(&tab0[0]);
  rz_copy(&tab0[0], &a);
  rz_mod(&tab0[0], &tab0[0], &m);
  u64 d0[1] = {9};
  rz_set_u64(&e, 9);
  rz_mod_exp(&want, &a, &e, &m);
  TEST_ASSERT(rz_mod_exp_fixedeuclid(&got, tab0, 0, d0, &m) == RABIN_SUCCESS,
              "fixedeuclid t=0");
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "fixedeuclid t=0 == rz_mod_exp");

  // All digits zero: e = 0, result 1 mod m.
  u64 dz[3] = {0, 0, 0};
  TEST_ASSERT(rz_mod_exp_fixedeuclid(&got, tab, 2, dz, &m) == RABIN_SUCCESS,
              "fixedeuclid zero digits");
  rz_set_u64(&want, 1);
  rz_mod(&want, &want, &m);
  TEST_ASSERT(rz_cmp(&got, &want) == 0, "fixedeuclid zero digits gives 1");

  for (int i = 0; i < 3; i++) rz_clear(&tab[i]);
  rz_clear(&tab0[0]);
  rz_clear_multi(&a, &m, &e, &want, &got, &tmp, NULL);
}

TEST(test_expmeth_fixedcomb)
{
  rz_t a, m, e, want, got;
  rz_init_multi(&a, &m, &e, &want, &got, NULL);

  TEST_ASSERT(rz_gen_prime(&m, 96) == RABIN_SUCCESS, "gen prime");
  rz_t tmp;
  rz_init(&tmp);
  rz_sub(&tmp, &m, &RZ_ONE);
  TEST_ASSERT(rz_gen_random_range(&a, &RZ_ONE, &tmp) == RABIN_SUCCESS,
              "gen base");

  // Handbook example 14.118: t = 9, h = 3, v = 2 (a = 4, b = 2).
  for (int trial = 0; trial < 4; trial++) {
    rand_exp(&e, 10);  // e < 2^11 covers t = 9 (bits 10, 11 are padding)
    rvec_t tab = {0};
    TEST_ASSERT(rvec_init(&tab, 2 * 8) == RABIN_SUCCESS, "comb tab init");
    TEST_ASSERT(
        rz_fixedcomb_precompute(tab.data, 9, 3, 2, &a, &m) == RABIN_SUCCESS,
        "comb precompute");
    rz_mod_exp(&want, &a, &e, &m);
    TEST_ASSERT(
        rz_mod_exp_fixedcomb(&got, tab.data, 9, 3, 2, &e, &m) == RABIN_SUCCESS,
        "comb consume");
    TEST_ASSERT(rz_cmp(&got, &want) == 0, "comb 14.118 == rz_mod_exp");
    rvec_clear(&tab);
  }

  // Randomized parameter sweep: t in {4, 9, 17, 40}, h in 1..6,
  // v in 1..a.
  const u64 ts[4] = {4, 9, 17, 40};
  for (int ti = 0; ti < 4; ti++) {
    u64 t = ts[ti];
    for (u64 h = 1; h <= 6; h++) {
      u64 aa = (t + h) / h;          // a = ceil((t+1)/h)
      u64 v = 1 + (u64)rand() % aa;  // 1 <= v <= a
      if (v > aa) v = aa;

      rand_exp(&e, (int)t + 1);  // e < 2^{t+1}: fits the precomputed range
      rvec_t tab = {0};
      u64 slots = v * ((u64)1 << h);
      if (rvec_init(&tab, slots) != RABIN_SUCCESS) continue;
      if (rz_fixedcomb_precompute(tab.data, t, h, v, &a, &m) != RABIN_SUCCESS) {
        rvec_clear(&tab);
        continue;
      }
      // Only test exponents within the precomputed range.
      if ((u64)rz_bit_length(&e) <= t + 1) {
        rz_mod_exp(&want, &a, &e, &m);
        rabin_err_t err = rz_mod_exp_fixedcomb(&got, tab.data, t, h, v, &e, &m);
        char detail[128];
        snprintf(detail, sizeof(detail), "comb t=%llu h=%llu v=%llu",
                 (unsigned long long)t, (unsigned long long)h,
                 (unsigned long long)v);
        TEST_ASSERT(err == RABIN_SUCCESS, detail);
        if (err == RABIN_SUCCESS) {
          TEST_ASSERT(rz_cmp(&got, &want) == 0, detail);
        }
      }
      rvec_clear(&tab);
    }
  }

  // Edges: v > a rejected by both functions; h = 0 rejected; exponent
  // beyond the precomputed range rejected; negative exponent rejected.
  rvec_t tab = {0};
  TEST_ASSERT(rvec_init(&tab, 4) == RABIN_SUCCESS, "comb tab init");
  TEST_ASSERT(rz_fixedcomb_precompute(tab.data, 4, 2, 5, &a, &m) ==
                  RABIN_ERR_INVALID_ARG,
              "comb v > a precompute");
  TEST_ASSERT(rz_mod_exp_fixedcomb(&got, tab.data, 4, 2, 5, &e, &m) ==
                  RABIN_ERR_INVALID_ARG,
              "comb v > a consume");
  TEST_ASSERT(rz_fixedcomb_precompute(tab.data, 4, 0, 1, &a, &m) ==
                  RABIN_ERR_INVALID_ARG,
              "comb h=0");
  TEST_ASSERT(rz_fixedcomb_precompute(tab.data, 4, 2, 0, &a, &m) ==
                  RABIN_ERR_INVALID_ARG,
              "comb v=0");
  rz_set_u64(&e, 100);  // 7 bits > t + 1 = 5
  TEST_ASSERT(rz_mod_exp_fixedcomb(&got, tab.data, 4, 2, 2, &e, &m) ==
                  RABIN_ERR_INVALID_ARG,
              "comb e out of range");
  rz_neg(&e, &e);
  TEST_ASSERT(rz_mod_exp_fixedcomb(&got, tab.data, 4, 2, 2, &e, &m) ==
                  RABIN_ERR_INVALID_ARG,
              "comb negative e");
  rvec_clear(&tab);

  rz_clear(&tmp);
  rz_clear_multi(&a, &m, &e, &want, &got, NULL);
}

TEST(test_expmeth_errors)
{
  rz_t x, a, m, e;
  rz_init_multi(&x, &a, &m, &e, NULL);
  rpol_t d = {0};
  rpol_init(&d);
  rz_set_u64(&e, 7);
  rz_set_u64(&a, 3);
  rz_set_u64(&m, 11);

  // NULL pointers on every entry point.
  TEST_ASSERT(rz_recode_naf(NULL, &e) == RABIN_ERR_NULL_PTR, "naf NULL d");
  TEST_ASSERT(rz_recode_naf(&d, NULL) == RABIN_ERR_NULL_PTR, "naf NULL e");
  TEST_ASSERT(rz_recode_sr(NULL, &e, 3) == RABIN_ERR_NULL_PTR, "sr NULL f");
  TEST_ASSERT(rz_recode_sr(&d, NULL, 3) == RABIN_ERR_NULL_PTR, "sr NULL e");
  TEST_ASSERT(rz_mod_exp_recode(NULL, &a, &d, &m) == RABIN_ERR_NULL_PTR,
              "recode NULL r");
  TEST_ASSERT(rz_mod_exp_recode(&x, NULL, &d, &m) == RABIN_ERR_NULL_PTR,
              "recode NULL a");
  TEST_ASSERT(rz_mod_exp_recode(&x, &a, NULL, &m) == RABIN_ERR_NULL_PTR,
              "recode NULL digits");
  TEST_ASSERT(rz_mod_exp_recode(&x, &a, &d, NULL) == RABIN_ERR_NULL_PTR,
              "recode NULL m");
  TEST_ASSERT(rz_mod_exp_window(NULL, &a, &e, NULL, 4) == RABIN_ERR_NULL_PTR,
              "window NULL");
  TEST_ASSERT(rz_mod_exp_kary_mod(NULL, &a, &e, NULL, 4) == RABIN_ERR_NULL_PTR,
              "kary NULL");
  TEST_ASSERT(rz_mod_exp_addchain(NULL, &a, &m, NULL, 0) == RABIN_ERR_NULL_PTR,
              "addchain NULL r");
  TEST_ASSERT(rz_mod_exp_addchain(&x, &a, &m, NULL, 2) == RABIN_ERR_NULL_PTR,
              "addchain NULL steps s>0");
  TEST_ASSERT(
      rz_mod_exp_fixedwin(NULL, NULL, 0, NULL, 1, &m) == RABIN_ERR_NULL_PTR,
      "fixedwin NULL");
  TEST_ASSERT(
      rz_mod_exp_fixedeuclid(NULL, NULL, 0, NULL, &m) == RABIN_ERR_NULL_PTR,
      "fixedeuclid NULL");
  TEST_ASSERT(
      rz_fixedcomb_precompute(NULL, 4, 2, 2, &a, &m) == RABIN_ERR_NULL_PTR,
      "comb precompute NULL");
  TEST_ASSERT(
      rz_mod_exp_fixedcomb(NULL, NULL, 4, 2, 2, &e, &m) == RABIN_ERR_NULL_PTR,
      "comb consume NULL");

  // Invalid arguments.
  rz_t neg;
  rz_init(&neg);
  rz_set_u64(&neg, 7);
  neg.is_neg = true;
  TEST_ASSERT(rz_recode_naf(&d, &neg) == RABIN_ERR_INVALID_ARG, "naf neg e");
  TEST_ASSERT(rz_recode_sr(&d, &neg, 3) == RABIN_ERR_INVALID_ARG, "sr neg e");
  TEST_ASSERT(rz_recode_sr(&d, &e, 0) == RABIN_ERR_INVALID_ARG, "sr k=0");
  TEST_ASSERT(rz_recode_sr(&d, &e, 64) == RABIN_ERR_INVALID_ARG, "sr k=64");

  rz_mont_ctx ctx;
  TEST_ASSERT(rz_mont_ctx_init(&ctx, &m) == RABIN_SUCCESS, "ctx init");
  TEST_ASSERT(rz_mod_exp_window(&x, &a, &neg, &ctx, 4) == RABIN_ERR_INVALID_ARG,
              "window neg e");
  TEST_ASSERT(
      rz_mod_exp_kary_mod(&x, &a, &neg, &ctx, 4) == RABIN_ERR_INVALID_ARG,
      "kary neg e");
  rz_mont_ctx_clear(&ctx);

  u64 dg[2] = {0, 5};
  TEST_ASSERT(
      rz_mod_exp_fixedwin(&x, &x, 1, dg, 0, &m) == RABIN_ERR_INVALID_ARG,
      "fixedwin h=0");
  TEST_ASSERT(
      rz_mod_exp_fixedcomb(&x, &x, 4, 0, 1, &e, &m) == RABIN_ERR_INVALID_ARG,
      "comb h=0 consume");

  rpol_clear(&d);
  rz_clear(&neg);
  rz_clear_multi(&x, &a, &m, &e, NULL);
}

int main(void)
{
  rz_init_constants();

  RUN_TEST(test_expmeth_naf_recode);
  RUN_TEST(test_expmeth_sr_recode);
  RUN_TEST(test_expmeth_recode_exp);
  RUN_TEST(test_expmeth_window_kary);
  RUN_TEST(test_expmeth_addchain);
  RUN_TEST(test_expmeth_fixedwin);
  RUN_TEST(test_expmeth_fixedeuclid);
  RUN_TEST(test_expmeth_fixedcomb);
  RUN_TEST(test_expmeth_errors);

  rz_clear_constants();
  return TEST_REPORT();
}