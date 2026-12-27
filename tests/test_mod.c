/*
 * test_mod.c
 *
 * Unified GMP-verified test suite for rz_mod (truncated remainder, C
 * semantics: sign(r) = sign(a)).
 *
 * Verified against mpz_tdiv_r (NOT mpz_mod, which is floor remainder).
 *
 *   1. Edge cases: 0, 1, -1, 2^64-1, 2^64 boundaries, negative divisor +
 *      pointer aliasing (r == a and r == b)
 *   2. 1000 randomized cases (1..4096 bits) vs mpz_tdiv_r
 *   3. Time-based benchmark vs GMP at 512/1024/2048/4096 bits
 *   4. Barrett reduction (algorithm 14.42) vs mpz_tdiv_r and rz_mod:
 *      edge + random x < b^(2k) over odd and even moduli, error paths
 *   5. Special-modulus reduction rz_mod_pow2c (algorithm 14.47 /
 *      Note 14.52) vs mpz_tdiv_r and rz_mod: both signs, boundary
 *      2c == b^t, negative-accumulator paths, error paths
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <gmp.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../include/rabin.h"

// =============================================================================
// HELPERS & VALIDATION
// =============================================================================

double get_elapsed_time(struct timespec start, struct timespec end)
{
  return (end.tv_sec - start.tv_sec) + (end.tv_nsec - start.tv_nsec) / 1e9;
}

void print_table_header()
{
  printf(
      "\n+--------------------+--------------+---------------+---------------+-"
      "-----------+\n");
  printf(
      "| Operation          | Bits/Size    | Custom (s)    | GMP (s)       | "
      "Ratio      |\n");
  printf(
      "+--------------------+--------------+---------------+---------------+---"
      "---------+\n");
}

void print_table_footer()
{
  printf(
      "+--------------------+--------------+---------------+---------------+---"
      "---------+\n");
}

void print_table_row(const char* op, const char* size_info, double avg_custom,
                     double avg_gmp)
{
  double ratio = (avg_gmp > 0) ? (avg_custom / avg_gmp) : 0.0;
  printf("| %-18s | %-12s | %10.7f    | %10.7f    | %7.2fx   |\n", op,
         size_info, avg_custom, avg_gmp, ratio);
}

void assert_match(const char* op, const char* a_str, const char* b_str,
                  const rz_t* bn, mpz_t expected)
{
  char* gmp_str = mpz_get_str(NULL, 10, expected);
  char* custom_str = rz_to_string(bn);

  if (strcmp(gmp_str, custom_str) != 0) {
    fprintf(stderr, "\n[FATAL ERROR] Correctness failure in %s!\n", op);
    fprintf(stderr, "Input A: %s\n", a_str ? a_str : "(n/a)");
    fprintf(stderr, "Input B: %s\n", b_str ? b_str : "(n/a)");
    fprintf(stderr, "GMP Result:    %s\n", gmp_str);
    fprintf(stderr, "Custom Result: %s\n", custom_str);
    free(gmp_str);
    free(custom_str);
    exit(EXIT_FAILURE);
  }

  free(gmp_str);
  free(custom_str);
}

static char* random_mpz_str(mpz_t z, int bits, gmp_randstate_t state)
{
  mpz_urandomb(z, state, bits);
  if (rand() & 1) mpz_neg(z, z);
  return mpz_get_str(NULL, 10, z);
}

// =============================================================================
// PART 1: EDGE CASES (incl. pointer aliasing)
// =============================================================================

static void run_case(const char* name, const char* a_str, const char* b_str)
{
  rz_t a, b, r;
  mpz_t za, zb, zr;
  char detail[256];

  rz_init_multi(&a, &b, &r, NULL);
  mpz_inits(za, zb, zr, NULL);
  rz_init_val(&a, a_str);
  rz_init_val(&b, b_str);
  mpz_set_str(za, a_str, 10);
  mpz_set_str(zb, b_str, 10);

  snprintf(detail, sizeof(detail), "rz_mod [%s] a=%s b=%s", name, a_str, b_str);

  // non-aliased
  rz_mod(&r, &a, &b);
  mpz_tdiv_r(zr, za, zb);
  assert_match(detail, a_str, b_str, &r, zr);

  // aliasing: r == a
  rz_init_val(&a, a_str);
  rz_mod(&a, &a, &b);
  assert_match("rz_mod (r==a)", a_str, b_str, &a, zr);

  // aliasing: r == b
  rz_init_val(&a, a_str);
  rz_init_val(&b, b_str);
  rz_mod(&b, &a, &b);
  assert_match("rz_mod (r==b)", a_str, b_str, &b, zr);

  rz_clear_multi(&a, &b, &r, NULL);
  mpz_clears(za, zb, zr, NULL);
}

static void run_edge_cases()
{
  printf("\n--- rz_mod: edge cases ---\n");

  run_case("zero mod five", "0", "5");
  run_case("one mod one (to 0)", "1", "1");
  run_case("seven mod two", "7", "2");
  run_case("neg seven mod two (trunc: -1, not +1)", "-7", "2");
  run_case("seven mod neg two (trunc: +1)", "7", "-2");
  run_case("neg seven mod neg two (trunc: -1)", "-7", "-2");
  run_case("neg one mod two (trunc: -1)", "-1", "2");
  run_case("a < b (r = a)", "1", "18446744073709551615");
  run_case("a == b (r = 0)", "18446744073709551615", "18446744073709551615");
  run_case("neg a < |b| (r = a)", "-18446744073709551615",
           "18446744073709551615");
  run_case("u64-max mod 3", "18446744073709551615", "3");
  run_case("2^64 mod 2^64 (to 0)", "18446744073709551616",
           "18446744073709551616");
  run_case("huge mod 2 (asymmetric)", "123456789012345678901234567890", "2");

  printf("all edge cases passed\n");
}

// =============================================================================
// PART 2: RANDOMIZED FUZZING vs GMP
// =============================================================================

#define FUZZ_ITERATIONS 1000

static void run_random(gmp_randstate_t state)
{
  printf("\n--- rz_mod: %d randomized cases vs mpz_tdiv_r ---\n",
         FUZZ_ITERATIONS);

  for (int i = 0; i < FUZZ_ITERATIONS; i++) {
    int bits_a = 1 + (rand() % 4096);
    int bits_b = 1 + (rand() % 4096);

    rz_t a, b, r;
    mpz_t za, zb, zr;
    char* sa;
    char* sb;
    char detail[64];

    rz_init_multi(&a, &b, &r, NULL);
    mpz_inits(za, zb, zr, NULL);

    sa = random_mpz_str(za, bits_a, state);
    sb = random_mpz_str(zb, bits_b, state);

    // divisor must be nonzero
    if (mpz_cmp_ui(zb, 0) == 0) {
      mpz_set_ui(zb, 1);
      free(sb);
      sb = mpz_get_str(NULL, 10, zb);
    }

    rz_init_val(&a, sa);
    rz_init_val(&b, sb);

    rz_mod(&r, &a, &b);
    mpz_tdiv_r(zr, za, zb);

    snprintf(detail, sizeof(detail), "case %d (a=%d bits, b=%d bits)", i,
             bits_a, bits_b);
    assert_match(detail, sa, sb, &r, zr);

    free(sa);
    free(sb);
    rz_clear_multi(&a, &b, &r, NULL);
    mpz_clears(za, zb, zr, NULL);
  }

  printf("all %d random cases passed\n", FUZZ_ITERATIONS);
}

// =============================================================================
// PART 3: TIME-BASED BENCHMARKS vs GMP
// =============================================================================

static void benchmark_mod(int bits, double target_sec, gmp_randstate_t state)
{
  rz_t rz_a, rz_b, rz_r;
  mpz_t mpz_a, mpz_b, mpz_r;

  rz_init_multi(&rz_a, &rz_b, &rz_r, NULL);
  mpz_inits(mpz_a, mpz_b, mpz_r, NULL);

  char* sa = random_mpz_str(mpz_a, bits, state);
  char* sb = random_mpz_str(mpz_b, bits, state);
  rz_init_val(&rz_a, sa);
  rz_init_val(&rz_b, sb);
  free(sa);
  free(sb);

  struct timespec start, end;
  int ops_custom = 0, ops_gmp = 0;
  double total_custom = 0, total_gmp = 0;

  clock_gettime(CLOCK_MONOTONIC, &start);
  do {
    rz_mod(&rz_r, &rz_a, &rz_b);
    ops_custom++;
    clock_gettime(CLOCK_MONOTONIC, &end);
    total_custom = get_elapsed_time(start, end);
  } while (total_custom < target_sec);

  clock_gettime(CLOCK_MONOTONIC, &start);
  do {
    mpz_tdiv_r(mpz_r, mpz_a, mpz_b);
    ops_gmp++;
    clock_gettime(CLOCK_MONOTONIC, &end);
    total_gmp = get_elapsed_time(start, end);
  } while (total_gmp < target_sec);

  // Validate correctness before reporting
  assert_match("rz_mod (benchmark)", "(bench input)", "(bench input)", &rz_r,
               mpz_r);

  char size_info[32];
  snprintf(size_info, sizeof(size_info), "%d bits", bits);
  print_table_row("rz_mod", size_info, total_custom / ops_custom,
                  total_gmp / ops_gmp);

  rz_clear_multi(&rz_a, &rz_b, &rz_r, NULL);
  mpz_clears(mpz_a, mpz_b, mpz_r, NULL);
}

// =============================================================================
// PART 4: BARRETT REDUCTION (ALGORITHM 14.42)
// =============================================================================

static void expect_err(const char* tag, rabin_err_t got, rabin_err_t want)
{
  if (got != want) {
    fprintf(stderr, "\n[FATAL ERROR] %s: expected error %d, got %d\n", tag,
            (int)want, (int)got);
    exit(EXIT_FAILURE);
  }
}

// One Barrett case: cross-check rz_barrett_redc (and rz_mod) against
// mpz_tdiv_r for the given modulus string and x string.
static void barrett_case(const char* m_str, const char* x_str)
{
  rz_t m = {0}, x = {0}, r = {0}, r2 = {0};
  mpz_t zx, zr, zm;
  rz_init_multi(&m, &x, &r, &r2, NULL);
  mpz_inits(zx, zr, zm, NULL);
  rz_init_val(&m, m_str);
  rz_init_val(&x, x_str);
  mpz_set_str(zx, x_str, 10);
  mpz_set_str(zm, m_str, 10);

  rz_barrett_ctx_t ctx = {0};
  if (rz_barrett_ctx_init(&ctx, &m) != RABIN_SUCCESS) {
    fprintf(stderr, "[FATAL ERROR] barrett init failed for m=%s\n", m_str);
    exit(EXIT_FAILURE);
  }

  rz_barrett_redc(&r, &x, &ctx);
  mpz_tdiv_r(zr, zx, zm);
  assert_match("rz_barrett_redc", m_str, x_str, &r, zr);

  rz_mod(&r2, &x, &m);
  assert_match("rz_mod (barrett cross-check)", m_str, x_str, &r2, zr);

  rz_barrett_ctx_clear(&ctx);
  rz_clear_multi(&m, &x, &r, &r2, NULL);
  mpz_clears(zx, zr, zm, NULL);
}

// Random x in [0, b^(2k)) — the enforced Barrett input range.
static void barrett_random(const char* m_str, u64 k, gmp_randstate_t state)
{
  mpz_t zx;
  mpz_init(zx);
  mpz_urandomb(zx, state, 128 * (unsigned)k);
  char* xs = mpz_get_str(NULL, 10, zx);
  barrett_case(m_str, xs);
  free(xs);
  mpz_clear(zx);
}

static void run_barrett(gmp_randstate_t state)
{
  printf("\n--- Barrett reduction (algorithm 14.42) ---\n");

  // Moduli with k = m.size limbs: tiny, even, powers of two, Goldilocks,
  // Mersenne, and a 255-bit curve prime. Barrett needs no oddity.
  struct {
    const char* m_str;
    u64 k;
  } mods[] = {
      {"3", 1},
      {"2", 1},
      {"18446744073709551615", 1},  // 2^64 - 1
      {"18446744073709551616", 1},  // 2^64 (even)
      {"18446744069414584321", 1},  // Goldilocks 2^64 - 2^32 + 1
      {"170141183460469231731687303715884105727", 2},  // 2^127 - 1
      {"340282366920938463463374607431768211455", 2},  // 2^128 - 1
      {"57896044618658097711785492504343953926634992332820282019728792003956564"
       "819967",
       4},  // 2^255 - 1
  };

  for (unsigned i = 0; i < sizeof(mods) / sizeof(mods[0]); i++) {
    const char* m_str = mods[i].m_str;
    u64 k = mods[i].k;

    mpz_t zm, ztmp;
    mpz_inits(zm, ztmp, NULL);
    mpz_set_str(zm, m_str, 10);

    // Deterministic edges: 0, 1, m-1, m, m+1, m^2, b^(2k)-1
    barrett_case(m_str, "0");
    barrett_case(m_str, "1");
    mpz_sub_ui(ztmp, zm, 1);
    char* xs = mpz_get_str(NULL, 10, ztmp);
    barrett_case(m_str, xs);
    free(xs);
    xs = mpz_get_str(NULL, 10, zm);
    barrett_case(m_str, xs);
    free(xs);
    mpz_add_ui(ztmp, zm, 1);
    xs = mpz_get_str(NULL, 10, ztmp);
    barrett_case(m_str, xs);
    free(xs);
    mpz_mul(ztmp, zm, zm);
    xs = mpz_get_str(NULL, 10, ztmp);
    barrett_case(m_str, xs);
    free(xs);
    mpz_set_ui(ztmp, 1);
    mpz_mul_2exp(ztmp, ztmp, 128 * (unsigned long)k);
    mpz_sub_ui(ztmp, ztmp, 1);
    xs = mpz_get_str(NULL, 10, ztmp);
    barrett_case(m_str, xs);
    free(xs);

    // Random x < b^(2k)
    for (int it = 0; it < 30; it++) {
      barrett_random(m_str, k, state);
    }

    mpz_clears(zm, ztmp, NULL);
  }

  // Error paths
  rz_t m3 = {0}, m0 = {0}, m1 = {0}, mneg = {0}, xneg = {0}, xbig = {0},
       r = {0};
  rz_init_multi(&m3, &m0, &m1, &mneg, &xneg, &xbig, &r, NULL);
  rz_init_val(&m3, "3");
  rz_init_val(&m0, "0");
  rz_init_val(&m1, "1");
  rz_init_val(&mneg, "-5");
  rz_init_val(&xneg, "-1");
  rz_init_val(&xbig, "340282366920938463463374607431768211456");  // 2^128

  rz_barrett_ctx_t ctx = {0};
  expect_err("barrett init NULL ctx", rz_barrett_ctx_init(NULL, &m3),
             RABIN_ERR_NULL_PTR);
  expect_err("barrett init NULL m", rz_barrett_ctx_init(&ctx, NULL),
             RABIN_ERR_NULL_PTR);
  expect_err("barrett init m=0", rz_barrett_ctx_init(&ctx, &m0),
             RABIN_ERR_INVALID_ARG);
  expect_err("barrett init m=1", rz_barrett_ctx_init(&ctx, &m1),
             RABIN_ERR_INVALID_ARG);
  expect_err("barrett init m<0", rz_barrett_ctx_init(&ctx, &mneg),
             RABIN_ERR_INVALID_ARG);

  if (rz_barrett_ctx_init(&ctx, &m3) != RABIN_SUCCESS) {
    fprintf(stderr, "[FATAL ERROR] barrett init m=3 failed\n");
    exit(EXIT_FAILURE);
  }
  expect_err("barrett redc NULL r", rz_barrett_redc(NULL, &m3, &ctx),
             RABIN_ERR_NULL_PTR);
  expect_err("barrett redc NULL x", rz_barrett_redc(&r, NULL, &ctx),
             RABIN_ERR_NULL_PTR);
  expect_err("barrett redc NULL ctx", rz_barrett_redc(&r, &m3, NULL),
             RABIN_ERR_NULL_PTR);
  expect_err("barrett redc x<0", rz_barrett_redc(&r, &xneg, &ctx),
             RABIN_ERR_INVALID_ARG);
  expect_err("barrett redc x=b^2 (out of range for m=3)",
             rz_barrett_redc(&r, &xbig, &ctx), RABIN_ERR_INVALID_ARG);
  rz_barrett_ctx_clear(&ctx);
  expect_err("barrett clear NULL", rz_barrett_ctx_clear(NULL),
             RABIN_ERR_NULL_PTR);

  // Re-init after clear works; r == x aliasing is documented safe
  rz_t x5 = {0};
  rz_init(&x5);
  rz_init_val(&x5, "12345");
  if (rz_barrett_ctx_init(&ctx, &m3) != RABIN_SUCCESS) {
    fprintf(stderr, "[FATAL ERROR] barrett re-init failed\n");
    exit(EXIT_FAILURE);
  }
  rz_barrett_redc(&r, &x5, &ctx);
  if (!rz_is_eq_i64(&r, 0)) {  // 12345 mod 3 == 0
    fprintf(stderr, "[FATAL ERROR] barrett re-init result wrong\n");
    exit(EXIT_FAILURE);
  }
  rz_barrett_redc(&x5, &x5, &ctx);
  if (!rz_is_eq_i64(&x5, 0)) {
    fprintf(stderr, "[FATAL ERROR] barrett r==x aliasing result wrong\n");
    exit(EXIT_FAILURE);
  }
  rz_barrett_ctx_clear(&ctx);

  rz_clear_multi(&m3, &m0, &m1, &mneg, &xneg, &xbig, &r, NULL);
  rz_clear(&x5);
}

// =============================================================================
// PART 5: SPECIAL-MODULUS REDUCTION rz_mod_pow2c (ALG 14.47 / NOTE 14.52)
// =============================================================================

// One pow2c case: cross-check rz_mod_pow2c (and rz_mod) against
// mpz_tdiv_r for m = b^t -/+ c.
static void pow2c_case(const char* c_str, u64 t, int sign, const char* x_str)
{
  rz_t c = {0}, x = {0}, r = {0}, r2 = {0}, m = {0};
  mpz_t zx, zr, zm, bt, cz;
  rz_init_multi(&c, &x, &r, &r2, &m, NULL);
  mpz_inits(zx, zr, zm, bt, cz, NULL);
  rz_init_val(&c, c_str);
  rz_init_val(&x, x_str);
  mpz_set_str(zx, x_str, 10);
  mpz_set_str(cz, c_str, 10);
  mpz_ui_pow_ui(bt, 2, 64 * (unsigned long)t);
  if (sign < 0)
    mpz_sub(zm, bt, cz);
  else
    mpz_add(zm, bt, cz);

  char op[160];
  snprintf(op, sizeof(op), "rz_mod_pow2c (c=%s t=%llu sign=%d)", c_str,
           (unsigned long long)t, sign);

  rz_mod_pow2c(&r, &x, &c, t, sign);
  mpz_tdiv_r(zr, zx, zm);
  assert_match(op, c_str, x_str, &r, zr);

  char* ms = mpz_get_str(NULL, 10, zm);
  rz_init_val(&m, ms);
  free(ms);
  rz_mod(&r2, &x, &m);
  assert_match(op, c_str, x_str, &r2, zr);

  rz_clear_multi(&c, &x, &r, &r2, &m, NULL);
  mpz_clears(zx, zr, zm, bt, cz, NULL);
}

static void pow2c_random(const char* c_str, u64 t, int sign, u64 max_bits,
                         gmp_randstate_t state)
{
  mpz_t zx;
  mpz_init(zx);
  u64 bits = 1 + (u64)(rand()) % max_bits;
  mpz_urandomb(zx, state, bits);
  char* xs = mpz_get_str(NULL, 10, zx);
  pow2c_case(c_str, t, sign, xs);
  free(xs);
  mpz_clear(zx);
}

static void run_pow2c(gmp_randstate_t state)
{
  printf("\n--- rz_mod_pow2c (algorithm 14.47 / Note 14.52) ---\n");

  struct {
    const char* c_str;
    u64 t;
    int sign;
  } cfgs[] = {
      {"4294967295", 1, -1},            // Goldilocks m = 2^64 - (2^32 - 1)
      {"1", 1, -1},                     // m = 2^64 - 1
      {"1", 2, -1},                     // m = 2^128 - 1
      {"5", 2, 1},                      // m = 2^128 + 5
      {"0", 1, -1},                     // m = 2^64 (c = 0)
      {"0", 3, 1},                      // m = 2^192 (c = 0)
      {"9223372036854775808", 1, -1},   // 2c == b^t boundary: m = 2^63
      {"18446744073709551687", 3, -1},  // m = 2^192 - 2^64 - 7 (P-192-like)
      {"7", 3, 1},                      // m = 2^192 + 7
  };

  for (unsigned i = 0; i < sizeof(cfgs) / sizeof(cfgs[0]); i++) {
    const char* c_str = cfgs[i].c_str;
    u64 t = cfgs[i].t;
    int sign = cfgs[i].sign;

    mpz_t zm, ztmp, bt;
    mpz_inits(zm, ztmp, bt, NULL);
    mpz_set_str(ztmp, c_str, 10);
    mpz_ui_pow_ui(bt, 2, 64 * (unsigned long)t);
    if (sign < 0)
      mpz_sub(zm, bt, ztmp);
    else
      mpz_add(zm, bt, ztmp);

    // Deterministic edges: 0, m-1, m, m+1, b^t-1, b^t, b^t+1, m^2,
    // 2*b^(2t)+7 (multi-fold; negative accumulator for sign > 0)
    pow2c_case(c_str, t, sign, "0");
    mpz_sub_ui(ztmp, zm, 1);
    char* xs = mpz_get_str(NULL, 10, ztmp);
    pow2c_case(c_str, t, sign, xs);
    free(xs);
    xs = mpz_get_str(NULL, 10, zm);
    pow2c_case(c_str, t, sign, xs);
    free(xs);
    mpz_add_ui(ztmp, zm, 1);
    xs = mpz_get_str(NULL, 10, ztmp);
    pow2c_case(c_str, t, sign, xs);
    free(xs);
    mpz_set_ui(ztmp, 1);
    mpz_mul_2exp(ztmp, ztmp, 64 * (unsigned long)t);
    mpz_sub_ui(ztmp, ztmp, 1);  // b^t - 1
    xs = mpz_get_str(NULL, 10, ztmp);
    pow2c_case(c_str, t, sign, xs);
    free(xs);
    mpz_add_ui(ztmp, ztmp, 1);  // b^t
    xs = mpz_get_str(NULL, 10, ztmp);
    pow2c_case(c_str, t, sign, xs);
    free(xs);
    mpz_add_ui(ztmp, ztmp, 1);  // b^t + 1
    xs = mpz_get_str(NULL, 10, ztmp);
    pow2c_case(c_str, t, sign, xs);
    free(xs);
    mpz_mul(ztmp, zm, zm);  // m^2
    xs = mpz_get_str(NULL, 10, ztmp);
    pow2c_case(c_str, t, sign, xs);
    free(xs);
    mpz_set_ui(ztmp, 2);
    mpz_mul_2exp(ztmp, ztmp, 128 * (unsigned long)t);
    mpz_add_ui(ztmp, ztmp, 7);  // 2*b^(2t) + 7
    xs = mpz_get_str(NULL, 10, ztmp);
    pow2c_case(c_str, t, sign, xs);
    free(xs);

    // Random x up to 400 bits, plus two large multi-fold cases
    for (int it = 0; it < 20; it++) {
      pow2c_random(c_str, t, sign, 400, state);
    }
    mpz_set_ui(ztmp, 1);
    mpz_mul_2exp(ztmp, ztmp, 2000);
    mpz_sub_ui(ztmp, ztmp, 1);  // 2^2000 - 1
    xs = mpz_get_str(NULL, 10, ztmp);
    pow2c_case(c_str, t, sign, xs);
    free(xs);
    mpz_urandomb(ztmp, state, 1999);
    xs = mpz_get_str(NULL, 10, ztmp);
    pow2c_case(c_str, t, sign, xs);
    free(xs);

    mpz_clears(zm, ztmp, bt, NULL);
  }

  // r == x aliasing (documented safe): (2^128 + 5) mod (2^128 + 5) == 0
  rz_t xa = {0}, c5 = {0};
  rz_init_multi(&xa, &c5, NULL);
  rz_init_val(&xa, "340282366920938463463374607431768211461");
  rz_init_val(&c5, "5");
  rz_mod_pow2c(&xa, &xa, &c5, 2, 1);
  if (!rz_is_eq_i64(&xa, 0)) {
    fprintf(stderr, "[FATAL ERROR] pow2c r==x aliasing result wrong\n");
    exit(EXIT_FAILURE);
  }
  rz_clear_multi(&xa, &c5, NULL);

  // Error paths
  rz_t c0 = {0}, cbig = {0}, cbigm2 = {0}, cbigm1 = {0}, cneg = {0}, xneg = {0},
       x = {0}, r = {0};
  rz_init_multi(&c0, &cbig, &cbigm2, &cbigm1, &cneg, &xneg, &x, &r, NULL);
  rz_init_val(&c0, "0");
  rz_init_val(&cbig, "18446744073709551616");    // b: size 2 > t = 1
  rz_init_val(&cbigm2, "18446744073709551614");  // b-2: 2c > b^t (t=1)
  rz_init_val(&cbigm1, "18446744073709551615");  // b-1: m = 1
  rz_init_val(&cneg, "-3");
  rz_init_val(&xneg, "-7");
  rz_init_val(&x, "12345");

  expect_err("pow2c NULL r", rz_mod_pow2c(NULL, &x, &c0, 1, -1),
             RABIN_ERR_NULL_PTR);
  expect_err("pow2c NULL x", rz_mod_pow2c(&r, NULL, &c0, 1, -1),
             RABIN_ERR_NULL_PTR);
  expect_err("pow2c NULL c", rz_mod_pow2c(&r, &x, NULL, 1, -1),
             RABIN_ERR_NULL_PTR);
  expect_err("pow2c sign=0", rz_mod_pow2c(&r, &x, &c0, 1, 0),
             RABIN_ERR_INVALID_ARG);
  expect_err("pow2c t=0", rz_mod_pow2c(&r, &x, &c0, 0, -1),
             RABIN_ERR_INVALID_ARG);
  expect_err("pow2c x<0", rz_mod_pow2c(&r, &xneg, &c0, 1, -1),
             RABIN_ERR_INVALID_ARG);
  expect_err("pow2c c<0", rz_mod_pow2c(&r, &x, &cneg, 1, -1),
             RABIN_ERR_INVALID_ARG);
  expect_err("pow2c c>=b^t", rz_mod_pow2c(&r, &x, &cbig, 1, -1),
             RABIN_ERR_INVALID_ARG);
  expect_err("pow2c 2c>b^t", rz_mod_pow2c(&r, &x, &cbigm2, 1, -1),
             RABIN_ERR_INVALID_ARG);
  expect_err("pow2c m=1", rz_mod_pow2c(&r, &x, &cbigm1, 1, -1),
             RABIN_ERR_INVALID_ARG);

  rz_clear_multi(&c0, &cbig, &cbigm2, &cbigm1, &cneg, &xneg, &x, &r, NULL);
}

// =============================================================================
// MAIN
// =============================================================================

// Time budget scales down with size: the largest sizes need only 1-2
// iterations to be representative, and this keeps the total run time of
// the extended size list reasonable.
static double bench_budget(int bits)
{
  if (bits <= 32768) return 1.0;
  if (bits <= 131072) return 0.5;
  return 0.25;
}

int main()
{
  gmp_randstate_t state;
  gmp_randinit_default(state);
  gmp_randseed_ui(state, (unsigned long)time(NULL));
  srand((unsigned int)time(NULL));

  run_edge_cases();
  run_random(state);
  run_barrett(state);
  run_pow2c(state);

  print_table_header();
  benchmark_mod(2048, bench_budget(2048), state);
  benchmark_mod(8192, bench_budget(8192), state);
  benchmark_mod(32768, bench_budget(32768), state);
  benchmark_mod(65536, bench_budget(65536), state);
  benchmark_mod(65539, bench_budget(65539), state);
  print_table_footer();

  gmp_randclear(state);
  return 0;
}
