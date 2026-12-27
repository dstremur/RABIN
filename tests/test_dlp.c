/*
 * test_dlp.c
 *
 * Test suite for the discrete logarithm family (rzdlp.h):
 *   - rz_dlp_bsgs()           (Handbook of Applied Cryptography,
 *                              Algorithm 3.56)
 *   - rz_dlp_rho()            (Algorithm 3.60)
 *   - rz_dlp_pohlig_hellman() (Algorithm 3.63)
 *
 * Coverage:
 *   1. Hand-computed logarithm tables for p=11 and p=13 (alpha=2).
 *   2. Smooth-group primes (p-1 smooth: 97, 257, 1009, 1297, 2017,
 *      4093) with generators from rz_find_gen_fp(): all three solvers
 *      must return the exact x for fixed and random exponents.
 *   3. Randomized 32-bit primes cross-checked across all three solvers.
 *   4. Trivial-group cases (beta=1, alpha=1) and the p=3 special case.
 *   5. Non-generator alpha: the solution is only determined modulo
 *      ord(alpha), so membership (alpha^x == beta, x in [0, n)) is
 *      checked instead of an exact value.
 *   6. Error paths: NULL pointers, even/tiny p, alpha == 0, beta
 *      outside <alpha>.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <stdio.h>

#include "../include/rabin.h"
#include "test_util.h"

typedef rabin_err_t (*dlp_fn)(rz_t*, const rz_t*, const rz_t*, const rz_t*);

static const dlp_fn solvers[3] = {rz_dlp_bsgs, rz_dlp_rho,
                                  rz_dlp_pohlig_hellman};
static const char* solver_names[3] = {"bsgs", "rho", "pohlig_hellman"};

// Run one solver and require the exact expected logarithm (valid when
// alpha is a generator, so the solution in [0, n) is unique).
static void check_exact(dlp_fn fn, const char* sname, const rz_t* alpha,
                        const rz_t* beta, const rz_t* p, const rz_t* expect,
                        const char* ctx)
{
  rz_t x;
  rz_init(&x);
  rabin_err_t err = fn(&x, alpha, beta, p);
  char detail[256];
  snprintf(detail, sizeof(detail), "%s [%s]: exact-log check (err=%d)", sname,
           ctx, (int)err);
  TEST_ASSERT(err == RABIN_SUCCESS, detail);
  if (err == RABIN_SUCCESS) {
    TEST_ASSERT(rz_cmp(&x, expect) == 0, detail);
  }
  rz_clear(&x);
}

// Run one solver for a non-generator alpha: require success, a
// canonical x in [0, n), and alpha^x == beta.
static void check_member(dlp_fn fn, const char* sname, const rz_t* alpha,
                         const rz_t* beta, const rz_t* p, const rz_t* n,
                         const char* ctx)
{
  rz_t x, chk;
  rz_init_multi(&x, &chk, NULL);
  rabin_err_t err = fn(&x, alpha, beta, p);
  char detail[256];
  snprintf(detail, sizeof(detail), "%s [%s]: membership check (err=%d)", sname,
           ctx, (int)err);
  TEST_ASSERT(err == RABIN_SUCCESS, detail);
  if (err == RABIN_SUCCESS) {
    TEST_ASSERT(rz_cmp(&x, n) < 0, detail);
    rz_mod_exp(&chk, alpha, &x, p);
    TEST_ASSERT(rz_cmp(&chk, beta) == 0, detail);
  }
  rz_clear_multi(&x, &chk, NULL);
}

// Run one solver and require the given error code.
static void check_err(dlp_fn fn, const char* sname, rabin_err_t want, rz_t* x,
                      const rz_t* alpha, const rz_t* beta, const rz_t* p,
                      const char* ctx)
{
  rabin_err_t err = fn(x, alpha, beta, p);
  char detail[256];
  snprintf(detail, sizeof(detail), "%s [%s]: expected err %d, got %d", sname,
           ctx, (int)want, (int)err);
  TEST_ASSERT(err == want, detail);
}

TEST(test_dlp_known_tables)
{
  // Hand-computed powers of 2: p=11 (n=10) and p=13 (n=12).
  struct {
    u64 p;
    struct {
      u64 beta;
      u64 x;
    } table[11];
    int count;
  } cases[] = {{11,
                {{2, 1},
                 {3, 8},
                 {4, 2},
                 {5, 4},
                 {6, 9},
                 {7, 7},
                 {8, 3},
                 {9, 6},
                 {10, 5}},
                9},
               {13,
                {{2, 1},
                 {3, 4},
                 {4, 2},
                 {5, 9},
                 {6, 5},
                 {7, 11},
                 {8, 3},
                 {9, 8},
                 {10, 10},
                 {11, 7},
                 {12, 6}},
                11}};

  rz_t p, alpha, beta, expect;
  rz_init_multi(&p, &alpha, &beta, &expect, NULL);
  rz_set_u64(&alpha, 2);

  for (int c = 0; c < 2; c++) {
    rz_set_u64(&p, cases[c].p);
    for (int i = 0; i < cases[c].count; i++) {
      rz_set_u64(&beta, cases[c].table[i].beta);
      rz_set_u64(&expect, cases[c].table[i].x);
      for (int s = 0; s < 3; s++) {
        char ctx[64];
        snprintf(ctx, sizeof(ctx), "p=%llu beta=%llu",
                 (unsigned long long)cases[c].p,
                 (unsigned long long)cases[c].table[i].beta);
        check_exact(solvers[s], solver_names[s], &alpha, &beta, &p, &expect,
                    ctx);
      }
    }
  }

  rz_clear_multi(&p, &alpha, &beta, &expect, NULL);
}

TEST(test_dlp_smooth_primes)
{
  // p-1 smooth for every case, so Pohlig-Hellman is cheap; generators
  // come from rz_find_gen_fp().
  const u64 primes[6] = {97, 257, 1009, 1297, 2017, 4093};

  rz_t p, alpha, n, nm1, zero, x, beta, expect, half;
  rz_init_multi(&p, &alpha, &n, &nm1, &zero, &x, &beta, &expect, &half, NULL);

  for (int c = 0; c < 6; c++) {
    rz_set_u64(&p, primes[c]);
    rabin_err_t err = rz_find_gen_fp(&alpha, &p);
    char detail[128];
    snprintf(detail, sizeof(detail), "rz_find_gen_fp(p=%llu)",
             (unsigned long long)primes[c]);
    TEST_ASSERT(err == RABIN_SUCCESS, detail);
    if (err != RABIN_SUCCESS) continue;

    rz_sub(&n, &p, &RZ_ONE);
    rz_sub(&nm1, &n, &RZ_ONE);

    // Fixed exponents: 0, 1, 2, n/2, n-1.
    rz_copy(&half, &n);
    rz_rshift1(&half);  // n/2 (n is even)
    for (int f = 0; f < 5; f++) {
      switch (f) {
        case 0:
          rz_set_u64(&expect, 0);
          break;
        case 1:
          rz_set_u64(&expect, 1);
          break;
        case 2:
          rz_set_u64(&expect, 2);
          break;
        case 3:
          rz_copy(&expect, &half);
          break;
        default:
          rz_copy(&expect, &nm1);
          break;
      }
      rz_mod_exp(&beta, &alpha, &expect, &p);
      for (int s = 0; s < 3; s++) {
        char ctx[64];
        snprintf(ctx, sizeof(ctx), "p=%llu fixed f=%d",
                 (unsigned long long)primes[c], f);
        check_exact(solvers[s], solver_names[s], &alpha, &beta, &p, &expect,
                    ctx);
      }
    }

    // Three random exponents per prime.
    for (int r = 0; r < 3; r++) {
      rz_gen_random_range(&x, &zero, &nm1);
      rz_mod_exp(&beta, &alpha, &x, &p);
      for (int s = 0; s < 3; s++) {
        char ctx[64];
        snprintf(ctx, sizeof(ctx), "p=%llu random #%d",
                 (unsigned long long)primes[c], r);
        check_exact(solvers[s], solver_names[s], &alpha, &beta, &p, &x, ctx);
      }
    }
  }

  rz_clear_multi(&p, &alpha, &n, &nm1, &zero, &x, &beta, &expect, &half, NULL);
}

TEST(test_dlp_random_32bit)
{
  for (int round = 0; round < 8; round++) {
    rz_t p, alpha, n, nm1, zero, x, beta;
    rz_init_multi(&p, &alpha, &n, &nm1, &zero, &x, &beta, NULL);

    // Retry until the prime genuinely has 31+ bits.
    do {
      rz_gen_prime(&p, 32);
    } while (rz_bit_length(&p) < 31);

    rabin_err_t err = rz_find_gen_fp(&alpha, &p);
    char detail[128];
    snprintf(detail, sizeof(detail), "round %d: rz_find_gen_fp", round);
    TEST_ASSERT(err == RABIN_SUCCESS, detail);
    if (err != RABIN_SUCCESS) {
      rz_clear_multi(&p, &alpha, &n, &nm1, &zero, &x, &beta, NULL);
      continue;
    }

    rz_sub(&n, &p, &RZ_ONE);
    rz_sub(&nm1, &n, &RZ_ONE);
    rz_gen_random_range(&x, &zero, &nm1);
    rz_mod_exp(&beta, &alpha, &x, &p);

    for (int s = 0; s < 3; s++) {
      char ctx[64];
      snprintf(ctx, sizeof(ctx), "round %d", round);
      check_exact(solvers[s], solver_names[s], &alpha, &beta, &p, &x, ctx);
    }

    rz_clear_multi(&p, &alpha, &n, &nm1, &zero, &x, &beta, NULL);
  }
}

TEST(test_dlp_trivial_and_degenerate)
{
  rz_t p, alpha, beta, expect, n;
  rz_init_multi(&p, &alpha, &beta, &expect, &n, NULL);

  // beta = 1: x = 0 for a generator alpha.
  rz_set_u64(&p, 11);
  rz_set_u64(&alpha, 2);
  rz_set_u64(&beta, 1);
  rz_set_u64(&expect, 0);
  for (int s = 0; s < 3; s++) {
    check_exact(solvers[s], solver_names[s], &alpha, &beta, &p, &expect,
                "beta=1");
  }

  // alpha = 1, beta = 1: trivial group; ord(alpha) = 1, so every x is
  // a valid logarithm — check membership, not an exact value.
  rz_set_u64(&alpha, 1);
  rz_sub(&n, &p, &RZ_ONE);
  for (int s = 0; s < 3; s++) {
    check_member(solvers[s], solver_names[s], &alpha, &beta, &p, &n,
                 "alpha=1 beta=1");
  }

  // p = 3: degenerate group of order 2 (the rho special case).
  rz_set_u64(&p, 3);
  rz_sub(&n, &p, &RZ_ONE);
  rz_set_u64(&alpha, 2);
  rz_set_u64(&beta, 1);
  rz_set_u64(&expect, 0);
  for (int s = 0; s < 3; s++) {
    check_exact(solvers[s], solver_names[s], &alpha, &beta, &p, &expect,
                "p=3 beta=1");
  }
  rz_set_u64(&beta, 2);
  rz_set_u64(&expect, 1);
  for (int s = 0; s < 3; s++) {
    check_exact(solvers[s], solver_names[s], &alpha, &beta, &p, &expect,
                "p=3 beta=2");
  }
  rz_set_u64(&alpha, 1);
  rz_set_u64(&beta, 1);
  for (int s = 0; s < 3; s++) {
    check_member(solvers[s], solver_names[s], &alpha, &beta, &p, &n,
                 "p=3 alpha=1");
  }

  rz_clear_multi(&p, &alpha, &beta, &expect, &n, NULL);
}

TEST(test_dlp_non_generator)
{
  // p=7: ord(4) = 3 (<4> = {1, 4, 2}); 2 = 4^2, so the solution set is
  // x = 2 (mod 3), i.e. x in {2, 5} within [0, 6).
  rz_t p, alpha, beta, n;
  rz_init_multi(&p, &alpha, &beta, &n, NULL);
  rz_set_u64(&p, 7);
  rz_set_u64(&alpha, 4);
  rz_set_u64(&beta, 2);
  rz_sub(&n, &p, &RZ_ONE);

  for (int s = 0; s < 3; s++) {
    // All three solvers are deterministic here: rho's restarts may
    // die (r = 0 collisions), but its baby-step giant-step fallback
    // is exhaustive within the group.
    check_member(solvers[s], solver_names[s], &alpha, &beta, &p, &n,
                 "p=7 alpha=4 beta=2");
  }

  rz_clear_multi(&p, &alpha, &beta, &n, NULL);
}

TEST(test_dlp_errors)
{
  rz_t p, alpha, beta, x;
  rz_init_multi(&p, &alpha, &beta, &x, NULL);

  // NULL pointers: every argument of every solver.
  rz_set_u64(&p, 11);
  rz_set_u64(&alpha, 2);
  rz_set_u64(&beta, 4);
  for (int s = 0; s < 3; s++) {
    check_err(solvers[s], solver_names[s], RABIN_ERR_NULL_PTR, NULL, &alpha,
              &beta, &p, "NULL x");
    check_err(solvers[s], solver_names[s], RABIN_ERR_NULL_PTR, &x, NULL, &beta,
              &p, "NULL alpha");
    check_err(solvers[s], solver_names[s], RABIN_ERR_NULL_PTR, &x, &alpha, NULL,
              &p, "NULL beta");
    check_err(solvers[s], solver_names[s], RABIN_ERR_NULL_PTR, &x, &alpha,
              &beta, NULL, "NULL p");
  }

  // Even and tiny moduli.
  rz_set_u64(&p, 8);
  for (int s = 0; s < 3; s++) {
    check_err(solvers[s], solver_names[s], RABIN_ERR_INVALID_ARG, &x, &alpha,
              &beta, &p, "p=8 even");
  }
  rz_set_u64(&p, 2);
  for (int s = 0; s < 3; s++) {
    check_err(solvers[s], solver_names[s], RABIN_ERR_INVALID_ARG, &x, &alpha,
              &beta, &p, "p=2");
  }

  // alpha == 0 (and alpha == p, i.e. alpha = 0 mod p).
  rz_set_u64(&p, 11);
  rz_set_u64(&alpha, 0);
  for (int s = 0; s < 3; s++) {
    check_err(solvers[s], solver_names[s], RABIN_ERR_INVALID_ARG, &x, &alpha,
              &beta, &p, "alpha=0");
  }
  rz_set_u64(&alpha, 11);
  for (int s = 0; s < 3; s++) {
    check_err(solvers[s], solver_names[s], RABIN_ERR_INVALID_ARG, &x, &alpha,
              &beta, &p, "alpha=p");
  }

  // beta outside <alpha>: p=7, ord(4)=3, <4> = {1, 4, 2}; 3 is not in
  // it. Also alpha=1 with beta=2.
  rz_set_u64(&p, 7);
  rz_set_u64(&alpha, 4);
  rz_set_u64(&beta, 3);
  for (int s = 0; s < 3; s++) {
    check_err(solvers[s], solver_names[s], RABIN_ERR_INVALID_ARG, &x, &alpha,
              &beta, &p, "beta not in <alpha>");
  }
  rz_set_u64(&alpha, 1);
  rz_set_u64(&beta, 2);
  for (int s = 0; s < 3; s++) {
    check_err(solvers[s], solver_names[s], RABIN_ERR_INVALID_ARG, &x, &alpha,
              &beta, &p, "alpha=1 beta=2");
  }

  rz_clear_multi(&p, &alpha, &beta, &x, NULL);
}

int main(void)
{
  rz_init_constants();

  RUN_TEST(test_dlp_known_tables);
  RUN_TEST(test_dlp_smooth_primes);
  RUN_TEST(test_dlp_random_32bit);
  RUN_TEST(test_dlp_trivial_and_degenerate);
  RUN_TEST(test_dlp_non_generator);
  RUN_TEST(test_dlp_errors);

  rz_clear_constants();
  return TEST_REPORT();
}