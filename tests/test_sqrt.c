/*
 * test_sqrt.c
 *
 * Test suite for the fast square-root paths:
 *   - rz_sqrt_mod_p_fast()  (Handbook of Applied Cryptography,
 *                            Algorithms 3.36 / 3.37)
 *   - rz_sqrt_mod_crt()     (Algorithm 3.44)
 *
 * Coverage:
 *   1. Deterministic cases for every p mod 8 class (3.36 path, 3.37
 *      d=1 and d=p-1 subcases, Tonelli-Shanks fallback) with hand
 *      checked roots.
 *   2. Randomized primes (64/128/256 bits) cross-checked against
 *      rz_tonelli_shanks().
 *   3. CRT combination: deterministic n=35 case plus randomized
 *      n=p*q, verifying both root pairs square to a and are distinct.
 *   4. Error paths: nonresidues, invalid moduli, n != p*q, p == q,
 *      a == 0, NULL pointers.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <stdio.h>

#include "../include/rabin.h"
#include "test_util.h"

// Verify r^2 == a (mod p) and neg_r^2 == a (mod p), both canonical.
static int roots_ok(const rz_t* r, const rz_t* neg_r, const rz_t* a,
                    const rz_t* p)
{
  rz_t check;
  rz_init(&check);

  rz_sqr(&check, r);
  rz_mod(&check, &check, p);
  int ok1 = rz_cmp(&check, a) == 0;

  rz_sqr(&check, neg_r);
  rz_mod(&check, &check, p);
  int ok2 = rz_cmp(&check, a) == 0;

  // Both roots must be in [0, p) and distinct (p odd, a nonzero).
  int ok3 = rz_cmp(r, p) < 0 && rz_cmp(neg_r, p) < 0 && rz_cmp(r, neg_r) != 0;

  rz_clear(&check);
  return ok1 && ok2 && ok3;
}

static void test_sqrt_mod_p_fast_deterministic(void)
{
  // (p, a, expected-r): roots verified by squaring, not hardcoded.
  struct {
    const char* p;
    const char* a;
    const char* note;
  } cases[] = {
      {"3", "1", "p=3 (mod 8): 3.36 path"},
      {"7", "2", "p=7 (mod 8): 3.36 path"},
      {"11", "3", "p=3 (mod 4): 3.36 path"},
      {"5", "4", "p=5 (mod 8), d=p-1: 3.37 path"},
      {"13", "10", "p=5 (mod 8), d=p-1: 3.37 path"},
      {"29", "1", "p=5 (mod 8), d=1: 3.37 path"},
      {"17", "4", "p=1 (mod 4): Tonelli-Shanks fallback"},
      {"41", "9", "p=1 (mod 4): Tonelli-Shanks fallback"},
  };

  for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
    rz_t p, a, r, neg_r;
    rz_init_multi(&p, &a, &r, &neg_r, NULL);
    rz_init_val(&p, cases[i].p);
    rz_init_val(&a, cases[i].a);

    rabin_err_t err = rz_sqrt_mod_p_fast(&r, &neg_r, &p, &a);
    TEST_ASSERT(err == RABIN_SUCCESS, cases[i].note);
    if (err == RABIN_SUCCESS) {
      TEST_ASSERT(roots_ok(&r, &neg_r, &a, &p), cases[i].note);
    }
    rz_clear_multi(&p, &a, &r, &neg_r, NULL);
  }
}

static void test_sqrt_mod_p_fast_random(void)
{
  // Track which p mod 8 classes the random loop exercised (reported,
  // not asserted — the deterministic cases above guarantee coverage).
  u64 seen[8] = {0};

  for (int i = 0; i < 30; i++) {
    rz_t p, x, a, r, neg_r, ts;
    rz_init_multi(&p, &x, &a, &r, &neg_r, &ts, NULL);

    // Mix sizes; all are >= 64 bits so every mod 8 class occurs.
    u64 bits = (u64)(64 + 64 * (i % 3));  // 64, 128, 192
    rz_gen_prime(&p, bits);

    rz_gen_random_range(&x, &RZ_ONE, &p);
    rz_sqr(&a, &x);
    rz_mod(&a, &a, &p);

    // Bucket p mod 8 via the low three bits.
    u64 m8 = (u64)rz_get_bit(&p, 0) | ((u64)rz_get_bit(&p, 1) << 1) |
             ((u64)rz_get_bit(&p, 2) << 2);
    seen[m8]++;

    rabin_err_t err = rz_sqrt_mod_p_fast(&r, &neg_r, &p, &a);
    TEST_ASSERT(err == RABIN_SUCCESS, "random sqrt_mod_p_fast succeeds");
    if (err != RABIN_SUCCESS) {
      rz_clear_multi(&p, &x, &a, &r, &neg_r, &ts, NULL);
      continue;
    }
    TEST_ASSERT(roots_ok(&r, &neg_r, &a, &p), "random roots square to a");

    // Cross-check against Tonelli-Shanks: its root must be +/- r.
    err = rz_tonelli_shanks(&ts, &a, &p);
    TEST_ASSERT(err == RABIN_SUCCESS, "tonelli_shanks cross-check");
    if (err == RABIN_SUCCESS) {
      TEST_ASSERT(rz_cmp(&ts, &r) == 0 || rz_cmp(&ts, &neg_r) == 0,
                  "tonelli root equals +/- fast root");
    }
    rz_clear_multi(&p, &x, &a, &r, &neg_r, &ts, NULL);
  }

  printf("p mod 8 coverage: 1:%llu 3:%llu 5:%llu 7:%llu\n",
         (unsigned long long)seen[1], (unsigned long long)seen[3],
         (unsigned long long)seen[5], (unsigned long long)seen[7]);
}

static void test_sqrt_mod_p_fast_errors(void)
{
  rz_t p, a, r, neg_r;
  rz_init_multi(&p, &a, &r, &neg_r, NULL);

  // Nonresidue: 3 is not a QR mod 7 (QRs are 1, 2, 4).
  rz_init_val(&p, "7");
  rz_init_val(&a, "3");
  TEST_ASSERT(rz_sqrt_mod_p_fast(&r, &neg_r, &p, &a) == RABIN_ERR_INVALID_ARG,
              "nonresidue rejected");

  // Even modulus rejected.
  rz_init_val(&p, "8");
  rz_init_val(&a, "1");
  TEST_ASSERT(rz_sqrt_mod_p_fast(&r, &neg_r, &p, &a) == RABIN_ERR_INVALID_ARG,
              "even modulus rejected");

  // p < 3 rejected.
  rz_init_val(&p, "2");
  TEST_ASSERT(rz_sqrt_mod_p_fast(&r, &neg_r, &p, &a) == RABIN_ERR_INVALID_ARG,
              "p=2 rejected");
  rz_init_val(&p, "1");
  TEST_ASSERT(rz_sqrt_mod_p_fast(&r, &neg_r, &p, &a) == RABIN_ERR_INVALID_ARG,
              "p=1 rejected");

  // a == 0 yields the double root 0 (matches rz_tonelli_shanks).
  rz_init_val(&p, "13");
  rz_init_val(&a, "0");
  TEST_ASSERT(rz_sqrt_mod_p_fast(&r, &neg_r, &p, &a) == RABIN_SUCCESS,
              "a=0 succeeds");
  TEST_ASSERT(rz_is_zero(&r) && rz_is_zero(&neg_r), "a=0 roots are zero");

  // NULL pointers rejected.
  rz_init_val(&p, "13");
  rz_init_val(&a, "10");
  TEST_ASSERT(rz_sqrt_mod_p_fast(NULL, &neg_r, &p, &a) == RABIN_ERR_NULL_PTR,
              "NULL r rejected");
  TEST_ASSERT(rz_sqrt_mod_p_fast(&r, NULL, &p, &a) == RABIN_ERR_NULL_PTR,
              "NULL neg_r rejected");
  TEST_ASSERT(rz_sqrt_mod_p_fast(&r, &neg_r, NULL, &a) == RABIN_ERR_NULL_PTR,
              "NULL p rejected");
  TEST_ASSERT(rz_sqrt_mod_p_fast(&r, &neg_r, &p, NULL) == RABIN_ERR_NULL_PTR,
              "NULL a rejected");

  rz_clear_multi(&p, &a, &r, &neg_r, NULL);
}

static void test_sqrt_mod_crt_deterministic(void)
{
  // n = 35 = 5 * 7, a = 2^2 = 4.
  rz_t n, p, q, a, x, y;
  rz_init_multi(&n, &p, &q, &a, &x, &y, NULL);
  rz_init_val(&p, "5");
  rz_init_val(&q, "7");
  rz_init_val(&a, "4");
  rz_mul(&n, &p, &q);

  rabin_err_t err = rz_sqrt_mod_crt(&x, &y, &a, &n, &p, &q);
  TEST_ASSERT(err == RABIN_SUCCESS, "crt sqrt n=35 succeeds");
  if (err == RABIN_SUCCESS) {
    rz_t check;
    rz_init(&check);
    rz_sqr(&check, &x);
    rz_mod(&check, &check, &n);
    TEST_ASSERT(rz_cmp(&check, &a) == 0, "x^2 == a mod 35");
    rz_sqr(&check, &y);
    rz_mod(&check, &check, &n);
    TEST_ASSERT(rz_cmp(&check, &a) == 0, "y^2 == a mod 35");
    // The four roots are +/-x, +/-y and must be pairwise distinct.
    rz_t nx, ny;
    rz_init_multi(&nx, &ny, NULL);
    rz_neg(&nx, &x);
    rz_mod_pos(&nx, &nx, &n);
    rz_neg(&ny, &y);
    rz_mod_pos(&ny, &ny, &n);
    TEST_ASSERT(rz_cmp(&x, &y) != 0 && rz_cmp(&x, &ny) != 0 &&
                    rz_cmp(&nx, &ny) != 0 && rz_cmp(&nx, &y) != 0 &&
                    rz_cmp(&nx, &x) != 0 && rz_cmp(&ny, &y) != 0,
                "four roots distinct");
    rz_clear_multi(&check, &nx, &ny, NULL);
  }
  rz_clear_multi(&n, &p, &q, &a, &x, &y, NULL);
}

static void test_sqrt_mod_crt_random(void)
{
  for (int i = 0; i < 20; i++) {
    rz_t p, q, n, x0, a, x, y, g;
    rz_init_multi(&p, &q, &n, &x0, &a, &x, &y, &g, NULL);

    rz_gen_prime(&p, 64 + 32 * (i % 2));
    rz_gen_prime(&q, 64 + 32 * ((i + 1) % 2));
    // Guarantee distinct primes (the CRT machinery needs gcd(p,q) = 1).
    while (rz_cmp(&p, &q) == 0) {
      rz_gen_prime(&q, 64 + 32 * ((i + 1) % 2));
    }
    rz_mul(&n, &p, &q);

    // Random x in [1, n) coprime to n (redraw on the negligible
    // chance it shares a factor with n).
    do {
      rz_gen_random_range(&x0, &RZ_ONE, &n);
      rz_gcd(&g, &x0, &n);
    } while (!rz_is_eq_i64(&g, 1));

    rz_sqr(&a, &x0);
    rz_mod(&a, &a, &n);

    rabin_err_t err = rz_sqrt_mod_crt(&x, &y, &a, &n, &p, &q);
    TEST_ASSERT(err == RABIN_SUCCESS, "random crt sqrt succeeds");
    if (err != RABIN_SUCCESS) {
      rz_clear_multi(&p, &q, &n, &x0, &a, &x, &y, &g, NULL);
      continue;
    }

    rz_t check;
    rz_init(&check);
    rz_sqr(&check, &x);
    rz_mod(&check, &check, &n);
    TEST_ASSERT(rz_cmp(&check, &a) == 0, "random x^2 == a mod n");
    rz_sqr(&check, &y);
    rz_mod(&check, &check, &n);
    TEST_ASSERT(rz_cmp(&check, &a) == 0, "random y^2 == a mod n");
    TEST_ASSERT(rz_cmp(&x, &y) != 0, "random x != y");
    rz_clear(&check);
    rz_clear_multi(&p, &q, &n, &x0, &a, &x, &y, &g, NULL);
  }
}

static void test_sqrt_mod_crt_errors(void)
{
  rz_t n, p, q, a, x, y;
  rz_init_multi(&n, &p, &q, &a, &x, &y, NULL);

  // n != p*q rejected.
  rz_init_val(&p, "5");
  rz_init_val(&q, "7");
  rz_init_val(&n, "36");
  rz_init_val(&a, "4");
  TEST_ASSERT(rz_sqrt_mod_crt(&x, &y, &a, &n, &p, &q) == RABIN_ERR_INVALID_ARG,
              "n != p*q rejected");

  // p == q rejected (gcd != 1).
  rz_init_val(&p, "5");
  rz_init_val(&q, "5");
  rz_init_val(&n, "25");
  TEST_ASSERT(rz_sqrt_mod_crt(&x, &y, &a, &n, &p, &q) == RABIN_ERR_INVALID_ARG,
              "p == q rejected");

  // Nonresidue mod p rejected (3 is not a QR mod 5).
  rz_init_val(&p, "5");
  rz_init_val(&q, "7");
  rz_init_val(&n, "35");
  rz_init_val(&a, "3");
  TEST_ASSERT(rz_sqrt_mod_crt(&x, &y, &a, &n, &p, &q) == RABIN_ERR_INVALID_ARG,
              "nonresidue mod p rejected");

  // a == 0 yields x == y == 0.
  rz_init_val(&a, "0");
  TEST_ASSERT(rz_sqrt_mod_crt(&x, &y, &a, &n, &p, &q) == RABIN_SUCCESS,
              "a=0 crt succeeds");
  TEST_ASSERT(rz_is_zero(&x) && rz_is_zero(&y), "a=0 crt roots are zero");

  // NULL pointers rejected.
  rz_init_val(&a, "4");
  TEST_ASSERT(rz_sqrt_mod_crt(NULL, &y, &a, &n, &p, &q) == RABIN_ERR_NULL_PTR,
              "NULL x rejected");
  TEST_ASSERT(rz_sqrt_mod_crt(&x, NULL, &a, &n, &p, &q) == RABIN_ERR_NULL_PTR,
              "NULL y rejected");
  TEST_ASSERT(rz_sqrt_mod_crt(&x, &y, NULL, &n, &p, &q) == RABIN_ERR_NULL_PTR,
              "NULL a rejected");
  TEST_ASSERT(rz_sqrt_mod_crt(&x, &y, &a, NULL, &p, &q) == RABIN_ERR_NULL_PTR,
              "NULL n rejected");
  TEST_ASSERT(rz_sqrt_mod_crt(&x, &y, &a, &n, NULL, &q) == RABIN_ERR_NULL_PTR,
              "NULL p rejected");
  TEST_ASSERT(rz_sqrt_mod_crt(&x, &y, &a, &n, &p, NULL) == RABIN_ERR_NULL_PTR,
              "NULL q rejected");

  rz_clear_multi(&n, &p, &q, &a, &x, &y, NULL);
}

int main(void)
{
  rz_init_constants();

  RUN_TEST(test_sqrt_mod_p_fast_deterministic);
  RUN_TEST(test_sqrt_mod_p_fast_random);
  RUN_TEST(test_sqrt_mod_p_fast_errors);
  RUN_TEST(test_sqrt_mod_crt_deterministic);
  RUN_TEST(test_sqrt_mod_crt_random);
  RUN_TEST(test_sqrt_mod_crt_errors);

  rz_clear_constants();
  return TEST_REPORT();
}
