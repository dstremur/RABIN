/*
 * test_qs.c
 *
 * Test suite for rz_quadratic_sieve() (HAC algorithm 3.21).
 *
 *   1. qs_small: deterministic small odd composites — certificate
 *      (1 < f < n, f | n, f*(n/f) == n) plus cross-check that the
 *      factorization of f refines the rz_factorize() factorization of n
 *   2. qs_even: even n returns f = 2 immediately (trial-division
 *      pre-step, incl. n = 2^64)
 *   3. qs_medium: semiprimes p*q with p, q ~ 2^31..2^32 — f must be
 *      exactly p or q (n has only those two non-trivial divisors)
 *   4. qs_large: one ~2^79-bit semiprime — certificate (~0.25 s)
 *   5. qs_random: deterministic random-ish semiprimes (primes found by
 *      scanning from fixed bases) — certificate + refinement check
 *   6. qs_errors: NULL args, n <= 3, negative n, primes (PRIME), odd
 *      prime powers (INVALID_ARG)
 *   7. qs_determinism: same input twice -> same factor
 *
 * No GMP dependency; pure library checks.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include "../include/rabin.h"
#include "test_util.h"

// Certificate: 1 < f < n, f | n exactly, and f * (n/f) == n.
static bool qs_certificate(const rz_t* f, const rz_t* n)
{
  rz_t one = {0}, cof = {0}, prod = {0};
  rz_init_multi(&one, &cof, &prod, NULL);
  rz_set_u64(&one, 1);

  bool ok = rz_cmp(f, &one) > 0 && rz_cmp(f, n) < 0;
  if (ok) ok = (rz_div_exact(&cof, n, f) == RABIN_SUCCESS);
  if (ok) {
    rz_mul(&prod, f, &cof);
    ok = (rz_cmp(&prod, n) == 0);
  }

  rz_clear_multi(&one, &cof, &prod, NULL);
  return ok;
}

// The prime factorization of `child` (with multiplicity) must be a
// sub-multiset of the prime factorization of `parent` (rz_factorize).
static bool qs_refines(const rz_t* child, const rz_t* parent)
{
  rvec_t vc = {0}, vp = {0};
  rvec_init_dynamic(&vc);
  rvec_init_dynamic(&vp);

  bool ok = rz_factorize(&vc, child) == RABIN_SUCCESS &&
            rz_factorize(&vp, parent) == RABIN_SUCCESS;
  if (ok) {
    for (u64 i = 0; i < vc.size && ok; i++) {
      bool found = false;
      for (u64 j = 0; j < vp.size; j++) {
        if (rz_cmp(&vc.data[i], &vp.data[j]) == 0) {
          rz_set_u64(&vp.data[j], 0);  // consume this occurrence
          found = true;
          break;
        }
      }
      ok = found;
    }
  }

  rvec_clear(&vc);
  rvec_clear(&vp);
  return ok;
}

// Run the sieve on the decimal string n; assert success + certificate.
static void qs_run_ok(const char* ns, bool check_refines)
{
  rz_t n = {0}, f = {0};
  rz_init_multi(&n, &f, NULL);
  rz_init_val(&n, ns);

  rabin_err_t e = rz_quadratic_sieve(&f, &n);
  if (e != RABIN_SUCCESS) {
    fprintf(stderr, "[qs] sieve failed on n=%s: err=%d\n", ns, (int)e);
    TEST_ASSERT(false, "rz_quadratic_sieve success");
  } else {
    TEST_ASSERT(qs_certificate(&f, &n), "factor certificate 1<f<n, f|n");
    if (check_refines) {
      TEST_ASSERT(qs_refines(&f, &n), "factor refines rz_factorize(n)");
    }
  }

  rz_clear_multi(&n, &f, NULL);
}

// Find a prime in [2^bits, 2^bits + scan_cap) by odd scanning.
static bool qs_find_prime(rz_t* out, u64 bits, u64 scan_cap)
{
  rz_t c = {0};
  rz_init(&c);
  rz_set_u64(&c, 1);
  rz_lshift(&c, &c, (int)(bits - 1));  // high bit set => exactly `bits` bits
  rz_set_u64(out, 0);
  rz_add(out, &c, out);  // start at 2^(bits-1) (even; scanning odd only)

  for (u64 step = 1; step < scan_cap; step += 2) {
    rz_t cand = {0};
    rz_init(&cand);
    rz_set_u64(&cand, step);
    rz_add(out, &c, &cand);
    if (rz_is_prime_mr_deterministic(out)) {
      rz_clear(&cand);
      rz_clear(&c);
      return true;
    }
    rz_clear(&cand);
  }
  rz_clear(&c);
  return false;
}

TEST(qs_small)
{
  // Small odd composites, incl. the perfect square 225 = 15^2 (composite,
  // not a prime power — valid sieve input) and 1024 = 2^10 (even path)
  static const char* cases[] = {"15",  "21",  "35",  "77",  "91",  "115",
                                "143", "209", "323", "667", "225", "1024"};
  for (u64 i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
    qs_run_ok(cases[i], true);
  }
}

TEST(qs_even)
{
  static const char* cases[] = {"4", "6", "100", "4294967296",
                                "18446744073709551616"};
  for (u64 i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
    rz_t n = {0}, f = {0}, two = {0};
    rz_init_multi(&n, &f, &two, NULL);
    rz_init_val(&n, cases[i]);
    rz_set_u64(&two, 2);
    TEST_ASSERT(rz_quadratic_sieve(&f, &n) == RABIN_SUCCESS, "even n succeeds");
    TEST_ASSERT(rz_cmp(&f, &two) == 0, "even n yields f = 2");
    rz_clear_multi(&n, &f, &two, NULL);
  }
}

TEST(qs_medium)
{
  // p*q with p, q ~ 2^31..2^32: the only non-trivial divisors are p and
  // q, so f must equal one of them exactly
  static const char* ps[] = {"2147483647", "1000000007", "2147483629"};
  static const char* qs[] = {"4294967291", "3037000493", "2147483647"};

  for (u64 i = 0; i < 3; i++) {
    rz_t p = {0}, q = {0}, n = {0}, f = {0};
    rz_init_multi(&p, &q, &n, &f, NULL);
    rz_init_val(&p, ps[i]);
    rz_init_val(&q, qs[i]);

    TEST_ASSERT(rz_is_prime_mr_deterministic(&p), "p is prime (self-check)");
    TEST_ASSERT(rz_is_prime_mr_deterministic(&q), "q is prime (self-check)");
    rz_mul(&n, &p, &q);

    TEST_ASSERT(rz_quadratic_sieve(&f, &n) == RABIN_SUCCESS,
                "medium semiprime succeeds");
    bool exact = (rz_cmp(&f, &p) == 0 || rz_cmp(&f, &q) == 0);
    TEST_ASSERT(exact, "f equals p or q exactly");
    TEST_ASSERT(qs_certificate(&f, &n), "medium certificate");

    rz_clear_multi(&p, &q, &n, &f, NULL);
  }
}

TEST(qs_large)
{
  // ~2^79-bit semiprime (primes verified at runtime); ~0.25 s
  rz_t p = {0}, q = {0}, n = {0}, f = {0};
  rz_init_multi(&p, &q, &n, &f, NULL);
  rz_init_val(&p, "549755813933");
  rz_init_val(&q, "549770814053");
  TEST_ASSERT(rz_is_prime_mr_deterministic(&p), "large p prime");
  TEST_ASSERT(rz_is_prime_mr_deterministic(&q), "large q prime");
  rz_mul(&n, &p, &q);

  TEST_ASSERT(rz_quadratic_sieve(&f, &n) == RABIN_SUCCESS,
              "large semiprime succeeds");
  bool exact = (rz_cmp(&f, &p) == 0 || rz_cmp(&f, &q) == 0);
  TEST_ASSERT(exact, "large f equals p or q exactly");

  rz_clear_multi(&p, &q, &n, &f, NULL);
}

TEST(qs_random)
{
  // Deterministic "random" semiprimes: primes scanned from two disjoint
  // bit ranges, n = p*q. Sizes ~2^48..2^72 keep the suite fast.
  static const u64 bits_a[] = {20, 24, 32};
  static const u64 bits_b[] = {28, 32, 40};

  for (u64 i = 0; i < 3; i++) {
    rz_t p = {0}, q = {0}, n = {0}, f = {0};
    rz_init_multi(&p, &q, &n, &f, NULL);

    TEST_ASSERT(qs_find_prime(&p, bits_a[i], 100000), "prime p found");
    TEST_ASSERT(qs_find_prime(&q, bits_b[i], 100000), "prime q found");
    rz_mul(&n, &p, &q);

    TEST_ASSERT(rz_quadratic_sieve(&f, &n) == RABIN_SUCCESS,
                "random-ish semiprime succeeds");
    TEST_ASSERT(qs_certificate(&f, &n), "random certificate");
    if (bits_a[i] + bits_b[i] <= 64) {
      // refinement cross-check only where rz_factorize stays fast
      TEST_ASSERT(qs_refines(&f, &n), "random factor refines rz_factorize(n)");
    }

    rz_clear_multi(&p, &q, &n, &f, NULL);
  }
}

TEST(qs_errors)
{
  rz_t n = {0}, f = {0};
  rz_init_multi(&n, &f, NULL);

  // NULL arguments
  rz_init_val(&n, "15");
  TEST_ASSERT(rz_quadratic_sieve(NULL, &n) == RABIN_ERR_NULL_PTR,
              "NULL f rejected");
  TEST_ASSERT(rz_quadratic_sieve(&f, NULL) == RABIN_ERR_NULL_PTR,
              "NULL n rejected");

  // n <= 3 and negative n: no non-trivial factor exists
  static const char* bad[] = {"0", "1", "2", "3", "-15"};
  for (u64 i = 0; i < 5; i++) {
    rz_init_val(&n, bad[i]);
    TEST_ASSERT(rz_quadratic_sieve(&f, &n) == RABIN_ERR_INVALID_ARG,
                "n <= 3 or negative rejected");
  }

  // Primes -> RABIN_ERR_PRIME
  static const char* primes[] = {"1009", "2305843009213693951", "1000003"};
  for (u64 i = 0; i < 3; i++) {
    rz_init_val(&n, primes[i]);
    TEST_ASSERT(rz_is_prime_mr_deterministic(&n), "prime self-check");
    TEST_ASSERT(rz_quadratic_sieve(&f, &n) == RABIN_ERR_PRIME,
                "prime n rejected with RABIN_ERR_PRIME");
  }

  // Odd prime powers -> RABIN_ERR_INVALID_ARG (handbook INPUT domain)
  static const char* pps[] = {"9", "27", "49", "125", "1594323", "1018081"};
  for (u64 i = 0; i < 6; i++) {
    rz_init_val(&n, pps[i]);
    rz_t pp = {0};
    rz_init(&pp);
    TEST_ASSERT(rz_is_prime_power(&pp, &n), "prime-power self-check");
    rz_clear(&pp);
    TEST_ASSERT(rz_quadratic_sieve(&f, &n) == RABIN_ERR_INVALID_ARG,
                "odd prime power rejected");
  }

  rz_clear_multi(&n, &f, NULL);
}

TEST(qs_determinism)
{
  // The x-scan order is fixed, so the same input must yield the same
  // factor on repeated runs
  rz_t n = {0}, f1 = {0}, f2 = {0};
  rz_init_multi(&n, &f1, &f2, NULL);
  rz_init_val(&n, "91");

  TEST_ASSERT(rz_quadratic_sieve(&f1, &n) == RABIN_SUCCESS, "run 1 ok");
  TEST_ASSERT(rz_quadratic_sieve(&f2, &n) == RABIN_SUCCESS, "run 2 ok");
  TEST_ASSERT(rz_cmp(&f1, &f2) == 0, "same factor on repeated runs");

  rz_clear_multi(&n, &f1, &f2, NULL);
}

int main(void)
{
  rz_init_constants();

  RUN_TEST(qs_small);
  RUN_TEST(qs_even);
  RUN_TEST(qs_medium);
  RUN_TEST(qs_large);
  RUN_TEST(qs_random);
  RUN_TEST(qs_errors);
  RUN_TEST(qs_determinism);

  rz_clear_constants();
  return TEST_REPORT();
}