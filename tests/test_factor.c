/*
 * test_factor.c
 *
 * Regression tests for rz_factorize(): prime factorization WITH
 * multiplicity, domain rejection (n <= 0), the empty factorization of 1,
 * and semiprime splits that exercise the Pollard rho / p-1 branch.
 *
 * The old implementation dropped repeated factors (12 -> [2, 3]),
 * silently accepted negative inputs (returning an empty vector), and
 * could emit composite "leaves" from the rho branch; every one of those
 * is covered here.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <stdio.h>

#include "../include/rabin.h"
#include "test_util.h"

/* Build a fresh empty dynamic vector. */
static rvec_t new_vec(void)
{
  rvec_t v = {0};
  rvec_init_dynamic(&v);
  return v;
}

/* Factorize val into v; asserts success and returns nothing. */
static void factorize_u64(rvec_t* v, u64 val)
{
  rz_t n;
  rz_init(&n);
  rz_set_u64(&n, val);
  TEST_ASSERT(rz_factorize(v, &n) == RABIN_SUCCESS, "rz_factorize success");
  rz_clear(&n);
}

/* Count how many times val appears among the factors. */
static u64 count_factor(const rvec_t* v, i64 val)
{
  u64 c = 0;
  for (u64 i = 0; i < v->size; i++) {
    if (rz_is_eq_i64(&v->data[i], val)) c++;
  }
  return c;
}

/*
 * A factor list is a genuine prime factorization of n iff every factor
 * passes BPSW and the product of all factors equals n (unique
 * factorization then forces the multiplicities to be right).
 */
static bool check_factorization(const rvec_t* v, const rz_t* n)
{
  rz_t prod;
  rz_init(&prod);
  rz_set_u64(&prod, 1);

  for (u64 i = 0; i < v->size; i++) {
    if (!rz_bpsw(&v->data[i])) {
      rz_clear(&prod);
      return false;
    }
    rz_mul(&prod, &prod, &v->data[i]);
  }

  bool ok = (rz_cmp(&prod, n) == 0);
  rz_clear(&prod);
  return ok;
}

TEST(factor_multiplicity)
{
  // 12 = 2^2 * 3: the old "distinct" policy returned [2, 3]
  rvec_t v = new_vec();
  factorize_u64(&v, 12);
  TEST_ASSERT(v.size == 3, "12 has three prime factors with multiplicity");
  TEST_ASSERT(count_factor(&v, 2) == 2, "12 = 2*2*3");
  TEST_ASSERT(count_factor(&v, 3) == 1, "12 = 2*2*3");
  rvec_clear(&v);

  // 98 = 2 * 7^2
  v = new_vec();
  factorize_u64(&v, 98);
  TEST_ASSERT(v.size == 3, "98 has three prime factors with multiplicity");
  TEST_ASSERT(count_factor(&v, 2) == 1, "98 = 2*7*7");
  TEST_ASSERT(count_factor(&v, 7) == 2, "98 = 2*7*7");
  rvec_clear(&v);

  // 360 = 2^3 * 3^2 * 5
  v = new_vec();
  factorize_u64(&v, 360);
  TEST_ASSERT(v.size == 6, "360 has six prime factors with multiplicity");
  TEST_ASSERT(count_factor(&v, 2) == 3, "360 = 2*2*2*3*3*5");
  TEST_ASSERT(count_factor(&v, 3) == 2, "360 = 2*2*2*3*3*5");
  TEST_ASSERT(count_factor(&v, 5) == 1, "360 = 2*2*2*3*3*5");
  rvec_clear(&v);

  // 1024 = 2^10
  v = new_vec();
  factorize_u64(&v, 1024);
  TEST_ASSERT(v.size == 10, "1024 has ten prime factors");
  TEST_ASSERT(count_factor(&v, 2) == 10, "1024 = 2^10");
  rvec_clear(&v);
}

TEST(factor_product_and_primality)
{
  // Every case must satisfy: product of factors == n, each factor prime.
  struct {
    u64 n;
    u64 expect_size;
  } cases[] = {
      {12, 3},
      {98, 3},
      {360, 6},
      {1024, 10},
      {1000003ULL, 1},                     // prime
      {1000003ULL * 1000003ULL, 2},        // p^2, p = 1000003
      {1000003ULL * 1000033ULL, 2},        // p*q semiprime
      {2147483647ULL * 2147483647ULL, 2},  // (2^31 - 1)^2
  };

  for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
    rz_t n;
    rz_init(&n);
    rz_set_u64(&n, cases[i].n);

    rvec_t v = new_vec();
    factorize_u64(&v, cases[i].n);
    TEST_ASSERT(v.size == cases[i].expect_size, "factor count matches");
    TEST_ASSERT(check_factorization(&v, &n), "product == n, all prime");
    rvec_clear(&v);
    rz_clear(&n);
  }
}

TEST(factor_large_semiprimes)
{
  // The rho/p-1 branch must split both primes out exactly.
  rz_t p, q, n;
  rz_init_multi(&p, &q, &n, NULL);
  rz_set_u64(&p, 1000003);  // prime
  rz_set_u64(&q, 1000033);  // prime
  rz_mul(&n, &p, &q);

  rvec_t v = new_vec();
  TEST_ASSERT(rz_factorize(&v, &n) == RABIN_SUCCESS, "factorize(p*q) ok");
  TEST_ASSERT(v.size == 2, "semiprime splits into two factors");
  bool has_p = false, has_q = false;
  for (u64 i = 0; i < v.size; i++) {
    if (rz_is_eq_i64(&v.data[i], 1000003)) has_p = true;
    if (rz_is_eq_i64(&v.data[i], 1000033)) has_q = true;
  }
  TEST_ASSERT(has_p && has_q, "factors are exactly 1000003 and 1000033");
  rvec_clear(&v);
  rz_clear_multi(&p, &q, &n, NULL);

  // (2^31 - 1)^2: a perfect square, so BPSW rejects it up front and the
  // rho branch must find the Mersenne prime factor.
  rz_t m2;
  rz_init(&m2);
  rz_set_u64(&m2, 2147483647ULL);
  rz_sqr(&m2, &m2);

  v = new_vec();
  TEST_ASSERT(rz_factorize(&v, &m2) == RABIN_SUCCESS, "factorize(p^2) ok");
  TEST_ASSERT(v.size == 2, "(2^31-1)^2 splits into two factors");
  TEST_ASSERT(count_factor(&v, 2147483647) == 2, "both factors are 2^31-1");
  rvec_clear(&v);
  rz_clear(&m2);
}

TEST(factor_one_and_domain_errors)
{
  // 1 is the empty product
  rvec_t v = new_vec();
  rz_t one;
  rz_init(&one);
  rz_set_u64(&one, 1);
  TEST_ASSERT(rz_factorize(&v, &one) == RABIN_SUCCESS, "factorize(1) ok");
  TEST_ASSERT(v.size == 0, "factorize(1) appends nothing");
  rvec_clear(&v);
  rz_clear(&one);

  // n <= 0 is a domain error (the old code silently returned success
  // with an empty vector for negative inputs)
  rz_t neg12, zero;
  rz_init_multi(&neg12, &zero, NULL);
  rz_set_u64(&neg12, 12);
  neg12.is_neg = true;
  rz_set_u64(&zero, 0);

  v = new_vec();
  TEST_ASSERT(rz_factorize(&v, &neg12) == RABIN_ERR_INVALID_ARG,
              "factorize(-12) rejected");
  TEST_ASSERT(v.size == 0, "nothing appended for -12");
  rvec_clear(&v);

  v = new_vec();
  TEST_ASSERT(rz_factorize(&v, &zero) == RABIN_ERR_INVALID_ARG,
              "factorize(0) rejected");
  rvec_clear(&v);

  rz_clear_multi(&neg12, &zero, NULL);
}

TEST(factor_null_args)
{
  rz_t n;
  rz_init(&n);
  rz_set_u64(&n, 12);

  rvec_t v = new_vec();
  TEST_ASSERT(rz_factorize(NULL, &n) == RABIN_ERR_NULL_PTR, "NULL vector");
  TEST_ASSERT(rz_factorize(&v, NULL) == RABIN_ERR_NULL_PTR, "NULL number");
  rvec_clear(&v);
  rz_clear(&n);
}

int main(void)
{
  rz_init_constants();

  RUN_TEST(factor_multiplicity);
  RUN_TEST(factor_product_and_primality);
  RUN_TEST(factor_large_semiprimes);
  RUN_TEST(factor_one_and_domain_errors);
  RUN_TEST(factor_null_args);
  return TEST_REPORT();
}