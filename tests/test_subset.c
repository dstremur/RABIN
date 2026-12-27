/*
 * test_subset.c
 *
 * Test suite for the subset-sum family (rzsubset.h):
 *   - rz_subset_naive()  (Handbook of Applied Cryptography,
 *                          Algorithm 3.92)
 *   - rz_subset_mitm()   (Algorithm 3.94)
 *   - rz_subset_lll()    (Algorithm 3.105)
 *   - rz_simul_dioph()   (Algorithm 3.108)
 *
 * Coverage:
 *   1. Naive vs. an independent brute-force reference (masks in natural
 *      order, sums recomputed from scratch) over exhaustive small
 *      instances: found/not-found agreement plus exact solution checks.
 *   2. Meet-in-the-middle: reference cross-check for n <= 16, constructed
 *      solvable instances up to n = 34, definitely-unsolvable targets
 *      (s = total + 1), and the n > 64 rejection.
 *   3. LLL solver: every success verifies exactly (no false positives);
 *      unsolvable instances are always rejected; the singular-lattice
 *      case (sum a = 2s) propagates RABIN_ERR_INVALID_ARG; n = 1 edge.
 *   4. Simultaneous Diophantine approximation: constructed instances
 *      with a known delta-quality approximation; solver outputs are
 *      re-verified with an independently coded exact-integer quality
 *      check plus a long-double sanity check; error paths (NULL,
 *      delta <= 0, q_i out of range, qden <= 0, empty vectors).
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <math.h>
#include <stdio.h>

#include "../include/rabin.h"
#include "test_util.h"

// Deterministic xorshift64 for test-side mask draws (reproducible runs;
// the library's own randomness supplies the knapsack/target values).
static u64 rng_u64(void)
{
  static u64 s = 0x12345678ABCDEF0ULL;
  s ^= s << 13;
  s ^= s >> 7;
  s ^= s << 17;
  return s;
}

// Independent brute-force subset-sum reference: enumerates masks in
// natural order and recomputes each subset sum from scratch (no Gray
// code, no incremental state) — deliberately unlike the implementation.
static bool ref_subset(const rvec_t* a, const rz_t* s, u64* mask_out)
{
  u64 n = a->size;
  rz_t sum;
  rz_init(&sum);
  bool found = false;
  u64 limit = 1ULL << n;  // tests keep n <= 20 here
  for (u64 mask = 0; mask < limit; mask++) {
    rz_set_u64(&sum, 0);
    for (u64 i = 0; i < n; i++) {
      if ((mask >> i) & 1ULL) rz_add(&sum, &sum, &a->data[i]);
    }
    if (rz_cmp(&sum, s) == 0) {
      found = true;
      if (mask_out != NULL) *mask_out = mask;
      break;
    }
  }
  rz_clear(&sum);
  return found;
}

// Random knapsack: every entry drawn uniformly from [1, 2^bits - 1].
static void gen_knapsack(rvec_t* a, u64 bits)
{
  rz_t lo, hi;
  rz_init_multi(&lo, &hi, NULL);
  rz_set_u64(&lo, 1);
  rz_set_u64(&hi, (1ULL << bits) - 1);
  for (u64 i = 0; i < a->size; i++) {
    rz_gen_random_range(&a->data[i], &lo, &hi);
  }
  rz_clear_multi(&lo, &hi, NULL);
}

// Sum of the entries selected by mask (bit i set => a_i included).
static void mask_sum(rz_t* out, const rvec_t* a, u64 mask)
{
  rz_set_u64(out, 0);
  for (u64 i = 0; i < a->size; i++) {
    if ((mask >> i) & 1ULL) rz_add(out, out, &a->data[i]);
  }
}

// Verify a solver bitmask: bit i set <=> a_i included, no bits beyond
// n-1, and the selected entries sum exactly to s.
static bool check_solution(const rvec_t* a, const rz_t* s, const rz_t* x)
{
  u64 n = a->size;
  rz_t sum;
  rz_init(&sum);
  bool ok = true;
  for (u64 i = 0; i < n; i++) {
    if (rz_get_bit(x, (i64)i)) rz_add(&sum, &sum, &a->data[i]);
  }
  for (i64 i = (i64)n; i < (i64)n + 64 && ok; i++) {
    if (rz_get_bit(x, i)) ok = false;
  }
  bool cmp_ok = (rz_cmp(&sum, s) == 0);
  rz_clear(&sum);
  return ok && cmp_ok;
}

// Convert a small bignum (|v| < 2^63, single limb) to long double for
// the floating-point sanity checks below.
static long double rz_to_ld(const rz_t* v)
{
  long double mag = (v->size > 0) ? (long double)v->limbs[0] : 0.0L;
  return v->is_neg ? -mag : mag;
}

// =============================================================================
// ALGORITHM 3.92 — NAIVE
// =============================================================================

TEST(test_subset_naive_exhaustive)
{
  for (u64 n = 1; n <= 12; n++) {
    rvec_t a = {0};
    rvec_init(&a, n);
    gen_knapsack(&a, 12);

    rz_t s, x, total, zero;
    rz_init_multi(&s, &x, &total, &zero, NULL);
    rz_set_u64(&total, 0);
    for (u64 i = 0; i < n; i++) rz_add(&total, &total, &a.data[i]);

    for (int trial = 0; trial < 16; trial++) {
      rz_clear(&x);
      if (trial < 8) {
        // Constructed solvable target: random mask -> s.
        u64 mask = rng_u64() & ((1ULL << n) - 1);
        mask_sum(&s, &a, mask);
      } else {
        // Random target in [0, total]: solvable or not, the reference
        // decides; naive must agree exactly (it is exhaustive).
        rz_gen_random_range(&s, &zero, &total);
      }
      bool ref_found = ref_subset(&a, &s, NULL);
      rabin_err_t e = rz_subset_naive(&x, &a, &s);
      char detail[160];
      snprintf(detail, sizeof(detail), "naive n=%llu trial=%d (err=%d)",
               (unsigned long long)n, trial, (int)e);
      if (ref_found) {
        TEST_ASSERT(e == RABIN_SUCCESS, detail);
        if (e == RABIN_SUCCESS) TEST_ASSERT(check_solution(&a, &s, &x), detail);
      } else {
        TEST_ASSERT(e == RABIN_ERR_INVALID_ARG, detail);
      }
    }
    rvec_clear(&a);
    rz_clear_multi(&s, &x, &total, &zero, NULL);
  }

  // Hard limit: n > 63 rejected before any enumeration (u64 counter).
  rvec_t a64 = {0};
  rvec_init(&a64, 64);
  rz_t one, s, x;
  rz_init_multi(&one, &s, &x, NULL);
  rz_set_u64(&one, 1);
  for (u64 i = 0; i < 64; i++) rz_copy(&a64.data[i], &one);
  rz_set_u64(&s, 1);
  TEST_ASSERT(rz_subset_naive(&x, &a64, &s) == RABIN_ERR_INVALID_ARG,
              "naive n=64 rejected");
  rz_clear_multi(&one, &s, &x, NULL);
  rvec_clear(&a64);
}

// =============================================================================
// ALGORITHM 3.94 — MEET-IN-THE-MIDDLE
// =============================================================================

TEST(test_subset_mitm)
{
  // (a) Reference cross-check for small n (constructed and random
  //     targets alike; mitm is exhaustive, so agreement is exact).
  static const u64 sizes_small[] = {4, 8, 13, 16};
  const u64 n_small = sizeof(sizes_small) / sizeof(sizes_small[0]);
  for (u64 si = 0; si < n_small; si++) {
    u64 n = sizes_small[si];
    rvec_t a = {0};
    rvec_init(&a, n);
    gen_knapsack(&a, 12);
    rz_t s, x, total, zero;
    rz_init_multi(&s, &x, &total, &zero, NULL);
    rz_set_u64(&total, 0);
    for (u64 i = 0; i < n; i++) rz_add(&total, &total, &a.data[i]);

    for (int trial = 0; trial < 10; trial++) {
      rz_clear(&x);
      if (trial < 5) {
        u64 mask = rng_u64() & ((1ULL << n) - 1);
        mask_sum(&s, &a, mask);
      } else {
        rz_gen_random_range(&s, &zero, &total);
      }
      bool ref_found = ref_subset(&a, &s, NULL);
      rabin_err_t e = rz_subset_mitm(&x, &a, &s);
      char detail[160];
      snprintf(detail, sizeof(detail), "mitm n=%llu trial=%d (err=%d)",
               (unsigned long long)n, trial, (int)e);
      if (ref_found) {
        TEST_ASSERT(e == RABIN_SUCCESS, detail);
        if (e == RABIN_SUCCESS) TEST_ASSERT(check_solution(&a, &s, &x), detail);
      } else {
        TEST_ASSERT(e == RABIN_ERR_INVALID_ARG, detail);
      }
    }

    // Unsolvable target: s = total + 1 exceeds every subset sum.
    rz_t one;
    rz_init(&one);
    rz_set_u64(&one, 1);
    rz_add(&s, &total, &one);
    rz_clear(&x);
    TEST_ASSERT(rz_subset_mitm(&x, &a, &s) == RABIN_ERR_INVALID_ARG,
                "mitm s=total+1 rejected");
    rz_clear_multi(&one, NULL);
    rz_clear_multi(&s, &x, &total, &zero, NULL);
    rvec_clear(&a);
  }

  // (b) Larger constructed instances (table stays small: 2^17 entries).
  static const u64 sizes_big[] = {20, 27, 34};
  const u64 n_big = sizeof(sizes_big) / sizeof(sizes_big[0]);
  for (u64 bi = 0; bi < n_big; bi++) {
    u64 n = sizes_big[bi];
    rvec_t a = {0};
    rvec_init(&a, n);
    gen_knapsack(&a, 30);
    u64 mask = rng_u64() & ((1ULL << n) - 1);
    rz_t s, x;
    rz_init_multi(&s, &x, NULL);
    mask_sum(&s, &a, mask);
    rabin_err_t e = rz_subset_mitm(&x, &a, &s);
    char detail[160];
    snprintf(detail, sizeof(detail), "mitm n=%llu constructed (err=%d)",
             (unsigned long long)n, (int)e);
    TEST_ASSERT(e == RABIN_SUCCESS, detail);
    if (e == RABIN_SUCCESS) TEST_ASSERT(check_solution(&a, &s, &x), detail);
    rz_clear_multi(&s, &x, NULL);
    rvec_clear(&a);
  }

  // (c) Hard limit: n > 64 rejected (u64 half-masks).
  rvec_t a65 = {0};
  rvec_init(&a65, 65);
  rz_t one, s, x;
  rz_init_multi(&one, &s, &x, NULL);
  rz_set_u64(&one, 1);
  for (u64 i = 0; i < 65; i++) rz_copy(&a65.data[i], &one);
  rz_set_u64(&s, 1);
  TEST_ASSERT(rz_subset_mitm(&x, &a65, &s) == RABIN_ERR_INVALID_ARG,
              "mitm n=65 rejected");
  rz_clear_multi(&one, &s, &x, NULL);
  rvec_clear(&a65);
}

// =============================================================================
// ALGORITHM 3.105 — LLL
// =============================================================================

TEST(test_subset_lll)
{
  // (a) Constructed solvable instances: successes must verify exactly;
  //     failures are acceptable (the algorithm is not guaranteed) but
  //     only as RABIN_ERR_INVALID_ARG. With density ~ n/36 < 0.9408 the
  //     solver should find at least one solution across the trials.
  int succ = 0;
  for (int trial = 0; trial < 24; trial++) {
    u64 n = 8 + (u64)(trial % 13);  // n in 8..20
    rvec_t a = {0};
    rvec_init(&a, n);
    gen_knapsack(&a, 36);
    u64 mask = rng_u64() & ((1ULL << n) - 1);
    rz_t s, x;
    rz_init_multi(&s, &x, NULL);
    mask_sum(&s, &a, mask);
    rabin_err_t e = rz_subset_lll(&x, &a, &s);
    char detail[160];
    snprintf(detail, sizeof(detail), "lll n=%llu trial=%d (err=%d)",
             (unsigned long long)n, trial, (int)e);
    TEST_ASSERT(e == RABIN_SUCCESS || e == RABIN_ERR_INVALID_ARG, detail);
    if (e == RABIN_SUCCESS) {
      TEST_ASSERT(check_solution(&a, &s, &x), detail);
      succ++;
    }
    rz_clear_multi(&s, &x, NULL);
    rvec_clear(&a);
  }
  TEST_ASSERT(succ >= 1, "lll found at least one solution in 24 trials");

  // (b) Unsolvable instances (s = total + 1): always rejected — the
  //     exact verification prevents false positives.
  for (int trial = 0; trial < 6; trial++) {
    u64 n = 6 + (u64)(trial % 8);
    rvec_t a = {0};
    rvec_init(&a, n);
    gen_knapsack(&a, 30);
    rz_t total, s, x, one;
    rz_init_multi(&total, &s, &x, &one, NULL);
    rz_set_u64(&total, 0);
    for (u64 i = 0; i < n; i++) rz_add(&total, &total, &a.data[i]);
    rz_set_u64(&one, 1);
    rz_add(&s, &total, &one);
    rabin_err_t e = rz_subset_lll(&x, &a, &s);
    TEST_ASSERT(e == RABIN_ERR_INVALID_ARG, "lll s=total+1 rejected");
    rz_clear_multi(&total, &s, &x, &one, NULL);
    rvec_clear(&a);
  }

  // (c) Singular lattice: sum(a) = 2s makes the basis dependent;
  //     rmat_lll's RABIN_ERR_INVALID_ARG propagates even though a
  //     solution exists (documented edge).
  {
    rvec_t a = {0};
    rvec_init(&a, 3);
    rz_t v1, v2, v3, s, x;
    rz_init_multi(&v1, &v2, &v3, &s, &x, NULL);
    rz_set_u64(&v1, 1);
    rz_set_u64(&v2, 2);
    rz_set_u64(&v3, 3);  // sum = 6 = 2*3, and s = 3 = a_3 is a solution
    rz_copy(&a.data[0], &v1);
    rz_copy(&a.data[1], &v2);
    rz_copy(&a.data[2], &v3);
    rz_set_u64(&s, 3);
    rabin_err_t e = rz_subset_lll(&x, &a, &s);
    TEST_ASSERT(e == RABIN_ERR_INVALID_ARG, "lll singular lattice rejected");
    rz_clear_multi(&v1, &v2, &v3, &s, &x, NULL);
    rvec_clear(&a);
  }

  // (d) n = 1 edge: a = {7}, s = 7 -> solution bit 0; s = 8 unsolvable.
  {
    rvec_t a = {0};
    rvec_init(&a, 1);
    rz_t v, s, x;
    rz_init_multi(&v, &s, &x, NULL);
    rz_set_u64(&v, 7);
    rz_copy(&a.data[0], &v);
    rz_set_u64(&s, 7);
    rabin_err_t e = rz_subset_lll(&x, &a, &s);
    char detail[128];
    snprintf(detail, sizeof(detail), "lll n=1 (err=%d)", (int)e);
    TEST_ASSERT(e == RABIN_SUCCESS || e == RABIN_ERR_INVALID_ARG, detail);
    if (e == RABIN_SUCCESS) TEST_ASSERT(check_solution(&a, &s, &x), detail);
    rz_set_u64(&s, 8);  // total + 1: unsolvable
    rz_clear(&x);
    e = rz_subset_lll(&x, &a, &s);
    TEST_ASSERT(e == RABIN_ERR_INVALID_ARG, "lll n=1 unsolvable rejected");
    rz_clear_multi(&v, &s, &x, NULL);
    rvec_clear(&a);
  }
}

// =============================================================================
// ALGORITHM 3.108 — SIMULTANEOUS DIOPHANTINE APPROXIMATION
// =============================================================================

// Independent exact-integer re-verification of the delta-quality bound,
// coded separately from the implementation: with delta = a/b
// (sign-normalized), 0 < pden < qden, and dd_i = |q_i*pden - p_i*qden|,
// the bound |q_i/q - p_i/p| <= q^{-delta} holds for all i iff
// dd_i^b * q^a <= (q*pden)^b for all i.
static bool ref_dioph_quality(const rvec_t* q, const rz_t* qden,
                              const rq_t* delta, const rvec_t* p,
                              const rz_t* pden)
{
  if (p->size != q->size) return false;
  rz_t zero, a, b, aa, bb;
  rz_init_multi(&zero, &a, &b, &aa, &bb, NULL);
  bool ok = false;
  if (rz_is_zero(&delta->den)) goto done;
  if (rz_cmp(&delta->den, &zero) < 0) {
    rz_sub(&a, &zero, &delta->num);
    rz_sub(&b, &zero, &delta->den);
  } else {
    rz_copy(&a, &delta->num);
    rz_copy(&b, &delta->den);
  }
  if (rz_cmp(&a, &zero) <= 0) goto done;  // delta <= 0
  // Definition 3.106: 0 < p < q.
  if (rz_cmp(pden, &zero) <= 0 || rz_cmp(pden, qden) >= 0) goto done;
  rz_copy(&aa, &a);
  rz_copy(&bb, &b);

  rz_t qp, rhs, lhs, dd, u1, u2, t;
  rz_init_multi(&qp, &rhs, &lhs, &dd, &u1, &u2, &t, NULL);
  rz_mul(&qp, qden, pden);
  rz_pow(&rhs, &qp, &bb);
  rz_pow(&t, qden, &aa);  // q^a, same for every i
  ok = true;
  for (u64 i = 0; i < q->size && ok; i++) {
    rz_mul(&u1, &q->data[i], pden);
    rz_mul(&u2, &p->data[i], qden);
    if (rz_cmp_abs(&u1, &u2) >= 0) {
      rz_sub(&dd, &u1, &u2);
    } else {
      rz_sub(&dd, &u2, &u1);
    }
    rz_pow(&lhs, &dd, &bb);  // dd^b
    rz_mul(&lhs, &lhs, &t);  // * q^a
    if (rz_cmp(&lhs, &rhs) > 0) ok = false;
  }
  rz_clear_multi(&qp, &rhs, &lhs, &dd, &u1, &u2, &t, NULL);
done:
  rz_clear_multi(&zero, &a, &b, &aa, &bb, NULL);
  return ok;
}

// Random inputs: q in [2^(bits-1), 2^bits), q_i in [0, q).
static void gen_dioph_inputs(rvec_t* q, rz_t* qden, u64 bits)
{
  rz_t lo, hi;
  rz_init_multi(&lo, &hi, NULL);
  rz_set_u64(&lo, 1);
  rz_set_u64(&hi, (1ULL << bits) - 1);
  rz_gen_random_range(qden, &lo, &hi);
  rz_set_u64(&lo, 0);
  rz_sub(&hi, qden, &lo);  // hi = q - 1
  for (u64 i = 0; i < q->size; i++) {
    rz_gen_random_range(&q->data[i], &lo, &hi);
  }
  rz_clear_multi(&lo, &hi, NULL);
}

// Constructed instance: p_c = floor(q/2), p_c_i = round(q_i*p_c/q).
// Quality <= 1/(2*p_c) ~ 1/q <= q^{-delta} for any delta <= 1 and
// q >= 4, so the instance provably admits a delta-quality approximation.
static void gen_constructed_approx(const rvec_t* q, const rz_t* qden,
                                   rvec_t* pc, rz_t* pcden)
{
  rz_t u, d, two;
  rz_init_multi(&u, &d, &two, NULL);
  rz_set_u64(&two, 2);
  rz_div_euclid(pcden, qden, &two);  // p_c = floor(q/2)
  rz_mul_i64(&d, qden, 2);           // 2q
  for (u64 i = 0; i < q->size; i++) {
    rz_mul(&u, &q->data[i], pcden);       // q_i * p_c
    rz_mul_i64(&u, &u, 2);                // 2 q_i p_c
    rz_add(&u, &u, qden);                 // + q
    rz_div_euclid(&pc->data[i], &u, &d);  // round(q_i p_c / q)
  }
  rz_clear_multi(&u, &d, &two, NULL);
}

TEST(test_simul_dioph_constructed)
{
  // Cycled quality exponents, all <= 1 so the construction proves
  // solvability: 1/2, 1/3, 2/3, 3/4.
  static const int deltas[][2] = {{1, 2}, {1, 3}, {2, 3}, {3, 4}};
  int succ = 0;
  for (int trial = 0; trial < 16; trial++) {
    u64 n = 3 + (u64)(trial % 6);      // n in 3..8
    u64 bits = 24 + (u64)(trial % 8);  // q ~ 2^24..2^31
    rvec_t q = {0}, pc = {0}, p = {0};
    rvec_init(&q, n);
    rvec_init(&pc, n);
    rz_t qden, pcden, pden;
    rz_init_multi(&qden, &pcden, &pden, NULL);
    rq_t delta;
    rq_init(&delta);

    gen_dioph_inputs(&q, &qden, bits);
    rz_set_i64(&delta.num, deltas[trial % 4][0]);
    rz_set_i64(&delta.den, deltas[trial % 4][1]);
    rq_normalize(&delta);
    gen_constructed_approx(&q, &qden, &pc, &pcden);

    // Sanity: the constructed approximation must pass the independent
    // quality check (validates the test machinery itself).
    char detail[192];
    snprintf(detail, sizeof(detail),
             "dioph trial=%d (n=%llu bits=%llu delta=%d/%d)", trial,
             (unsigned long long)n, (unsigned long long)bits,
             deltas[trial % 4][0], deltas[trial % 4][1]);
    TEST_ASSERT(ref_dioph_quality(&q, &qden, &delta, &pc, &pcden),
                "constructed approximation passes quality check");

    rabin_err_t e = rz_simul_dioph(&p, &pden, &q, &qden, &delta);
    TEST_ASSERT(e == RABIN_SUCCESS || e == RABIN_ERR_INVALID_ARG, detail);
    if (e == RABIN_SUCCESS) {
      // Exact-integer re-verification of the solver output.
      TEST_ASSERT(ref_dioph_quality(&q, &qden, &delta, &p, &pden),
                  "solver output passes independent quality check");
      // Long-double sanity: |q_i/q - p_i/p| <= q^{-delta} evaluated in
      // floating point (all values are < 2^32 here, so the products are
      // exact; the 1e-12 slack only absorbs ulp-level rounding).
      for (u64 i = 0; i < n; i++) {
        long double lhs = fabsl(rz_to_ld(&q.data[i]) / rz_to_ld(&qden) -
                                rz_to_ld(&p.data[i]) / rz_to_ld(&pden));
        long double rhs =
            powl(rz_to_ld(&qden), -(long double)deltas[trial % 4][0] /
                                      (long double)deltas[trial % 4][1]);
        TEST_ASSERT(lhs <= rhs * (1.0L + 1e-12L),
                    "floating-point quality sanity");
      }
      succ++;
    }
    rvec_clear(&q);
    rvec_clear(&pc);
    rvec_clear(&p);
    rz_clear_multi(&qden, &pcden, &pden, NULL);
    rq_clear(&delta);
  }
  TEST_ASSERT(succ >= 1, "dioph found at least one approximation");
}

// =============================================================================
// ERROR PATHS
// =============================================================================

TEST(test_subset_errors)
{
  // A valid 2-element knapsack {1, 2} and target 2.
  rvec_t a = {0};
  rvec_init(&a, 2);
  rz_t v1, v2, s, x, neg;
  rz_init_multi(&v1, &v2, &s, &x, &neg, NULL);
  rz_set_u64(&v1, 1);
  rz_set_u64(&v2, 2);
  rz_copy(&a.data[0], &v1);
  rz_copy(&a.data[1], &v2);
  rz_set_u64(&s, 2);

  // NULL pointers on all three subset-sum solvers.
  TEST_ASSERT(rz_subset_naive(NULL, &a, &s) == RABIN_ERR_NULL_PTR,
              "naive NULL x");
  TEST_ASSERT(rz_subset_naive(&x, NULL, &s) == RABIN_ERR_NULL_PTR,
              "naive NULL a");
  TEST_ASSERT(rz_subset_naive(&x, &a, NULL) == RABIN_ERR_NULL_PTR,
              "naive NULL s");
  TEST_ASSERT(rz_subset_mitm(NULL, &a, &s) == RABIN_ERR_NULL_PTR,
              "mitm NULL x");
  TEST_ASSERT(rz_subset_mitm(&x, NULL, &s) == RABIN_ERR_NULL_PTR,
              "mitm NULL a");
  TEST_ASSERT(rz_subset_mitm(&x, &a, NULL) == RABIN_ERR_NULL_PTR,
              "mitm NULL s");
  TEST_ASSERT(rz_subset_lll(NULL, &a, &s) == RABIN_ERR_NULL_PTR, "lll NULL x");
  TEST_ASSERT(rz_subset_lll(&x, NULL, &s) == RABIN_ERR_NULL_PTR, "lll NULL a");
  TEST_ASSERT(rz_subset_lll(&x, &a, NULL) == RABIN_ERR_NULL_PTR, "lll NULL s");

  // Invalid knapsack entries: zero and negative (all three solvers).
  rz_set_u64(&a.data[1], 0);
  TEST_ASSERT(rz_subset_naive(&x, &a, &s) == RABIN_ERR_INVALID_ARG,
              "zero entry rejected");
  TEST_ASSERT(rz_subset_mitm(&x, &a, &s) == RABIN_ERR_INVALID_ARG,
              "zero entry rejected (mitm)");
  TEST_ASSERT(rz_subset_lll(&x, &a, &s) == RABIN_ERR_INVALID_ARG,
              "zero entry rejected (lll)");
  rz_set_i64(&a.data[1], -5);
  TEST_ASSERT(rz_subset_naive(&x, &a, &s) == RABIN_ERR_INVALID_ARG,
              "negative entry rejected");
  TEST_ASSERT(rz_subset_mitm(&x, &a, &s) == RABIN_ERR_INVALID_ARG,
              "negative entry rejected (mitm)");
  TEST_ASSERT(rz_subset_lll(&x, &a, &s) == RABIN_ERR_INVALID_ARG,
              "negative entry rejected (lll)");
  rz_copy(&a.data[1], &v2);  // restore {1, 2}

  // Negative target.
  rz_set_i64(&neg, -1);
  TEST_ASSERT(rz_subset_naive(&x, &a, &neg) == RABIN_ERR_INVALID_ARG,
              "negative s rejected");
  TEST_ASSERT(rz_subset_mitm(&x, &a, &neg) == RABIN_ERR_INVALID_ARG,
              "negative s rejected (mitm)");
  TEST_ASSERT(rz_subset_lll(&x, &a, &neg) == RABIN_ERR_INVALID_ARG,
              "negative s rejected (lll)");

  // Empty knapsack.
  rvec_t a0 = {0};
  rvec_init(&a0, 0);
  TEST_ASSERT(rz_subset_naive(&x, &a0, &s) == RABIN_ERR_INVALID_ARG,
              "empty a rejected");
  TEST_ASSERT(rz_subset_mitm(&x, &a0, &s) == RABIN_ERR_INVALID_ARG,
              "empty a rejected (mitm)");
  TEST_ASSERT(rz_subset_lll(&x, &a0, &s) == RABIN_ERR_INVALID_ARG,
              "empty a rejected (lll)");
  rvec_clear(&a0);

  // s = 0 is solved by the empty subset (x = 0) for the exhaustive
  // solvers.
  rz_set_u64(&s, 0);
  rz_clear(&x);
  TEST_ASSERT(rz_subset_naive(&x, &a, &s) == RABIN_SUCCESS && rz_is_zero(&x),
              "naive s=0 empty subset");
  rz_clear(&x);
  TEST_ASSERT(rz_subset_mitm(&x, &a, &s) == RABIN_SUCCESS && rz_is_zero(&x),
              "mitm s=0 empty subset");

  // ---- rz_simul_dioph error paths ----
  rvec_t p = {0};
  rvec_t q = {0};
  rvec_init(&q, 2);
  rz_set_u64(&q.data[0], 1);
  rz_set_u64(&q.data[1], 2);
  rz_t qden, pden;
  rq_t delta;
  rz_init_multi(&qden, &pden, NULL);
  rq_init(&delta);
  rz_set_i64(&delta.num, 1);
  rz_set_i64(&delta.den, 2);
  rq_normalize(&delta);
  rz_set_u64(&qden, 3);

  TEST_ASSERT(
      rz_simul_dioph(NULL, &pden, &q, &qden, &delta) == RABIN_ERR_NULL_PTR,
      "dioph NULL p");
  TEST_ASSERT(rz_simul_dioph(&p, NULL, &q, &qden, &delta) == RABIN_ERR_NULL_PTR,
              "dioph NULL pden");
  TEST_ASSERT(
      rz_simul_dioph(&p, &pden, NULL, &qden, &delta) == RABIN_ERR_NULL_PTR,
      "dioph NULL q");
  TEST_ASSERT(rz_simul_dioph(&p, &pden, &q, NULL, &delta) == RABIN_ERR_NULL_PTR,
              "dioph NULL qden");
  TEST_ASSERT(rz_simul_dioph(&p, &pden, &q, &qden, NULL) == RABIN_ERR_NULL_PTR,
              "dioph NULL delta");

  // qden <= 0.
  rz_set_u64(&qden, 0);
  TEST_ASSERT(
      rz_simul_dioph(&p, &pden, &q, &qden, &delta) == RABIN_ERR_INVALID_ARG,
      "dioph qden=0 rejected");
  rz_set_i64(&qden, -3);
  TEST_ASSERT(
      rz_simul_dioph(&p, &pden, &q, &qden, &delta) == RABIN_ERR_INVALID_ARG,
      "dioph qden<0 rejected");
  rz_set_u64(&qden, 3);

  // q_i outside [0, q).
  rz_set_u64(&q.data[1], 3);
  TEST_ASSERT(
      rz_simul_dioph(&p, &pden, &q, &qden, &delta) == RABIN_ERR_INVALID_ARG,
      "dioph q_i=qden rejected");
  rz_set_i64(&q.data[1], -1);
  TEST_ASSERT(
      rz_simul_dioph(&p, &pden, &q, &qden, &delta) == RABIN_ERR_INVALID_ARG,
      "dioph q_i<0 rejected");
  rz_set_u64(&q.data[1], 2);  // restore

  // delta <= 0 and delta with zero denominator.
  rz_set_i64(&delta.num, 0);
  TEST_ASSERT(
      rz_simul_dioph(&p, &pden, &q, &qden, &delta) == RABIN_ERR_INVALID_ARG,
      "dioph delta=0 rejected");
  rz_set_i64(&delta.num, -1);
  TEST_ASSERT(
      rz_simul_dioph(&p, &pden, &q, &qden, &delta) == RABIN_ERR_INVALID_ARG,
      "dioph delta<0 rejected");
  rz_set_i64(&delta.num, 1);
  rz_set_i64(&delta.den, 0);  // zero denominator
  TEST_ASSERT(
      rz_simul_dioph(&p, &pden, &q, &qden, &delta) == RABIN_ERR_INVALID_ARG,
      "dioph delta den=0 rejected");
  rz_set_i64(&delta.den, 2);  // restore 1/2

  // Empty input vector.
  rvec_t q0 = {0};
  rvec_init(&q0, 0);
  TEST_ASSERT(
      rz_simul_dioph(&p, &pden, &q0, &qden, &delta) == RABIN_ERR_INVALID_ARG,
      "dioph empty q rejected");
  rvec_clear(&q0);

  rvec_clear(&q);
  rvec_clear(&p);
  rz_clear_multi(&qden, &pden, &v1, &v2, &s, &x, &neg, NULL);
  rq_clear(&delta);
  rvec_clear(&a);
}

int main(void)
{
  rz_init_constants();

  RUN_TEST(test_subset_naive_exhaustive);
  RUN_TEST(test_subset_mitm);
  RUN_TEST(test_subset_lll);
  RUN_TEST(test_simul_dioph_constructed);
  RUN_TEST(test_subset_errors);

  rz_clear_constants();
  return TEST_REPORT();
}