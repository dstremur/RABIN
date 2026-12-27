/*
 * rzsubset.c
 *
 * Subset-sum solvers and simultaneous Diophantine approximation:
 *   - rz_subset_naive()  (Handbook of Applied Cryptography,
 *                          Algorithm 3.92)
 *   - rz_subset_mitm()   (Algorithm 3.94)
 *   - rz_subset_lll()    (Algorithm 3.105)
 *   - rz_simul_dioph()   (Algorithm 3.108)
 *
 * The subset-sum solvers return the solution as a bitmask: bit i of the
 * result (bit 0 the least significant) is set iff a_i belongs to the
 * subset. All exhaustive solvers verify their answer before returning.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#include <stdlib.h>
#include <string.h>

#include "../../include/rabin.h"

// =============================================================================
// INTERNAL HELPERS
// =============================================================================

/* Shared input validation for the subset-sum solvers: the knapsack set
 * must be non-empty with strictly positive entries (Definition 3.90),
 * and the target must be non-negative (s = 0 is solved by the empty
 * subset, which the x_i in {0,1} formulation admits). */
static rabin_err_t subset_validate(const rvec_t* a, const rz_t* s, u64* n_out)
{
  u64 n = a->size;
  if (n == 0) return RABIN_ERR_INVALID_ARG;

  rz_t zero;
  rz_init(&zero);
  rabin_err_t err = RABIN_SUCCESS;
  for (u64 i = 0; i < n; i++) {
    if (rz_cmp(&a->data[i], &zero) <= 0) {
      err = RABIN_ERR_INVALID_ARG;
      break;
    }
  }
  if (err == RABIN_SUCCESS && rz_cmp(s, &zero) < 0) err = RABIN_ERR_INVALID_ARG;

  rz_clear(&zero);
  if (err == RABIN_SUCCESS) *n_out = n;
  return err;
}

/* floor(sqrt(v)) for v < 2^64, digit-by-digit (no bignum needed: the
 * handbook's m = ceil(sqrt(n)/2) is tiny). */
static u64 subset_isqrt_u64(u64 v)
{
  u64 x = 0;
  u64 bit = 1ULL << 62;
  while (bit > v) bit >>= 2;
  while (bit != 0) {
    if (v >= x + bit) {
      v -= x + bit;
      x = (x >> 1) + bit;
    } else {
      x >>= 1;
    }
    bit >>= 2;
  }
  return x;
}

/* m = ceil(sqrt(n)/2) = (floor(sqrt(n-1)) + 2) / 2 for n >= 1. */
static u64 subset_lattice_m(u64 n) { return (subset_isqrt_u64(n - 1) + 2) / 2; }

/* floor(n^(1/k)) for n >= 0 and k >= 1, via a power-of-two starting
 * guess, Newton descent, and an exact final adjustment. Only reached
 * with k <= bitlen(n) (the caller short-circuits larger k to 1). */
static rabin_err_t subset_iroot(rz_t* r, const rz_t* n, u64 k)
{
  rabin_err_t err = RABIN_SUCCESS;
  rz_t x, xk, t1, t2, y, one, kk, km1;
  rz_init_multi(&x, &xk, &t1, &t2, &y, &one, &kk, &km1, NULL);
  TRY(rz_set_u64(&one, 1));
  TRY(rz_set_u64(&kk, k));

  if (rz_is_zero(n)) {
    TRY(rz_set_u64(r, 0));
    goto cleanup;
  }
  if (k == 1) {
    TRY(rz_copy(r, n));
    goto cleanup;
  }
  TRY(rz_set_u64(&km1, k - 1));  // k >= 2 from here on

  // Starting guess: the smallest power of two x with x^k > n, so
  // x < 2 * n^(1/k).
  TRY(rz_set_u64(&x, 1));
  for (;;) {
    TRY(rz_pow(&xk, &x, &kk));
    if (rz_cmp(&xk, n) > 0) break;
    TRY(rz_mul_i64(&t1, &x, 2));
    TRY(rz_copy(&x, &t1));
  }

  // Newton descent: y = ((k-1)x + floor(n / x^(k-1))) / k while y < x.
  // All quantities are non-negative, so truncating division is floor.
  for (;;) {
    TRY(rz_pow(&xk, &x, &km1));  // x^(k-1) >= 1
    TRY(rz_div(&t1, n, &xk));
    TRY(rz_mul(&t2, &x, &km1));
    TRY(rz_add(&t2, &t2, &t1));
    TRY(rz_div(&y, &t2, &kk));
    if (rz_cmp(&y, &x) >= 0) break;
    TRY(rz_copy(&x, &y));
  }

  // Exact adjustment: x is within a hair of floor(n^(1/k)).
  for (;;) {  // while ((x+1)^k <= n) x++
    TRY(rz_add(&t1, &x, &one));
    TRY(rz_pow(&xk, &t1, &kk));
    if (rz_cmp(&xk, n) > 0) break;
    TRY(rz_copy(&x, &t1));
  }
  for (;;) {  // while ((x-1)^k >= n) x--   (x >= 1 since n >= 1)
    if (rz_is_zero(&x)) break;  // defensive; unreachable
    TRY(rz_sub(&t1, &x, &one));
    TRY(rz_pow(&xk, &t1, &kk));
    if (rz_cmp(&xk, n) < 0) break;
    TRY(rz_copy(&x, &t1));
  }
  TRY(rz_copy(r, &x));

cleanup:
  rz_clear_multi(&x, &xk, &t1, &t2, &y, &one, &kk, &km1, NULL);
  return err;
}

// =============================================================================
// ALGORITHM 3.92 — NAIVE EXHAUSTIVE ENUMERATION
// =============================================================================

rabin_err_t rz_subset_naive(rz_t* x, const rvec_t* a, const rz_t* s)
{
  if (x == NULL || a == NULL || s == NULL) return RABIN_ERR_NULL_PTR;

  u64 n = 0;
  rabin_err_t verr = subset_validate(a, s, &n);
  if (verr != RABIN_SUCCESS) return verr;
  // The Gray-code step counter is a u64: 2^n candidates must fit.
  if (n > 63) return RABIN_ERR_INVALID_ARG;

  rabin_err_t err = RABIN_SUCCESS;
  rz_t sum, res, chk;
  if (rz_init_multi(&sum, &res, &chk, NULL) != RABIN_SUCCESS)
    return RABIN_ERR_OUT_OF_MEMORY;

  // Visit every x in {0,1}^n exactly once, in Gray-code order: step k
  // flips bit ctz(k) of the running mask g, and the sum changes by
  // +/- a_j accordingly.
  u64 g = 0;
  u64 limit = 1ULL << n;
  bool found = false;
  for (u64 k = 0; k < limit; k++) {
    if (k > 0) {
      int j = __builtin_ctzll(k);
      g ^= (1ULL << j);
      if ((g >> j) & 1ULL) {
        TRY(rz_add(&sum, &sum, &a->data[j]));
      } else {
        TRY(rz_sub(&sum, &sum, &a->data[j]));
      }
    }
    if (rz_cmp(&sum, s) == 0) {
      found = true;
      break;
    }
  }

  if (found) {
    for (u64 i = 0; i < n; i++) {
      if ((g >> i) & 1ULL) TRY(rz_set_bit(&res, (int)i));
    }
    // Defensive verification: recompute the subset sum from the bitmask.
    TRY(rz_set_u64(&chk, 0));
    for (u64 i = 0; i < n; i++) {
      if (rz_get_bit(&res, (i64)i)) TRY(rz_add(&chk, &chk, &a->data[i]));
    }
    if (rz_cmp(&chk, s) != 0) {
      err = RABIN_ERR_INVALID_ARG;  // internal inconsistency; unreachable
      goto cleanup;
    }
    TRY(rz_copy(x, &res));
  } else {
    // Exhaustive enumeration: no solution exists.
    err = RABIN_ERR_INVALID_ARG;
  }

cleanup:
  rz_clear_multi(&sum, &res, &chk, NULL);
  return err;
}

// =============================================================================
// ALGORITHM 3.94 — MEET-IN-THE-MIDDLE
// =============================================================================

/* Table entry for the meet-in-the-middle method: a first-half partial
 * sum together with the bitmask that produced it. */
typedef struct {
  rz_t sum;
  u64 mask;
} subset_mitm_entry_t;

static int subset_mitm_cmp(const void* pa, const void* pb)
{
  const subset_mitm_entry_t* ea = (const subset_mitm_entry_t*)pa;
  const subset_mitm_entry_t* eb = (const subset_mitm_entry_t*)pb;
  int c = rz_cmp(&ea->sum, &eb->sum);
  return (c > 0) - (c < 0);
}

rabin_err_t rz_subset_mitm(rz_t* x, const rvec_t* a, const rz_t* s)
{
  if (x == NULL || a == NULL || s == NULL) return RABIN_ERR_NULL_PTR;

  u64 n = 0;
  rabin_err_t verr = subset_validate(a, s, &n);
  if (verr != RABIN_SUCCESS) return verr;
  // Half-masks live in u64 (the 2^(n/2) table makes larger n academic).
  if (n > 64) return RABIN_ERR_INVALID_ARG;

  u64 t = n / 2;  // first-half size
  u64 r = n - t;  // second-half size (r >= t)
  u64 count = 1ULL << t;

  rabin_err_t err = RABIN_SUCCESS;
  rz_t sum1, sum2, target, res, chk;
  if (rz_init_multi(&sum1, &sum2, &target, &res, &chk, NULL) != RABIN_SUCCESS)
    return RABIN_ERR_OUT_OF_MEMORY;

  subset_mitm_entry_t* table = malloc(count * sizeof(*table));
  if (table == NULL) {
    rz_clear_multi(&sum1, &sum2, &target, &res, &chk, NULL);
    return RABIN_ERR_OUT_OF_MEMORY;
  }
  // Zeroed rz_t is the empty state produced by rz_init().
  memset(table, 0, count * sizeof(*table));

  // Enumerate all 2^t first-half subsets (Gray-code order), storing
  // (sum, mask) pairs; the running sum updates by one bignum op per step.
  u64 g1 = 0;
  for (u64 k = 0; k < count; k++) {
    if (k > 0) {
      int j = __builtin_ctzll(k);
      g1 ^= (1ULL << j);
      if ((g1 >> j) & 1ULL) {
        TRY(rz_add(&sum1, &sum1, &a->data[j]));
      } else {
        TRY(rz_sub(&sum1, &sum1, &a->data[j]));
      }
    }
    TRY(rz_copy(&table[k].sum, &sum1));
    table[k].mask = g1;
  }
  qsort(table, count, sizeof(*table), subset_mitm_cmp);

  // Enumerate the second half; binary-search s - sum2 in the table.
  u64 g2 = 0;
  u64 limit2 = 1ULL << r;
  bool found = false;
  u64 hit_mask = 0;
  for (u64 k = 0; k < limit2 && !found; k++) {
    if (k > 0) {
      int j = __builtin_ctzll(k);
      g2 ^= (1ULL << j);
      u64 idx = t + j;  // element index in a
      if ((g2 >> j) & 1ULL) {
        TRY(rz_add(&sum2, &sum2, &a->data[idx]));
      } else {
        TRY(rz_sub(&sum2, &sum2, &a->data[idx]));
      }
    }
    TRY(rz_sub(&target, s, &sum2));
    i64 lo = 0, hi = (i64)count - 1;
    while (lo <= hi) {
      i64 mid = lo + (hi - lo) / 2;
      int c = rz_cmp(&table[mid].sum, &target);
      if (c == 0) {
        hit_mask = table[mid].mask;
        found = true;
        break;
      }
      if (c < 0) {
        lo = mid + 1;
      } else {
        hi = mid - 1;
      }
    }
  }

  if (!found) {
    // Exhaustive over both halves: no solution exists.
    err = RABIN_ERR_INVALID_ARG;
    goto cleanup;
  }

  // Assemble the full bitmask: first half from the table hit, second
  // half from the running Gray code.
  for (u64 i = 0; i < t; i++) {
    if ((hit_mask >> i) & 1ULL) TRY(rz_set_bit(&res, (int)i));
  }
  for (u64 j = 0; j < r; j++) {
    if ((g2 >> j) & 1ULL) TRY(rz_set_bit(&res, (int)(t + j)));
  }
  // Defensive verification: recompute the subset sum from the bitmask.
  TRY(rz_set_u64(&chk, 0));
  for (u64 i = 0; i < n; i++) {
    bool inc = (i < t) ? ((hit_mask >> i) & 1ULL) : ((g2 >> (i - t)) & 1ULL);
    if (inc) TRY(rz_add(&chk, &chk, &a->data[i]));
  }
  if (rz_cmp(&chk, s) != 0) {
    err = RABIN_ERR_INVALID_ARG;  // internal inconsistency; unreachable
    goto cleanup;
  }
  TRY(rz_copy(x, &res));

cleanup:
  for (u64 i = 0; i < count; i++) rz_clear(&table[i].sum);
  free(table);
  rz_clear_multi(&sum1, &sum2, &target, &res, &chk, NULL);
  return err;
}

// =============================================================================
// ALGORITHM 3.105 — SUBSET SUM VIA LLL
// =============================================================================

rabin_err_t rz_subset_lll(rz_t* x, const rvec_t* a, const rz_t* s)
{
  if (x == NULL || a == NULL || s == NULL) return RABIN_ERR_NULL_PTR;

  u64 n = 0;
  rabin_err_t verr = subset_validate(a, s, &n);
  if (verr != RABIN_SUCCESS) return verr;

  rabin_err_t err = RABIN_SUCCESS;
  u64 m = subset_lattice_m(n);  // m = ceil(sqrt(n)/2)
  rmat_t B = {0}, H = {0};
  rz_t two, one, tv, minus_one, sum, res;
  if (rz_init_multi(&two, &one, &tv, &minus_one, &sum, &res, NULL) !=
      RABIN_SUCCESS)
    return RABIN_ERR_OUT_OF_MEMORY;
  i64 m2 = (i64)(2 * m);  // 2m <= 2^33 fits in i64

  // Integer-scaled lattice (handbook rows multiplied by 2). Columns are
  // the basis vectors (rmat_lll convention): column j < n carries 2 at
  // row j and 2*m*a_j at row n; column n carries 1 at rows 0..n-1 and
  // 2*m*s at row n. The lattice is singular exactly when sum(a) = 2s,
  // in which case rmat_lll reports RABIN_ERR_INVALID_ARG.
  TRY(rmat_init(&B, n + 1, n + 1));
  TRY(rz_set_u64(&two, 2));
  TRY(rz_set_u64(&one, 1));
  TRY(rz_set_i64(&minus_one, -1));
  for (u64 j = 0; j < n; j++) {
    TRY(rmat_set(&B, &two, j, j));
    TRY(rz_mul_i64(&tv, &a->data[j], m2));
    TRY(rmat_set(&B, &tv, n, j));
    TRY(rmat_set(&B, &one, j, n));
  }
  TRY(rz_mul_i64(&tv, s, m2));
  TRY(rmat_set(&B, &tv, n, n));

  TRY(rmat_lll(&B, n + 1, 0.99, &H));

  // Scan the reduced columns for the target shape: last coordinate 0
  // and all other entries +/-1 (handbook step 4.1).
  bool found = false;
  for (u64 col = 0; col <= n && !found; col++) {
    if (!rz_is_zero(RMAT_GET(&B, n, col))) continue;
    bool shape_ok = true;
    for (u64 i = 0; i < n; i++) {
      rz_t* v = RMAT_GET(&B, i, col);
      if (rz_cmp(v, &one) != 0 && rz_cmp(v, &minus_one) != 0) {
        shape_ok = false;
        break;
      }
    }
    if (!shape_ok) continue;

    // Both sign conventions of step 4.1, in scaled form:
    //   x_i = (v_i + 1)/2   (convention 0: v_i = 2y_i)
    //   x_i = (1 - v_i)/2   (convention 1: v_i = -2y_i)
    for (int conv = 0; conv < 2 && !found; conv++) {
      TRY(rz_set_u64(&sum, 0));
      TRY(rz_set_u64(&res, 0));
      for (u64 i = 0; i < n; i++) {
        rz_t* v = RMAT_GET(&B, i, col);
        bool inc =
            (conv == 0) ? (rz_cmp(v, &one) == 0) : (rz_cmp(v, &minus_one) == 0);
        if (inc) {
          TRY(rz_add(&sum, &sum, &a->data[i]));
          TRY(rz_set_bit(&res, (int)i));
        }
      }
      if (rz_cmp(&sum, s) == 0) {
        TRY(rz_copy(x, &res));
        found = true;
      }
    }
  }
  if (!found) {
    // Either no solution exists, or the reduction missed the short
    // vector (the algorithm is not guaranteed; density < 0.9408 helps).
    err = RABIN_ERR_INVALID_ARG;
  }

cleanup:
  rmat_clear(&B);
  rmat_clear(&H);
  rz_clear_multi(&two, &one, &tv, &minus_one, &sum, &res, NULL);
  return err;
}

// =============================================================================
// ALGORITHM 3.108 — SIMULTANEOUS DIOPHANTINE APPROXIMATION
// =============================================================================

rabin_err_t rz_simul_dioph(rvec_t* p, rz_t* pden, const rvec_t* q,
                           const rz_t* qden, const rq_t* delta)
{
  if (p == NULL || pden == NULL || q == NULL || qden == NULL || delta == NULL)
    return RABIN_ERR_NULL_PTR;

  u64 n = q->size;
  if (n == 0) return RABIN_ERR_INVALID_ARG;

  rabin_err_t err = RABIN_SUCCESS;
  rz_t zero, a, b, aa, bb, umax, N, lambda, lq, lden, tv, t1, t2, pval, qp, rhs,
      lhs, dd, u1, u2;
  if (rz_init_multi(&zero, &a, &b, &aa, &bb, &umax, &N, &lambda, &lq, &lden,
                    &tv, &t1, &t2, &pval, &qp, &rhs, &lhs, &dd, &u1, &u2,
                    NULL) != RABIN_SUCCESS)
    return RABIN_ERR_OUT_OF_MEMORY;
  rvec_t lcol = {0}, pis = {0};
  rmat_t B = {0}, H = {0};
  u64 a_u, b_u;

  // Domain checks: q > 0 and 0 <= q_i < q for all i.
  if (rz_cmp(qden, &zero) <= 0) {
    err = RABIN_ERR_INVALID_ARG;
    goto cleanup;
  }
  for (u64 i = 0; i < n; i++) {
    if (rz_cmp(&q->data[i], &zero) < 0 || rz_cmp(&q->data[i], qden) >= 0) {
      err = RABIN_ERR_INVALID_ARG;
      goto cleanup;
    }
  }

  // delta = a/b sign-normalized (b > 0); require delta > 0 and a, b in
  // u64 range (the lattice scaling arithmetic is integer-based).
  if (rz_is_zero(&delta->den)) {
    err = RABIN_ERR_INVALID_ARG;
    goto cleanup;
  }
  if (rz_cmp(&delta->den, &zero) < 0) {
    TRY(rz_sub(&a, &zero, &delta->num));
    TRY(rz_sub(&b, &zero, &delta->den));
  } else {
    TRY(rz_copy(&a, &delta->num));
    TRY(rz_copy(&b, &delta->den));
  }
  if (rz_cmp(&a, &zero) <= 0) {  // delta <= 0
    err = RABIN_ERR_INVALID_ARG;
    goto cleanup;
  }
  TRY(rz_set_u64(&umax, UINT64_MAX));
  if (rz_cmp(&a, &umax) > 0 || rz_cmp(&b, &umax) > 0) {
    err = RABIN_ERR_INVALID_ARG;
    goto cleanup;
  }
  // a, b <= UINT64_MAX and canonical => single limb.
  a_u = rz_is_zero(&a) ? 0 : a.limbs[0];
  b_u = rz_is_zero(&b) ? 0 : b.limbs[0];

  // lambda = floor(q^(a/b)): the integer b-th root of N = q^a. N is
  // also reused as q^a in the exact quality check below. When
  // bitlen(N) <= b we have 1 <= N^(1/b) < 2, so the floor is 1.
  TRY(rz_set_u64(&aa, a_u));
  TRY(rz_pow(&N, qden, &aa));
  u64 bl = (u64)rz_bit_length(&N);
  if (bl <= b_u) {
    TRY(rz_set_u64(&lambda, 1));
  } else {
    TRY(subset_iroot(&lambda, &N, b_u));
  }

  // Lattice generated by the handbook rows (columns of B):
  //   col j < n: lambda*q at row j, zero elsewhere (handbook row j)
  //   col n:     -lambda*q_j at row j < n, 1 at row n (handbook row
  //              n+1); the zero block stays zero by initialization.
  TRY(rmat_init(&B, n + 1, n + 1));
  TRY(rz_mul(&lq, &lambda, qden));
  for (u64 j = 0; j < n; j++) {
    TRY(rmat_set(&B, &lq, j, j));
    TRY(rz_mul(&tv, &lambda, &q->data[j]));
    TRY(rz_sub(&tv, &zero, &tv));  // -lambda*q_j
    TRY(rmat_set(&B, &tv, j, n));
  }
  TRY(rz_set_u64(&tv, 1));
  TRY(rmat_set(&B, &tv, n, n));
  TRY(rmat_lll(&B, n + 1, 0.99, &H));

  // Scan the reduced basis: for each column with v_n != 0, sign-normalize
  // (p_i/p is invariant), require 0 < p < q (Definition 3.106), compute
  // p_i = round((v_i/lambda + p*q_i)/q) in exact integer arithmetic, and
  // accept when |q_i p - p_i q|^b * q^a <= (q p)^b for all i.
  TRY(rz_set_u64(&bb, b_u));
  TRY(rvec_init(&lcol, n + 1));
  TRY(rvec_init(&pis, n));

  bool found = false;
  for (u64 col = 0; col <= n && !found; col++) {
    for (u64 i = 0; i <= n; i++) {
      TRY(rz_copy(&lcol.data[i], RMAT_GET(&B, i, col)));
    }
    if (rz_is_zero(&lcol.data[n])) continue;  // v_n = 0: p would be 0
    if (rz_cmp(&lcol.data[n], &zero) < 0) {
      for (u64 i = 0; i <= n; i++) {
        TRY(rz_sub(&tv, &zero, &lcol.data[i]));
        TRY(rz_copy(&lcol.data[i], &tv));
      }
    }
    TRY(rz_copy(&pval, &lcol.data[n]));
    if (rz_cmp(&pval, qden) >= 0) continue;  // Definition 3.106: p < q

    // p_i = round((v_i + lambda*p*q_i) / (lambda*q)):
    // floor((2u + d)/(2d)) with u = v_i + lambda*p*q_i, d = 2*lambda*q.
    // (For lattice vectors this division is exact: p_i equals the
    // integer combination coefficient of row i.)
    TRY(rz_mul_i64(&lden, &lq, 2));  // d = 2*lambda*q
    for (u64 i = 0; i < n; i++) {
      TRY(rz_mul(&t1, &lambda, &pval));              // lambda*p
      TRY(rz_mul(&t1, &t1, &q->data[i]));            // lambda*p*q_i
      TRY(rz_add(&t2, &lcol.data[i], &t1));          // u = v_i + lambda*p*q_i
      TRY(rz_mul_i64(&t1, &t2, 2));                  // 2u
      TRY(rz_add(&t1, &t1, &lden));                  // 2u + d
      TRY(rz_div_euclid(&pis.data[i], &t1, &lden));  // round-to-nearest
    }

    // Quality check: rhs = (q*p)^b, lhs_i = |q_i p - p_i q|^b * q^a.
    TRY(rz_mul(&qp, qden, &pval));
    TRY(rz_pow(&rhs, &qp, &bb));
    bool ok = true;
    for (u64 i = 0; i < n; i++) {
      TRY(rz_mul(&u1, &q->data[i], &pval));  // q_i * p
      TRY(rz_mul(&u2, &pis.data[i], qden));  // p_i * q
      if (rz_cmp_abs(&u1, &u2) >= 0) {
        TRY(rz_sub(&dd, &u1, &u2));
      } else {
        TRY(rz_sub(&dd, &u2, &u1));
      }
      TRY(rz_pow(&lhs, &dd, &bb));  // |q_i p - p_i q|^b
      TRY(rz_mul(&lhs, &lhs, &N));  // * q^a
      if (rz_cmp(&lhs, &rhs) > 0) {
        ok = false;
        break;
      }
    }
    if (!ok) continue;

    // Accept: commit the outputs.
    rvec_clear(p);
    TRY(rvec_init(p, n));
    for (u64 i = 0; i < n; i++) TRY(rvec_set(p, &pis.data[i], i));
    TRY(rz_copy(pden, &pval));
    found = true;
  }
  if (!found) {
    // Either no delta-quality approximation exists, or the reduction
    // missed the short vector (the algorithm is heuristic).
    err = RABIN_ERR_INVALID_ARG;
  }

cleanup:
  // rvec_init() failures leave size=d with data=NULL; guard the clears.
  if (lcol.data != NULL) rvec_clear(&lcol);
  if (pis.data != NULL) rvec_clear(&pis);
  rmat_clear(&B);
  rmat_clear(&H);
  rz_clear_multi(&zero, &a, &b, &aa, &bb, &umax, &N, &lambda, &lq, &lden, &tv,
                 &t1, &t2, &pval, &qp, &rhs, &lhs, &dd, &u1, &u2, NULL);
  return err;
}