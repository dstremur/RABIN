/*
 * rzfrobenius.c
 *
 * Quadratic Frobenius primality test (Grantham).
 *
 * For parameters b, c with D = b^2 + 4c, work in the ring
 * R = Z_n[x] / (x^2 - b*x - c). With the Lucas sequences
 *
 *   x^k = U_k * x + (V_k - b * U_k) / 2   (mod n)
 *
 * the test checks:
 *   1. U_k == 0 and V_k^2 == -2c for k = (n+1)/2, i.e. x^{(n+1)/2} lies
 *      in Z/nZ and x^{n+1} == -2c/2 as a ring element.
 *   2. Writing n^2 - 1 = 2^r * s with s odd, either x^s == 1 or
 *      x^{2^j s} == -1 for some j in [0, r-2].
 *
 * Cost: two Lucas solves (exponents (n+1)/2 and s), plus one squaring per
 * step of the loop over j. U_k staying 0 along the doubling chain lets
 * V_{2k} = (V_k^2 + D*U_k^2)/2 reduce to V_k^2/2, so no further Lucas
 * solves are needed after the second one.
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

#include <fcntl.h>
#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "../../include/rns_primes.h"
#include "../../include/rz.h"
#include "../../include/rzcert.h"
#include "../../include/rzfactor.h"
#include "../../include/rzlucas.h"
#include "../../include/rzmath.h"
#include "../../include/rzprime.h"
#include "../../include/rzrabin.h"
#include "../../include/rzrand.h"
#include "../../include/u64.h"

/* Reduce a into [0, n): rz_mod may leave a negative value, add n if so. */
static inline void rz_canon(rz_t* a, const rz_t* n)
{
  rz_mod(a, a, n);
  if (a->is_neg) {
    rz_add(a, a, n);
  }
}

/*
 * One doubling step of the Lucas sequence mod n.
 *
 * General identity: V_{2k} = (V_k^2 + D * U_k^2) / 2 with D = b^2 + 4c.
 * In this test U_k == 0 is maintained along the chain (U_{2k} = U_k*V_k),
 * so the identity reduces to V_{2k} = V_k^2 / 2. Division by 2 uses
 * inv2 = (n+1)/2, which satisfies 2*inv2 == 1 (mod n) for odd n.
 */
static inline void lucas_chain_step(rz_t* v, const rz_t* inv2, const rz_t* n,
                                    rz_t* t)
{
  rz_sqr(t, v);
  rz_mul(v, t, inv2);
  rz_canon(v, n);
}

/*
 * Find b, c in [1, 1000]^2 satisfying Grantham's conditions:
 *   ((b^2 + 4c) / n) == -1   and   ((-c) / n) == 1
 *
 * The second condition depends only on c, so the qualifying c values are
 * collected once; the b-loop then evaluates only the first Jacobi symbol.
 *
 * Internal helper of the QFT pipeline; not part of the public API.
 */
static bool qft_select_parameters(const rz_t* n, rz_t* out_b, rz_t* out_c,
                                  rz_t* out_delta)
{
  rz_t c, neg_c, delta;
  if (rz_init_multi(&c, &neg_c, &delta, NULL) != RABIN_SUCCESS) return false;

  // Collect c in [1, 1000] with ((-c)/n) == 1
  uint32_t good_c[1000];
  uint32_t n_good = 0;

  for (uint32_t c_val = 1; c_val <= 1000; c_val++) {
    rz_set_i64(&c, (int64_t)c_val);
    rz_copy(&neg_c, &c);
    neg_c.is_neg = !neg_c.is_neg;
    if (rz_jacobi(&neg_c, n) == 1) {
      good_c[n_good++] = c_val;
    }
  }

  bool found = false;

  // delta = b^2 + 4c <= 1000^2 + 4*1000, so plain i64 arithmetic suffices
  for (uint32_t b_val = 1; b_val <= 1000 && !found; b_val++) {
    const int64_t b2 = (int64_t)b_val * (int64_t)b_val;
    for (uint32_t i = 0; i < n_good; i++) {
      const int64_t d = b2 + 4 * (int64_t)good_c[i];
      rz_set_i64(&delta, d);
      if (rz_jacobi(&delta, n) == -1) {
        rz_set_i64(out_b, (int64_t)b_val);
        rz_set_i64(out_c, (int64_t)good_c[i]);
        rz_set_i64(out_delta, d);
        found = true;
        break;
      }
    }
  }

  rz_clear_multi(&c, &neg_c, &delta, NULL);
  return found;
}

/*
 * Core test with pre-selected parameters. Ring: R = Z_n[x]/(x^2 - b*x - c).
 *
 *   x^k in Z/nZ     <=>  U_k == 0
 *   x^k == 1        <=>  U_k == 0 and V_k ==  2
 *   x^k == -1       <=>  U_k == 0 and V_k == -2
 */
rabin_err_t rz_qft_core(const rz_t* n, rz_t* b, rz_t* c, rz_t* delta)
{
  (void)delta;  // unused: with U_k == 0 the doubling step needs only v^2/2

  // Perfect square => composite
  if (rz_is_square(NULL, n)) {
    return RABIN_ERR_COMPOSITE;
  }

  // From here on n is odd and >= 3
  rabin_err_t result = RABIN_ERR_COMPOSITE;

  rz_t q_param, two_c, two, minus_two, inv2;
  rz_t idx, u, v, q, t;
  rz_t nm1, np1, s;
  if (rz_init_multi(&q_param, &two_c, &two, &minus_two, &inv2, &idx, &u, &v, &q,
                    &t, &nm1, &np1, &s, NULL) != RABIN_SUCCESS) {
    return RABIN_ERR_OUT_OF_MEMORY;
  }

  // q_param = -c mod n (the "Q" of the Lucas sequence, char. poly x^2 - bx - c)
  rz_neg(&q_param, c);
  rz_canon(&q_param, n);

  rz_set_i64(&two, 2);

  rz_set_i64(&minus_two, -2);
  rz_canon(&minus_two, n);

  // inv2 = (n+1)/2; for odd n, 2 * inv2 == 1 mod n
  rz_add_u64(&inv2, n, 1);
  rz_rshift1(&inv2);

  /* Stage 1: k = (n+1)/2.
   * Require U_k == 0 (x^k in Z/nZ). Then U_{n+1} = U_k*V_k == 0 follows,
   * and V_{n+1} = (V_k^2 + D*U_k^2)/2 == V_k^2/2; this must equal -2c. */
  rz_add_u64(&idx, n, 1);
  rz_rshift1(&idx);

  if (rz_lucas_solve_mod(&u, &v, b, &q_param, &q, &idx, n) != RABIN_SUCCESS) {
    goto cleanup;
  }

  if (!rz_is_zero(&u)) {
    goto cleanup;  // x^k not in Z/nZ => composite
  }

  lucas_chain_step(&v, &inv2, n, &t);  // v now holds V_{n+1}

  rz_mul_i64(&two_c, c, -2);
  rz_canon(&two_c, n);

  if (rz_cmp(&v, &two_c) != 0) {
    goto cleanup;  // V_{n+1} != -2c => composite
  }

  /* Stage 2: write n^2 - 1 = 2^r * s with s odd.
   * v2(n-1) + v2(n+1) gives r without computing n^2; the odd parts of
   * (n-1) and (n+1) multiply to s. For odd n >= 3, r >= 3. */
  rz_copy(&nm1, n);
  rz_set_i64(&t, 1);
  rz_sub(&nm1, &nm1, &t);  // nm1 = n - 1
  rz_add_u64(&np1, n, 1);  // np1 = n + 1

  const u64 r1 = rz_cnt_trailing_zeros(&nm1);
  const u64 r2 = rz_cnt_trailing_zeros(&np1);
  rz_rshift(&nm1, &nm1, r1);
  rz_rshift(&np1, &np1, r2);
  rz_mul(&s, &nm1, &np1);  // s = odd part of n^2 - 1
  const u64 r = r1 + r2;

  if (rz_lucas_solve_mod(&u, &v, b, &q_param, &q, &s, n) != RABIN_SUCCESS) {
    goto cleanup;
  }

  // Require U_s == 0 so the chain below keeps U at 0
  if (!rz_is_zero(&u)) {
    goto cleanup;  // composite
  }

  // x^s == 1 <=> V_s == 2 (given U_s == 0)
  if (rz_cmp(&v, &two) == 0) {
    result = RABIN_SUCCESS;
    goto cleanup;
  }

  /* Check x^{2^j s} == -1 for j = 0..r-2 (i.e. V == -2 with U == 0).
   * Each step doubles the exponent: v <- v^2/2, using inv2. The bound
   * j + 2 <= r keeps the u64 loop counter from underflowing. */
  for (u64 j = 0; j + 2 <= r; j++) {
    if (rz_cmp(&v, &minus_two) == 0) {
      result = RABIN_SUCCESS;
      goto cleanup;
    }
    lucas_chain_step(&v, &inv2, n, &t);
  }

cleanup:
  rz_clear_multi(&q_param, &two_c, &two, &minus_two, &inv2, &idx, &u, &v, &q,
                 &t, &nm1, &np1, &s, NULL);
  return result;
}

rabin_err_t rz_qft_deterministic(const rz_t* n)
{
  // Trial division by primes <= min{B, sqrt(n)}
  if (!rz_trialdiv(n, 50000)) {
    return RABIN_ERR_COMPOSITE;
  }

  rz_t b, c, delta;
  if (rz_init_multi(&b, &c, &delta, NULL) != RABIN_SUCCESS)
    return RABIN_ERR_OUT_OF_MEMORY;

  if (!qft_select_parameters(n, &b, &c, &delta)) {
    rz_clear_multi(&b, &c, &delta, NULL);
    return RABIN_ERR_INCONSISTENT;
  }

  rabin_err_t result = rz_qft_core(n, &b, &c, &delta);

  rz_clear_multi(&b, &c, &delta, NULL);
  return result;
}

bool rz_is_prime_qft(const rz_t* n)
{
  return rz_qft_deterministic(n) == RABIN_SUCCESS;
}
