/*
 * rz_mod.c
 *
 * rz_t modulo routines.
 *
 * This file implements reduction of a rz_t modulo a 64-bit divisor
 * (with and without quotient output), the modular multiplicative
 * inverse via the extended Lehmer GCD, and reduction modulo special
 * moduli m = b^t -/+ c (handbook algorithm 14.47 / Note 14.52).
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

#include <ctype.h>
#include <limits.h>
#include <stddef.h>
#include <stdio.h>
#include <string.h>

#include "../../include/rz.h"
#include "../../include/rzlimb.h"
#include "../../include/rzmath.h"
#include "rz_internal.h"

uint64_t rz_mod_u64(const rz_t* a, uint64_t d)
{
  // no error channel in the return type; reject invalid inputs with 0
  if (a == NULL || d == 0) return 0;

  unsigned __int128 rem = 0;

  // Purely mathematical reduction with zero memory allocation
  for (i64 i = a->size - 1; i >= 0; i--) {
    unsigned __int128 cur = (rem << 64) | a->limbs[i];
    rem = cur % d;
  }

  u64 res = (u64)rem;

  if (a->is_neg && res != 0) {
    return d - res;
  }

  return res;
}

uint64_t rz_divmod_u64(rz_t* q, const rz_t* a, uint64_t d)
{
  // no error channel in the return type; reject invalid inputs with 0
  if (q == NULL || a == NULL || d == 0) return 0;

  // aliasing
  if (q == a) {
    rz_t tmp;
    rz_init(&tmp);
    uint64_t rem = rz_divmod_u64(&tmp, a, d);
    rz_copy(q, &tmp);
    rz_clear(&tmp);
    return rem;
  }
  rabin_err_t err = rz_alloc(q, a->size);
  if (err != RABIN_SUCCESS) return 0;
  q->size = a->size;
  q->is_neg = a->is_neg;

  unsigned __int128 rem = 0;

  for (i64 i = a->size - 1; i >= 0; i--) {
    unsigned __int128 cur = (rem << 64) | a->limbs[i];

    q->limbs[i] = (u64)(cur / d);
    rem = cur % d;
  }

  rz_trim(q);
  return (u64)rem;
}

rabin_err_t rz_mod_inverse(rz_t* res, const rz_t* a, const rz_t* m)
{
  if (res == NULL || a == NULL || m == NULL) return RABIN_ERR_NULL_PTR;

  rz_t u, v, d, one;
  if (rz_init_multi(&u, &v, &d, &one, NULL) != RABIN_SUCCESS)
    return RABIN_ERR_OUT_OF_MEMORY;

  rabin_err_t err = rz_set_u64(&one, 1);
  if (err == RABIN_SUCCESS) {
    err = rz_gcd_extended_lehmer(&u, &v, &d, a, m);
  }

  if (err == RABIN_SUCCESS && rz_cmp(&d, &one) != 0) {
    // gcd(a, m) != 1: no modular inverse exists
    rabin_err_t e = rz_set_u64(res, 0);
    err = (e == RABIN_SUCCESS) ? RABIN_ERR_INVALID_ARG : e;
  }

  if (err == RABIN_SUCCESS) {
    err = rz_mod(res, &u, m);
    if (err == RABIN_SUCCESS && res->is_neg) {
      err = rz_add(res, res, m);
    }
  }

  rz_clear_multi(&u, &v, &d, &one, NULL);

  return err;
}

rabin_err_t rz_mod_pow2c(rz_t* r, const rz_t* x, const rz_t* c, u64 t, int sign)
{
  if (r == NULL || x == NULL || c == NULL) return RABIN_ERR_NULL_PTR;
  if (sign == 0) return RABIN_ERR_INVALID_ARG;
  // b^t must fit the int-bit shift API; t >= 1 by definition
  if (t == 0 || t > (u64)INT_MAX / 64) return RABIN_ERR_INVALID_ARG;
  // handbook inputs: positive x and positive c; allow c = 0 (m = b^t)
  if (x->is_neg || c->is_neg) return RABIN_ERR_INVALID_ARG;
  // c < b^t is required for the fold to converge (canonical c: <= t limbs)
  if (c->size > t) return RABIN_ERR_INVALID_ARG;

  rabin_err_t err = RABIN_SUCCESS;
  const int shift = (int)(t * 64);

  rz_t bt = {0}, m = {0}, q = {0}, qc = {0}, qn = {0}, rn = {0}, acc = {0},
       two_c = {0};
  rz_init_multi(&bt, &m, &q, &qc, &qn, &rn, &acc, &two_c, NULL);

  // m = b^t - c (sign < 0, algorithm 14.47) or m = b^t + c (Note 14.52)
  err = rz_set_u64(&bt, 1);
  if (err == RABIN_SUCCESS) err = rz_lshift(&bt, &bt, shift);
  if (err == RABIN_SUCCESS) {
    err = (sign < 0) ? rz_sub(&m, &bt, c) : rz_add(&m, &bt, c);
  }
  // m >= 2 is required: for m = 1 the normalization would be O(r) work
  if (err == RABIN_SUCCESS && rz_is_eq_i64(&m, 1)) err = RABIN_ERR_INVALID_ARG;
  // Convergence precondition 2c <= b^t: gives q_{i+1} <= q_i / 2, so the
  // fold loop runs O(log q0) times. With c close to b^t (m tiny relative
  // to b^t) the quotients would shrink additively and the loop would run
  // O(q0) times — e.g. m = b - 2 with a multi-limb x.
  if (err == RABIN_SUCCESS) err = rz_add(&two_c, c, c);
  if (err == RABIN_SUCCESS && rz_cmp(&two_c, &bt) > 0)
    err = RABIN_ERR_INVALID_ARG;

  // Step 1: q0 = floor(x / b^t), acc = x - q0*b^t = x mod b^t
  if (err == RABIN_SUCCESS) err = rz_rshift(&q, x, shift);
  if (err == RABIN_SUCCESS) err = rz_mul(&qc, &q, &bt);
  if (err == RABIN_SUCCESS) err = rz_sub(&acc, x, &qc);

  // Step 2: fold each quotient back in. q_{i+1} = floor(q_i*c / b^t),
  // r_{i+1} = (q_i*c) mod b^t, acc += r_{i+1} for m = b^t - c (b^t = c)
  // or acc += (-1)^i * r_{i+1} for m = b^t + c (b^t = -c). Since
  // 2c <= b^t each q_{i+1} <= q_i / 2: the loop runs O(log q0) times.
  u64 i = 0;
  while (err == RABIN_SUCCESS && !rz_is_zero(&q)) {
    err = rz_mul(&qc, &q, c);
    if (err == RABIN_SUCCESS) err = rz_rshift(&qn, &qc, shift);
    if (err == RABIN_SUCCESS) err = rz_mask_low(&rn, &qc, t);
    i++;
    if (err == RABIN_SUCCESS) {
      err = (sign > 0 && (i & 1)) ? rz_sub(&acc, &acc, &rn)
                                  : rz_add(&acc, &acc, &rn);
    }
    if (err == RABIN_SUCCESS) err = rz_copy(&q, &qn);
  }

  // Step 3: normalize acc to [0, m). For m = b^t + c the accumulator
  // may be negative; one truncated rz_mod() plus at most one +m brings
  // it home. (Equivalent to the handbook's repeated-subtraction loop,
  // but bounded even when m is tiny relative to the accumulated r.)
  if (err == RABIN_SUCCESS && !rz_is_zero(&acc)) {
    err = rz_mod(&acc, &acc, &m);
    if (err == RABIN_SUCCESS && acc.is_neg && !rz_is_zero(&acc)) {
      err = rz_add(&acc, &acc, &m);
    }
  }

  if (err == RABIN_SUCCESS) err = rz_copy(r, &acc);

  rz_clear_multi(&bt, &m, &q, &qc, &qn, &rn, &acc, &two_c, NULL);
  return err;
}
