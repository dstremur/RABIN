/*
 * rz_barrett.c
 *
 * Barrett modular reduction for bignums.
 *
 * This file implements the Barrett context (modulus m and the
 * precomputed quotient mu = floor(b^(2k)/m), b = 2^64) and the
 * reduction itself, following the handbook's algorithm 14.42 verbatim.
 * Unlike Montgomery reduction the modulus need not be odd; unlike
 * rz_mod() the per-reduction cost contains no division.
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

#include <limits.h>
#include <stddef.h>
#include <stdint.h>

#include "../../include/rabin.h"
#include "rz_internal.h"

rabin_err_t rz_mask_low(rz_t* r, const rz_t* a, u64 nlimbs)
{
  if (r == NULL || a == NULL) return RABIN_ERR_NULL_PTR;

  u64 take = RZ_MIN(nlimbs, a->size);

  rabin_err_t err = rz_alloc(r, take);
  if (err != RABIN_SUCCESS) return err;

  for (u64 i = 0; i < take; i++) {
    r->limbs[i] = a->limbs[i];
  }
  r->size = take;
  r->is_neg = false;

  return rz_trim(r);
}

rabin_err_t rz_barrett_ctx_init(rz_barrett_ctx_t* ctx, const rz_t* m)
{
  if (ctx == NULL || m == NULL) return RABIN_ERR_NULL_PTR;
  // modulus must be >= 2; any parity is fine for Barrett reduction
  if (m->is_neg || rz_is_zero(m) || rz_is_eq_i64(m, 1))
    return RABIN_ERR_INVALID_ARG;

  rz_init_multi(&ctx->m, &ctx->mu, NULL);

  rabin_err_t err = rz_copy(&ctx->m, m);

  if (err == RABIN_SUCCESS) {
    // mu = floor(b^(2k) / m) with b = 2^64: build b^(2k) as a single
    // shifted 1 and divide once. The shift must fit into an int.
    u64 k = m->size;
    if (k > (u64)INT_MAX / 128) {
      err = RABIN_ERR_INVALID_ARG;
    } else {
      rz_t b2k;
      rz_init(&b2k);

      err = rz_set_u64(&b2k, 1);
      if (err == RABIN_SUCCESS) err = rz_lshift(&b2k, &b2k, (int)(128 * k));
      if (err == RABIN_SUCCESS) err = rz_div(&ctx->mu, &b2k, &ctx->m);

      rz_clear(&b2k);
    }
  }

  if (err != RABIN_SUCCESS) {
    rz_barrett_ctx_clear(ctx);
  }
  return err;
}

rabin_err_t rz_barrett_ctx_clear(rz_barrett_ctx_t* ctx)
{
  if (ctx == NULL) return RABIN_ERR_NULL_PTR;

  rz_clear_multi(&ctx->m, &ctx->mu, NULL);
  return RABIN_SUCCESS;
}

// TODO: rewrite with TRY
rabin_err_t rz_barrett_redc(rz_t* r, const rz_t* x, const rz_barrett_ctx_t* ctx)
{
  if (r == NULL || x == NULL || ctx == NULL) return RABIN_ERR_NULL_PTR;
  // handbook INPUT: x is a positive integer with at most 2k limbs
  if (x->is_neg) return RABIN_ERR_INVALID_ARG;

  u64 k = ctx->m.size;
  rabin_err_t err = RABIN_SUCCESS;

  rz_t b2k = {0}, bpk1 = {0}, q1 = {0}, q2 = {0}, q3 = {0}, r1 = {0}, r2 = {0};
  rz_init_multi(&b2k, &bpk1, &q1, &q2, &q3, &r1, &r2, NULL);

  // Precondition x < b^(2k): bounds the correction loop below
  err = rz_set_u64(&b2k, 1);
  if (err == RABIN_SUCCESS) err = rz_lshift(&b2k, &b2k, (int)(128 * k));
  if (err == RABIN_SUCCESS && rz_cmp(x, &b2k) >= 0) err = RABIN_ERR_INVALID_ARG;

  // Step 1: q1 = floor(x / b^(k-1)), q2 = q1 * mu, q3 = floor(q2 / b^(k+1))
  if (err == RABIN_SUCCESS) err = rz_rshift(&q1, x, (int)(64 * (k - 1)));
  if (err == RABIN_SUCCESS) err = rz_mul(&q2, &q1, &ctx->mu);
  if (err == RABIN_SUCCESS) err = rz_rshift(&q3, &q2, (int)(64 * (k + 1)));

  // Step 2: r1 = x mod b^(k+1), r2 = (q3 * m) mod b^(k+1), r = r1 - r2
  if (err == RABIN_SUCCESS) err = rz_mask_low(&r1, x, k + 1);
  if (err == RABIN_SUCCESS) err = rz_mul(&q2, &q3, &ctx->m); /* q2 reused */
  if (err == RABIN_SUCCESS) err = rz_mask_low(&r2, &q2, k + 1);
  if (err == RABIN_SUCCESS) err = rz_sub(&r1, &r1, &r2);

  // Step 3: if r < 0 then r += b^(k+1). For b = 2^64 and x < b^(2k) one
  // has 0 <= x - q3*m < 3m < b^(k+1), so r1 - r2 equals x - q3*m exactly
  // and this branch never fires; kept for faithfulness to the algorithm.
  if (err == RABIN_SUCCESS && r1.is_neg && !rz_is_zero(&r1)) {
    err = rz_set_u64(&bpk1, 1);
    if (err == RABIN_SUCCESS)
      err = rz_lshift(&bpk1, &bpk1, (int)(64 * (k + 1)));
    if (err == RABIN_SUCCESS) err = rz_add(&r1, &r1, &bpk1);
  }

  // Steps 4-5: while r >= m: r -= m (at most two iterations under
  // x < b^(2k), since r < 3m there)
  while (err == RABIN_SUCCESS && rz_cmp(&r1, &ctx->m) >= 0) {
    err = rz_sub(&r1, &r1, &ctx->m);
  }

  if (err == RABIN_SUCCESS) err = rz_copy(r, &r1);

  rz_clear_multi(&b2k, &bpk1, &q1, &q2, &q3, &r1, &r2, NULL);
  return err;
}