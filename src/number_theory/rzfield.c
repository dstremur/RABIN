/*
 * rzfield.c
 *
 * Arithmetic in Z_m and in the polynomial ring Z_m[x]/(q).
 *
 * This file implements a higher layer on top of the rz_t and polynomial
 * types:
 *
 *   - field_ctx_t: arithmetic modulo m. When m is odd and > 1 the elements
 *     live in the Montgomery domain and the operations use REDC; for even
 *     m the elements live in plain form [0, m) and the operations use
 *     plain multiply + reduce. The representation is an internal detail.
 *   - rpol_divmod / rpol_xgcd: polynomial long division and extended
 *     GCD over the coefficient ring.
 *   - poly_ring_t: the ring of polynomials modulo q with coefficients in
 *     Z_m.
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

#include "../../include/rzfield.h"

#include <assert.h>
#include <stdlib.h>
#include <string.h>

#include "../../include/rzprime.h"

/*===========================================================================
 *  context management
 *=========================================================================*/

rabin_err_t field_ctx_init(field_ctx_t* ctx, const rz_t* m)
{
  if (ctx == NULL || m == NULL) return RABIN_ERR_NULL_PTR;
  if (m->is_neg || rz_is_zero(m) || rz_is_eq_i64(m, 1))
    return RABIN_ERR_INVALID_ARG;

  ctx->q = malloc(sizeof(rz_t));
  if (ctx->q == NULL) return RABIN_ERR_OUT_OF_MEMORY;
  rz_init(ctx->q);

  rabin_err_t err = rz_copy(ctx->q, m);
  if (err != RABIN_SUCCESS) goto cleanup;

  ctx->mont = !rz_is_even(m);

  if (ctx->mont) {
    TRY(rz_mont_ctx_init(&ctx->mctx, m));
  }

  return err;
cleanup:
  rz_clear(ctx->q);
  free(ctx->q);
  ctx->q = NULL;
  return err;
}

rabin_err_t field_ctx_clear(field_ctx_t* ctx)
{
  if (ctx == NULL) return RABIN_ERR_NULL_PTR;

  if (ctx->mont) {
    rz_mont_ctx_clear(&ctx->mctx);
  }
  rz_clear(ctx->q);
  free(ctx->q);
  ctx->q = NULL;
  ctx->mont = false;
  return RABIN_SUCCESS;
}

/*===========================================================================
 *  Z_m element operations
 *=========================================================================*/

rabin_err_t field_in(rz_t* r, const rz_t* a, field_ctx_t* ctx)
{
  if (r == NULL || a == NULL || ctx == NULL) return RABIN_ERR_NULL_PTR;

  if (ctx->mont) {
    return rz_mont_in(r, a, &ctx->mctx);
  }

  rabin_err_t err = rz_mod(r, a, ctx->q);
  if (err != RABIN_SUCCESS) return err;
  if (r->is_neg) {
    err = rz_add(r, r, ctx->q);
  }
  return err;
}

rabin_err_t field_out(rz_t* r, const rz_t* a, field_ctx_t* ctx)
{
  if (r == NULL || a == NULL || ctx == NULL) return RABIN_ERR_NULL_PTR;

  if (ctx->mont) {
    return rz_mont_out(r, a, &ctx->mctx);
  }

  return rz_copy(r, a);
}

rabin_err_t field_set_u64(rz_t* r, u64 v, field_ctx_t* ctx)
{
  if (r == NULL || ctx == NULL) return RABIN_ERR_NULL_PTR;

  rz_t tmp;
  rz_init(&tmp);
  rabin_err_t err = rz_set_u64(&tmp, v);
  if (err == RABIN_SUCCESS) {
    err = field_in(r, &tmp, ctx);
  }
  rz_clear(&tmp);
  return err;
}

rabin_err_t field_add(rz_t* r, const rz_t* a, const rz_t* b, field_ctx_t* ctx)
{
  if (r == NULL || a == NULL || b == NULL || ctx == NULL)
    return RABIN_ERR_NULL_PTR;

  rabin_err_t err = rz_add(r, a, b);
  if (err != RABIN_SUCCESS) return err;
  if (rz_cmp(r, ctx->q) >= 0) {
    err = rz_sub_abs(r, r, ctx->q);
  }
  return err;
}

rabin_err_t field_sub(rz_t* r, const rz_t* a, const rz_t* b, field_ctx_t* ctx)
{
  if (r == NULL || a == NULL || b == NULL || ctx == NULL)
    return RABIN_ERR_NULL_PTR;

  rabin_err_t err = rz_sub(r, a, b);
  if (err != RABIN_SUCCESS) return err;
  if (r->is_neg) {
    err = rz_add(r, r, ctx->q);
  }
  return err;
}

rabin_err_t field_neg(rz_t* r, const rz_t* a, field_ctx_t* ctx)
{
  if (r == NULL || a == NULL || ctx == NULL) return RABIN_ERR_NULL_PTR;

  rabin_err_t err = rz_sub(r, ctx->q, a);
  if (err != RABIN_SUCCESS) return err;
  if (rz_cmp(r, ctx->q) >= 0) {
    err = rz_sub_abs(r, r, ctx->q);
  }
  return err;
}

rabin_err_t field_mul(rz_t* r, const rz_t* a, const rz_t* b, field_ctx_t* ctx)
{
  if (r == NULL || a == NULL || b == NULL || ctx == NULL)
    return RABIN_ERR_NULL_PTR;

  if (ctx->mont) {
    return rz_mont_mul(r, a, b, &ctx->mctx);
  }

  rz_t t;
  rz_init(&t);
  rabin_err_t err = rz_mul(&t, a, b);
  if (err == RABIN_SUCCESS) {
    err = rz_mod(r, &t, ctx->q);
  }
  rz_clear(&t);
  return err;
}

/*
 * Modular inverse via the classical extended Euclidean algorithm.
 *
 * Computes res = a^(-1) mod m (in [0, m)) using the iterative extended
 * Euclidean algorithm, which is valid for ANY modulus (odd or even) as
 * long as gcd(a, m) == 1. This is the path used by field_inv() when the
 * context is not Montgomery-enabled; the Montgomery path goes through
 * the faster extended Lehmer GCD (rz_mod_inverse).
 *
 * Complexity:
 *   Time: O(n^3) - O(n) division steps, each an O(n^2) rz_t division
 *   Auxiliary memory: O(n) limbs
 *   Output memory: O(n) limbs
 *
 * @param[out] res Receives a^(-1) mod m if it exists.
 * @param[in]  a   Value to invert (nonnegative).
 * @param[in]  m   Modulus (nonzero).
 *
 * @return true  If a is a unit (gcd(a, m) == 1); res is set.
 * @return false If a is zero, m is zero or one, or a and m are not
 *               coprime; res is left unchanged.
 */
static rabin_err_t u64_mod_inverse_euclid(rz_t* res, const rz_t* a,
                                          const rz_t* m)
{
  if (res == NULL || a == NULL || m == NULL) return RABIN_ERR_NULL_PTR;
  if (rz_is_zero(a) || rz_is_zero(m) || rz_is_eq_i64(m, 1))
    return RABIN_ERR_INVALID_ARG;

  // (old_r, r) = (a, m); (old_x, x) = (1, 0)
  // Invariant: old_x * a + old_y * m = old_r (old_y implicit)
  rz_t old_r, r, old_x, x, q, tmp;
  rz_init_multi(&old_r, &r, &old_x, &x, &q, &tmp, NULL);

  rabin_err_t err = rz_copy(&old_r, a);
  if (err == RABIN_SUCCESS) err = rz_copy(&r, m);
  if (err == RABIN_SUCCESS) err = rz_set_u64(&old_x, 1);
  if (err == RABIN_SUCCESS) err = rz_set_u64(&x, 0);
  if (err != RABIN_SUCCESS) goto cleanup;

  while (!rz_is_zero(&r)) {
    TRY(rz_div(&q, &old_r, &r));

    // (old_r, r) = (r, old_r - q*r)
    TRY(rz_mul(&tmp, &q, &r));
    TRY(rz_sub(&tmp, &old_r, &tmp));
    TRY(rz_copy(&old_r, &r));
    TRY(rz_copy(&r, &tmp));

    // (old_x, x) = (x, old_x - q*x)
    TRY(rz_mul(&tmp, &q, &x));
    TRY(rz_sub(&tmp, &old_x, &tmp));
    TRY(rz_copy(&old_x, &x));
    TRY(rz_copy(&x, &tmp));
  }

  // old_r = gcd(a, m); old_x is the Bezout coefficient of a
  if (!rz_is_eq_i64(&old_r, 1)) {
    err = RABIN_ERR_INVALID_ARG;
    goto cleanup;
  }

  TRY(rz_mod(res, &old_x, m));
  if (res->is_neg) {
    TRY(rz_add(res, res, m));
  }

  err = RABIN_SUCCESS;
cleanup:
  rz_clear_multi(&old_r, &r, &old_x, &x, &q, &tmp, NULL);
  return err;
}

rabin_err_t field_inv(rz_t* r, const rz_t* a, field_ctx_t* ctx)
{
  if (r == NULL || a == NULL || ctx == NULL) return RABIN_ERR_NULL_PTR;
  if (rz_is_zero(a)) return RABIN_ERR_INVALID_ARG;

  if (!ctx->mont) {
    return u64_mod_inverse_euclid(r, a, ctx->q);
  }

  rz_t plain, inv;
  rz_init_multi(&plain, &inv, NULL);

  rabin_err_t err = rz_mont_out(&plain, a, &ctx->mctx);
  if (err == RABIN_SUCCESS) {
    if ((err = rz_mod_inverse(&inv, &plain, ctx->q)) == RABIN_SUCCESS) {
      err = rz_mont_in(r, &inv, &ctx->mctx);
    }
  }

  rz_clear_multi(&plain, &inv, NULL);
  return err;
}

rabin_err_t field_div(rz_t* r, const rz_t* a, const rz_t* b, field_ctx_t* ctx)
{
  if (r == NULL || a == NULL || b == NULL || ctx == NULL)
    return RABIN_ERR_NULL_PTR;

  rz_t inv;
  rz_init(&inv);

  rabin_err_t err = field_inv(&inv, b, ctx);
  if (err == RABIN_SUCCESS) {
    err = field_mul(r, a, &inv, ctx);
  }

  rz_clear(&inv);
  return err;
}

rabin_err_t field_pow(rz_t* r, const rz_t* a, const rz_t* e, field_ctx_t* ctx)
{
  if (r == NULL || a == NULL || e == NULL || ctx == NULL)
    return RABIN_ERR_NULL_PTR;

  if (ctx->mont) {
    return rz_mont_exp(r, a, e, &ctx->mctx);
  }

  return rz_mod_exp(r, a, e, ctx->q);
}

bool field_is_zero(const rz_t* a) { return a != NULL && rz_is_zero(a); }

bool field_equal(const rz_t* a, const rz_t* b)
{
  return a != NULL && b != NULL && rz_cmp(a, b) == 0;
}

/*===========================================================================
 *  polynomial helpers over the coefficient ring (no reduction mod q)
 *=========================================================================*/

/**
 * @brief Test whether a polynomial is the zero polynomial.
 *
 * Complexity:
 *   Time: O(d) where d = p->deg
 *   Auxiliary memory: O(1)
 *   Output memory: O(1)
 *
 * @param[in] p Polynomial.
 *
 * @return true If all coefficients up to the degree are zero.
 */
static bool poly_is_zero(const rpol_t* p)
{
  for (u64 i = 0; i <= p->deg; i++) {
    if (!rz_is_zero(&p->coeff[i])) {
      return false;
    }
  }
  return true;
}

/**
 * @brief Deep-copy src into dst (dst grows as needed, deg is set).
 *
 * Complexity:
 *   Time: O(d * n) where d = src->deg and n the coefficient size
 *   Auxiliary memory: O(1)
 *   Output memory: O(d) bignums
 *
 * @param[out] dst Destination polynomial.
 * @param[in]  src Source polynomial.
 */
static rabin_err_t poly_assign(rpol_t* dst, const rpol_t* src)
{
  if (dst == NULL || src == NULL) return RABIN_ERR_NULL_PTR;

  rabin_err_t err = rpol_alloc(dst, src->deg);
  if (err != RABIN_SUCCESS) return err;
  for (u64 i = 0; i <= src->deg; i++) {
    if ((err = rz_copy(&dst->coeff[i], &src->coeff[i])) != RABIN_SUCCESS)
      return err;
  }
  dst->deg = src->deg;
  return RABIN_SUCCESS;
}

/**
 * @brief r = a + b in Z_m[x] (coefficients reduced mod m, no q-reduction).
 *
 * Complexity:
 *   Time: O(d * n) where d = max(a->deg, b->deg)
 *   Auxiliary memory: O(1)
 *   Output memory: O(d) bignums
 *
 * @param[out] r Result polynomial.
 * @param[in]  a First polynomial.
 * @param[in]  b Second polynomial.
 * @param[in]  fctx Coefficient ring.
 */
static rabin_err_t poly_fadd(rpol_t* r, const rpol_t* a, const rpol_t* b,
                             field_ctx_t* fctx)
{
  if (r == NULL || a == NULL || b == NULL || fctx == NULL)
    return RABIN_ERR_NULL_PTR;

  u64 max = RZ_MAX(a->deg, b->deg);
  rabin_err_t err = rpol_alloc(r, max);
  if (err != RABIN_SUCCESS) return err;

  for (u64 i = 0; i <= max; i++) {
    if (i <= a->deg && i <= b->deg) {
      if ((err = field_add(&r->coeff[i], &a->coeff[i], &b->coeff[i], fctx)) !=
          RABIN_SUCCESS)
        return err;
    } else if (i <= a->deg) {
      if ((err = rz_copy(&r->coeff[i], &a->coeff[i])) != RABIN_SUCCESS)
        return err;
    } else {
      if ((err = rz_copy(&r->coeff[i], &b->coeff[i])) != RABIN_SUCCESS)
        return err;
    }
  }

  r->deg = max;
  rpol_trim(r);
  return RABIN_SUCCESS;
}

/**
 * @brief r = a - b in Z_m[x] (coefficients reduced mod m, no q-reduction).
 *
 * Complexity:
 *   Time: O(d * n) where d = max(a->deg, b->deg)
 *   Auxiliary memory: O(1)
 *   Output memory: O(d) bignums
 *
 * @param[out] r Result polynomial.
 * @param[in]  a First polynomial.
 * @param[in]  b Second polynomial.
 * @param[in]  fctx Coefficient ring.
 */
static rabin_err_t poly_fsub(rpol_t* r, const rpol_t* a, const rpol_t* b,
                             field_ctx_t* fctx)
{
  if (r == NULL || a == NULL || b == NULL || fctx == NULL)
    return RABIN_ERR_NULL_PTR;

  u64 max = RZ_MAX(a->deg, b->deg);
  rabin_err_t err = rpol_alloc(r, max);
  if (err != RABIN_SUCCESS) return err;

  for (u64 i = 0; i <= max; i++) {
    if (i <= a->deg && i <= b->deg) {
      if ((err = field_sub(&r->coeff[i], &a->coeff[i], &b->coeff[i], fctx)) !=
          RABIN_SUCCESS)
        return err;
    } else if (i <= a->deg) {
      if ((err = rz_copy(&r->coeff[i], &a->coeff[i])) != RABIN_SUCCESS)
        return err;
    } else {
      if ((err = field_neg(&r->coeff[i], &b->coeff[i], fctx)) != RABIN_SUCCESS)
        return err;
    }
  }

  r->deg = max;
  rpol_trim(r);
  return RABIN_SUCCESS;
}

/**
 * @brief r = a * b in Z_m[x] (coefficients reduced mod m, no q-reduction).
 *
 * Schoolbook convolution with the coefficient ring operations.
 *
 * Complexity:
 *   Time: O((a->deg + 1) * (b->deg + 1) * n^2)
 *   Auxiliary memory: O(1)
 *   Output memory: O(a->deg + b->deg) bignums
 *
 * @param[out] r Result polynomial.
 * @param[in]  a First polynomial.
 * @param[in]  b Second polynomial.
 * @param[in]  fctx Coefficient ring.
 */
static rabin_err_t poly_fmul(rpol_t* r, const rpol_t* a, const rpol_t* b,
                             field_ctx_t* fctx)
{
  if (r == NULL || a == NULL || b == NULL || fctx == NULL)
    return RABIN_ERR_NULL_PTR;
  if (a->deg > UINT64_MAX - b->deg) return RABIN_ERR_OVERFLOW;

  u64 r_deg = a->deg + b->deg;
  rabin_err_t err = rpol_alloc(r, r_deg);
  if (err != RABIN_SUCCESS) return err;

  for (u64 i = 0; i <= r_deg; i++) {
    if ((err = rz_set_u64(&r->coeff[i], 0)) != RABIN_SUCCESS) return err;
  }

  rz_t t;
  rz_init(&t);

  for (u64 i = 0; i <= a->deg; i++) {
    for (u64 j = 0; j <= b->deg; j++) {
      TRY(field_mul(&t, &a->coeff[i], &b->coeff[j], fctx));
      TRY(field_add(&r->coeff[i + j], &r->coeff[i + j], &t, fctx));
    }
  }

  r->deg = r_deg;
  rpol_trim(r);
  err = RABIN_SUCCESS;
cleanup:
  rz_clear(&t);
  return err;
}

/*===========================================================================
 *  polynomial division and extended GCD
 *=========================================================================*/

rabin_err_t rpol_divmod(rpol_t* q, rpol_t* r, const rpol_t* a, const rpol_t* b,
                        field_ctx_t* fctx)
{
  if (a == NULL || b == NULL || fctx == NULL) return RABIN_ERR_NULL_PTR;

  rz_t inv_lead;
  rz_init(&inv_lead);
  rz_t factor, t;
  rz_init_multi(&factor, &t, NULL);

  // write q = 0, r = a on the "not a valid divisor" errors
  if (poly_is_zero(b)) {
    rabin_err_t err = RABIN_ERR_DIV_BY_ZERO;
    if (r != NULL) {
      err = poly_assign(r, a);
      if (err == RABIN_SUCCESS && q != NULL) {
        err = rpol_alloc(q, 0);
        if (err == RABIN_SUCCESS) err = rz_set_u64(&q->coeff[0], 0);
        if (err == RABIN_SUCCESS) q->deg = 0;
      }
      if (err != RABIN_SUCCESS) {
        rz_clear_multi(&inv_lead, &factor, &t, NULL);
        return err;
      }
    } else if (q != NULL) {
      err = rpol_alloc(q, 0);
      if (err == RABIN_SUCCESS) err = rz_set_u64(&q->coeff[0], 0);
      if (err == RABIN_SUCCESS) q->deg = 0;
      if (err != RABIN_SUCCESS) {
        rz_clear_multi(&inv_lead, &factor, &t, NULL);
        return err;
      }
    }
    rz_clear_multi(&inv_lead, &factor, &t, NULL);
    return RABIN_ERR_DIV_BY_ZERO;
  }

  rabin_err_t err = field_inv(&inv_lead, &b->coeff[b->deg], fctx);
  if (err != RABIN_SUCCESS) {
    if (r != NULL) {
      rabin_err_t err2 = poly_assign(r, a);
      if (err2 != RABIN_SUCCESS) {
        rz_clear_multi(&inv_lead, &factor, &t, NULL);
        return err2;
      }
    }
    if (q != NULL) {
      rabin_err_t err2 = rpol_alloc(q, 0);
      if (err2 == RABIN_SUCCESS) err2 = rz_set_u64(&q->coeff[0], 0);
      if (err2 == RABIN_SUCCESS) q->deg = 0;
      if (err2 != RABIN_SUCCESS) {
        rz_clear_multi(&inv_lead, &factor, &t, NULL);
        return err2;
      }
    }
    rz_clear_multi(&inv_lead, &factor, &t, NULL);
    return err;
  }

  rpol_t rem = {0}, quo = {0};
  rpol_init(&rem);
  rpol_init(&quo);
  TRY(poly_assign(&rem, a));

  TRY(rpol_alloc(&quo, a->deg));
  for (u64 i = 0; i <= a->deg; i++) {
    TRY(rz_set_u64(&quo.coeff[i], 0));
  }
  quo.deg = 0;

  while (rem.deg >= b->deg && !poly_is_zero(&rem)) {
    u64 shift = rem.deg - b->deg;

    // factor = r[deg r] / b[deg b]
    TRY(field_mul(&factor, &rem.coeff[rem.deg], &inv_lead, fctx));

    TRY(field_add(&quo.coeff[shift], &quo.coeff[shift], &factor, fctx));
    if (shift > quo.deg) {
      quo.deg = shift;
    }

    // r -= factor * x^shift * b
    for (u64 i = 0; i <= b->deg; i++) {
      TRY(field_mul(&t, &factor, &b->coeff[i], fctx));
      TRY(field_sub(&rem.coeff[i + shift], &rem.coeff[i + shift], &t, fctx));
    }

    rpol_trim(&rem);
  }

  rpol_trim(&quo);

  if (q != NULL) {
    TRY(poly_assign(q, &quo));
  }
  if (r != NULL) {
    TRY(poly_assign(r, &rem));
  }

cleanup:
  rz_clear_multi(&factor, &t, NULL);
  rpol_clear(&quo);
  rpol_clear(&rem);
  rz_clear(&inv_lead);
  return err;
}

rabin_err_t rpol_xgcd(rpol_t* g, rpol_t* x, rpol_t* y, const rpol_t* a,
                      const rpol_t* b, field_ctx_t* fctx)
{
  if (a == NULL || b == NULL || fctx == NULL) return RABIN_ERR_NULL_PTR;

  rpol_t r0 = {0}, r1 = {0}, r2 = {0}, s0 = {0}, s1 = {0}, s2 = {0}, t0 = {0},
         t1 = {0}, t2 = {0}, qq = {0}, tmp = {0};
  rpol_init(&r0);
  rpol_init(&r1);
  rpol_init(&r2);
  rpol_init(&s0);
  rpol_init(&s1);
  rpol_init(&s2);
  rpol_init(&t0);
  rpol_init(&t1);
  rpol_init(&t2);
  rpol_init(&qq);
  rpol_init(&tmp);
  rabin_err_t err = RABIN_SUCCESS;

  TRY(poly_assign(&r0, a));
  TRY(poly_assign(&r1, b));

  TRY(rpol_alloc(&s0, 0));
  TRY(rz_set_u64(&s0.coeff[0], 1));
  s0.deg = 0;
  TRY(rpol_alloc(&t0, 0));
  TRY(rz_set_u64(&t0.coeff[0], 0));
  t0.deg = 0;
  TRY(rpol_alloc(&s1, 0));
  TRY(rz_set_u64(&s1.coeff[0], 0));
  s1.deg = 0;
  TRY(rpol_alloc(&t1, 0));
  TRY(rz_set_u64(&t1.coeff[0], 1));
  t1.deg = 0;

  while (!poly_is_zero(&r1)) {
    TRY(rpol_divmod(&qq, &r2, &r0, &r1, fctx));

    TRY(poly_assign(&r0, &r1));
    TRY(poly_assign(&r1, &r2));

    // s2 = s0 - qq * s1
    TRY(poly_fmul(&tmp, &qq, &s1, fctx));
    TRY(poly_fsub(&s2, &s0, &tmp, fctx));
    TRY(poly_assign(&s0, &s1));
    TRY(poly_assign(&s1, &s2));

    // t2 = t0 - qq * t1
    TRY(poly_fmul(&tmp, &qq, &t1, fctx));
    TRY(poly_fsub(&t2, &t0, &tmp, fctx));
    TRY(poly_assign(&t0, &t1));
    TRY(poly_assign(&t1, &t2));
  }

  if (g != NULL) {
    TRY(poly_assign(g, &r0));
  }
  if (x != NULL) {
    TRY(poly_assign(x, &s0));
  }
  if (y != NULL) {
    TRY(poly_assign(y, &t0));
  }

cleanup:
  rpol_clear(&tmp);
  rpol_clear(&qq);
  rpol_clear(&t2);
  rpol_clear(&t1);
  rpol_clear(&t0);
  rpol_clear(&s2);
  rpol_clear(&s1);
  rpol_clear(&s0);
  rpol_clear(&r2);
  rpol_clear(&r1);
  rpol_clear(&r0);
  return err;
}

/*===========================================================================
 *  ring Z_m[x]/(q) operations
 *=========================================================================*/

rabin_err_t poly_ring_init(poly_ring_t* ctx, const rpol_t* q, field_ctx_t* fctx)
{
  if (ctx == NULL || q == NULL || fctx == NULL) return RABIN_ERR_NULL_PTR;

  ctx->q = malloc(sizeof(rpol_t));
  if (ctx->q == NULL) return RABIN_ERR_OUT_OF_MEMORY;
  *ctx->q = (rpol_t){0};
  rabin_err_t err = rpol_init(ctx->q);
  if (err == RABIN_SUCCESS) {
    err = poly_assign(ctx->q, q);
  }
  if (err != RABIN_SUCCESS) {
    rpol_clear(ctx->q);
    free(ctx->q);
    ctx->q = NULL;
    ctx->fctx = NULL;
    return err;
  }
  ctx->fctx = fctx;
  return RABIN_SUCCESS;
}

rabin_err_t poly_ring_clear(poly_ring_t* ctx)
{
  if (ctx == NULL) return RABIN_ERR_NULL_PTR;

  rpol_clear(ctx->q);
  free(ctx->q);
  ctx->q = NULL;
  ctx->fctx = NULL;
  return RABIN_SUCCESS;
}

/**
 * @brief Reduce a polynomial modulo the ring modulus (in place into r).
 *
 * Thin wrapper around rpol_divmod() keeping the remainder.
 *
 * Complexity:
 *   Time: O((a->deg - q->deg + 1) * q->deg * n^2)
 *   Auxiliary memory: O(a->deg) bignums
 *   Output memory: O(q->deg) bignums
 *
 * @param[out] r Remainder a mod q.
 * @param[in]  a Polynomial to reduce.
 * @param[in]  ctx Ring context.
 */
static rabin_err_t poly_reduce_mod_q(rpol_t* r, const rpol_t* a,
                                     poly_ring_t* ctx)
{
  return rpol_divmod(NULL, r, a, ctx->q, ctx->fctx);
}

rabin_err_t poly_ring_add(rpol_t* r, const rpol_t* a, const rpol_t* b,
                          poly_ring_t* ctx)
{
  if (r == NULL || a == NULL || b == NULL || ctx == NULL)
    return RABIN_ERR_NULL_PTR;

  rpol_t t = {0};
  rabin_err_t err = rpol_init(&t);
  if (err == RABIN_SUCCESS) err = poly_fadd(&t, a, b, ctx->fctx);
  if (err == RABIN_SUCCESS) err = poly_reduce_mod_q(r, &t, ctx);
  rpol_clear(&t);
  return err;
}

rabin_err_t poly_ring_sub(rpol_t* r, const rpol_t* a, const rpol_t* b,
                          poly_ring_t* ctx)
{
  if (r == NULL || a == NULL || b == NULL || ctx == NULL)
    return RABIN_ERR_NULL_PTR;

  rpol_t t = {0};
  rabin_err_t err = rpol_init(&t);
  if (err == RABIN_SUCCESS) err = poly_fsub(&t, a, b, ctx->fctx);
  if (err == RABIN_SUCCESS) err = poly_reduce_mod_q(r, &t, ctx);
  rpol_clear(&t);
  return err;
}

rabin_err_t poly_ring_neg(rpol_t* r, const rpol_t* a, poly_ring_t* ctx)
{
  if (r == NULL || a == NULL || ctx == NULL) return RABIN_ERR_NULL_PTR;

  rpol_t zero = {0}, t = {0};
  rabin_err_t err = rpol_init(&zero);
  if (err == RABIN_SUCCESS) err = rpol_init(&t);
  if (err != RABIN_SUCCESS) goto cleanup;

  TRY(rpol_alloc(&zero, 0));
  TRY(rz_set_u64(&zero.coeff[0], 0));
  zero.deg = 0;

  TRY(poly_fsub(&t, &zero, a, ctx->fctx));
  err = poly_reduce_mod_q(r, &t, ctx);

cleanup:
  rpol_clear(&zero);
  rpol_clear(&t);
  return err;
}

rabin_err_t poly_ring_mul(rpol_t* r, const rpol_t* a, const rpol_t* b,
                          poly_ring_t* ctx)
{
  if (r == NULL || a == NULL || b == NULL || ctx == NULL)
    return RABIN_ERR_NULL_PTR;

  rpol_t t = {0};
  rabin_err_t err = rpol_init(&t);
  if (err == RABIN_SUCCESS) err = poly_fmul(&t, a, b, ctx->fctx);
  if (err == RABIN_SUCCESS) err = poly_reduce_mod_q(r, &t, ctx);
  rpol_clear(&t);
  return err;
}

rabin_err_t poly_ring_inv(rpol_t* r, const rpol_t* a, poly_ring_t* ctx)
{
  if (r == NULL || a == NULL || ctx == NULL) return RABIN_ERR_NULL_PTR;

  rpol_t g = {0}, x = {0}, y = {0};
  rabin_err_t err = rpol_init(&g);
  if (err == RABIN_SUCCESS) err = rpol_init(&x);
  if (err == RABIN_SUCCESS) err = rpol_init(&y);
  if (err != RABIN_SUCCESS) goto cleanup;

  err = rpol_xgcd(&g, &x, &y, a, ctx->q, ctx->fctx);
  if (err != RABIN_SUCCESS) goto cleanup;

  if (g.deg != 0 || rz_is_zero(&g.coeff[0])) {
    err = RABIN_ERR_INVALID_ARG;
    goto cleanup;
  }

  rz_t g_inv;
  rz_init(&g_inv);
  if ((err = field_inv(&g_inv, &g.coeff[0], ctx->fctx)) != RABIN_SUCCESS) {
    rz_clear(&g_inv);
    goto cleanup;
  }

  rpol_t scaled = {0};
  if ((err = rpol_init(&scaled)) != RABIN_SUCCESS) {
    rz_clear(&g_inv);
    goto cleanup;
  }
  if ((err = rpol_alloc(&scaled, x.deg)) == RABIN_SUCCESS) {
    for (u64 i = 0; i <= x.deg; i++) {
      if ((err = field_mul(&scaled.coeff[i], &x.coeff[i], &g_inv, ctx->fctx)) !=
          RABIN_SUCCESS)
        break;
    }
    if (err == RABIN_SUCCESS) {
      scaled.deg = x.deg;
      rpol_trim(&scaled);
      err = poly_reduce_mod_q(r, &scaled, ctx);
    }
  }
  rpol_clear(&scaled);
  rz_clear(&g_inv);

cleanup:
  rpol_clear(&y);
  rpol_clear(&x);
  rpol_clear(&g);
  return err;
}

rabin_err_t poly_ring_div(rpol_t* r, const rpol_t* a, const rpol_t* b,
                          poly_ring_t* ctx)
{
  if (r == NULL || a == NULL || b == NULL || ctx == NULL)
    return RABIN_ERR_NULL_PTR;

  rpol_t b_inv = {0};
  rabin_err_t err = rpol_init(&b_inv);
  if (err == RABIN_SUCCESS) err = poly_ring_inv(&b_inv, b, ctx);
  if (err == RABIN_SUCCESS) err = poly_ring_mul(r, a, &b_inv, ctx);
  rpol_clear(&b_inv);
  return err;
}

rabin_err_t poly_ring_pow(rpol_t* r, const rpol_t* a, const rz_t* e,
                          poly_ring_t* ctx)
{
  if (r == NULL || a == NULL || e == NULL || ctx == NULL)
    return RABIN_ERR_NULL_PTR;

  rpol_t result = {0}, base = {0}, tmp = {0};
  rpol_init(&result);
  rpol_init(&base);
  rpol_init(&tmp);
  rz_t exp;
  rz_init(&exp);
  rabin_err_t err = RABIN_SUCCESS;

  // result = 1 (internal representation: field_set_u64, not a plain
  // rz_set_u64 — for the Montgomery path the plain integer 1 differs
  // from the internal representation of 1 unless R == 1 mod m)
  TRY(rpol_alloc(&result, 0));
  TRY(field_set_u64(&result.coeff[0], 1, ctx->fctx));
  result.deg = 0;

  TRY(poly_assign(&base, a));

  TRY(rz_copy(&exp, e));

  while (!rz_is_zero(&exp)) {
    if (!rz_is_even(&exp)) {
      TRY(poly_ring_mul(&tmp, &result, &base, ctx));
      TRY(poly_assign(&result, &tmp));
    }
    TRY(poly_ring_mul(&tmp, &base, &base, ctx));
    TRY(poly_assign(&base, &tmp));
    TRY(rz_rshift1(&exp));
  }

  TRY(poly_assign(r, &result));

cleanup:
  rz_clear(&exp);
  rpol_clear(&tmp);
  rpol_clear(&base);
  rpol_clear(&result);
  return err;
}

bool poly_ring_is_zero(const rpol_t* a) { return a != NULL && poly_is_zero(a); }

bool poly_ring_equal(const rpol_t* a, const rpol_t* b)
{
  if (a == NULL || b == NULL) return false;
  u64 max = RZ_MAX(a->deg, b->deg);
  for (u64 i = 0; i <= max; i++) {
    bool ai_zero = (i > a->deg) || rz_is_zero(&a->coeff[i]);
    bool bi_zero = (i > b->deg) || rz_is_zero(&b->coeff[i]);
    if (ai_zero != bi_zero) {
      return false;
    }
    if (!ai_zero && rz_cmp(&a->coeff[i], &b->coeff[i]) != 0) {
      return false;
    }
  }
  return true;
}

/*===========================================================================
 *  polynomial factorization over prime fields
 *  (Handbook of Applied Cryptography, Algorithms 3.110 and 3.111)
 *=========================================================================*/

/* Dynamic list of (polynomial, multiplicity) pairs; used by the
 * square-free collector and by Berlekamp's factor set. */

typedef struct {
  rpol_t* polys; /* count owned entries, each zero-initialized */
  u64* mults;    /* count parallel multiplicities              */
  u64 count;
  u64 cap;
} poly_list_t;

static void poly_list_init(poly_list_t* L)
{
  L->polys = NULL;
  L->mults = NULL;
  L->count = 0;
  L->cap = 0;
}

static void poly_list_clear(poly_list_t* L)
{
  if (L->polys != NULL) {
    for (u64 i = 0; i < L->count; i++) {
      rpol_clear(&L->polys[i]);
    }
    free(L->polys);
  }
  free(L->mults);
  L->polys = NULL;
  L->mults = NULL;
  L->count = 0;
  L->cap = 0;
}

static rabin_err_t poly_list_push(poly_list_t* L, const rpol_t* p, u64 m)
{
  if (L == NULL || p == NULL) return RABIN_ERR_NULL_PTR;

  if (L->count == L->cap) {
    u64 new_cap = (L->cap == 0) ? 4 : L->cap * 2;
    if (new_cap < L->cap) return RABIN_ERR_OVERFLOW;
    if (new_cap > SIZE_MAX / sizeof(rpol_t)) return RABIN_ERR_OVERFLOW;
    if (new_cap > SIZE_MAX / sizeof(u64)) return RABIN_ERR_OVERFLOW;
    rpol_t* np = realloc(L->polys, new_cap * sizeof(rpol_t));
    if (np == NULL) return RABIN_ERR_OUT_OF_MEMORY;
    L->polys = np;
    u64* nm = realloc(L->mults, new_cap * sizeof(u64));
    if (nm == NULL) return RABIN_ERR_OUT_OF_MEMORY;
    L->mults = nm;
    for (u64 i = L->cap; i < new_cap; i++) {
      L->polys[i].coeff = NULL;
      L->polys[i].size = 0;
      L->polys[i].deg = 0;
    }
    L->cap = new_cap;
  }

  rabin_err_t err = poly_assign(&L->polys[L->count], p);
  if (err == RABIN_SUCCESS) {
    L->mults[L->count] = m;
    L->count++;
  }
  return err;
}

/* True when p is the constant polynomial 1. Precondition: p is zero or
 * monic (poly_monic() output), so deg == 0 characterizes the value 1. */
static bool poly_is_one(const rpol_t* p)
{
  return p->deg == 0 && !poly_is_zero(p);
}

/* Scale p by the inverse of its leading coefficient, making it monic.
 * The zero polynomial is left unchanged; trailing zero coefficients are
 * trimmed first so the leading coefficient is nonzero. */
static rabin_err_t poly_monic(rpol_t* p, field_ctx_t* fc)
{
  if (p == NULL || fc == NULL) return RABIN_ERR_NULL_PTR;
  if (poly_is_zero(p)) return RABIN_SUCCESS;

  rz_t inv, t;
  rz_init(&inv);
  rz_init(&t);
  rabin_err_t err = rpol_trim(p);
  if (err == RABIN_SUCCESS) {
    err = field_inv(&inv, &p->coeff[p->deg], fc);
  }
  for (u64 j = 0; j <= p->deg && err == RABIN_SUCCESS; j++) {
    err = field_mul(&t, &inv, &p->coeff[j], fc);
    if (err == RABIN_SUCCESS) err = rz_copy(&p->coeff[j], &t);
  }
  rz_clear(&inv);
  rz_clear(&t);
  return err;
}

/* Check that fc's modulus is a prime < 2^64 and return it as a u64. */
static rabin_err_t field_prime_u64(u64* q_u64, field_ctx_t* fc)
{
  if (q_u64 == NULL || fc == NULL) return RABIN_ERR_NULL_PTR;
  if (fc->q->is_neg || rz_bit_length(fc->q) > 64) {
    return RABIN_ERR_INVALID_ARG;
  }
  if (!rz_bpsw(fc->q)) {
    return RABIN_ERR_INVALID_ARG;
  }
  *q_u64 = (fc->q->size == 0) ? 0 : fc->q->limbs[0];
  return RABIN_SUCCESS;
}

/* Copy p into *dst with every coefficient reduced mod q (field_in),
 * then verify that dst is monic of degree >= 1. */
static rabin_err_t field_poly_load(rpol_t* dst, const rpol_t* p,
                                   field_ctx_t* fc)
{
  if (dst == NULL || p == NULL || fc == NULL) return RABIN_ERR_NULL_PTR;
  if (p->deg == 0 || p->size <= p->deg) return RABIN_ERR_INVALID_ARG;

  rabin_err_t err = rpol_alloc(dst, p->deg);
  if (err != RABIN_SUCCESS) return err;

  rz_t one;
  rz_init(&one);
  for (u64 j = 0; j <= p->deg; j++) {
    err = field_in(&dst->coeff[j], &p->coeff[j], fc);
    if (err != RABIN_SUCCESS) break;
  }
  if (err == RABIN_SUCCESS) err = field_set_u64(&one, 1, fc);
  if (err == RABIN_SUCCESS) {
    if (!field_equal(&dst->coeff[p->deg], &one)) {
      err = RABIN_ERR_INVALID_ARG;
    }
  }
  if (err == RABIN_SUCCESS) dst->deg = p->deg;
  rz_clear(&one);
  return err;
}

/* r = p' (derivative) over F_q: the coefficient of x^{j-1} in r is
 * (j mod q) * p.coeff[j]. q_u64 is the prime modulus as a u64.
 * Trailing zero coefficients are trimmed. */
static rabin_err_t poly_fderive(rpol_t* r, const rpol_t* p, field_ctx_t* fc,
                                u64 q_u64)
{
  if (r == NULL || p == NULL || fc == NULL) return RABIN_ERR_NULL_PTR;

  if (p->deg == 0) {
    rabin_err_t err = rpol_alloc(r, 0);
    if (err == RABIN_SUCCESS) err = rz_set_u64(&r->coeff[0], 0);
    if (err == RABIN_SUCCESS) r->deg = 0;
    return err;
  }

  rabin_err_t err = rpol_alloc(r, p->deg - 1);
  if (err != RABIN_SUCCESS) return err;

  rz_t jp, ji, t;
  rz_init(&jp);
  rz_init(&ji);
  rz_init(&t);
  for (u64 j = 1; j <= p->deg; j++) {
    u64 jm = j % q_u64;
    if (jm == 0) {
      err = rz_set_u64(&r->coeff[j - 1], 0);
    } else {
      err = rz_set_u64(&jp, jm);
      if (err == RABIN_SUCCESS) err = field_in(&ji, &jp, fc);
      if (err == RABIN_SUCCESS) err = field_mul(&t, &ji, &p->coeff[j], fc);
      if (err == RABIN_SUCCESS) err = rz_copy(&r->coeff[j - 1], &t);
    }
    if (err != RABIN_SUCCESS) break;
  }
  if (err == RABIN_SUCCESS) {
    r->deg = p->deg - 1;
    err = rpol_trim(r);
  }
  rz_clear(&jp);
  rz_clear(&ji);
  rz_clear(&t);
  return err;
}

/* r = p^{1/q} over F_q. Requires p to lie in F_q[x^q] (every nonzero
 * coefficient at an exponent divisible by q); by Fermat's little
 * theorem the q-th root keeps the coefficients and divides the
 * exponents by q. Returns RABIN_ERR_INVALID_ARG otherwise. */
static rabin_err_t poly_qth_root(rpol_t* r, const rpol_t* p, u64 q_u64)
{
  if (r == NULL || p == NULL) return RABIN_ERR_NULL_PTR;

  i64 top = -1;
  for (i64 j = (i64)p->deg; j >= 0; j--) {
    if (!rz_is_zero(&p->coeff[j])) {
      if ((u64)j % q_u64 != 0) return RABIN_ERR_INVALID_ARG;
      if (top < 0) top = j;
    }
  }

  if (top < 0) { /* p is the zero polynomial */
    rabin_err_t err = rpol_alloc(r, 0);
    if (err == RABIN_SUCCESS) err = rz_set_u64(&r->coeff[0], 0);
    if (err == RABIN_SUCCESS) r->deg = 0;
    return err;
  }

  u64 root_deg = (u64)top / q_u64;
  rabin_err_t err = rpol_alloc(r, root_deg);
  if (err != RABIN_SUCCESS) return err;

  for (u64 j = 0; j <= root_deg; j++) {
    u64 src = j * q_u64;
    if (src <= p->deg && !rz_is_zero(&p->coeff[src])) {
      err = rz_copy(&r->coeff[j], &p->coeff[src]);
    } else {
      err = rz_set_u64(&r->coeff[j], 0);
    }
    if (err != RABIN_SUCCESS) return err;
  }
  r->deg = root_deg;
  return RABIN_SUCCESS;
}

/* Recursive core of Algorithm 3.110 (Yun's square-free factorization).
 * Appends to *out the pairs (c, m) with f = prod c^m; trivial components
 * (c = 1) are omitted. f must be monic of degree >= 1. */
static rabin_err_t sf_collect(poly_list_t* out, const rpol_t* f,
                              field_ctx_t* fc, u64 q_u64)
{
  if (out == NULL || f == NULL || fc == NULL) return RABIN_ERR_NULL_PTR;
  if (f->deg == 0) return RABIN_ERR_INVALID_ARG;

  rpol_t df = {0}, g = {0}, h = {0}, a = {0}, l = {0}, root = {0}, t = {0};
  rpol_init(&df);
  rpol_init(&g);
  rpol_init(&h);
  rpol_init(&a);
  rpol_init(&l);
  rpol_init(&root);
  rpol_init(&t);
  poly_list_t sub;
  poly_list_init(&sub);
  rabin_err_t err = poly_fderive(&df, f, fc, q_u64);

  if (err == RABIN_SUCCESS && poly_is_zero(&df)) {
    /* f lies in F_q[x^q], so f = root^q (handbook step 2): recurse on
     * the root and scale every multiplicity by q. */
    err = poly_qth_root(&root, f, q_u64);
    if (err == RABIN_SUCCESS) err = sf_collect(&sub, &root, fc, q_u64);
    if (err == RABIN_SUCCESS) {
      for (u64 k = 0; k < sub.count; k++) {
        if (sub.mults[k] > UINT64_MAX / q_u64) {
          err = RABIN_ERR_OVERFLOW;
          break;
        }
        err = poly_list_push(out, &sub.polys[k], sub.mults[k] * q_u64);
        if (err != RABIN_SUCCESS) break;
      }
    }
  } else if (err == RABIN_SUCCESS) {
    u64 i = 1;
    err = rpol_xgcd(&g, NULL, NULL, f, &df, fc);
    if (err == RABIN_SUCCESS) err = poly_monic(&g, fc);
    if (err == RABIN_SUCCESS) err = rpol_divmod(&h, NULL, f, &g, fc);
    if (err == RABIN_SUCCESS) err = poly_monic(&h, fc);

    while (err == RABIN_SUCCESS && !poly_is_one(&h)) {
      err = rpol_xgcd(&a, NULL, NULL, &h, &g, fc);
      if (err == RABIN_SUCCESS) err = poly_monic(&a, fc);
      if (err == RABIN_SUCCESS) err = rpol_divmod(&l, NULL, &h, &a, fc);
      if (err == RABIN_SUCCESS) err = poly_monic(&l, fc);
      if (err == RABIN_SUCCESS && !poly_is_one(&l)) {
        err = poly_list_push(out, &l, i);
      }
      i++;
      if (err == RABIN_SUCCESS) err = poly_assign(&h, &a);
      if (err == RABIN_SUCCESS) err = rpol_divmod(&t, NULL, &g, &a, fc);
      if (err == RABIN_SUCCESS) err = poly_assign(&g, &t);
      if (err == RABIN_SUCCESS) err = poly_monic(&g, fc);
    }

    if (err == RABIN_SUCCESS && !poly_is_one(&g)) {
      /* The remaining g carries only multiplicities divisible by q
       * (handbook step 2.3): g = root^q, recurse with scaling. */
      err = poly_qth_root(&root, &g, q_u64);
      if (err == RABIN_SUCCESS) err = sf_collect(&sub, &root, fc, q_u64);
      if (err == RABIN_SUCCESS) {
        for (u64 k = 0; k < sub.count; k++) {
          if (sub.mults[k] > UINT64_MAX / q_u64) {
            err = RABIN_ERR_OVERFLOW;
            break;
          }
          err = poly_list_push(out, &sub.polys[k], sub.mults[k] * q_u64);
          if (err != RABIN_SUCCESS) break;
        }
      }
    }
  }

  poly_list_clear(&sub);
  rpol_clear(&t);
  rpol_clear(&root);
  rpol_clear(&l);
  rpol_clear(&a);
  rpol_clear(&h);
  rpol_clear(&g);
  rpol_clear(&df);
  return err;
}

/* In-place reduced row echelon form over F_q. The first *rank rows of A
 * are in RREF; pivot_col[r] holds the pivot column of row r for
 * r < *rank. Entries are field elements in the internal representation. */
static rabin_err_t field_rref(rmat_t* A, u64* rank, u64* pivot_col,
                              field_ctx_t* fc)
{
  if (A == NULL || rank == NULL || pivot_col == NULL || fc == NULL)
    return RABIN_ERR_NULL_PTR;

  rz_t inv, t1, t2, tfac;
  rz_init(&inv);
  rz_init(&t1);
  rz_init(&t2);
  rz_init(&tfac);
  rabin_err_t err = RABIN_SUCCESS;
  u64 rk = 0;

  for (u64 col = 0; col < A->cols && rk < A->rows; col++) {
    u64 pr = A->rows; /* sentinel: no pivot found in this column */
    for (u64 r = rk; r < A->rows; r++) {
      if (!rz_is_zero(RMAT_GET(A, r, col))) {
        pr = r;
        break;
      }
    }
    if (pr == A->rows) continue; /* free column */

    if (pr != rk) {
      for (u64 c = 0; c < A->cols; c++) {
        rz_t tx = *RMAT_GET(A, rk, c);
        *RMAT_GET(A, rk, c) = *RMAT_GET(A, pr, c);
        *RMAT_GET(A, pr, c) = tx;
      }
    }

    err = field_inv(&inv, RMAT_GET(A, rk, col), fc);
    if (err != RABIN_SUCCESS) break;
    for (u64 c = 0; c < A->cols; c++) {
      err = field_mul(&t1, &inv, RMAT_GET(A, rk, c), fc);
      if (err == RABIN_SUCCESS) {
        err = rz_copy(RMAT_GET(A, rk, c), &t1);
      }
      if (err != RABIN_SUCCESS) break;
    }
    if (err != RABIN_SUCCESS) break;

    for (u64 r = 0; r < A->rows; r++) {
      if (r == rk) continue;
      rz_t* fcell = RMAT_GET(A, r, col);
      if (rz_is_zero(fcell)) continue;
      // Copy the multiplier out: A[r][col] is zeroed when c reaches
      // col, and must not be re-read for the remaining columns.
      err = rz_copy(&tfac, fcell);
      if (err != RABIN_SUCCESS) break;
      for (u64 c = 0; c < A->cols; c++) {
        err = field_mul(&t1, &tfac, RMAT_GET(A, rk, c), fc);
        if (err == RABIN_SUCCESS) {
          err = field_sub(&t2, RMAT_GET(A, r, c), &t1, fc);
        }
        if (err == RABIN_SUCCESS) {
          err = rz_copy(RMAT_GET(A, r, c), &t2);
        }
        if (err != RABIN_SUCCESS) break;
      }
      if (err != RABIN_SUCCESS) break;
    }
    if (err != RABIN_SUCCESS) break;

    pivot_col[rk] = col;
    rk++;
  }

  rz_clear(&inv);
  rz_clear(&t1);
  rz_clear(&t2);
  rz_clear(&tfac);
  *rank = rk;
  return err;
}

/* Basis of the null space of A over F_q: A (internal field elements) is
 * reduced in place to RREF; N receives a basis of {v : A v = 0} as rows
 * (t x cols with t = cols - rank, internal representation). */
static rabin_err_t field_nullspace(rmat_t* A, rmat_t* N, field_ctx_t* fc)
{
  if (A == NULL || N == NULL || fc == NULL) return RABIN_ERR_NULL_PTR;
  if (A->cols != 0 && A->cols > SIZE_MAX / sizeof(u64)) {
    return RABIN_ERR_OVERFLOW;
  }

  u64* pivot_col = malloc((A->cols ? A->cols : 1) * sizeof(u64));
  if (pivot_col == NULL) return RABIN_ERR_OUT_OF_MEMORY;

  u64 rank = 0;
  rabin_err_t err = field_rref(A, &rank, pivot_col, fc);

  u64 t = (err == RABIN_SUCCESS) ? (A->cols - rank) : 0;
  if (err == RABIN_SUCCESS) err = rmat_init(N, t, A->cols);

  if (err == RABIN_SUCCESS) {
    rz_t neg;
    rz_init(&neg);
    u64 k = 0;
    for (u64 col = 0; col < A->cols; col++) {
      bool is_pivot = false;
      for (u64 r = 0; r < rank; r++) {
        if (pivot_col[r] == col) {
          is_pivot = true;
          break;
        }
      }
      if (is_pivot) continue;

      /* Basis vector for the free column: 1 at col, -A[r][col] at the
       * pivot column of row r, zero at the other free columns. */
      err = field_set_u64(RMAT_GET(N, k, col), 1, fc);
      if (err == RABIN_SUCCESS) {
        for (u64 r = 0; r < rank; r++) {
          err = field_neg(&neg, RMAT_GET(A, r, col), fc);
          if (err == RABIN_SUCCESS) {
            err = rz_copy(RMAT_GET(N, k, pivot_col[r]), &neg);
          }
          if (err != RABIN_SUCCESS) break;
        }
      }
      if (err != RABIN_SUCCESS) break;
      k++;
    }
    rz_clear(&neg);
  }

  free(pivot_col);
  return err;
}

rabin_err_t rpol_squarefree(rmat_t* factors, rvec_t* exponents, const rpol_t* f,
                            field_ctx_t* fc)
{
  if (factors == NULL || exponents == NULL || f == NULL || fc == NULL)
    return RABIN_ERR_NULL_PTR;

  rabin_err_t err = rmat_init(factors, 0, 0);
  if (err == RABIN_SUCCESS) err = rvec_init_dynamic(exponents);

  u64 q_u64 = 0;
  if (err == RABIN_SUCCESS) err = field_prime_u64(&q_u64, fc);

  rpol_t fin = {0};
  rpol_init(&fin);
  poly_list_t list;
  poly_list_init(&list);

  if (err == RABIN_SUCCESS) err = field_poly_load(&fin, f, fc);
  if (err == RABIN_SUCCESS) err = sf_collect(&list, &fin, fc, q_u64);

  if (err == RABIN_SUCCESS) {
    if (list.count == 0) {
      err = RABIN_ERR_INVALID_ARG; /* cannot happen for valid input */
    } else {
      u64 width = 1;
      for (u64 k = 0; k < list.count; k++) {
        width = RZ_MAX(width, list.polys[k].deg + 1);
      }
      err = rmat_init(factors, list.count, width);
      if (err == RABIN_SUCCESS) {
        rz_t e;
        rz_init(&e);
        for (u64 k = 0; k < list.count; k++) {
          for (u64 j = 0; j <= list.polys[k].deg; j++) {
            err =
                field_out(RMAT_GET(factors, k, j), &list.polys[k].coeff[j], fc);
            if (err != RABIN_SUCCESS) break;
          }
          if (err == RABIN_SUCCESS) err = rz_set_u64(&e, list.mults[k]);
          if (err == RABIN_SUCCESS) err = rvec_append(exponents, &e);
          if (err != RABIN_SUCCESS) break;
        }
        rz_clear(&e);
      }
    }
  }

  if (err != RABIN_SUCCESS) {
    rmat_clear(factors);
    rvec_clear(exponents);
  }

  poly_list_clear(&list);
  rpol_clear(&fin);
  return err;
}

rabin_err_t rpol_berlekamp(rmat_t* factors, const rpol_t* f, field_ctx_t* fc)
{
  if (factors == NULL || f == NULL || fc == NULL) return RABIN_ERR_NULL_PTR;

  rabin_err_t err = rmat_init(factors, 0, 0);

  u64 q_u64 = 0;
  if (err == RABIN_SUCCESS) err = field_prime_u64(&q_u64, fc);

  rpol_t fin = {0}, df = {0}, g = {0};
  rpol_init(&fin);
  rpol_init(&df);
  rpol_init(&g);

  rpol_t x = {0}, xq = {0}, pow = {0}, nxt = {0}, v = {0}, w = {0}, gc = {0};
  rpol_init(&x);
  rpol_init(&xq);
  rpol_init(&pow);
  rpol_init(&nxt);
  rpol_init(&v);
  rpol_init(&w);
  rpol_init(&gc);

  rz_t qrz = {0}, one = {0}, aint = {0}, t1 = {0};
  rz_init(&qrz);
  rz_init(&one);
  rz_init(&aint);
  rz_init(&t1);

  poly_ring_t ring = {0};
  bool ring_open = false;
  rmat_t A = {0}, N = {0};
  poly_list_t list, next;
  poly_list_init(&list);
  poly_list_init(&next);

  if (err == RABIN_SUCCESS) err = field_poly_load(&fin, f, fc);

  /* Square-free check: gcd(f, f') must be constant. */
  if (err == RABIN_SUCCESS) err = poly_fderive(&df, &fin, fc, q_u64);
  if (err == RABIN_SUCCESS) err = rpol_xgcd(&g, NULL, NULL, &fin, &df, fc);
  if (err == RABIN_SUCCESS) err = poly_monic(&g, fc);
  if (err == RABIN_SUCCESS && g.deg >= 1) err = RABIN_ERR_INVALID_ARG;

  u64 n = fin.deg;

  /* Build the Frobenius matrix A = M - I_n whose column i holds
   * x^{iq} mod fin (the fixed space of v -> v^q is null(A)). */
  if (err == RABIN_SUCCESS) {
    err = poly_ring_init(&ring, &fin, fc);
    ring_open = true;
  }
  if (err == RABIN_SUCCESS) err = rmat_init(&A, n, n);
  if (err == RABIN_SUCCESS) err = field_set_u64(&one, 1, fc);
  if (err == RABIN_SUCCESS) err = rz_set_u64(&qrz, q_u64);
  if (err == RABIN_SUCCESS) {
    err = rpol_alloc(&x, 1);
    if (err == RABIN_SUCCESS) err = rz_set_u64(&x.coeff[0], 0);
    if (err == RABIN_SUCCESS) err = field_set_u64(&x.coeff[1], 1, fc);
    if (err == RABIN_SUCCESS) x.deg = 1;
  }
  if (err == RABIN_SUCCESS) err = poly_ring_pow(&xq, &x, &qrz, &ring);
  if (err == RABIN_SUCCESS) {
    err = rpol_alloc(&pow, 0);
    if (err == RABIN_SUCCESS) err = field_set_u64(&pow.coeff[0], 1, fc);
    if (err == RABIN_SUCCESS) pow.deg = 0;
  }
  if (err == RABIN_SUCCESS) {
    for (u64 i = 0; i < n; i++) {
      for (u64 j = 0; j <= pow.deg && j < n; j++) {
        if (!rz_is_zero(&pow.coeff[j])) {
          err = rz_copy(RMAT_GET(&A, j, i), &pow.coeff[j]);
        }
        if (err != RABIN_SUCCESS) break;
      }
      if (err != RABIN_SUCCESS) break;
      /* Diagonal entry: A[i][i] -= 1 */
      err = field_sub(&t1, RMAT_GET(&A, i, i), &one, fc);
      if (err == RABIN_SUCCESS) {
        err = rz_copy(RMAT_GET(&A, i, i), &t1);
      }
      if (err != RABIN_SUCCESS) break;
      if (i + 1 < n) {
        err = poly_ring_mul(&nxt, &pow, &xq, &ring);
        if (err == RABIN_SUCCESS) err = poly_assign(&pow, &nxt);
      }
    }
  }

  if (err == RABIN_SUCCESS) err = field_nullspace(&A, &N, fc);

  /* Factor set F = {f}; split every h of degree > 1 by the gcds
   * gcd(h, v_i - alpha), alpha running over F_q (handbook step 5). */
  if (err == RABIN_SUCCESS) err = poly_list_push(&list, &fin, 0);

  if (err == RABIN_SUCCESS) {
    u64 t = N.rows;
    for (u64 i = 0; i < t; i++) {
      /* v = polynomial with the coefficients of row i of N */
      err = rpol_alloc(&v, n - 1);
      if (err == RABIN_SUCCESS) {
        for (u64 j = 0; j < n; j++) {
          err = rz_copy(&v.coeff[j], RMAT_GET(&N, i, j));
        }
        if (err == RABIN_SUCCESS) v.deg = n - 1;
        if (err == RABIN_SUCCESS) err = rpol_trim(&v);
      }
      if (err != RABIN_SUCCESS) break;

      for (u64 hk = 0; hk < list.count; hk++) {
        rpol_t* h = &list.polys[hk];
        if (h->deg <= 1) {
          err = poly_list_push(&next, h, 0); /* already irreducible */
          if (err != RABIN_SUCCESS) break;
          continue;
        }
        u64 before = next.count;
        for (u64 alpha = 0; alpha < q_u64; alpha++) {
          err = field_set_u64(&aint, alpha, fc);
          if (err == RABIN_SUCCESS) err = rpol_alloc(&w, n - 1);
          if (err == RABIN_SUCCESS) {
            err = field_sub(&t1, &v.coeff[0], &aint, fc);
            if (err == RABIN_SUCCESS) err = rz_copy(&w.coeff[0], &t1);
            if (err == RABIN_SUCCESS) {
              for (u64 j = 1; j < n; j++) {
                err = rz_copy(&w.coeff[j], &v.coeff[j]);
              }
            }
            if (err == RABIN_SUCCESS) w.deg = n - 1;
            if (err == RABIN_SUCCESS) err = rpol_trim(&w);
          }
          if (err != RABIN_SUCCESS) break;
          if (poly_is_zero(&w) || w.deg == 0) continue; /* constant: no split */

          err = rpol_xgcd(&gc, NULL, NULL, h, &w, fc);
          if (err == RABIN_SUCCESS) err = poly_monic(&gc, fc);
          if (err == RABIN_SUCCESS && gc.deg >= 1) {
            err = poly_list_push(&next, &gc, 0);
          }
          if (err != RABIN_SUCCESS) break;
        }
        if (err != RABIN_SUCCESS) break;
        if (next.count == before) {
          /* Only possible when every basis vector is constant (f
           * irreducible with a one-dimensional null space): keep h. */
          err = poly_list_push(&next, h, 0);
          if (err != RABIN_SUCCESS) break;
        }
      }
      if (err != RABIN_SUCCESS) break;

      poly_list_clear(&list);
      list = next;
      poly_list_init(&next);
    }
  }

  if (err == RABIN_SUCCESS) {
    if (list.count == 0) {
      err = RABIN_ERR_INVALID_ARG; /* cannot happen for valid input */
    } else {
      u64 width = 1;
      for (u64 k = 0; k < list.count; k++) {
        width = RZ_MAX(width, list.polys[k].deg + 1);
      }
      err = rmat_init(factors, list.count, width);
      if (err == RABIN_SUCCESS) {
        for (u64 k = 0; k < list.count; k++) {
          for (u64 j = 0; j <= list.polys[k].deg; j++) {
            err =
                field_out(RMAT_GET(factors, k, j), &list.polys[k].coeff[j], fc);
            if (err != RABIN_SUCCESS) break;
          }
          if (err != RABIN_SUCCESS) break;
        }
      }
    }
  }

  if (err != RABIN_SUCCESS) {
    rmat_clear(factors);
  }

  poly_list_clear(&list);
  poly_list_clear(&next);
  rmat_clear(&N);
  rmat_clear(&A);
  if (ring_open) poly_ring_clear(&ring);
  rpol_clear(&gc);
  rpol_clear(&w);
  rpol_clear(&v);
  rpol_clear(&nxt);
  rpol_clear(&pow);
  rpol_clear(&xq);
  rpol_clear(&x);
  rz_clear(&t1);
  rz_clear(&aint);
  rz_clear(&one);
  rz_clear(&qrz);
  rpol_clear(&g);
  rpol_clear(&df);
  rpol_clear(&fin);
  return err;
}
