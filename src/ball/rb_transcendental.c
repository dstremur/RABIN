/*
 * rb_transcendental.c
 *
 * Exp and natural logarithm for the ball layer.
 *
 * Both routines reduce the argument so that a fast convergent series can
 * be evaluated with interval (ball) semantics: since every ball
 * operation is an inclusion, the series evaluated on the reduced BALL
 * already encloses exp/ln of every member of the input ball; the only
 * approximation is the truncated tail, which is charged exactly.
 *
 *   exp(x): k = round(mid(x) / ln 2), y = x - k*ln2, so |y| < 1 (or the
 *       input is rejected as too loose), then exp(y) = sum y^n/n! with
 *       tail bound |t_n|/n for n >= 1 (ratio |t_{j+1}|/|t_j| = |y|/(j+1)
 *       < 1/(n+1)), finally multiply by 2^k exactly. |k| <= 2^24.
 *   ln(x):  x = 2^k * p, k = floor(log2 mid(x)), p in [1, 2); then
 *       ln(p) = 2*atanh(z), z = (p-1)/(p+1) in [0, 1/3), with series
 *       z + z^3/3 + z^5/5 + ... and tail <= 2|t_n| for |z| <= 3/4
 *       (ratio |t_{j+1}|/|t_j| <= |z|^2 * (2j+1)/(2j+3) <= 9/16).
 *       Domain: x strictly positive, else poison + INVALID_ARG.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "../../include/rabin_errors.h"
#include "rb_internal.h"

/* exp() refuses reductions beyond |k| = 2^24 (keeps result exponents and
 * all shift amounts comfortably inside i64). */
#define TRSC_K_MAX (1u << 24)

/* The series costs O(w^2) per term with ~w/ln(w) terms, so a single call
 * grows superlinearly: past 2^16 working bits it takes minutes-to-hours,
 * and everything beyond RB_ARITH_MAX_SHIFT (2^24) fails outright in the
 * ball-arithmetic layer. Cap prec so every accepted call stays bounded
 * to worst-case seconds. */
#define TRSC_MAX_PREC (UINT64_C(1) << 16)

/* floor of the dyadic midpoint mid = m * 2^e, as an i64.
 * RABIN_ERR_OVERFLOW when the value does not fit. */
static rabin_err_t ball_mid_floor_i64(i64* out, const rb_t* b)
{
  if (rz_is_zero(&b->m)) {
    *out = 0;
    return RABIN_SUCCESS;
  }
  const bool neg = b->m.is_neg;
  i64 bits = rz_bit_length(&b->m);
  i64 e = b->e;

  if (e >= 0) {
    if (bits + e > 63) return RABIN_ERR_OVERFLOW;
    uint64_t v = b->m.limbs[0] << (unsigned)e; /* bits+e <= 63 */
    *out = neg ? (i64)(0 - v) : (i64)v;
    return RABIN_SUCCESS;
  }

  /* e < 0: floor of |m| * 2^e is (|m| >> -e); a negative midpoint needs
   * the fractional remainder pushed one more unit down. */
  if (bits <= -e) {
    /* 0 < |mid| < 1: floor is 0, or -1 when negative. */
    *out = neg ? -1 : 0;
    return RABIN_SUCCESS;
  }
  if (bits + e > 63) return RABIN_ERR_OVERFLOW;

  rz_t A = {0}, T = {0}, T2 = {0};
  rabin_err_t err = rz_init_multi(&A, &T, &T2, NULL);
  if (err != RABIN_SUCCESS) return err;
  err = rz_copy(&A, &b->m);
  if (err == RABIN_SUCCESS) A.is_neg = false;
  if (err == RABIN_SUCCESS) err = rz_rshift(&T, &A, (int)(-e));
  if (err == RABIN_SUCCESS) {
    err = rz_lshift(&T2, &T, (int)(-e));
    if (err == RABIN_SUCCESS && neg && rz_cmp(&T2, &A) != 0) {
      rz_t one = {0};
      err = rz_init(&one);
      if (err == RABIN_SUCCESS) {
        err = rz_set_u64(&one, 1);
        if (err == RABIN_SUCCESS) err = rz_add(&T, &T, &one);
      }
      rz_clear(&one);
    }
  }
  if (err == RABIN_SUCCESS) *out = neg ? -(i64)T.limbs[0] : (i64)T.limbs[0];
  rz_clear_multi(&A, &T, &T2, NULL);
  return err;
}

rabin_err_t rb_exp(rb_t* r, const rb_t* x, u64 prec)
{
  if (r == NULL || x == NULL) return RABIN_ERR_NULL_PTR;
  if (prec == 0 || prec > TRSC_MAX_PREC) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }

  u64 w = prec + rb_guard_bits(prec) + 12;
  rb_t L = {{0}, 0, 0, 0}, q = {{0}, 0, 0, 0}, h = {{0}, 0, 0, 0};
  rb_t kb = {{0}, 0, 0, 0}, prod = {{0}, 0, 0, 0}, y = {{0}, 0, 0, 0};
  rb_t ya = {{0}, 0, 0, 0}, one = {{0}, 0, 0, 0}, tol = {{0}, 0, 0, 0};
  rb_t S = {{0}, 0, 0, 0}, t = {{0}, 0, 0, 0}, nb = {{0}, 0, 0, 0};
  rb_t at = {{0}, 0, 0, 0}, ch = {{0}, 0, 0, 0}, nAt = {{0}, 0, 0, 0};
  rabin_err_t err = rb_init_multi(&L, &q, &h, &kb, &prod, &y, &ya, &one, &tol,
                                  &S, &t, &nb, &at, &ch, &nAt, NULL);
  if (err != RABIN_SUCCESS) {
    ball_poison(r);
    return err;
  }

  /* k = floor(mid(x)/ln2 + 1/2), using a ball ln2 (exact ln2 lies in it). */
  if (err == RABIN_SUCCESS) err = rb_set_ln2(&L, w);
  if (err == RABIN_SUCCESS) {
    err = rb_div(&q, x, &L, w);
    if (err == RABIN_SUCCESS) {
      err = rb_set_u64(&h, 1);
      if (err == RABIN_SUCCESS) err = rb_div_2exp(&h, &h, 1);
      if (err == RABIN_SUCCESS) err = rb_add(&q, &q, &h, w);
    }
  }
  i64 k = 0;
  if (err == RABIN_SUCCESS) err = ball_mid_floor_i64(&k, &q);
  if (err == RABIN_SUCCESS && (k > (i64)TRSC_K_MAX || k < -(i64)TRSC_K_MAX))
    err = RABIN_ERR_OVERFLOW;

  /* y = x - k*ln2 must reduce to radius-bounded |y| < 1. */
  if (err == RABIN_SUCCESS) {
    err = rb_set_i64(&kb, k);
    if (err == RABIN_SUCCESS) err = rb_mul(&prod, &kb, &L, w);
    if (err == RABIN_SUCCESS) err = rb_sub(&y, x, &prod, w);
    if (err == RABIN_SUCCESS) err = rb_abs(&ya, &y);
    if (err == RABIN_SUCCESS) {
      err = rb_set_u64(&one, 1);
      int c;
      if (err == RABIN_SUCCESS) err = rb_cmp(&c, &ya, &one);
      if (err == RABIN_SUCCESS && c != -1) err = RABIN_ERR_INVALID_ARG;
    }
  }

  /* exp(y) = sum y^n/n! as interval arithmetic on the ball y. */
  if (err == RABIN_SUCCESS) {
    err = rb_set_u64(&tol, 1);
    if (err == RABIN_SUCCESS) err = rb_div_2exp(&tol, &tol, w + 2);
    if (err == RABIN_SUCCESS) err = rb_set_u64(&S, 1);
    if (err == RABIN_SUCCESS) err = rb_set_u64(&t, 1);
    bool done = false;
    u64 n_max = w / 2 + 128; /* |t_n| <= 1/n! since |y| < 1 */
    for (u64 n = 1; err == RABIN_SUCCESS && n <= n_max; n++) {
      err = rb_mul(&t, &t, &y, w);
      if (err == RABIN_SUCCESS) err = rb_set_u64(&nb, n);
      if (err == RABIN_SUCCESS) err = rb_div(&t, &t, &nb, w);
      if (err == RABIN_SUCCESS) err = rb_add(&S, &S, &t, w);
      if (err == RABIN_SUCCESS) {
        err = rb_abs(&at, &t);
        int c;
        if (err == RABIN_SUCCESS) err = rb_cmp(&c, &at, &tol);
        if (err == RABIN_SUCCESS && (c == -1 || c == 0)) done = true;
      }
      if (err == RABIN_SUCCESS && done) break;
    }
    if (err == RABIN_SUCCESS && !done) err = RABIN_ERR_OVERFLOW;

    /* Tail after term n: ratio < 1/(n+1), so |tail| <= |t_n|/n <= |t_n|.
     * Charge it as the symmetric interval +/-|t_n| widened to +/-2|t_n|. */
    if (err == RABIN_SUCCESS) {
      err = rb_mul_2exp(&nAt, &at, 1);
      if (err == RABIN_SUCCESS) err = rb_neg(&at, &nAt);
      if (err == RABIN_SUCCESS) err = rb_set_interval(&ch, &at, &nAt, w + 2);
      if (err == RABIN_SUCCESS) err = rb_add(&S, &S, &ch, w);
    }

    /* Exact scale by 2^k, then one outward round to prec. */
    if (err == RABIN_SUCCESS) {
      if (k >= 0) {
        err = rb_mul_2exp(&S, &S, (u64)k);
      } else {
        err = rb_div_2exp(&S, &S, (u64)(-(k + 1)) + 1u);
      }
      if (err == RABIN_SUCCESS) err = rb_round(r, &S, prec);
    }
  }

  rb_clear_multi(&L, &q, &h, &kb, &prod, &y, &ya, &one, &tol, &S, &t, &nb, &at,
                 &ch, &nAt, NULL);
  if (err != RABIN_SUCCESS) ball_poison(r);
  return err;
}

rabin_err_t rb_ln(rb_t* r, const rb_t* a, u64 prec)
{
  if (r == NULL || a == NULL) return RABIN_ERR_NULL_PTR;
  if (prec == 0 || prec > TRSC_MAX_PREC) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  if (!rb_is_pos(a)) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }

  u64 w = prec + rb_guard_bits(prec) + 12;

  /* k = floor(log2 mid(a)); mid > 0 because the ball is strictly so. */
  i64 bits = rz_bit_length(&a->m);
  i64 k = bits - 1 + a->e;
  if (k > (i64)TRSC_K_MAX || k < -(i64)TRSC_K_MAX) {
    ball_poison(r);
    return RABIN_ERR_OVERFLOW;
  }

  rb_t p = {{0}, 0, 0, 0}, one = {{0}, 0, 0, 0}, z = {{0}, 0, 0, 0};
  rb_t za = {{0}, 0, 0, 0}, cap = {{0}, 0, 0, 0}, z2 = {{0}, 0, 0, 0};
  rb_t acc = {{0}, 0, 0, 0}, t = {{0}, 0, 0, 0}, nb = {{0}, 0, 0, 0};
  rb_t u = {{0}, 0, 0, 0};
  rb_t at = {{0}, 0, 0, 0}, nAt = {{0}, 0, 0, 0}, ch = {{0}, 0, 0, 0};
  rb_t L = {{0}, 0, 0, 0}, kb = {{0}, 0, 0, 0}, prod = {{0}, 0, 0, 0};
  rb_t acc2 = {{0}, 0, 0, 0}, tol = {{0}, 0, 0, 0};
  rabin_err_t err =
      rb_init_multi(&p, &one, &z, &za, &cap, &z2, &acc, &t, &nb, &u, &at, &nAt,
                    &ch, &L, &kb, &prod, &acc2, &tol, NULL);
  if (err != RABIN_SUCCESS) {
    ball_poison(r);
    return err;
  }

  /* p = a * 2^-k (exact), z = (p - 1) / (p + 1). */
  if (err == RABIN_SUCCESS) {
    if (k >= 0) {
      err = rb_div_2exp(&p, a, (u64)k);
    } else {
      err = rb_mul_2exp(&p, a, (u64)(-(k + 1)) + 1u);
    }
    if (err == RABIN_SUCCESS) err = rb_set_u64(&one, 1);
    if (err == RABIN_SUCCESS) {
      rb_t lo = {{0}, 0, 0, 0}, hi = {{0}, 0, 0, 0};
      err = rb_init_multi(&lo, &hi, NULL);
      if (err == RABIN_SUCCESS) err = rb_sub(&lo, &p, &one, w);
      if (err == RABIN_SUCCESS) err = rb_add(&hi, &p, &one, w);
      if (err == RABIN_SUCCESS) err = rb_div(&z, &lo, &hi, w);
      rb_clear_multi(&lo, &hi, NULL);
    }
    /* Require |z| <= 3/4: guaranteed for tight balls (z < 1/3); loose
     * inputs whose band spans a wide multiplicative range are rejected. */
    if (err == RABIN_SUCCESS) {
      err = rb_abs(&za, &z);
      if (err == RABIN_SUCCESS) err = rb_set_u64(&cap, 3);
      if (err == RABIN_SUCCESS) err = rb_div_2exp(&cap, &cap, 2);
      int c;
      if (err == RABIN_SUCCESS) err = rb_cmp(&c, &za, &cap);
      if (err == RABIN_SUCCESS && c != -1) err = RABIN_ERR_INVALID_ARG;
    }
  }

  /* ln(p) = 2*atanh(z) = 2*(z + z^3/3 + z^5/5 + ...), on the ball. */
  if (err == RABIN_SUCCESS) {
    err = rb_mul(&z2, &z, &z, w);
    if (err == RABIN_SUCCESS) err = rb_set_u64(&tol, 1);
    if (err == RABIN_SUCCESS) err = rb_div_2exp(&tol, &tol, w + 2);
    if (err == RABIN_SUCCESS) err = rb_set(&acc, &z);
    if (err == RABIN_SUCCESS) err = rb_set(&t, &z);
    bool done = false;
    u64 n_max = 2 * w + 64; /* |t_n| <= (3/4)^(2n+1) */
    for (u64 n = 1; err == RABIN_SUCCESS && n <= n_max; n++) {
      err = rb_mul(&t, &t, &z2, w); /* pure power z^(2n+1) */
      if (err == RABIN_SUCCESS) err = rb_set_u64(&nb, 2 * n + 1);
      if (err == RABIN_SUCCESS) err = rb_div(&u, &t, &nb, w);
      if (err == RABIN_SUCCESS) err = rb_add(&acc, &acc, &u, w);
      if (err == RABIN_SUCCESS) {
        err = rb_abs(&at, &u);
        int c;
        if (err == RABIN_SUCCESS) err = rb_cmp(&c, &at, &tol);
        if (err == RABIN_SUCCESS && (c == -1 || c == 0)) done = true;
      }
      if (err == RABIN_SUCCESS && done) break;
    }
    if (err == RABIN_SUCCESS && !done) err = RABIN_ERR_OVERFLOW;

    /* Tail ratio <= 9/16: |tail| <= |u_n| * (9/16)/(1 - 9/16) < 1.3|u_n|;
     * charge the symmetric interval +/-2|u_n|. */
    if (err == RABIN_SUCCESS) {
      err = rb_mul_2exp(&nAt, &at, 1);
      if (err == RABIN_SUCCESS) err = rb_neg(&at, &nAt);
      if (err == RABIN_SUCCESS) err = rb_set_interval(&ch, &at, &nAt, w + 2);
      if (err == RABIN_SUCCESS) err = rb_add(&acc, &acc, &ch, w);
    }

    /* ln(a) = k*ln2 + 2*atanh(z); ln2 as ball, 2* via shift, add, round. */
    if (err == RABIN_SUCCESS) {
      err = rb_set_ln2(&L, w);
      if (err == RABIN_SUCCESS) err = rb_set_i64(&kb, k);
      if (err == RABIN_SUCCESS) err = rb_mul(&prod, &kb, &L, w);
      if (err == RABIN_SUCCESS) err = rb_mul_2exp(&acc2, &acc, 1);
      if (err == RABIN_SUCCESS) err = rb_add(&prod, &prod, &acc2, w);
      if (err == RABIN_SUCCESS) err = rb_round(r, &prod, prec);
    }
  }

  rb_clear_multi(&p, &one, &z, &za, &cap, &z2, &acc, &t, &nb, &u, &at, &nAt,
                 &ch, &L, &kb, &prod, &acc2, &tol, NULL);
  if (err != RABIN_SUCCESS) ball_poison(r);
  return err;
}
