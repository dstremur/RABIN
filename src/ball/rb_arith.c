/*
 * rb_arith.c
 *
 * Arithmetic for the rb (ball) module: add, sub, mul, sqr, div, inv,
 * sqrt, and integer powers. Every operation computes the exact dyadic
 * result of the midpoint formula, charges a rigorous radius
 * (propagated input radii + one conservative truncation charge per
 * operation), then rounds the midpoint to prec bits.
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

#include <stdint.h>

#include "rb_internal.h"

/* Local allocation guard for shifts (mirrors rb.c). */
#define RB_ARITH_MAX_SHIFT (1u << 24)

/* Exponent gap beyond which an addend's whole magnitude is folded into
 * the radius instead of being aligned into the mantissa sum. */
#define RB_ABSORB_GAP 80

/* Left- or right-shift x in place by sh, with overflow guards. A right
 * shift beyond x's bit length collapses to zero (exact for floors). */
static rabin_err_t rz_shift(rz_t* x, i64 sh)
{
  if (sh == 0) return RABIN_SUCCESS;
  if (sh > 0) {
    if (sh > (i64)RB_ARITH_MAX_SHIFT) return RABIN_ERR_OVERFLOW;
    return rz_lshift(x, x, (int)sh);
  }
  i64 n = (i64)rb_bits(x);
  if (0 - sh >= n) return rz_set_u64(x, 0);
  return rz_rshift(x, x, (int)(0 - sh));
}

/* --- add / sub ----------------------------------------------------------- */

/* r = am * 2^ea + bm * 2^eb +/- (ra + rb), rounded to prec bits.
 * When one addend's magnitude is far below the other's, its proven
 * magnitude bound (mantissa + radius) is folded into the radius; this
 * keeps mantissa alignment shifts bounded. */
static rabin_err_t ball_add_core(rb_t* r, const rb_t* a, const rz_t* bm, i64 eb,
                                 const rb_mag_t* ra, const rb_mag_t* rbm,
                                 u64 prec)
{
  rb_mag_t rad;
  rb_mag_zero(&rad);
  rb_mag_add_up(&rad, ra, rbm);

  const bool az = rz_is_zero(&a->m);
  const bool bz = rz_is_zero(bm);
  const i64 uea = az ? INT64_MIN : i64_add_clamped(a->e, (i64)rb_bits(&a->m));
  const i64 ueb = bz ? INT64_MIN : i64_add_clamped(eb, (i64)rb_bits(bm));
  /* Absorption thresholds ue - prec - RB_ABSORB_GAP. Exponents are
   * bounded by RB_EXP_MIN/MAX (±2^53), so uea/ueb differ by at most
   * ~2^54 plus mantissa bits: any prec at or above 2^55 always absorbs.
   * Saturating prec there keeps the threshold arithmetic in i64 without
   * overflow for arbitrarily large prec. */
  const i64 prec_sat =
      prec > (u64)(INT64_C(1) << 55) ? (INT64_C(1) << 55) : (i64)prec;
  const i64 thr_a =
      i64_sub_clamped(i64_sub_clamped(ueb, prec_sat), RB_ABSORB_GAP);
  const i64 thr_b =
      i64_sub_clamped(i64_sub_clamped(uea, prec_sat), RB_ABSORB_GAP);

  /* TLS scratch mantissas: zero-initialized (rz_init state), kept warm
   * across calls and never cleared, so hot-path add/sub perform no
   * allocation once the buffers have grown to the working size. All
   * rz_add / rz_shift calls use non-aliasing operands (the core
   * allocates an internal temp when the result aliases an input). */
  static __thread rz_t mid, T, S;
  rabin_err_t err = RABIN_SUCCESS;
  i64 e = 0;

  if (az && bz) {
    /* Zero + zero: the exact zero mantissa carries ra + rb. */
    err = rz_copy(&mid, bm); /* bm is zero */
    if (err != RABIN_SUCCESS) return err;
  } else if (az || (!bz && uea <= thr_a)) {
    /* The a-mantissa is zero or negligible: fold |a| into the radius
     * and take b as the result mantissa. */
    if (!az) {
      rb_mag_t ma, t;
      err = rb_mag_from_rz_up(&ma, &a->m, a->e);
      if (err == RABIN_SUCCESS) {
        rb_mag_add_up(&t, &ma, ra);
        rb_mag_add_up(&rad, &rad, &t);
      }
      if (err != RABIN_SUCCESS) return err;
    }
    err = rz_copy(&mid, bm);
    e = eb;
  } else if (bz || ueb <= thr_b) {
    /* Symmetric: fold |b| into the radius, keep a's mantissa. */
    if (!bz) {
      rb_mag_t mb, t;
      err = rb_mag_from_rz_up(&mb, bm, eb);
      if (err == RABIN_SUCCESS) {
        rb_mag_add_up(&t, &mb, rbm);
        rb_mag_add_up(&rad, &rad, &t);
      }
      if (err != RABIN_SUCCESS) return err;
    }
    err = rz_copy(&mid, &a->m);
    e = a->e;
  } else {
    /* Exact aligned mantissa sum. With the gap ruled out above, the
     * alignment shift is bounded by prec + RB_ABSORB_GAP + bits(other),
     * but prec itself is uncapped, so guard the shifts explicitly:
     * rz_lshift takes an int and materializing more than
     * RB_ARITH_MAX_SHIFT bits is refused, matching ball_truncate. */
    i64 ne = a->e < eb ? a->e : eb;
    i64 sh_b, sh_a;
    if (!i64_sub_checked(eb, ne, &sh_b) || !i64_sub_checked(a->e, ne, &sh_a) ||
        sh_b > (i64)RB_ARITH_MAX_SHIFT || sh_a > (i64)RB_ARITH_MAX_SHIFT)
      return RABIN_ERR_OVERFLOW;
    err = rz_lshift(&mid, bm, (int)sh_b);
    if (err == RABIN_SUCCESS) err = rz_lshift(&T, &a->m, (int)sh_a);
    if (err == RABIN_SUCCESS) err = rz_add(&S, &mid, &T);
    if (err == RABIN_SUCCESS) rz_swap(&mid, &S);
    e = ne;
    if (err != RABIN_SUCCESS) return err;
  }

  err = ball_truncate(&e, &mid, &rad, e, prec);
  if (err == RABIN_SUCCESS) err = ball_store(r, &mid, e, &rad);
  return err;
}

rabin_err_t rb_add(rb_t* r, const rb_t* a, const rb_t* b, u64 prec)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  if (a == NULL || b == NULL) {
    ball_poison(r);
    return RABIN_ERR_NULL_PTR;
  }
  if (prec == 0) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  rb_mag_t ra = {a->rm, a->re}, rbm = {b->rm, b->re};
  rabin_err_t err = ball_add_core(r, a, &b->m, b->e, &ra, &rbm, prec);
  if (err != RABIN_SUCCESS) ball_poison(r);
  return err;
}

rabin_err_t rb_sub(rb_t* r, const rb_t* a, const rb_t* b, u64 prec)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  if (a == NULL || b == NULL) {
    ball_poison(r);
    return RABIN_ERR_NULL_PTR;
  }
  if (prec == 0) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  rb_mag_t ra = {a->rm, a->re}, rbm = {b->rm, b->re};
  /* Negate b's mantissa into a TLS scratch (warm limbs, never cleared);
   * the radius is unchanged. */
  static __thread rz_t NB;
  rabin_err_t err = rz_copy(&NB, &b->m);
  if (err == RABIN_SUCCESS) {
    if (!rz_is_zero(&NB)) NB.is_neg = !NB.is_neg;
    err = ball_add_core(r, a, &NB, b->e, &ra, &rbm, prec);
  }
  if (err != RABIN_SUCCESS) ball_poison(r);
  return err;
}

/* --- mul / sqr ----------------------------------------------------------- */

rabin_err_t rb_mul(rb_t* r, const rb_t* a, const rb_t* b, u64 prec)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  if (a == NULL || b == NULL) {
    ball_poison(r);
    return RABIN_ERR_NULL_PTR;
  }
  if (prec == 0) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  rb_mag_t ma, mb, ra = {a->rm, a->re}, rbm = {b->rm, b->re};
  rb_mag_t t1, t2, t3, rad;
  rb_mag_zero(&rad);
  rabin_err_t err = rb_mag_from_rz_up(&ma, &a->m, a->e);
  if (err == RABIN_SUCCESS) err = rb_mag_from_rz_up(&mb, &b->m, b->e);
  if (err == RABIN_SUCCESS) {
    /* |a*b - ma*mb * 2^(ea+eb)| <= |ma|*rb + |mb|*ra + ra*rb */
    rb_mag_mul_up(&t1, &ma, &rbm);
    rb_mag_mul_up(&t2, &mb, &ra);
    rb_mag_mul_up(&t3, &ra, &rbm);
    rb_mag_add_up(&rad, &t1, &t2);
    rb_mag_add_up(&rad, &rad, &t3);
  }
  /* TLS scratch midpoint product (warm limbs; never cleared). */
  static __thread rz_t mid;
  if (err == RABIN_SUCCESS) err = rz_mul(&mid, &a->m, &b->m);
  i64 e = 0;
  if (err == RABIN_SUCCESS && !i64_add_checked(a->e, b->e, &e))
    err = RABIN_ERR_OVERFLOW;
  if (err == RABIN_SUCCESS) err = ball_truncate(&e, &mid, &rad, e, prec);
  if (err == RABIN_SUCCESS) err = ball_store(r, &mid, e, &rad);
  if (err != RABIN_SUCCESS) ball_poison(r);
  return err;
}

rabin_err_t rb_sqr(rb_t* r, const rb_t* a, u64 prec)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  if (a == NULL) {
    ball_poison(r);
    return RABIN_ERR_NULL_PTR;
  }
  if (prec == 0) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  return rb_mul(r, a, a, prec); /* rb_mul poisons on error */
}

/* --- div / inv ----------------------------------------------------------- */

/* 1/a for a provably excluding zero. With L = a.lo > 0, H = a.hi (after
 * sign normalization), 1/a is contained in [1/H, 1/L]. With w working
 * bits and a = ar * 2^e:
 *   QL = ceil(2^w / Lr)  =>  1/L <= QL * 2^(-w-eL),   (QL-1)*... < 1/L
 *   QH = floor(2^w / Hr) =>  1/H >= QH * 2^(-w-eH),   (QH+1)*... > 1/H
 * so 1/a subset [QH', QL'] * 2^s after aligning both at scale s. */
static rabin_err_t ball_inv_core(rb_t* r, const rb_t* a, u64 prec)
{
  int s_lo = ball_bound_sign(a, -1);
  int s_hi = ball_bound_sign(a, +1);
  bool pos = s_lo > 0; /* whole ball strictly above zero */
  bool neg = s_hi < 0; /* whole ball strictly below zero */
  if (!pos && !neg) return RABIN_ERR_DIV_BY_ZERO;

  u64 w = prec + rb_guard_bits(prec);
  if (w > RB_ARITH_MAX_SHIFT) return RABIN_ERR_OVERFLOW;

  /* TLS scratch (warm limbs, never cleared; see ball_add_core). NB and
   * bp share the positive-mantissa buffer: bp.m is only ever read. */
  static __thread rz_t NB, L, H, P, QL, QH;
  rabin_err_t err = RABIN_SUCCESS;
  rb_t bp = *a;
  if (neg) {
    err = rz_copy(&NB, &a->m);
    if (err != RABIN_SUCCESS) return err;
    if (!rz_is_zero(&NB)) NB.is_neg = !NB.is_neg;
    bp.m = NB; /* shallow: NB owns the limbs for the life of this call */
  }

  i64 eL = 0, eH = 0, scL = 0, scH = 0;
  if (err == RABIN_SUCCESS) err = ball_bound_rz(&L, &eL, &bp, -1);
  if (err == RABIN_SUCCESS) err = ball_bound_rz(&H, &eH, &bp, +1);
  if (err == RABIN_SUCCESS && (L.is_neg || rz_is_zero(&L)))
    err = RABIN_ERR_DIV_BY_ZERO;
  /* Bounds are integer mantissas holding value L * 2^eL (eL may be
   * negative when the radius scale is fine). Scale P = 2^W with
   * W = w + max(bitlen) so the quotients P/L, P/H always carry ~w
   * bits of reciprocal regardless of the bounds' scaling. */
  if (err == RABIN_SUCCESS) {
    i64 nb = rz_bit_length(&L);
    i64 nbh = rz_bit_length(&H);
    if (nbh > nb) nb = nbh;
    i64 W64 = i64_add_clamped((i64)w, nb);
    if (W64 > (i64)RB_ARITH_MAX_SHIFT) err = RABIN_ERR_OVERFLOW;
    if (err == RABIN_SUCCESS) {
      /* Build 2^W64 without rz_set_u64 (which would free P's warm
       * limbs): copy a lazily initialized static 1, then shift into a
       * second scratch and swap (an aliased shift would make the core
       * allocate a temporary every call). */
      static __thread rz_t one, P2;
      if (one.size == 0) {
        err = rz_set_u64(&one, 1);
        if (err != RABIN_SUCCESS) return err;
      }
      err = rz_copy(&P, &one);
      if (err == RABIN_SUCCESS) err = rz_lshift(&P2, &P, (int)W64);
      if (err == RABIN_SUCCESS) rz_swap(&P, &P2);
      if (err == RABIN_SUCCESS) err = rz_ceil_div(&QL, &P, &L);
      if (err == RABIN_SUCCESS) err = rz_div(&QH, &P, &H);
    }
    /* QL holds ~1/(L*2^eL) at scale s = -W - eL, likewise QH. */
    scL = i64_sub_clamped(-W64, eL);
    scH = i64_sub_clamped(-W64, eH);
  }
  i64 s = scL < scH ? scL : scH;
  if (err == RABIN_SUCCESS) {
    err = rz_shift(&QL, i64_sub_clamped(scL, s));
    if (err == RABIN_SUCCESS) err = rz_shift(&QH, i64_sub_clamped(scH, s));
  }

  /* z = floor((QL + QH)/2) * 2^s,
   * z_rad >= (floor((QL - QH)/2) + 1) * 2^s. */
  static __thread rz_t Z, RD, T, ONE;
  if (err == RABIN_SUCCESS) err = rz_add(&Z, &QL, &QH);
  if (err == RABIN_SUCCESS) {
    err = rz_rshift(&T, &Z, 1); /* exact floor, both nonneg */
    if (err == RABIN_SUCCESS) err = rz_swap(&Z, &T);
  }
  if (err == RABIN_SUCCESS) err = rz_sub(&RD, &QL, &QH);
  if (err == RABIN_SUCCESS) {
    err = rz_rshift(&T, &RD, 1);
    if (err == RABIN_SUCCESS) err = rz_swap(&RD, &T);
  }
  /* RD += 1. When RD is zero (exact divisors hit this every call),
   * rz_add_u64 routes through rz_set_u64, which would free RD's warm
   * limbs; seeding from a lazily built static 1 avoids that. */
  if (err == RABIN_SUCCESS) {
    if (ONE.size == 0) err = rz_set_u64(&ONE, 1);
    if (err == RABIN_SUCCESS) {
      if (rz_is_zero(&RD)) {
        err = rz_copy(&RD, &ONE);
      } else {
        err = rz_add_u64(&RD, &RD, 1);
      }
    }
  }

  if (err == RABIN_SUCCESS) {
    if (neg && !rz_is_zero(&Z)) Z.is_neg = !Z.is_neg;
    rb_mag_t zra;
    err = rb_mag_from_rz_up(&zra, &RD, s);
    if (err == RABIN_SUCCESS) {
      err = ball_truncate(&s, &Z, &zra, s, prec);
      if (err == RABIN_SUCCESS) err = ball_store(r, &Z, s, &zra);
    }
  }
  return err;
}

rabin_err_t rb_inv(rb_t* r, const rb_t* a, u64 prec)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  if (a == NULL) {
    ball_poison(r);
    return RABIN_ERR_NULL_PTR;
  }
  if (prec == 0) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  /* No entry poison: r may alias a, which must remain readable; the
   * core writes r only in its final store and every error path ends
   * poisoned below. */
  rabin_err_t err = ball_inv_core(r, a, prec);
  if (err != RABIN_SUCCESS) ball_poison(r);
  return err;
}

rabin_err_t rb_div(rb_t* r, const rb_t* a, const rb_t* b, u64 prec)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  if (a == NULL || b == NULL) {
    ball_poison(r);
    return RABIN_ERR_NULL_PTR;
  }
  if (prec == 0) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  u64 t = prec + rb_guard_bits(prec);
  if (t > RB_ARITH_MAX_SHIFT) {
    ball_poison(r);
    return RABIN_ERR_OVERFLOW;
  }

  /* TLS scratch ball holding the working-precision inverse (its mantissa
   * stays warm; see ball_add_core). */
  static __thread rb_t inv;
  rabin_err_t err = ball_inv_core(&inv, b, t);
  if (err == RABIN_SUCCESS) err = rb_mul(r, a, &inv, prec);
  if (err != RABIN_SUCCESS) ball_poison(r);
  return err;
}

/* --- sqrt ---------------------------------------------------------------- */

rabin_err_t rb_sqrt(rb_t* r, const rb_t* a, u64 prec)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  if (a == NULL) {
    ball_poison(r);
    return RABIN_ERR_NULL_PTR;
  }
  if (prec == 0) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  if (!rb_is_nonneg(a)) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }

  /* TLS scratch bounds and results (warm limbs, never cleared; see
   * ball_add_core). All error paths below just return: the scratch is
   * rewritten on the next call. */
  static __thread rz_t L, H, SH, SL, mid, RD, T;
  rabin_err_t err = RABIN_SUCCESS;
  i64 eL = 0, eH = 0;
  err = ball_bound_rz(&L, &eL, a, -1);
  if (err == RABIN_SUCCESS) err = ball_bound_rz(&H, &eH, a, +1);
  if (err != RABIN_SUCCESS) {
    ball_poison(r);
    return err;
  }
  if (rz_is_zero(&H)) {
    /* Nonneg with hi bound 0: a is the exact zero ball. */
    return rb_set_u64(r, 0);
  }

  /* Working bits. Choose k so that SH = floor_sqrt(H * 2^(2k)) carries
   * about prec + guard bits: k = t - ceil((ueH + 1) / 2). The total
   * materialization shift eH + 2k is then bounded by ~2t, independent
   * of how large |eH| is. */
  u64 t = prec + rb_guard_bits(prec);
  if (t > RB_ARITH_MAX_SHIFT / 2) {
    ball_poison(r);
    return RABIN_ERR_OVERFLOW;
  }
  i64 ueH = i64_add_clamped(eH, (i64)rb_bits(&H));
  i64 k = (i64)t - (ueH + 1) / 2; /* k may be negative; that is fine */
  if (k > (INT64_C(1) << 50) || k < -(INT64_C(1) << 50)) {
    ball_poison(r);
    return RABIN_ERR_OVERFLOW;
  }

  /* floor_sqrt of the scaled bounds; flooring before sqrt is exact for
   * floor-sqrt since floor(sqrt(floor(x))) = floor(sqrt(x)). */
  err = rz_copy(&SH, &H);
  if (err == RABIN_SUCCESS) err = rz_shift(&SH, i64_add_clamped(eH, 2 * k));
  if (err == RABIN_SUCCESS) err = rz_copy(&SL, &L);
  if (err == RABIN_SUCCESS) err = rz_shift(&SL, i64_add_clamped(eL, 2 * k));
  if (err == RABIN_SUCCESS) err = rz_isqrt(&SH, &SH);
  if (err == RABIN_SUCCESS) err = rz_isqrt(&SL, &SL);
  if (err != RABIN_SUCCESS) {
    ball_poison(r);
    return err;
  }

  /* mid = floor((SL + SH)/2) * 2^-k
   * rad >= (floor((SH - SL)/2) + 2) * 2^-k  (covers sqrt flooring and
   * midpoint truncation; sqrt(x) in [SL*2^-k, (SH+1)*2^-k]). */
  rb_mag_t rad;
  rb_mag_zero(&rad);
  if (err == RABIN_SUCCESS) err = rz_add(&mid, &SL, &SH);
  if (err == RABIN_SUCCESS) {
    err = rz_rshift(&T, &mid, 1);
    if (err == RABIN_SUCCESS) err = rz_swap(&mid, &T);
  }
  if (err == RABIN_SUCCESS) err = rz_sub(&RD, &SH, &SL);
  if (err == RABIN_SUCCESS) {
    err = rz_rshift(&T, &RD, 1);
    if (err == RABIN_SUCCESS) err = rz_swap(&RD, &T);
  }
  if (err == RABIN_SUCCESS) err = rz_add_u64(&RD, &RD, 2);
  if (err == RABIN_SUCCESS) err = rb_mag_from_rz_up(&rad, &RD, -k);
  i64 e_out = -k;
  if (err == RABIN_SUCCESS)
    err = ball_truncate(&e_out, &mid, &rad, e_out, prec);
  if (err == RABIN_SUCCESS) err = ball_store(r, &mid, e_out, &rad);

  if (err != RABIN_SUCCESS) ball_poison(r);
  return err;
}

/* --- integer power -------------------------------------------------------- */

rabin_err_t rb_pow_u64(rb_t* r, const rb_t* a, u64 k, u64 prec)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  if (a == NULL) {
    ball_poison(r);
    return RABIN_ERR_NULL_PTR;
  }
  if (prec == 0) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  if (k == 0) {
    rabin_err_t err = rb_set_u64(r, 1);
    if (err != RABIN_SUCCESS) ball_poison(r);
    return err;
  }
  if (k == 1) return rb_round(r, a, prec); /* rb_round poisons on error */

  u64 lb = 0;
  for (u64 x = k; x; x >>= 1) lb++;
  u64 t = prec + rb_guard_bits(prec) + lb;
  if (t > RB_ARITH_MAX_SHIFT) {
    ball_poison(r);
    return RABIN_ERR_OVERFLOW;
  }

  /* TLS scratch balls (warm mantissas; see ball_add_core). */
  static __thread rb_t acc, base, tmp;
  rabin_err_t err = rb_set_u64(&acc, 1);
  if (err == RABIN_SUCCESS) err = rb_round(&base, a, t);
  while (err == RABIN_SUCCESS && k > 0) {
    if (k & 1) {
      err = rb_mul(&tmp, &acc, &base, t);
      if (err == RABIN_SUCCESS) err = rb_swap(&acc, &tmp);
    }
    k >>= 1;
    if (err == RABIN_SUCCESS && k > 0) {
      err = rb_sqr(&tmp, &base, t);
      if (err == RABIN_SUCCESS) err = rb_swap(&base, &tmp);
    }
  }
  if (err == RABIN_SUCCESS) err = rb_round(r, &acc, prec);
  if (err != RABIN_SUCCESS) ball_poison(r);
  return err;
}
