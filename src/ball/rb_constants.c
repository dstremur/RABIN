/*
 * rb_constants.c
 *
 * Mathematical constants for the ball layer: pi, ln 2, e, Euler's
 * constant gamma, and the arithmetic-geometric mean (rb_agm).
 *
 * Every constant is produced by a fixed-point series with a rigorous
 * tail bound: the integer partial sum S at scale 2^-w is computed with
 * every floor biasing the sum DOWN by a known number of units, the tail
 * bound is added in the same units, and the final pack to prec midpoint
 * bits only adds ulp charges. The result is a valid ball; no floating
 * point is involved.
 *
 *   pi:   BBP series   pi = sum_k 16^-k (4/(8k+1) - 2/(8k+4)
 *                                         - 1/(8k+5) - 1/(8k+6)),
 *         positive terms t_k <= 4*16^-k give tail < (64/15)*16^-(K+1).
 *   ln 2: ln 2 = sum_{k>=1} 2^-k / k, tail after K terms
 *         < 2^-K / (K+1).
 *   e:    e = A/N! + R with A = sum_{k<=N} N!/k! (exact Horner) and
 *         0 < R < 1/(N*N!); N is minimal with N! >= 2^w so R < 2^-w.
 *   gamma: Euler-Maclaurin at N = 2^13 through B16:
 *         gamma = H_N - ln N - 1/(2N) + sum_{k=1..8} B_2k/(2k N^2k) + R,
 *         |R| <= |B18|/(18 N^18) < 4.78 * 2^-234 (Stieltjes sign bound
 *         for the psi expansion). This caps the useful precision of
 *         rb_set_gamma() at roughly 230 bits; full-precision gamma via
 *         binary splitting is future work.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "../../include/rabin_errors.h"
#include "rb_internal.h"

/* Constant loops are O(prec)-term; cap prec so loop counters, radius
 * unit counts and exponents stay comfortably inside i64/u64. */
#define RB_CONST_MAX_PREC (UINT64_C(1) << 40)

/* --- small local helpers -------------------------------------------------- */

static rabin_err_t rz_pow2(rz_t* r, i64 k)
{
  rabin_err_t err = rz_set_u64(r, 1);
  if (err != RABIN_SUCCESS) return err;
  if (k <= 0) return RABIN_SUCCESS;
  if (k > (i64)RB_MAX_SHIFT) return RABIN_ERR_OVERFLOW;
  return rz_lshift(r, r, (int)k);
}

/* r = a * 2^sh: exact for sh >= 0, floored (biased down) for sh < 0. */
static rabin_err_t rz_scale(rz_t* r, const rz_t* a, i64 sh)
{
  rabin_err_t err = rz_copy(r, a);
  if (err != RABIN_SUCCESS) return err;
  if (rz_is_zero(r) || sh == 0) return RABIN_SUCCESS;
  if (sh > 0) {
    if (sh > (i64)RB_MAX_SHIFT) return RABIN_ERR_OVERFLOW;
    return rz_lshift(r, r, (int)sh);
  }
  if (0 - sh > (i64)RB_MAX_SHIFT) return RABIN_ERR_OVERFLOW;
  return rz_rshift(r, r, (int)(0 - sh));
}

/* q = floor(a / d) and rem = a mod d for d > 0 (rem may be NULL). This
 * deliberately wraps rz_divmod rather than calling rz_divmod_u64: the
 * latter has no error channel, and a silent allocation failure would
 * corrupt the rigorous bias accounting. With a one-limb divisor rz_divmod
 * takes its single-word fast path, so the cost is the same. */
static rabin_err_t rz_div_u64(rz_t* q, rz_t* rem, const rz_t* a, u64 d,
                              rz_t* dscratch)
{
  rabin_err_t err = rz_set_u64(dscratch, d);
  if (err != RABIN_SUCCESS) return err;
  return rz_divmod(q, rem, a, dscratch);
}

/* Exact ball for the value v * 2^e. */
static rabin_err_t exact_val_ball(rb_t* out, const rz_t* v, i64 e)
{
  rabin_err_t err = rb_set_rz(out, v);
  if (err != RABIN_SUCCESS) return err;
  if (e > 0)
    err = rb_mul_2exp(out, out, (u64)e);
  else if (e < 0)
    err = rb_div_2exp(out, out, (u64)(-e));
  return err;
}

/* Pack value = T * 2^-w +/- units * 2^-w (T >= 0) into r with at most
 * prec midpoint bits. T is shifted right toward zero, which moves the
 * value scale UP by the same amount: the packed ball is
 * (T >> shift) * 2^(-w + shift) +/- ceil(units / 2^shift) * 2^(-w + shift).
 * The dropped sticky bit and the radius rounding are charged to the
 * radius. */
static rabin_err_t pack_units(rb_t* r, rz_t* T, i64 w, u64 units, u64 prec)
{
  i64 bl = (i64)rz_bit_length(T);
  i64 shift = (bl > (i64)prec) ? (bl - (i64)prec) : 0;
  if (shift >= (i64)RB_MAX_SHIFT) return RABIN_ERR_OVERFLOW;

  if (shift > 0) {
    int sticky = 0;
    rabin_err_t err = rb_rshift_sticky(&sticky, T, T, (int)shift);
    if (err != RABIN_SUCCESS) return err;
    if (units != 0) {
      units =
          (shift >= 63) ? 1u : ((units + (UINT64_C(1) << shift) - 1u) >> shift);
    }
    if (sticky) units++;
  }

  i64 e = i64_add_clamped(-w, shift);
  rb_mag_t rad;
  rb_mag_from_u64_up(&rad, units, e);
  return ball_store(r, T, e, &rad);
}

/* --- pi (BBP) --------------------------------------------------------------
 *
 * With K = floor(w/4) every 2^(w-4k) stays integral and the four floors
 * of term k bias the sum down by less than 8 units. The omitted tail is
 * sum_{k>K} t_k <= (64/15)*16^-(K+1), i.e. ceil(2^(r+2)/15) units with
 * r = w - 4K in {0,1,2,3}. */
static rabin_err_t pi_fixed(rz_t* S, u64* units, i64 w)
{
  rz_t P = {0}, q = {0}, tmp = {0}, rem = {0}, dv = {0};
  rabin_err_t err = rz_init_multi(&P, &q, &tmp, &rem, &dv, NULL);
  if (err != RABIN_SUCCESS) {
    rz_clear_multi(&P, &q, &tmp, &rem, &dv, NULL);
    return err;
  }
  err = rz_pow2(&P, w);

  u64 K = (u64)(w / 4);
  for (u64 k = 0; k <= K; k++) {
    const u64 b = 8u * k + 1u;
    if (err == RABIN_SUCCESS) err = rz_div_u64(&q, &rem, &P, b, &dv);
    if (err == RABIN_SUCCESS) err = rz_mul_i64(&tmp, &q, 4);
    if (err == RABIN_SUCCESS) err = rz_add(S, S, &tmp);
    if (err == RABIN_SUCCESS) err = rz_div_u64(&q, &rem, &P, b + 3u, &dv);
    if (err == RABIN_SUCCESS) err = rz_mul_i64(&tmp, &q, 2);
    if (err == RABIN_SUCCESS) err = rz_sub(S, S, &tmp);
    if (err == RABIN_SUCCESS) err = rz_div_u64(&q, &rem, &P, b + 4u, &dv);
    if (err == RABIN_SUCCESS) err = rz_sub(S, S, &q);
    if (err == RABIN_SUCCESS) err = rz_div_u64(&q, &rem, &P, b + 5u, &dv);
    if (err == RABIN_SUCCESS) err = rz_sub(S, S, &q);
    if (err != RABIN_SUCCESS) break;
    rz_rshift(&P, &P, 4); /* exact: P = 2^(w-4k) */
  }

  u64 r = (u64)(w - 4 * (i64)K);         /* 0..3 */
  u64 tail_units = (4u << r) / 15u + 1u; /* ceil(2^(r+2)/15) */
  *units = 8u * (K + 1u) + tail_units + 1u;
  rz_clear_multi(&P, &q, &tmp, &rem, &dv, NULL);
  return err;
}

/* --- ln 2 ------------------------------------------------------------------
 *
 * K = w terms, each floor biases down by less than one unit; the tail
 * after K terms is 2^-K/(K+1) <= 2^-w. Total: w + 1 units. */
static rabin_err_t ln2_fixed(rz_t* S, u64* units, i64 w)
{
  rz_t P = {0}, q = {0}, rem = {0}, dv = {0};
  rabin_err_t err = rz_init_multi(&P, &q, &rem, &dv, NULL);
  if (err != RABIN_SUCCESS) {
    rz_clear_multi(&P, &q, &rem, &dv, NULL);
    return err;
  }
  err = rz_pow2(&P, w);

  for (i64 k = 1; k <= w; k++) {
    rz_rshift(&P, &P, 1); /* exact: P = 2^(w-k) */
    if (err == RABIN_SUCCESS) err = rz_div_u64(&q, &rem, &P, (u64)k, &dv);
    if (err == RABIN_SUCCESS) err = rz_add(S, S, &q);
    if (err != RABIN_SUCCESS) break;
  }

  *units = (u64)w + 1u;
  rz_clear_multi(&P, &q, &rem, &dv, NULL);
  return err;
}

/* --- e ----------------------------------------------------------------------
 *
 * A = sum_{k<=N} N!/k! via the Horner recurrence q <- q*j + 1 (N ~ w /
 * log2 w iterations). T = floor(A * 2^w / N!) biases down < 1 unit;
 * since N! >= 2^w the tail R < 1/(N*N!) is < 1 unit. Total: 3 units. */
static rabin_err_t e_fixed(rz_t* S, u64* units, i64 w)
{
  rz_t F = {0}, P2 = {0}, A = {0}, q = {0}, rem = {0};
  rabin_err_t err = rz_init_multi(&F, &P2, &A, &q, &rem, NULL);
  if (err != RABIN_SUCCESS) {
    rz_clear_multi(&F, &P2, &A, &q, &rem, NULL);
    return err;
  }
  err = rz_pow2(&P2, w);
  rz_set_u64(&F, 1);
  u64 n = 1;
  while (err == RABIN_SUCCESS && rz_cmp(&F, &P2) < 0) {
    err = rz_mul_i64(&F, &F, (i64)(++n));
  }
  if (err == RABIN_SUCCESS) {
    rz_set_u64(&A, 1);
    for (u64 j = 1; j <= n; j++) {
      err = rz_mul_i64(&A, &A, (i64)j);
      if (err == RABIN_SUCCESS) err = rz_add_u64(&A, &A, 1);
      if (err != RABIN_SUCCESS) break;
    }
  }
  if (err == RABIN_SUCCESS) {
    err = rz_scale(&q, &A, w); /* q = A * 2^w, exact */
    if (err == RABIN_SUCCESS) err = rz_divmod(S, &rem, &q, &F);
  }
  *units = 3u;
  rz_clear_multi(&F, &P2, &A, &q, &rem, NULL);
  return err;
}

/* --- gamma (Euler-Maclaurin) -----------------------------------------------
 *
 * gamma = H_N - ln N - 1/(2N) + sum_{k=1..8} B_2k/(2k N^2k) + R, N=2^13.
 * The B_2k/(2k) coefficients are
 *   +1/12, -1/120, +1/252, -1/240, +1/132, -691/32760, +1/12, -3617/8160
 * and N^2k = 2^(26k). The first omitted term is B18/(18 N^18) with
 * B18 = 43867/510, so |R| <= (43867/9180) * 2^-234 < 4.78 * 2^-234
 * (Stieltjes sign bound for the psi expansion). w is capped so the
 * radius unit count fits u64; beyond ~230 bits the ball still
 * rigorously reports the achieved (capped) accuracy. */
#define RB_GAMMA_N_BITS 13
#define RB_GAMMA_MAX_W 280

static rabin_err_t gamma_fixed(rz_t* S, u64* units, i64 w)
{
  rz_t P2 = {0}, q = {0}, num = {0}, den = {0}, rem = {0}, L = {0}, dv = {0};
  rabin_err_t err = rz_init_multi(&P2, &q, &num, &den, &rem, &L, &dv, NULL);
  if (err != RABIN_SUCCESS) {
    rz_clear_multi(&P2, &q, &num, &den, &rem, &L, &dv, NULL);
    return err;
  }
  err = rz_pow2(&P2, w);

  /* H_N = sum_{k=1..N} 1/k: floor per term, bias < N units. */
  u64 bias = 1u << RB_GAMMA_N_BITS;
  for (u64 k = 1; k <= (1u << RB_GAMMA_N_BITS); k++) {
    if (err == RABIN_SUCCESS) err = rz_div_u64(&q, &rem, &P2, k, &dv);
    if (err == RABIN_SUCCESS) err = rz_add(S, S, &q);
    if (err != RABIN_SUCCESS) break;
  }

  /* ln N = 13 * ln 2 at the same scale. */
  u64 lu = 0;
  if (err == RABIN_SUCCESS) {
    err = ln2_fixed(&L, &lu, w);
    if (err == RABIN_SUCCESS) {
      err = rz_mul_i64(&q, &L, RB_GAMMA_N_BITS);
      if (err == RABIN_SUCCESS) err = rz_sub(S, S, &q);
    }
    bias += 13u * (lu + 1u);
  }

  /* -1/(2N) = -2^(w-14), exact at this scale (w >= 64 by construction). */
  if (err == RABIN_SUCCESS) {
    err = rz_pow2(&q, w - (RB_GAMMA_N_BITS + 1));
    if (err == RABIN_SUCCESS) err = rz_sub(S, S, &q);
  }

  /* Bernoulli corrections, each floor biasing < 1 unit. */
  static const i64 coef[8][3] = {
      {1, 1, 12},  {-1, 1, 120},     {1, 1, 252}, {-1, 1, 240},
      {1, 1, 132}, {-1, 691, 32760}, {1, 1, 12},  {-1, 3617, 8160},
  };
  for (int k = 0; err == RABIN_SUCCESS && k < 8; k++) {
    err = rz_pow2(&num, w);
    if (err == RABIN_SUCCESS && coef[k][1] != 1) {
      err = rz_mul_i64(&num, &num, coef[k][1]);
    }
    if (err == RABIN_SUCCESS) err = rz_pow2(&den, 26 * (k + 1));
    if (err == RABIN_SUCCESS && coef[k][2] != 1) {
      err = rz_mul_i64(&den, &den, coef[k][2]);
    }
    if (err == RABIN_SUCCESS) err = rz_divmod(&q, &rem, &num, &den);
    if (err == RABIN_SUCCESS) {
      err = (coef[k][0] > 0) ? rz_add(S, S, &q) : rz_sub(S, S, &q);
    }
    bias += 1u;
  }

  /* |R| < (43867/9180) * 2^-234: charge ceil(43867 * 2^(w-234) / 9180)
   * units when w > 234 (the first omitted EM term, B18 = 43867/510). */
  u64 ru = 1u;
  if (err == RABIN_SUCCESS && w > 234) {
    u64 sh = (u64)(w - 234);
    u64 rn = UINT64_C(43867) << sh; /* sh <= 46 (w <= 280): < 2^62 */
    ru = (rn + 9179u) / 9180u + 1u;
  }
  if (err == RABIN_SUCCESS) *units = bias + ru + 2u;

  rz_clear_multi(&P2, &q, &num, &den, &rem, &L, &dv, NULL);
  return err;
}

/* --- cached values ---------------------------------------------------------
 *
 * Constants are computed once per precision into static slots and copied
 * out; a request at or below the cached precision reuses the slot, a
 * higher one recomputes (the tighter ball is always a valid answer, so
 * only "more than cached" needs work). Not thread-safe (documented in
 * rb.h); rb_clear_constants() frees the caches. Zero-initialized slots
 * are safe to rb_clear() unconditionally, so the cached precision is the
 * only state that matters. */
static rb_t g_pi = {{0}, 0, 0, 0};
static rb_t g_ln2 = {{0}, 0, 0, 0};
static rb_t g_gamma = {{0}, 0, 0, 0};
static rb_t g_e = {{0}, 0, 0, 0};
static u64 g_pi_prec = 0, g_ln2_prec = 0, g_gamma_prec = 0, g_e_prec = 0;

/* Run fill at a scale derived from prec, pack into the cache slot, then
 * copy out. wcap limits the working scale (the gamma formula caps at
 * ~234 bits); wmin floors it so every derived shift stays integral. */
static rabin_err_t const_get(rb_t* r, rb_t* slot, u64* slot_prec,
                             rabin_err_t (*fill)(rz_t*, u64*, i64), u64 prec,
                             i64 wcap)
{
  if (*slot_prec >= prec) {
    /* Serve the finer cached constant rounded outward to the requested
     * precision: same enclosure, but mantissa and radius stay sized to
     * prec as the API contract requires. */
    return rb_round(r, slot, prec);
  }

  i64 w = (i64)prec + (i64)rb_guard_bits(prec) + 8;
  if (w > wcap) w = wcap;
  if (w < 64) w = 64;

  rz_t T = {0};
  u64 units = 0;
  rabin_err_t err = rz_init(&T);
  if (err == RABIN_SUCCESS) err = fill(&T, &units, w);
  if (err == RABIN_SUCCESS) err = pack_units(slot, &T, w, units, prec);
  rz_clear(&T);
  if (err != RABIN_SUCCESS) {
    ball_poison(r);
    return err;
  }
  *slot_prec = prec;
  return rb_set(r, slot);
}

rabin_err_t rb_set_pi(rb_t* r, u64 prec)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  if (prec == 0 || prec > RB_CONST_MAX_PREC) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  return const_get(r, &g_pi, &g_pi_prec, pi_fixed, prec, RB_CONST_MAX_PREC);
}

rabin_err_t rb_set_ln2(rb_t* r, u64 prec)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  if (prec == 0 || prec > RB_CONST_MAX_PREC) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  return const_get(r, &g_ln2, &g_ln2_prec, ln2_fixed, prec, RB_CONST_MAX_PREC);
}

rabin_err_t rb_set_e(rb_t* r, u64 prec)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  if (prec == 0 || prec > RB_CONST_MAX_PREC) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  return const_get(r, &g_e, &g_e_prec, e_fixed, prec, RB_CONST_MAX_PREC);
}

rabin_err_t rb_set_gamma(rb_t* r, u64 prec)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  if (prec == 0 || prec > RB_CONST_MAX_PREC) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }
  return const_get(r, &g_gamma, &g_gamma_prec, gamma_fixed, prec,
                   RB_GAMMA_MAX_W);
}

rabin_err_t rb_clear_constants(void)
{
  /* rz_clear only fails on a NULL slot and the static slots are never
   * NULL, so clearing them always succeeds. */
  rb_clear(&g_pi);
  rb_clear(&g_ln2);
  rb_clear(&g_gamma);
  rb_clear(&g_e);
  g_pi_prec = 0;
  g_ln2_prec = 0;
  g_gamma_prec = 0;
  g_e_prec = 0;
  return RABIN_SUCCESS;
}

/* --- AGM -------------------------------------------------------------------
 *
 * Sandwich iteration on balls. For the TRUE iterates a_n (arithmetic)
 * and g_n (geometric) starting from any positive pair, a_n >= AGM >=
 * g_n at every step and a_n - g_n -> 0 quadratically. We maintain balls
 * A_n, G_n containing the true a_n, g_n (interval arithmetic
 * over-approximates, truncations are charged to radii, so containment
 * is inductive), hence AGM is in the exact bracket [G_n.lo, A_n.hi]
 * for every n. The geometric mean uses a TIGHT product interval
 * [Alo*Glo, Ahi*Ghi] so the sqrt argument stays provably nonnegative
 * even when rb_mul's loose radius would touch zero.
 *
 * The loop stops once the bracket is below ulp scale; if a pathological
 * start exhausts the iteration cap, the bracket is still a rigorous
 * (just looser) answer. */
rabin_err_t rb_agm(rb_t* r, const rb_t* a, const rb_t* b, u64 prec)
{
  if (r == NULL || a == NULL || b == NULL) return RABIN_ERR_NULL_PTR;
  if (prec == 0) return RABIN_ERR_INVALID_ARG;
  if (!rb_is_pos(a) || !rb_is_pos(b)) {
    ball_poison(r);
    return RABIN_ERR_INVALID_ARG;
  }

  u64 t = prec + rb_guard_bits(prec) + 16;

  rb_t A = {{0}, 0, 0, 0}, G = {{0}, 0, 0, 0}, D = {{0}, 0, 0, 0};
  rb_t T1 = {{0}, 0, 0, 0}, P = {{0}, 0, 0, 0};
  rb_t blo = {{0}, 0, 0, 0}, bhi = {{0}, 0, 0, 0};
  rz_t alo = {0}, ahi = {0}, glo = {0}, ghi = {0};
  rz_t plo = {0}, phi = {0};
  rabin_err_t err = rb_init_multi(&A, &G, &D, &T1, &P, &blo, &bhi, NULL);
  if (err != RABIN_SUCCESS)
    err = rz_init_multi(&alo, &ahi, &glo, &ghi, &plo, &phi, NULL);
  if (err != RABIN_SUCCESS) {
    ball_poison(r);
    return err;
  }

  i64 uea0 = ball_upper_exp(a);
  i64 uediff = i64_sub_clamped(uea0, ball_upper_exp(b));
  if (uediff < 0) uediff = -uediff;
  if (uediff > 2000) uediff = 2000; /* extreme starts degrade, not hang */
  u64 nmax = 100u + 2u * (u64)u64_bit_len(t) + (u64)uediff;

  err = rb_set(&A, a);
  if (err == RABIN_SUCCESS) err = rb_set(&G, b);

  for (u64 it = 0; err == RABIN_SUCCESS && it <= nmax; it++) {
    i64 elo = 0, ehi = 0, eglo = 0, eghi = 0;
    err = ball_bound_rz(&alo, &elo, &A, -1);
    if (err == RABIN_SUCCESS) err = ball_bound_rz(&ahi, &ehi, &A, +1);
    if (err == RABIN_SUCCESS) err = ball_bound_rz(&glo, &eglo, &G, -1);
    if (err == RABIN_SUCCESS) err = ball_bound_rz(&ghi, &eghi, &G, +1);
    /* All bounds positive (inputs are), so the endpoint products are
     * the true min and max of the product set. */
    if (err == RABIN_SUCCESS) err = rz_mul(&plo, &alo, &glo);
    if (err == RABIN_SUCCESS) err = rz_mul(&phi, &ahi, &ghi);
    if (err == RABIN_SUCCESS)
      err = exact_val_ball(&blo, &plo, i64_add_clamped(elo, eglo));
    if (err == RABIN_SUCCESS)
      err = exact_val_ball(&bhi, &phi, i64_add_clamped(ehi, eghi));
    if (err == RABIN_SUCCESS) err = rb_set_interval(&P, &blo, &bhi, t);
    if (err == RABIN_SUCCESS) {
      rb_t Gnew = {{0}, 0, 0, 0};
      err = rb_init(&Gnew);
      if (err == RABIN_SUCCESS) err = rb_sqrt(&Gnew, &P, t);
      if (err == RABIN_SUCCESS) {
        err = rb_add(&T1, &A, &G, t);
        if (err == RABIN_SUCCESS) err = rb_div_2exp(&T1, &T1, 1);
      }
      if (err == RABIN_SUCCESS) {
        rb_swap(&A, &T1);
        rb_swap(&G, &Gnew);
      }
      rb_clear(&Gnew);
    }
    if (err != RABIN_SUCCESS) break;

    /* Converged when the true gap ball is a few ulps below the working
     * ulp (radii are then all at the rounding floor). */
    err = rb_sub(&D, &A, &G, t);
    if (err == RABIN_SUCCESS && it >= 1) {
      i64 ueD = ball_upper_exp(&D);
      i64 ueA = ball_upper_exp(&A);
      if (ueD == INT64_MIN || ueD < i64_sub_clamped(ueA, (i64)t - 12)) break;
    }
  }

  if (err == RABIN_SUCCESS) err = rb_set_interval(r, &G, &A, prec);

  rb_clear_multi(&A, &G, &D, &T1, &P, &blo, &bhi, NULL);
  rz_clear_multi(&alo, &ahi, &glo, &ghi, &plo, &phi, NULL);
  if (err != RABIN_SUCCESS) ball_poison(r);
  return err;
}
