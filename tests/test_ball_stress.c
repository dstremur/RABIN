/*
 * test_ball_stress.c
 *
 * Stress and rigor suite for rb ball arithmetic:
 *
 *   1. SOUNDNESS SWEEPS: randomized inputs for add/sub/mul/div/sqrt across
 *      working precisions 32..2048. The exact Minkowski image of every input
 *      interval is computed with rq_t (ball endpoints are dyadic rationals,
 *      hence exact) and the computed ball must contain it. Domain-error
 *      paths (zero or straddling divisor, sqrt of a negative) must return
 *      hard error codes and poison the result to the exact zero ball.
 *
 *   2. GROUND-TRUTH SERIES ORACLES: ln2, e and pi are cross-checked against
 *      independently computed exact-rational series bounds (Taylor/Machin
 *      with explicit integer tail bounds -- no magic digit strings), at
 *      precisions 32..2048. exp/ln round-trips (ln(exp x) contains x,
 *      exp(ln band) contains the band, exp(10*ln2) contains 1024)
 *      chain-verify the transcendental layer without external references.
 *
 *   3. PRECISION vs EXPONENT RANGE: increasing prec must tighten radii
 *      while exponents run deep (|e| up to 2^45) without ever tripping the
 *      +/-2^53 exponent limit spuriously. Values AT the limit are probed
 *      separately: in-range, boundary, and past-range exponents must give
 *      deterministic codes (success / OVERFLOW + poison) with no int64
 *      wraparound.
 *
 *   4. RADEMACHER / STEP-FUNCTION STRESS: the series
 *      S(t) = sum_{k=1..N} c_k * sgn(sin(2^k * pi * t)), with weights
 *      c_k = 2^-k and dyadically enclosed c_k ~ 1/k^2, is ball-summed for
 *      dyadic and non-dyadic input balls centered near sign-jump points.
 *      Whether the k-th sign is constant over an input ball is decided with
 *      exact lattice arithmetic (jumps sit at j/2^k), so the exact
 *      enclosure of S over the input ball is known and the computed sum
 *      must contain it. Straddling inputs keep an information-theoretic
 *      radius floor at every prec; resolved inputs tighten with prec.
 *      Radius-vs-prec and ball-op throughput are charted with bench_plot.h.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../include/rabin_errors.h"
#include "../include/rb.h"
#include "../include/rq.h"
#include "../include/rz.h"
#include "bench_plot.h"
#include "test_util.h"

/* --- rng (xorshift64, same family as the other ball suites) --------------- */

static uint64_t rng_state = 0x9E3779B97F4A7C15ull ^ 0x0BADF00Dull;

static uint64_t rng_u64(void)
{
  rng_state ^= rng_state << 13;
  rng_state ^= rng_state >> 7;
  rng_state ^= rng_state << 17;
  return rng_state;
}

static int rng_range(int lo, int hi)
{
  return lo + (int)(rng_u64() % (u64)(hi - lo + 1));
}

/* --- ball helpers ----------------------------------------------------------
 */

/* Attach exact power-of-two radius 2^k (normalized: 2^63 * 2^(k-63)). */
static void set_pow2_radius(rb_t* a, int64_t k)
{
  a->rm = UINT64_C(0x8000000000000000);
  a->re = k - 63;
}

/* Exact ball with value m * 2^e (mantissa copied, sign preserved). */
static void set_ball_exact(rb_t* r, const rz_t* m, int64_t e)
{
  rz_copy(&r->m, m);
  r->e = e;
  r->rm = 0;
  r->re = 0;
}

/* rz = 1 << k for k >= 0. */
static void rz_p2(rz_t* r, int k)
{
  rz_set_u64(r, 1);
  if (k > 0) rz_lshift(r, r, k);
}

/* Multiply rz in place by 2^sh (any sign). Mirrors the fuzz-suite helper. */
static void rz_scale(rz_t* x, int64_t sh)
{
  if (sh == 0 || rz_is_zero(x)) return;
  if (sh > 0) {
    rz_lshift(x, x, (int)sh);
  } else if (sh < -(i64)rz_bit_length(x)) {
    rz_set_u64(x, 0); /* right shift past bit length: exact floor to 0 */
  } else {
    rz_rshift(x, x, (int)(-sh));
  }
}

/* Poison check: exact zero ball (midpoint 0 with zero radius). */
static int is_poison(const rb_t* a) { return rz_is_zero(&a->m) && a->rm == 0; }

/* Exact rational endpoint of a ball: side -1 = mid-rad, +1 = mid+rad.
 * Valid for moderate exponents only (materializes 2^s as an integer). */
static void ball_bound_rq(rq_t* out, const rb_t* a, int side)
{
  i64 s = 0;
  if (a->e < 0 && -a->e > s) s = -a->e;
  if (a->rm != 0 && a->re < 0 && -a->re > s) s = -a->re;

  rz_t n, d, rad;
  rz_init_multi(&n, &d, &rad, NULL);
  rz_copy(&n, &a->m);
  rz_scale(&n, s + a->e);
  rz_set_u64(&rad, a->rm);
  rz_scale(&rad, s + a->re);
  if (side < 0) rz_sub(&n, &n, &rad);
  if (side > 0) rz_add(&n, &n, &rad);
  rz_p2(&d, (int)s);

  rz_copy(&out->num, &n);
  rz_copy(&out->den, &d);
  rq_normalize(out);
  rz_clear_multi(&n, &d, &rad, NULL);
}

/* Exact predicate: does ball b contain rational x? */
static int ball_contains_rq(const rb_t* b, const rq_t* x)
{
  rq_t lo, hi;
  rq_init_multi(&lo, &hi, NULL);
  ball_bound_rq(&lo, b, -1);
  ball_bound_rq(&hi, b, +1);
  int ok = rq_cmp(x, &lo) >= 0 && rq_cmp(x, &hi) <= 0;
  rq_clear_multi(&lo, &hi, NULL);
  return ok;
}

/* Multiply a rational in place by 2^sh (exact; moderate shifts only). */
static void rq_scale2(rq_t* q, int64_t sh)
{
  if (sh == 0) return;
  TEST_ASSERT(sh > INT32_MIN && sh < INT32_MAX, "rq_scale2 shift in range");
  if (sh > 0) {
    rz_lshift(&q->num, &q->num, (int)sh);
  } else {
    rz_lshift(&q->den, &q->den, (int)(-sh));
  }
  rq_normalize(q);
}

/* Midpoint and radius of a as exact rationals (radius 0 when exact). */
static void ball_mid_rq(rq_t* out, const rb_t* a)
{
  rq_set(out, &a->m);
  rq_scale2(out, a->e);
  rq_normalize(out);
}

static void ball_rad_rq(rq_t* out, const rb_t* a)
{
  if (a->rm == 0) {
    rq_set_u64(out, 0);
    return;
  }
  rz_set_u64(&out->num, a->rm);
  rz_set_u64(&out->den, 1);
  rq_scale2(out, a->re);
  rq_normalize(out);
}

static void ball_endpoints_rq(rq_t* out_lo, rq_t* out_hi, const rb_t* a)
{
  rq_t rad;
  rq_init(&rad);
  ball_mid_rq(out_lo, a);
  ball_rad_rq(&rad, a);
  rq_copy(out_hi, out_lo);
  rq_add(out_hi, out_hi, &rad);
  rq_sub(out_lo, out_lo, &rad);
  rq_clear(&rad);
}

/* Exact assertion: ball 'res' must contain every rational in [lo, hi]. */
#define ASSERT_CONTAINS_RQ(res, lo_rq, hi_rq, tag)                \
  do {                                                            \
    TEST_ASSERT(ball_contains_rq((res), (lo_rq)), (tag " [lo]")); \
    TEST_ASSERT(ball_contains_rq((res), (hi_rq)), (tag " [hi]")); \
  } while (0)

/* Is the sqrt-image [sqrt(lo), sqrt(hi)] (lo, hi >= 0 exact) inside res?
 * Equivalent to reslo <= sqrt(lo) and reshi >= sqrt(hi); squared away with
 * sign guards, all comparisons exact rationals. */
static int sqrt_image_contained(const rb_t* res, const rq_t* lo, const rq_t* hi)
{
  rq_t rlo, rhi, sq, zero;
  rq_init_multi(&rlo, &rhi, &sq, &zero, NULL);
  rq_set_u64(&zero, 0);
  ball_bound_rq(&rlo, res, -1);
  ball_bound_rq(&rhi, res, +1);

  int ok = 1;
  if (rq_cmp(&rlo, &zero) > 0) { /* need rlo^2 <= lo */
    rq_mul(&sq, &rlo, &rlo);
    if (rq_cmp(&sq, lo) > 0) ok = 0;
  }
  if (rq_cmp(&rhi, &zero) < 0) {
    ok = 0; /* reshi < 0 <= sqrt(hi): cannot contain the upper image */
  } else {
    rq_mul(&sq, &rhi, &rhi);
    if (rq_cmp(&sq, hi) < 0) ok = 0;
  }
  rq_clear_multi(&rlo, &rhi, &sq, &zero, NULL);
  return ok;
}

static const u64 SWEEP_PRECS[] = {32, 64, 128, 256, 512, 1024, 2048};
#define SWEEP_N (sizeof(SWEEP_PRECS) / sizeof(SWEEP_PRECS[0]))

/* --- test 1: randomized Minkowski sweeps, add/sub/mul/div/sqrt ------------ */

static void sweep_once(u64 prec, int trials)
{
  rb_t a, b, r;
  rb_init_multi(&a, &b, &r, NULL);
  rq_t alo, ahi, blo, bhi, img1, img2, t;
  rq_init_multi(&alo, &ahi, &blo, &bhi, &img1, &img2, &t, NULL);

  for (int i = 0; i < trials; i++) {
    uint64_t ma = rng_u64() & ((1ull << 40) - 1);
    uint64_t mb = rng_u64() & ((1ull << 40) - 1);
    if (ma == 0) ma = 1;
    if (mb == 0) mb = 1;
    rz_set_u64(&a.m, ma);
    rz_set_u64(&b.m, mb);
    if (rng_u64() & 1) a.m.is_neg = true;
    if (rng_u64() & 1) b.m.is_neg = true;
    a.e = rng_range(-400, 400);
    b.e = rng_range(-400, 400);
    if (rng_u64() & 3) {
      a.rm = b.rm = 0;
      a.re = b.re = 0;
    } else {
      set_pow2_radius(&a, a.e - rng_range(20, 70));
      set_pow2_radius(&b, b.e - rng_range(20, 70));
    }

    ball_endpoints_rq(&alo, &ahi, &a);
    ball_endpoints_rq(&blo, &bhi, &b);

    /* add: image [alo+blo, ahi+bhi] */
    TEST_ASSERT(rb_add(&r, &a, &b, prec) == RABIN_SUCCESS, "sweep add ok");
    rq_add(&img1, &alo, &blo);
    rq_add(&img2, &ahi, &bhi);
    ASSERT_CONTAINS_RQ(&r, &img1, &img2, "sweep add");

    /* sub: image [alo-bhi, ahi-blo] */
    TEST_ASSERT(rb_sub(&r, &a, &b, prec) == RABIN_SUCCESS, "sweep sub ok");
    rq_sub(&img1, &alo, &bhi);
    rq_sub(&img2, &ahi, &blo);
    ASSERT_CONTAINS_RQ(&r, &img1, &img2, "sweep sub");

    /* mul: image = [min, max] over the four endpoint products */
    TEST_ASSERT(rb_mul(&r, &a, &b, prec) == RABIN_SUCCESS, "sweep mul ok");
    rq_mul(&t, &alo, &blo);
    rq_copy(&img1, &t);
    rq_copy(&img2, &t);
    rq_mul(&t, &alo, &bhi);
    if (rq_cmp(&t, &img1) < 0) rq_copy(&img1, &t);
    if (rq_cmp(&t, &img2) > 0) rq_copy(&img2, &t);
    rq_mul(&t, &ahi, &blo);
    if (rq_cmp(&t, &img1) < 0) rq_copy(&img1, &t);
    if (rq_cmp(&t, &img2) > 0) rq_copy(&img2, &t);
    rq_mul(&t, &ahi, &bhi);
    if (rq_cmp(&t, &img1) < 0) rq_copy(&img1, &t);
    if (rq_cmp(&t, &img2) > 0) rq_copy(&img2, &t);
    ASSERT_CONTAINS_RQ(&r, &img1, &img2, "sweep mul");

    /* div: exact corner image when b provably excludes 0; else reject. */
    if (rb_excludes_zero(&b)) {
      TEST_ASSERT(rb_div(&r, &a, &b, prec) == RABIN_SUCCESS, "sweep div ok");
      const rq_t* an[2] = {&alo, &ahi};
      const rq_t* bn[2] = {&blo, &bhi};
      int first = 1;
      for (int x = 0; x < 2; x++) {
        for (int y = 0; y < 2; y++) {
          rq_div(&t, an[x], bn[y]);
          if (first) {
            rq_copy(&img1, &t);
            rq_copy(&img2, &t);
            first = 0;
          } else {
            if (rq_cmp(&t, &img1) < 0) rq_copy(&img1, &t);
            if (rq_cmp(&t, &img2) > 0) rq_copy(&img2, &t);
          }
        }
      }
      ASSERT_CONTAINS_RQ(&r, &img1, &img2, "sweep div");
    } else {
      TEST_ASSERT(rb_div(&r, &a, &b, prec) == RABIN_ERR_DIV_BY_ZERO,
                  "sweep div rejects zero-containing b");
      TEST_ASSERT(is_poison(&r), "sweep div poisons on reject");
    }

    /* sqrt: image [sqrt(alo), sqrt(ahi)] for provably nonnegative inputs. */
    if (rb_is_nonneg(&a)) {
      TEST_ASSERT(rb_sqrt(&r, &a, prec) == RABIN_SUCCESS, "sweep sqrt ok");
      TEST_ASSERT(sqrt_image_contained(&r, &alo, &ahi), "sweep sqrt image");
    } else {
      TEST_ASSERT(rb_sqrt(&r, &a, prec) == RABIN_ERR_INVALID_ARG,
                  "sweep sqrt rejects negative");
      TEST_ASSERT(is_poison(&r), "sweep sqrt poisons on reject");
    }
  }

  rq_clear_multi(&alo, &ahi, &blo, &bhi, &img1, &img2, &t, NULL);
  rb_clear_multi(&a, &b, &r, NULL);
}

TEST(sound_random_sweep)
{
  for (size_t i = 0; i < SWEEP_N; i++) {
    int trials = SWEEP_PRECS[i] >= 1024 ? 4 : (SWEEP_PRECS[i] >= 256 ? 12 : 30);
    sweep_once(SWEEP_PRECS[i], trials);
  }
}

/* --- test 2: cancellation / absorption rigor ------------------------------ */

TEST(sound_cancellation)
{
  rb_t a, b, r;
  rb_init_multi(&a, &b, &r, NULL);

  /* (1 + 2^-800) - 1: the difference is an exactly representable dyadic, so
   * the result must stay EXACT at every prec (2-bit mantissa, no
   * truncation charge applies anywhere in the path). */
  for (size_t i = 0; i < SWEEP_N; i++) {
    u64 p = SWEEP_PRECS[i];
    rz_t big;
    rz_init(&big);
    rz_p2(&big, 800);
    rz_add_u64(&big, &big, 1); /* 2^800 + 1 */
    set_ball_exact(&a, &big, -800);
    rb_set_i64(&b, 1);
    TEST_ASSERT(rb_sub(&r, &a, &b, p) == RABIN_SUCCESS, "cancel sub ok");
    {
      rb_t want;
      rb_init(&want);
      rz_set_u64(&want.m, 1);
      want.e = -800;
      want.rm = 0;
      TEST_ASSERT(rb_contains(&r, &want), "cancel contains 2^-800");
      TEST_ASSERT(rb_is_exact(&r), "cancel inputs stay exact");
      rb_clear(&want);
    }
    rz_clear(&big);
  }

  /* (1 +/- 2^-40) - (1 +/- 2^-41): the result must cover the FULL spread
   * +/- 3*2^-41 around zero. */
  rb_set_i64(&a, 1);
  set_pow2_radius(&a, -40);
  rb_set_i64(&b, 1);
  set_pow2_radius(&b, -41);
  TEST_ASSERT(rb_sub(&r, &a, &b, 64) == RABIN_SUCCESS, "spread sub ok");
  {
    rq_t lo, hi;
    rq_init_multi(&lo, &hi, NULL);
    rz_set_u64(&lo.num, 3);
    rz_p2(&lo.den, 41);
    lo.num.is_neg = true;
    rq_normalize(&lo);
    rz_set_u64(&hi.num, 3);
    rz_p2(&hi.den, 41);
    ASSERT_CONTAINS_RQ(&r, &lo, &hi, "spread sub");
    rq_clear_multi(&lo, &hi, NULL);
  }

  /* Catastrophic cancellation with radii keeps the radius (never 0). */
  rb_set_i64(&a, 1000000007);
  set_pow2_radius(&a, -30);
  rb_set_i64(&b, 1000000007);
  set_pow2_radius(&b, -30);
  TEST_ASSERT(rb_sub(&r, &a, &b, 32) == RABIN_SUCCESS, "catcancel ok");
  TEST_ASSERT(!rb_is_exact(&r), "catcancel radius survives");
  {
    rb_t z;
    rb_init(&z);
    rb_set_i64(&z, 0);
    TEST_ASSERT(rb_contains(&r, &z), "catcancel covers 0");
    rb_clear(&z);
  }

  rb_clear_multi(&a, &b, &r, NULL);
}

/* --- test 3: domain errors are hard errors + poison, all precs ------------ */

TEST(sound_domain_errors)
{
  rb_t a, b, r;
  rb_init_multi(&a, &b, &r, NULL);

  for (size_t i = 0; i < SWEEP_N; i++) {
    u64 p = SWEEP_PRECS[i];
    rb_set_i64(&a, 1);

    for (int rep = 0; rep < 2; rep++) {
      rb_set_i64(&b, 0);
      TEST_ASSERT(rb_div(&r, &a, &b, p) == RABIN_ERR_DIV_BY_ZERO,
                  "dom div0 code");
      TEST_ASSERT(is_poison(&r), "dom div0 poison");

      rb_set_i64(&b, 1);
      set_pow2_radius(&b, 2); /* 1 +/- 4 straddles 0 */
      TEST_ASSERT(rb_div(&r, &a, &b, p) == RABIN_ERR_DIV_BY_ZERO,
                  "dom div straddle code");
      TEST_ASSERT(is_poison(&r), "dom div straddle poison");
      TEST_ASSERT(rb_inv(&r, &b, p) == RABIN_ERR_DIV_BY_ZERO,
                  "dom inv straddle");
      TEST_ASSERT(is_poison(&r), "dom inv straddle poison");

      rb_set_i64(&b, -1);
      TEST_ASSERT(rb_sqrt(&r, &b, p) == RABIN_ERR_INVALID_ARG,
                  "dom sqrt neg code");
      TEST_ASSERT(is_poison(&r), "dom sqrt neg poison");

      rb_set_i64(&b, 0);
      set_pow2_radius(&b, -100); /* 0 +/- 2^-100 is not provably >= 0 */
      TEST_ASSERT(rb_sqrt(&r, &b, p) == RABIN_ERR_INVALID_ARG,
                  "dom sqrt straddle code");
      TEST_ASSERT(is_poison(&r), "dom sqrt straddle poison");

      TEST_ASSERT(rb_ln(&r, &b, p) == RABIN_ERR_INVALID_ARG, "dom ln 0 code");
      TEST_ASSERT(is_poison(&r), "dom ln 0 poison");

      rb_set_i64(&b, 1);
      set_pow2_radius(&b, 3); /* straddles 0 -> not strictly positive */
      TEST_ASSERT(rb_ln(&r, &b, p) == RABIN_ERR_INVALID_ARG, "dom ln neg code");
      TEST_ASSERT(is_poison(&r), "dom ln neg poison");
    }

    /* A zero-centered ball 0 +/- 2^-1000 is legal input for exp (gives
     * 1 +/- tiny) but still rejected by ln (not strictly positive). */
    rb_set_i64(&b, 0);
    set_pow2_radius(&b, -1000);
    TEST_ASSERT(rb_exp(&r, &b, p) == RABIN_SUCCESS, "dom exp zero-ball ok");
    {
      rb_t one;
      rb_init(&one);
      rb_set_i64(&one, 1);
      TEST_ASSERT(rb_contains(&r, &one), "dom exp(0+-) contains 1");
      rb_clear(&one);
    }
    TEST_ASSERT(rb_ln(&r, &b, p) == RABIN_ERR_INVALID_ARG, "dom ln zero-ball");
    TEST_ASSERT(is_poison(&r), "dom ln zero-ball poison");

    /* Exact 0 sqrt stays legal. */
    rb_set_i64(&b, 0);
    TEST_ASSERT(rb_sqrt(&r, &b, p) == RABIN_SUCCESS, "dom sqrt(0) ok");
  }

  rb_clear_multi(&a, &b, &r, NULL);
}

/* --- test 4: ground-truth series oracles (exact rationals, no magic) -------
 *
 * ln2 = sum_{k>=1} 1/(k*2^k): the partial sum L_K is an exact lower bound
 * and the tail obeys 0 < ln2 - L_K < 1/((K+1)*2^K).
 *
 * e = sum_{k>=0} 1/k!: the partial sum E_K lower-bounds, and for K >= 1
 * the tail obeys 0 < e - E_K < 1/(K*K!) (geometric domination).
 *
 * pi via Machin: pi = 16*atan(1/5) - 4*atan(1/239); both alternating
 * series are bracketed by a partial sum +/- its next (magnitude) term.
 *
 * All sums are built with rq_t, so each oracle interval [lo, hi] is an
 * exact rational enclosure computed from integer arithmetic only. */

/* q = num / (den_mul * 2^den_pow2). */
static void rq_set_unit_pow(rq_t* q, uint64_t num, int den_pow2,
                            uint64_t den_mul)
{
  rz_set_u64(&q->num, num);
  rz_p2(&q->den, den_pow2);
  if (den_mul != 1) {
    rz_t m;
    rz_init(&m);
    rz_set_u64(&m, den_mul);
    rz_mul(&q->den, &q->den, &m);
    rz_clear(&m);
  }
  rq_normalize(q);
}

static void oracle_ln2(rq_t* lo, rq_t* hi, int K)
{
  rq_t sum, term;
  rq_init_multi(&sum, &term, NULL);
  rq_set_u64(&sum, 0);
  for (int k = 1; k <= K; k++) {
    rq_set_unit_pow(&term, 1, k, (uint64_t)k); /* 1/(k*2^k) */
    rq_add(&sum, &sum, &term);
  }
  rq_copy(lo, &sum);
  rq_copy(hi, &sum);
  rq_set_unit_pow(&term, 1, K, (uint64_t)(K + 1)); /* tail < 1/((K+1)*2^K) */
  rq_add(hi, hi, &term);
  rq_clear_multi(&sum, &term, NULL);
}

static void oracle_e(rq_t* lo, rq_t* hi, int K)
{
  rq_t sum, term, fact;
  rq_init_multi(&sum, &term, &fact, NULL);
  rq_set_u64(&sum, 0);
  rq_set_u64(&fact, 1);
  for (int k = 0; k <= K; k++) {
    if (k > 0) {
      rz_t kk;
      rz_init(&kk);
      rz_set_u64(&kk, (u64)k);
      rz_mul(&fact.num, &fact.num, &kk); /* fact = k! */
      rq_normalize(&fact);
      rz_clear(&kk);
    }
    rq_inv(&term, &fact); /* term = 1/k! */
    rq_add(&sum, &sum, &term);
  }
  rq_copy(lo, &sum);
  rq_copy(hi, &sum);
  /* tail < 1/(K*K!): term = 1/(K * k!) with k! still in fact. */
  {
    rz_t kk;
    rz_init(&kk);
    rz_set_u64(&kk, (u64)K);
    rz_mul(&fact.num, &fact.num, &kk); /* fact = K*K! */
    rq_normalize(&fact);
    rq_inv(&term, &fact);
    rz_clear(&kk);
  }
  rq_add(hi, hi, &term);
  rq_clear_multi(&sum, &term, &fact, NULL);
}

/* sum = Σ_{n=0..N} (-1)^n * coeff / ((2n+1) * a^(2n+1)), and on return
 * err = coeff / ((2N+3) * a^(2N+3)) (brackets the truncated tail).
 * sum and err must be initialized by the caller. */
static void atan_terms(rq_t* sum, rq_t* err, uint64_t a, uint64_t coeff, int N)
{
  rq_t term;
  rz_t p, odd, c;
  rq_init(&term);
  rz_init_multi(&p, &odd, &c, NULL);
  rq_set_u64(sum, 0);
  rz_set_u64(&p, a); /* p = a^(2n+1) */
  for (int n = 0; n <= N; n++) {
    rz_set_u64(&odd, (u64)(2 * n + 1));
    rz_mul(&c, &p, &odd);
    rz_set_u64(&term.num, coeff);
    rz_copy(&term.den, &c);
    rq_normalize(&term);
    if (n & 1)
      rq_sub(sum, sum, &term);
    else
      rq_add(sum, sum, &term);
    if (n < N) {
      rz_set_u64(&odd, a * a);
      rz_mul(&p, &p, &odd);
    }
  }
  /* err: p is a^(2N+1); multiply by a^2 * (2N+3). */
  rz_set_u64(&odd, a * a);
  rz_mul(&p, &p, &odd);
  rz_set_u64(&c, (u64)(2 * N + 3));
  rz_mul(&p, &p, &c);
  rz_set_u64(&err->num, coeff);
  rz_copy(&err->den, &p);
  rq_normalize(err);
  rq_clear(&term);
  rz_clear_multi(&p, &odd, &c, NULL);
}

static void oracle_pi(rq_t* lo, rq_t* hi, int N)
{
  rq_t SA, eA, SB, eB;
  rq_init_multi(&SA, &eA, &SB, &eB, NULL);
  atan_terms(&SA, &eA, 5, 16, N);
  atan_terms(&SB, &eB, 239, 4, N);
  /* pi = SA' - SB' with SA' in [SA-eA, SA+eA], SB' in [SB-eB, SB+eB]. */
  rq_sub(lo, &SA, &eA);
  rq_add(&SB, &SB, &eB);
  rq_sub(lo, lo, &SB);
  rq_add(hi, &SA, &eA);
  rq_sub(&SB, &SB, &eB);
  rq_sub(hi, hi, &SB);
  rq_clear_multi(&SA, &eA, &SB, &eB, NULL);
}

/* The ball must overlap the certified oracle interval (soundness) and carry
 * ~prec bits of accuracy (anti-sloppiness). All comparisons exact. */
static void check_oracle(const rb_t* ball, const rq_t* lo, const rq_t* hi,
                         u64 prec, const char* tag)
{
  rq_t blo, bhi;
  rq_init_multi(&blo, &bhi, NULL);
  ball_bound_rq(&blo, ball, -1);
  ball_bound_rq(&bhi, ball, +1);
  TEST_ASSERT(rq_cmp(&blo, hi) <= 0, tag);
  TEST_ASSERT(rq_cmp(&bhi, lo) >= 0, tag);
  i64 acc = rb_rel_accuracy_bits(ball);
  i64 need = (i64)prec - 12;
  if (need < 1) need = 1;
  TEST_ASSERT(acc >= need, tag);
  rq_clear_multi(&blo, &bhi, NULL);
}

TEST(sound_oracles)
{
  rb_t c;
  rb_init(&c);
  rq_t lo, hi;
  rq_init_multi(&lo, &hi, NULL);

  for (size_t i = 0; i < SWEEP_N; i++) {
    int p = (int)SWEEP_PRECS[i];

    TEST_ASSERT(rb_set_ln2(&c, (u64)p) == RABIN_SUCCESS, "oracle ln2 ok");
    oracle_ln2(&lo, &hi, p + 16);
    check_oracle(&c, &lo, &hi, (u64)p, "ln2 in series oracle");

    TEST_ASSERT(rb_set_e(&c, (u64)p) == RABIN_SUCCESS, "oracle e ok");
    oracle_e(&lo, &hi, p / 2 > 16 ? p / 2 : 16);
    check_oracle(&c, &lo, &hi, (u64)p, "e in factorial oracle");

    TEST_ASSERT(rb_set_pi(&c, (u64)p) == RABIN_SUCCESS, "oracle pi ok");
    oracle_pi(&lo, &hi, p / 4 + 8);
    check_oracle(&c, &lo, &hi, (u64)p, "pi in Machin oracle");
  }

  rq_clear_multi(&lo, &hi, NULL);
  rb_clear(&c);
  rb_clear_constants();
}

/* --- test 5: exp/ln chain soundness (identity round-trips) ---------------- */

TEST(sound_exp_ln_roundtrip)
{
  rb_t x, l, w;
  rb_init_multi(&x, &l, &w, NULL);

  for (size_t i = 0; i < SWEEP_N; i++) {
    u64 p = SWEEP_PRECS[i];

    rb_set_i64(&x, 7);
    TEST_ASSERT(rb_exp(&l, &x, p) == RABIN_SUCCESS, "rt exp ok");
    TEST_ASSERT(rb_ln(&w, &l, p) == RABIN_SUCCESS, "rt ln ok");
    TEST_ASSERT(rb_contains(&w, &x), "rt ln(exp 7) contains 7");

    rb_set_i64(&x, -3);
    TEST_ASSERT(rb_exp(&l, &x, p) == RABIN_SUCCESS, "rt exp neg ok");
    TEST_ASSERT(rb_ln(&w, &l, p) == RABIN_SUCCESS, "rt ln neg ok");
    TEST_ASSERT(rb_contains(&w, &x), "rt ln(exp -3) contains -3");

    /* a = 3/2 +/- 2^-40 exact dyadic band survives exp(ln(.)) */
    rz_set_u64(&x.m, 3);
    x.e = -1;
    x.rm = 0;
    set_pow2_radius(&x, -40);
    TEST_ASSERT(rb_ln(&l, &x, p) == RABIN_SUCCESS, "rt ln band ok");
    TEST_ASSERT(rb_exp(&w, &l, p) == RABIN_SUCCESS, "rt exp band ok");
    TEST_ASSERT(rb_contains(&w, &x), "rt exp(ln band) contains band");

    /* exp(10*ln2) contains exact 1024; exp(-3*ln2) contains 1/8. */
    {
      rb_t ln2, ten, key;
      rb_init_multi(&ln2, &ten, &key, NULL);
      rb_set_ln2(&ln2, p + 32);
      rb_set_i64(&ten, 10);
      TEST_ASSERT(rb_mul(&l, &ln2, &ten, p + 32) == RABIN_SUCCESS,
                  "rt mul ln2 ok");
      TEST_ASSERT(rb_exp(&w, &l, p + 32) == RABIN_SUCCESS, "rt exp ln2 ok");
      rz_set_u64(&key.m, 1024);
      key.e = 0;
      key.rm = 0;
      TEST_ASSERT(rb_contains(&w, &key), "rt exp(10 ln2) contains 1024");

      rb_set_i64(&ten, -3);
      TEST_ASSERT(rb_mul(&l, &ln2, &ten, p + 32) == RABIN_SUCCESS,
                  "rt mul neg ok");
      TEST_ASSERT(rb_exp(&w, &l, p + 32) == RABIN_SUCCESS, "rt exp neg2 ok");
      rz_set_u64(&key.m, 1);
      key.e = -3;
      TEST_ASSERT(rb_contains(&w, &key), "rt exp(-3 ln2) contains 1/8");
      rb_clear_multi(&ln2, &ten, &key, NULL);
    }
  }

  rb_clear_multi(&x, &l, &w, NULL);
  rb_clear_constants();
}

/* --- test 6: deep binary exponents (|e| up to 2^45), no overflow ---------- */

TEST(deep_exponents_no_overflow)
{
  static const int64_t EXPS[] = {
      -(INT64_C(1) << 45), -(INT64_C(1) << 20), -1000, 0, 1000,
      INT64_C(1) << 20,    INT64_C(1) << 45};
  static const u64 PRECS[] = {32, 128, 512};
  rb_t a, b, r, q, want;
  rb_init_multi(&a, &b, &r, &q, &want, NULL);

  for (size_t i = 0; i < sizeof(EXPS) / sizeof(EXPS[0]); i++) {
    for (size_t j = 0; j < sizeof(PRECS) / sizeof(PRECS[0]); j++) {
      u64 p = PRECS[j];
      i64 e0 = EXPS[i];
      i64 e1 = e0 + 1000;

      /* a = 3*2^e0, b = 5*2^e1 exact: product exact 15*2^(e0+e1). */
      rz_set_u64(&a.m, 3);
      a.e = e0;
      a.rm = 0;
      rz_set_u64(&b.m, 5);
      b.e = e1;
      b.rm = 0;
      TEST_ASSERT(rb_mul(&r, &a, &b, p) == RABIN_SUCCESS, "deep mul ok");
      rz_set_u64(&want.m, 15);
      want.e = e0 + e1;
      want.rm = 0;
      TEST_ASSERT(rb_equal(&r, &want), "deep mul exact value");

      /* Squaring doubles the exponent: still far below 2^53. */
      TEST_ASSERT(rb_sqr(&q, &r, p) == RABIN_SUCCESS, "deep sqr ok");
      rz_set_u64(&want.m, 225);
      want.e = 2 * (e0 + e1);
      TEST_ASSERT(rb_equal(&q, &want), "deep sqr exact value");

      /* Aligned exact add and self-subtraction at depth. */
      TEST_ASSERT(rb_add(&r, &a, &a, p) == RABIN_SUCCESS, "deep add ok");
      rz_set_u64(&want.m, 6);
      want.e = e0;
      TEST_ASSERT(rb_equal(&r, &want), "deep add exact value");
      TEST_ASSERT(rb_sub(&r, &a, &a, p) == RABIN_SUCCESS, "deep sub ok");
      TEST_ASSERT(rb_is_exact_zero(&r), "deep self-sub exact zero");

      /* Division of deep dyadics: (3*2^e0) / (5*2^e1) is inexact but must
       * stay tight and carry the deep exponent. */
      TEST_ASSERT(rb_div(&r, &a, &b, p) == RABIN_SUCCESS, "deep div ok");
      TEST_ASSERT(rb_rel_accuracy_bits(&r) >= (i64)p - 12, "deep div tight");
      /* r * b contains a exactly. */
      TEST_ASSERT(rb_mul(&q, &r, &b, p) == RABIN_SUCCESS, "deep div chk ok");
      rz_set_u64(&want.m, 3);
      want.e = e0;
      TEST_ASSERT(rb_contains(&q, &want), "deep div roundtrip contains");
    }

    /* exp/ln with deep midpoint exponents. The transcendental layer has
     * its own documented domain, tighter than the +/-2^53 ball-store
     * range: argument reduction is capped at k = 2^24 (TRSC_K_MAX), so
     * ln accepts |floor(log2 mid)| <= 2^24 and exp accepts
     * |round(mid/ln2)| <= 2^24; everything beyond is RABIN_ERR_OVERFLOW
     * plus poison (never a wrong answer). */
    {
      u64 p = 256;
      rz_set_u64(&a.m, 1);
      a.e = EXPS[i];
      a.rm = 0;
      if (EXPS[i] > (INT64_C(1) << 24) || EXPS[i] < -(INT64_C(1) << 24)) {
        TEST_ASSERT(rb_ln(&r, &a, p) == RABIN_ERR_OVERFLOW,
                    "deep ln out of domain reports overflow");
        TEST_ASSERT(is_poison(&r), "deep ln overflow poisons");
      } else {
        TEST_ASSERT(rb_ln(&r, &a, p) == RABIN_SUCCESS, "deep ln ok");
        TEST_ASSERT(rb_exp(&q, &r, p) == RABIN_SUCCESS, "deep exp ok");
        TEST_ASSERT(rb_contains(&q, &a), "deep exp(ln) contains");
      }
    }
  }

  /* Exact domain edges of the transcendental layer. */
  {
    u64 p = 64;
    rz_set_u64(&a.m, 1);
    a.rm = 0;
    a.e = INT64_C(1) << 24;
    TEST_ASSERT(rb_ln(&r, &a, p) == RABIN_SUCCESS, "ln at k=2^24 ok");
    a.e = (INT64_C(1) << 24) + 1;
    TEST_ASSERT(rb_ln(&r, &a, p) == RABIN_ERR_OVERFLOW, "ln past k=2^24");
    TEST_ASSERT(is_poison(&r), "ln domain edge poisons");

    /* exp domain is on the VALUE: argument reduction needs k =
     * round(x/ln2) <= 2^24, i.e. |x| < ~1.16e7. */
    a.m.is_neg = false;
    rz_set_u64(&a.m, UINT64_C(10000000));
    a.e = 0;
    TEST_ASSERT(rb_exp(&r, &a, p) == RABIN_SUCCESS, "exp(1e7) ok");
    rz_set_u64(&a.m, UINT64_C(1) << 24);
    a.e = 0;
    TEST_ASSERT(rb_exp(&r, &a, p) == RABIN_ERR_OVERFLOW, "exp(2^24) past k");
    TEST_ASSERT(is_poison(&r), "exp domain edge poisons");
  }

  rb_clear_multi(&a, &b, &r, &q, &want, NULL);
}

/* --- test 7: exponent-range boundary behavior, no int64 wraparound -------- */

TEST(exponent_range_boundary)
{
  rb_t a, b, r;
  rb_init_multi(&a, &b, &r, NULL);

  const i64 MAXE = RB_EXP_MAX; /*  2^53 */
  const i64 MINE = RB_EXP_MIN; /* -2^53 */

  /* Exact boundary success: (2^(2^52))^2 = 2^(2^53), exponent == MAXE. */
  rz_set_u64(&a.m, 1);
  a.e = INT64_C(1) << 52;
  a.rm = 0;
  TEST_ASSERT(rb_sqr(&r, &a, 64) == RABIN_SUCCESS, "sqr at ceiling ok");
  TEST_ASSERT(r.e == MAXE && r.rm == 0, "sqr lands exactly on RB_EXP_MAX");

  /* Past the ceiling the exponent is clamped and reported, twice
   * deterministically; no int64 wraparound happens anywhere. */
  for (int rep = 0; rep < 2; rep++) {
    rz_set_u64(&a.m, 1);
    a.e = MAXE;
    a.rm = 0;
    rz_set_u64(&b.m, 1);
    b.e = MAXE;
    b.rm = 0;
    rz_set_u64(&r.m, 1); /* deterministic start for the sqr check */
    r.e = MAXE;
    r.rm = 0;
    /* Squaring a ceiling ball pushes the (clamped) exponent sum way past
     * the range: must report OVERFLOW, never a wrapped exponent. */
    TEST_ASSERT(rb_sqr(&r, &r, 64) == RABIN_ERR_OVERFLOW,
                "ceiling sqr overflows (clamped)");
    TEST_ASSERT(rb_mul(&r, &a, &b, 64) == RABIN_ERR_OVERFLOW,
                "2^MAXE * 2^MAXE overflows (clamped)");
    /* Midpoint mantissas are NOT renormalized on store, so the doubled
     * mantissa 2 * 2^MAXE stays representable at e == MAXE exactly. */
    TEST_ASSERT(rb_add(&r, &a, &b, 64) == RABIN_SUCCESS,
                "2^MAXE + 2^MAXE stays at ceiling exponent");
    TEST_ASSERT(r.e == MAXE && r.rm == 0, "add keeps ceiling exponent");
    rb_t want;
    rb_init(&want);
    rz_set_u64(&want.m, 1);
    want.e = MAXE + 1; /* poked directly: past what ball_store would accept */
    want.rm = 0;
    TEST_ASSERT(rb_contains(&r, &want) && rb_contains(&want, &r),
                "doubled mantissa equals 2^(MAXE+1) exactly");
    rb_clear(&want);
  }

  /* Negative side mirrors: floor boundary success, then overflow. */
  rz_set_u64(&a.m, 1);
  a.e = -(INT64_C(1) << 52);
  a.rm = 0;
  TEST_ASSERT(rb_sqr(&r, &a, 64) == RABIN_SUCCESS, "sqr at floor ok");
  TEST_ASSERT(r.e == MINE && r.rm == 0, "sqr lands exactly on RB_EXP_MIN");
  TEST_ASSERT(rb_mul(&r, &r, &a, 64) == RABIN_ERR_OVERFLOW,
              "past-floor mul overflows");

  /* Radius exponents: a ball 1 +/- 2^MAXE is storable; doubling its radius
   * overflows. Dividing by it must fail too: the reciprocal enclosure's
   * scale runs past the exponent range (OVERFLOW, poisoned) — ordinary
   * zero-straddling divisors report DIV_BY_ZERO, covered in
   * sound_domain_errors. Either way this is a sound refusal. */
  rz_set_u64(&a.m, 1);
  a.e = 0;
  a.rm = UINT64_C(0x8000000000000000);
  a.re = MAXE;
  TEST_ASSERT(rb_add(&r, &a, &a, 64) == RABIN_ERR_OVERFLOW,
              "radius past ceiling overflows");
  TEST_ASSERT(is_poison(&r), "radius past ceiling add poisons");
  TEST_ASSERT(rb_div(&r, &a, &a, 64) == RABIN_ERR_OVERFLOW,
              "huge-radius div overflows");
  TEST_ASSERT(is_poison(&r), "huge-radius div poisons");
  TEST_ASSERT(rb_inv(&r, &a, 64) == RABIN_ERR_OVERFLOW,
              "huge-radius inv overflows");
  TEST_ASSERT(is_poison(&r), "huge-radius inv poisons");

  /* A radius exactly AT the ceiling stays legal: adding zero to a ball
   * whose radius has re == MAXE must succeed. */
  rb_set_i64(&b, 0);
  TEST_ASSERT(rb_add(&r, &a, &b, 64) == RABIN_SUCCESS, "radius at ceiling ok");
  TEST_ASSERT(r.re == MAXE, "radius kept at ceiling exponent");

  /* State sanity: after all the overflow traffic, ordinary operations and
   * decimal rendering still work. */
  rb_set_i64(&a, 2);
  rb_set_i64(&b, 3);
  TEST_ASSERT(rb_mul(&r, &a, &b, 64) == RABIN_SUCCESS, "post-limit mul ok");
  {
    rb_t want;
    rb_init(&want);
    rb_set_i64(&want, 6);
    TEST_ASSERT(rb_equal(&r, &want), "post-limit value correct");
    rb_clear(&want);
  }
  {
    char buf[256];
    TEST_ASSERT(rb_get_decimal(&r, buf, sizeof(buf)) == RABIN_SUCCESS,
                "post-limit decimal ok");
  }

  rb_clear_multi(&a, &b, &r, NULL);
}

/* --- test 8: accuracy grows with prec, no spurious range hits ------------- */

TEST(precision_tightening)
{
  static const u64 PRECS[] = {32, 64, 128, 256, 512, 1024, 2048, 4096};
  const size_t NP = sizeof(PRECS) / sizeof(PRECS[0]);
  rb_t a, b, r;
  rb_init_multi(&a, &b, &r, NULL);

  i64 prev13 = -1, prevH = -1, prevS = -1;
  for (size_t i = 0; i < NP; i++) {
    u64 p = PRECS[i];

    /* 1/3: relative accuracy tracks prec and grows monotonically. */
    rb_set_i64(&a, 1);
    rb_set_i64(&b, 3);
    TEST_ASSERT(rb_div(&r, &a, &b, p) == RABIN_SUCCESS, "tight 1/3 ok");
    i64 acc = rb_rel_accuracy_bits(&r);
    TEST_ASSERT(acc >= (i64)p - 8, "tight 1/3 acc >= prec-8");
    TEST_ASSERT(acc > prev13, "tight 1/3 acc grows");
    prev13 = acc;

    /* Harmonic sum H_16 = sum 1/k: accumulated rounding, still ~prec bits. */
    rb_set_i64(&r, 0);
    int ok = 1;
    for (u64 k = 1; k <= 16 && ok; k++) {
      rb_set_i64(&a, 1);
      rb_set_u64(&b, k);
      ok = rb_div(&a, &a, &b, p) == RABIN_SUCCESS;
      if (ok) ok = rb_add(&r, &r, &a, p) == RABIN_SUCCESS;
    }
    TEST_ASSERT(ok, "tight H16 ok");
    acc = rb_rel_accuracy_bits(&r);
    TEST_ASSERT(acc >= (i64)p - 24, "tight H16 acc >= prec-24");
    TEST_ASSERT(acc >= prevH, "tight H16 acc grows");
    prevH = acc;

    /* sqrt(2) at prec 4096: deep radii, deep exponents, no range hits. */
    rb_set_i64(&a, 2);
    TEST_ASSERT(rb_sqrt(&r, &a, p) == RABIN_SUCCESS, "tight sqrt2 ok");
    acc = rb_rel_accuracy_bits(&r);
    TEST_ASSERT(acc >= (i64)p - 8, "tight sqrt2 acc >= prec-8");
    TEST_ASSERT(acc >= prevS, "tight sqrt2 acc grows");
    prevS = acc;

    /* Chain at the far end: pi + ln2 and their product, at prec 4096,
     * must not trip any exponent limit (the +/-2^53 guard is far away). */
    {
      rb_t c1, c2;
      rb_init_multi(&c1, &c2, NULL);
      TEST_ASSERT(rb_set_pi(&c1, p) == RABIN_SUCCESS, "tight pi ok");
      TEST_ASSERT(rb_set_ln2(&c2, p) == RABIN_SUCCESS, "tight ln2 ok");
      TEST_ASSERT(rb_add(&r, &c1, &c2, p) == RABIN_SUCCESS, "tight pi+ln2 ok");
      acc = rb_rel_accuracy_bits(&r);
      TEST_ASSERT(acc >= (i64)p - 20, "tight pi+ln2 acc >= prec-20");
      TEST_ASSERT(rb_mul(&r, &c1, &c2, p) == RABIN_SUCCESS, "tight pi*ln2 ok");
      acc = rb_rel_accuracy_bits(&r);
      TEST_ASSERT(acc >= (i64)p - 20, "tight pi*ln2 mul acc >= prec-20");
      rb_clear_multi(&c1, &c2, NULL);
    }
  }

  rb_clear_multi(&a, &b, &r, NULL);
  rb_clear_constants();
}

/* --- test 9: Rademacher-style sign series over enclosed inputs ------------
 *
 * S(t) = sum_{k=1..N} c_k * f_k(t) with f_k(t) = sgn(sin(2^k * pi * t)).
 * f_k is +1 on floor(2^k t) even, -1 on floor(2^k t) odd, 0 at the jumps
 * (2^k t integral). All inputs and sample points are multiples of 2^-24,
 * so for k <= 20 every decision below is exact int64 lattice arithmetic:
 * the jumps sit at j/2^k and a term is "unresolved" over an input ball
 * exactly when the open image interval contains a jump.
 *
 * Weights: POW2 uses c_k = 2^-k (exact dyadic balls); INVSQ uses
 * c_k = 1/k^2 (resolved terms computed by rb_div; unresolved terms covered
 * by the exact dyadic bound 1/k^2 <= 2^(-2*floor(log2 k))).
 *
 * Assertions: (a) the ball sum contains the EXACT value S(t0) at interior
 * sample points; (b) the radius is at least the sum of unresolved weights
 * (information-theoretic floor: the library only ever adds nonnegative
 * radius charges); (c) POW2 + exact input yields an EXACT result with the
 * exact value; (d) INVSQ accuracy tightens monotonically with prec while
 * straddling inputs keep their floor at every prec.
 */

#define RD_N 20
#define RD_D 24

typedef enum { RD_POW2, RD_INVSQ } rd_weight_t;

/* floor(n / 2^s) without implementation-defined shifts on negatives. */
static int64_t i64_floor_div(int64_t n, int s)
{
  const int64_t p = INT64_C(1) << s;
  if (n >= 0) return n >> s;
  return -(((-n) + p - 1) >> s);
}

/* f_k at the exact point num/2^RD_D scaled by 2^k: x = (num << k)/2^(RD_D-k).
 */
static int rd_sign_at(int64_t num, int k)
{
  int64_t nx = num << k;
  int D = RD_D - k;
  if ((nx & ((INT64_C(1) << D) - 1)) == 0) return 0; /* exact jump point */
  int64_t fl = i64_floor_div(nx, D);
  return (fl & 1) ? -1 : 1;
}

/* Does the open interval (nl/2^RD_D, nr/2^RD_D) contain a jump j/2^k of
 * f_k, i.e. an integer strictly inside (nl<<k, nr<<k)/2^(RD_D-k)? */
static int rd_unresolved(int64_t nl, int64_t nr, int k)
{
  int64_t nL = nl << k, nR = nr << k;
  int D = RD_D - k;
  int64_t j = i64_floor_div(nL, D) + 1; /* smallest integer > nL/2^D */
  return (j << D) < nR;
}

/* Exact dyadic upper bound 2^(-2*floor(log2 k)) >= 1/k^2. */
static int rd_pow2_bound_exp(int k)
{
  int fl = 0;
  while ((1 << (fl + 1)) <= k) fl++;
  return -2 * fl;
}

/* Accumulate the exact rational sum S(t0) of f_k(t0)*c_k into acc. */
static void rd_exact_at(rq_t* acc, int64_t num, rd_weight_t w)
{
  rq_t term;
  rq_init(&term);
  for (int k = 1; k <= RD_N; k++) {
    int s = rd_sign_at(num, k);
    if (s == 0) continue;
    if (w == RD_POW2) {
      rz_set_u64(&term.num, 1);
      term.num.is_neg = (s < 0);
      rz_p2(&term.den, k);
    } else {
      rz_set_u64(&term.num, 1);
      term.num.is_neg = (s < 0);
      rz_set_u64(&term.den, (u64)k * (u64)k);
    }
    rq_normalize(&term);
    rq_add(acc, acc, &term);
  }
  rq_clear(&term);
}

/* Accumulate the exact sum of unresolved weights into floor_sum. */
static void rd_floor_sum(rq_t* floor_sum, int64_t nl, int64_t nr, rd_weight_t w)
{
  rq_t term;
  rq_init(&term);
  for (int k = 1; k <= RD_N; k++) {
    if (!rd_unresolved(nl, nr, k)) continue;
    if (w == RD_POW2) {
      rz_set_u64(&term.num, 1);
      rz_p2(&term.den, k);
    } else {
      rz_set_u64(&term.num, 1);
      rz_set_u64(&term.den, (u64)k * (u64)k);
    }
    rq_normalize(&term);
    rq_add(floor_sum, floor_sum, &term);
  }
  rq_clear(&term);
}

/* Sum the series as balls at working precision p over the input ball with
 * midpoint numerator mid/2^RD_D and radius exponent rre (INT64_MIN: point
 * input). Returns via 'out'; 'radius_floor' (exact rationals) accumulates. */
static void rd_ball_sum(rb_t* out, int64_t mid, int64_t rre, rd_weight_t w,
                        u64 p)
{
  rb_t acc, term, one, kk;
  rb_init_multi(&acc, &term, &one, &kk, NULL);
  rb_set_i64(&acc, 0);

  for (int k = 1; k <= RD_N; k++) {
    int unresolved;
    if (rre == INT64_MIN) {
      unresolved = 0; /* exact point input: every sign decided */
    } else {
      int64_t rad = INT64_C(1)
                    << (RD_D + rre); /* radius as /2^RD_D numerator */
      unresolved = rd_unresolved(mid - rad, mid + rad, k);
    }

    if (w == RD_POW2) {
      if (unresolved) {
        rb_set_i64(&term, 0);
        set_pow2_radius(&term, -k);
      } else {
        int s = rd_sign_at(mid, k);
        rz_set_u64(&term.m, s == 0 ? 0 : 1);
        term.m.is_neg = (s < 0);
        term.e = -k;
        term.rm = 0;
        if (s == 0) term.e = 0;
      }
    } else {
      /* c_k ball: 1/k^2 via division (rounds at prec p). */
      rb_set_i64(&one, 1);
      rb_set_u64(&kk, (u64)k * (u64)k);
      TEST_ASSERT(rb_div(&term, &one, &kk, p) == RABIN_SUCCESS,
                  "rademacher ck ok");
      if (unresolved) {
        /* Cover [-c_hi, c_hi] by 0 +/- 2^(-2*floor(log2 k)) >= 1/k^2; the
         * accumulated ball radius only grows from here on. */
        rb_set_i64(&term, 0);
        set_pow2_radius(&term, rd_pow2_bound_exp(k));
      } else {
        int s = rd_sign_at(mid, k);
        if (s < 0) rb_neg(&term, &term);
        if (s == 0) {
          /* jump exactly at the point: term contributes 0; replace by an
           * exact 0 so the enclosing ball property is trivial. */
          rb_set_i64(&term, 0);
        }
      }
    }
    TEST_ASSERT(rb_add(&acc, &acc, &term, p) == RABIN_SUCCESS,
                "rademacher add ok");
  }

  rb_set(out, &acc);
  rb_clear_multi(&acc, &term, &one, &kk, NULL);
}

TEST(rademacher_series)
{
  /* Input t = mid / 2^24 with an optional exact power-of-two radius 2^rre. */
  static const struct {
    const char* name;
    int64_t mid;
    int64_t rre; /* INT64_MIN: exact point input */
  } INPUTS[] = {
      /* t ~ 0.3, generic point */
      {"generic", INT64_C(5033165), -12},
      /* t ~ 1/3: binary expansion never terminates */
      {"third", INT64_C(5592406), -3},
      /* center 3 ulp past the jump t = 1/512 = 2^-9 of every k >= 9 */
      {"near-jump", INT64_C(32771), INT64_MIN},
      {"near-jump-wide", INT64_C(32771), -20},
  };
  static const u64 PRECS[] = {32, 64, 128, 256, 512, 1024, 2048};

  rb_t res;
  rb_init(&res);
  rq_t sx, floor_sum, blo, bhi;
  rq_init_multi(&sx, &floor_sum, &blo, &bhi, NULL);

  i64 invsq_prev_acc = -1;
  for (size_t i = 0; i < sizeof(INPUTS) / sizeof(INPUTS[0]); i++) {
    for (size_t wp = 0; wp < 2; wp++) {
      rd_weight_t w = (rd_weight_t)wp;
      for (size_t pi = 0; pi < sizeof(PRECS) / sizeof(PRECS[0]); pi++) {
        u64 p = PRECS[pi];
        int64_t mid = INPUTS[i].mid;
        int64_t rre = INPUTS[i].rre;

        rd_ball_sum(&res, mid, rre, w, p);

        /* Endpoint numerators of the input ball at scale 2^24. */
        int64_t nl = mid, nr = mid;
        if (rre != INT64_MIN) {
          int64_t rad = INT64_C(1) << (RD_D + rre);
          nl -= rad;
          nr += rad;
        }

        /* (b) information floor: radius >= sum of unresolved weights. */
        rq_set_u64(&floor_sum, 0);
        rd_floor_sum(&floor_sum, nl, nr, w);
        ball_bound_rq(&blo, &res, -1);
        ball_bound_rq(&bhi, &res, +1);
        rq_sub(&blo, &bhi, &blo); /* blo = full width = 2*radius */
        rq_add(&floor_sum, &floor_sum, &floor_sum);
        TEST_ASSERT(rq_cmp(&blo, &floor_sum) >= 0, "rademacher radius floor");

        /* (a) containment of exact interior sample evaluations. */
        {
          const int64_t* samples;
          int64_t off_samples[3];
          int nsamp;
          if (rre == INT64_MIN) {
            samples = &mid;
            nsamp = 1;
          } else {
            int64_t half = (INT64_C(1) << (RD_D + rre)) >> 1;
            off_samples[0] = mid - half;
            off_samples[1] = mid;
            off_samples[2] = mid + half;
            samples = off_samples;
            nsamp = 3;
          }
          for (int s = 0; s < nsamp; s++) {
            rq_set_u64(&sx, 0);
            rd_exact_at(&sx, samples[s], w);
            TEST_ASSERT(ball_contains_rq(&res, &sx), "rademacher contains S");
          }
        }

        /* (c) POW2 + exact point input: the whole sum is an exact dyadic
         * multiple of 2^-RD_N and must come out EXACT. */
        if (w == RD_POW2 && rre == INT64_MIN) {
          TEST_ASSERT(rb_is_exact(&res), "rademacher pow2 point exact");
          /* Exact value: sum f_k * 2^(RD_N-k) / 2^RD_N. */
          int64_t num = 0;
          for (int k = 1; k <= RD_N; k++) {
            int s = rd_sign_at(mid, k);
            if (s > 0)
              num += INT64_C(1) << (RD_N - k);
            else if (s < 0)
              num -= INT64_C(1) << (RD_N - k);
          }
          rb_t want;
          rb_init(&want);
          rz_set_u64(&want.m, num < 0 ? (u64)(-num) : (u64)num);
          want.m.is_neg = (num < 0);
          want.e = -RD_N;
          want.rm = 0;
          TEST_ASSERT(rb_equal(&res, &want), "rademacher pow2 exact value");
          rb_clear(&want);
        }

        /* (d) INVSQ always carries a strictly positive radius. For POINT
         * inputs every term is resolved, so the only radius mass is the
         * per-term rounding and accuracy must tighten monotonically with
         * prec. Straddling inputs keep the (prec-independent) floor from
         * above, which (b) already certifies. */
        if (w == RD_INVSQ) {
          TEST_ASSERT(!rb_is_exact(&res), "rademacher invsq inexact");
          if (rre == INT64_MIN) {
            i64 acc = rb_rel_accuracy_bits(&res);
            TEST_ASSERT(acc >= (i64)p - 40 - RD_N, "rademacher invsq acc");
            TEST_ASSERT(acc > invsq_prev_acc, "rademacher invsq tightens");
            invsq_prev_acc = acc;
          }
        }
      }
    }
  }

  rq_clear_multi(&sx, &floor_sum, &blo, &bhi, NULL);
  rb_clear(&res);
}

/* --- ball-op throughput chart (printed after the test report) ------------- */

typedef struct {
  u64 prec;
  rb_t a, b, r;
} bench_ctx_t;

static uint64_t op_ball_add(void* ctx, size_t iters)
{
  bench_ctx_t* c = (bench_ctx_t*)ctx;
  uint64_t sink = 0;
  for (size_t i = 0; i < iters; i++) {
    rb_add(&c->r, &c->a, &c->b, c->prec);
    sink ^= c->r.rm;
  }
  return sink;
}

static uint64_t op_ball_mul(void* ctx, size_t iters)
{
  bench_ctx_t* c = (bench_ctx_t*)ctx;
  uint64_t sink = 0;
  for (size_t i = 0; i < iters; i++) {
    rb_mul(&c->r, &c->a, &c->b, c->prec);
    sink ^= c->r.rm;
  }
  return sink;
}

static uint64_t op_ball_div(void* ctx, size_t iters)
{
  bench_ctx_t* c = (bench_ctx_t*)ctx;
  uint64_t sink = 0;
  for (size_t i = 0; i < iters; i++) {
    rb_div(&c->r, &c->a, &c->b, c->prec);
    sink ^= c->r.rm;
  }
  return sink;
}

static void run_ball_throughput_chart(void)
{
  static const u64 PRECS[] = {32, 128, 512, 2048};
  const size_t NP = sizeof(PRECS) / sizeof(PRECS[0]);
  bench_ctx_t ctxs[4];
  bench_case_t cases[4];
  size_t built = 0;

  for (size_t i = 0; i < NP; i++) {
    if (rb_init_multi(&ctxs[i].a, &ctxs[i].b, &ctxs[i].r, NULL) !=
        RABIN_SUCCESS)
      break;
    ctxs[i].prec = PRECS[i];
    rb_set_i64(&ctxs[i].a, 1000000007);
    set_pow2_radius(&ctxs[i].a, -60);
    rb_set_i64(&ctxs[i].b, 999999937);
    set_pow2_radius(&ctxs[i].b, -60);
    cases[built] = (bench_case_t){.bits = (int)PRECS[i], .ctx = &ctxs[i]};
    built++;
  }

  if (built > 0) {
    bench_algo_t algos[] = {
        {"add", "\x1b[36m", op_ball_add},
        {"mul", "\x1b[33m", op_ball_mul},
        {"div", "\x1b[32m", op_ball_div},
    };
    bench_run_and_plot("Ball arithmetic (prec)", algos,
                       sizeof(algos) / sizeof(algos[0]), cases, built, 500);
  }

  for (size_t i = 0; i < built; i++)
    rb_clear_multi(&ctxs[i].a, &ctxs[i].b, &ctxs[i].r, NULL);
}

/* --- double vs rb_t throughput chart --------------------------------------
 *
 * The same add/mul/div workload measured plain IEEE-754 double style
 * (baseline) against rb_t balls at 64, 128 and 256 bits. The volatile
 * double operands keep the compiler from hoisting the math out of the
 * loop; operand magnitudes near 1.0 keep the u64 range of the returned
 * sink safe for any iteration count we use (double-op timing does not
 * depend on magnitude for normal numbers).
 */

static volatile double dbl_a = 1.000000007;
static volatile double dbl_b = 0.999999937;

static uint64_t op_double_add(void* ctx, size_t iters)
{
  (void)ctx;
  double sink = 0.0;
  for (size_t i = 0; i < iters; i++) sink += dbl_a + dbl_b;
  return (uint64_t)sink;
}

static uint64_t op_double_mul(void* ctx, size_t iters)
{
  (void)ctx;
  double sink = 0.0;
  for (size_t i = 0; i < iters; i++) sink += dbl_a * dbl_b;
  return (uint64_t)sink;
}

static uint64_t op_double_div(void* ctx, size_t iters)
{
  (void)ctx;
  double sink = 0.0;
  for (size_t i = 0; i < iters; i++) sink += dbl_a / dbl_b;
  return (uint64_t)sink;
}

static void run_double_vs_ball_chart(void)
{
  static const u64 PRECS[] = {64, 128, 256};
  const size_t NP = sizeof(PRECS) / sizeof(PRECS[0]);
  bench_ctx_t ctxs[3];
  bench_case_t cases[3];
  size_t built = 0;

  for (size_t i = 0; i < NP; i++) {
    if (rb_init_multi(&ctxs[i].a, &ctxs[i].b, &ctxs[i].r, NULL) !=
        RABIN_SUCCESS)
      break;
    ctxs[i].prec = PRECS[i];
    rb_set_i64(&ctxs[i].a, 1000000007);
    set_pow2_radius(&ctxs[i].a, -60);
    rb_set_i64(&ctxs[i].b, 999999937);
    set_pow2_radius(&ctxs[i].b, -60);
    cases[built] = (bench_case_t){.bits = (int)PRECS[i], .ctx = &ctxs[i]};
    built++;
  }

  if (built > 0) {
    bench_algo_t algos[] = {
        {"add dbl", "\x1b[37m", op_double_add},
        {"add rb_t", "\x1b[36m", op_ball_add},
        {"mul dbl", "\x1b[37m", op_double_mul},
        {"mul rb_t", "\x1b[33m", op_ball_mul},
        {"div dbl", "\x1b[37m", op_double_div},
        {"div rb_t", "\x1b[32m", op_ball_div},
    };
    bench_run_and_plot("double vs rb_t", algos,
                       sizeof(algos) / sizeof(algos[0]), cases, built, 100000);
  }

  for (size_t i = 0; i < built; i++)
    rb_clear_multi(&ctxs[i].a, &ctxs[i].b, &ctxs[i].r, NULL);
}

/* --- entry point ---------------------------------------------------------- */

int main(void)
{
  RUN_TEST(sound_random_sweep);
  RUN_TEST(sound_cancellation);
  RUN_TEST(sound_domain_errors);
  RUN_TEST(sound_oracles);
  RUN_TEST(sound_exp_ln_roundtrip);
  RUN_TEST(deep_exponents_no_overflow);
  RUN_TEST(exponent_range_boundary);
  RUN_TEST(precision_tightening);
  RUN_TEST(rademacher_series);

  int rc = TEST_REPORT();

  run_ball_throughput_chart();
  run_double_vs_ball_chart();
  return rc;
}
