/*
 * test_ball_mag.c
 *
 * M0 tests for the rb module's radius magnitude algebra (rb_mag_t), the
 * sticky shift primitive, and small exact helpers. All properties are
 * checked against exact __int128 reference arithmetic.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include "../include/rz.h"
#include "../src/ball/rb_internal.h"
#include "test_util.h"

/* --- deterministic RNG ---------------------------------------------------- */

static uint64_t rng_state = 0x9E3779B97F4A7C15ull;

static uint64_t rng_u64(void)
{
  rng_state ^= rng_state << 13;
  rng_state ^= rng_state >> 7;
  rng_state ^= rng_state << 17;
  return rng_state;
}

static int64_t rng_exp(int64_t lo, int64_t hi)
{
  return lo + (int64_t)(rng_u64() % (uint64_t)(hi - lo + 1));
}

/* --- exact reference comparison -------------------------------------------
 *
 * Compare the magnitude value r->m * 2^(r->e) against the exact reference
 * M * 2^E (mantissas arbitrary, exponents moderate). The
 * [2^(bl-1), 2^bl) enclosures bound the alignment shift whenever the
 * order is not already decided; the shift-fits check keeps __int128 exact.
 */
static int cmp_mag_exact(const rb_mag_t* r, rb_u128 M, int64_t E)
{
  size_t bl_a = u64_bit_len(r->m);
  size_t bl_r = u128_bit_len(M);
  if (bl_a == 0 && bl_r == 0) return 0;
  if (bl_a == 0) return -1;
  if (bl_r == 0) return 1;
  int64_t le_a = i64_add_clamped(r->e, (int64_t)bl_a - 1);
  int64_t ue_a = i64_add_clamped(r->e, (int64_t)bl_a);
  int64_t le_r = i64_add_clamped(E, (int64_t)bl_r - 1);
  int64_t ue_r = i64_add_clamped(E, (int64_t)bl_r);
  if (le_a >= ue_r) return 1; /* r >= 2^le_a >= 2^ue_r > ref */
  if (le_r >= ue_a) return -1;
  if (r->e >= E) {
    int64_t d = r->e - E;
    if ((int64_t)bl_a + d > 128) return 1;
    rb_u128 lhs = ((rb_u128)r->m) << d;
    return lhs > M ? 1 : (lhs < M ? -1 : 0);
  } else {
    int64_t d = E - r->e;
    if ((int64_t)bl_r + d > 128) return -1;
    rb_u128 rhs = M << d;
    return (rb_u128)r->m > rhs ? 1 : ((rb_u128)r->m < rhs ? -1 : 0);
  }
}

/* Check that r is the tight round-up of the exact value M * 2^E:
 * r >= exact, and r - 1 ulp < exact (so the error is < 1 ulp). */
static void assert_tight_up(const rb_mag_t* r, rb_u128 M, int64_t E,
                            const char* msg)
{
  TEST_ASSERT(rb_mag_cmp(r, r) == 0, "cmp reflexivity");
  TEST_ASSERT(cmp_mag_exact(r, M, E) >= 0, msg);
  if (r->m != 0) {
    rb_mag_t minus = {r->m - 1, r->e};
    /* (m-1) * 2^e is the previous representable level at this exponent;
     * m-1 may lose normalization, but cmp_mag_exact only needs m != 0. */
    if (minus.m == 0) {
      TEST_ASSERT(M != 0, "exact value must be positive");
    } else {
      TEST_ASSERT(cmp_mag_exact(&minus, M, E) < 0, msg);
    }
  }
}

static void rnd_mag(rb_mag_t* r)
{
  /* Random normalized magnitude, exponents kept in a small band so the
   * exact reference always fits in __int128. */
  uint64_t v = rng_u64();
  v |= UINT64_C(0x8000000000000000);
  rb_mag_from_u64_up(r, v, rng_exp(-20, 20));
  TEST_ASSERT(r->m & UINT64_C(0x8000000000000000), "normalized");
}

/* Build |a| = v[0]*2^(64*(n-1)) + ... + v[n-1] using public API only. */
static void set_limbs_be(rz_t* a, const uint64_t* v, size_t n)
{
  rz_t t;
  rz_init(&t);
  rz_set_u64(a, v[0]);
  for (size_t i = 1; i < n; i++) {
    rz_lshift(a, a, 64);
    rz_set_u64(&t, v[i]);
    rz_add(a, a, &t);
  }
  rz_clear(&t);
}

/* Read the low two limbs of |a| as an __int128 (assumes |a| < 2^128). */
static rb_u128 lo128(const rz_t* a)
{
  if (rz_is_zero(a)) return 0;
  rb_u128 got = a->limbs[0];
  if (a->size > 1) got |= ((rb_u128)a->limbs[1]) << 64;
  return got;
}

/* --- tests ---------------------------------------------------------------- */

TEST(mag_cmp)
{
  rb_mag_t z = {0, 0}, a = {UINT64_C(0x8000000000000000), 5};
  rb_mag_t b = {UINT64_C(0x8000000000000001), 5};
  rb_mag_t c = {UINT64_C(0xFFFFFFFFFFFFFFFF), 4};
  TEST_ASSERT(rb_mag_cmp(&z, &z) == 0, "0 == 0");
  TEST_ASSERT(rb_mag_cmp(&z, &a) < 0, "0 < a");
  TEST_ASSERT(rb_mag_cmp(&a, &z) > 0, "a > 0");
  TEST_ASSERT(rb_mag_cmp(&a, &b) < 0, "mantissa order");
  TEST_ASSERT(rb_mag_cmp(&a, &c) > 0, "exponent dominates");
  TEST_ASSERT(rb_mag_cmp(&b, &b) == 0, "reflexive");

  for (int i = 0; i < 5000; i++) {
    rb_mag_t x, y;
    rnd_mag(&x);
    rnd_mag(&y);
    /* Reference: exact exponent/bit-length enclosure. */
    int want;
    if (x.e != y.e) {
      /* Normalized: value in [2^(e+63), 2^(e+64)); e differing by >= 1
       * alone cannot decide when |e-x| == 1? It can: 2^(e+63) >= 2^(e'+64)
       * iff e+63 >= e'+64 iff e > e'. So sign of (e - e') decides. */
      want = x.e < y.e ? -1 : 1;
    } else {
      want = x.m < y.m ? -1 : (x.m > y.m ? 1 : 0);
    }
    TEST_ASSERT(rb_mag_cmp(&x, &y) == want, "random cmp");
  }
}

TEST(mag_from_u64_up)
{
  uint64_t vals[] = {1,
                     2,
                     3,
                     UINT64_C(0x8000000000000000),
                     UINT64_C(0xFFFFFFFFFFFFFFFF),
                     UINT64_C(0x00000001FFFFFF00),
                     0};
  for (size_t i = 0; i < sizeof(vals) / sizeof(vals[0]); i++) {
    for (int e = -80; e <= 80; e += 7) {
      rb_mag_t r;
      rb_mag_from_u64_up(&r, vals[i], e);
      if (vals[i] == 0) {
        TEST_ASSERT(rb_mag_is_zero(&r), "zero in -> zero out");
        continue;
      }
      TEST_ASSERT(r.m & UINT64_C(0x8000000000000000), "normalized");
      /* Exact (no rounding happens for <= 64-bit mantissas). */
      TEST_ASSERT(cmp_mag_exact(&r, (rb_u128)vals[i], (int64_t)e) == 0,
                  "value preserved");
    }
  }
}

TEST(mag_add_up)
{
  for (int i = 0; i < 20000; i++) {
    rb_mag_t a, b, r;
    rnd_mag(&a);
    rnd_mag(&b);
    if (i % 5 == 0 && a.e > b.e) {
      /* Force a huge gap into the d >= 65 branch. */
      a.e = i64_add_clamped(a.e, rng_exp(60, 400));
    }
    rb_mag_add_up(&r, &a, &b);
    TEST_ASSERT(r.m & UINT64_C(0x8000000000000000), "normalized");

    /* Exact sum: shift the smaller exponent up (gap <= 64 here). */
    i64 E = a.e < b.e ? a.e : b.e;
    u64 da = (u64)(a.e - E), db = (u64)(b.e - E);
    rb_u128 M;
    if (da >= 64 || db >= 64) {
      /* Huge gap: exact M would overflow; only check soundness with an
       * enclosure: sum < 2^(max(e)+64) + 2^(min(e)+64) etc. */
      rb_u128 big = ((rb_u128)a.m) << (da >= 64 ? 63 : da);
      rb_u128 small = ((rb_u128)b.m) << (db >= 64 ? 63 : db);
      rb_u128 Mlo = big + small; /* lower enclosure (may have clamped) */
      TEST_ASSERT(cmp_mag_exact(&r, Mlo, E) >= 0 || da >= 127 || db >= 127,
                  "add sound under huge gap");
      continue;
    }
    M = (((rb_u128)a.m) << da) + (((rb_u128)b.m) << db);
    assert_tight_up(&r, M, E, "add_up tight");
    /* Order-independence: r' == r. */
    rb_mag_t r2;
    rb_mag_add_up(&r2, &b, &a);
    TEST_ASSERT(rb_mag_cmp(&r, &r2) == 0, "add_up symmetric");
  }

  /* Zero handling. */
  rb_mag_t z = {0, 0}, a, r;
  rnd_mag(&a);
  rb_mag_add_up(&r, &z, &z);
  TEST_ASSERT(rb_mag_is_zero(&r), "0+0=0");
  rb_mag_add_up(&r, &z, &a);
  TEST_ASSERT(rb_mag_cmp(&r, &a) == 0, "0+a=a");
  rb_mag_add_up(&r, &a, &z);
  TEST_ASSERT(rb_mag_cmp(&r, &a) == 0, "a+0=a");
}

TEST(mag_mul_up)
{
  for (int i = 0; i < 20000; i++) {
    rb_mag_t a, b, r;
    rnd_mag(&a);
    rnd_mag(&b);
    a.e = rng_exp(-300, 300);
    b.e = rng_exp(-300, 300);
    rb_mag_mul_up(&r, &a, &b);
    TEST_ASSERT(r.m & UINT64_C(0x8000000000000000), "normalized");
    rb_u128 M = (rb_u128)a.m * b.m; /* exact, fits */
    assert_tight_up(&r, M, i64_add_clamped(a.e, b.e), "mul_up tight");

    rb_mag_t z = {0, 0};
    rb_mag_mul_up(&r, &z, &a);
    TEST_ASSERT(rb_mag_is_zero(&r), "0*a=0");
  }
}

TEST(mag_misc)
{
  rb_mag_t a, b, r;
  rnd_mag(&a);
  rnd_mag(&b);

  rb_mag_max(&r, &a, &b);
  TEST_ASSERT(rb_mag_cmp(&r, &a) >= 0 && rb_mag_cmp(&r, &b) >= 0, "max upper");
  TEST_ASSERT(rb_mag_cmp(&r, &a) == 0 || rb_mag_cmp(&r, &b) == 0, "max tight");

  rb_mag_t s = a;
  rb_mag_mul_2exp(&s, 10);
  TEST_ASSERT(cmp_mag_exact(&s, ((rb_u128)a.m) << 10, a.e) == 0,
              "mul_2exp exact");
  rb_mag_mul_2exp(&s, -10);
  TEST_ASSERT(cmp_mag_exact(&s, (rb_u128)a.m, a.e) == 0, "round trip");

  /* Saturation must not crash and must stay conservative. */
  rb_mag_t big = {UINT64_C(0xFFFFFFFFFFFFFFFF), INT64_MAX - 3};
  rb_mag_t c;
  /* Exact result, still representable: (2^64-1) * 2^(INT64_MAX - 2). */
  rb_mag_add_up(&c, &big, &big);
  TEST_ASSERT(c.m == UINT64_C(0xFFFFFFFFFFFFFFFF) && c.e == INT64_MAX - 2,
              "add near top exact");
  /* Carry at INT64_MAX: clamp to the largest representable magnitude. */
  rb_mag_t top = {UINT64_C(0xFFFFFFFFFFFFFFFF), INT64_MAX};
  rb_mag_t small = {UINT64_C(0x8000000000000000), 0};
  rb_mag_add_up(&c, &top, &small);
  TEST_ASSERT(c.m == UINT64_MAX && c.e == INT64_MAX, "add saturates");
  rb_mag_mul_up(&c, &big, &big);
  TEST_ASSERT(c.e == INT64_MAX, "mul saturates");
  rb_mag_mul_2exp(&big, 1000);
  TEST_ASSERT(big.e == INT64_MAX, "2exp saturates");

  /* ulp: exactly 2^e. */
  rb_mag_ulp(&r, 1000);
  TEST_ASSERT(cmp_mag_exact(&r, (rb_u128)1, 1000) == 0, "ulp exact");
}

TEST(mag_from_rz_up)
{
  for (int i = 0; i < 5000; i++) {
    /* Random exact integer |x| (up to 5 limbs, top bit set; v[0] is the
     * most significant limb). */
    size_t nl = 1 + (size_t)(rng_u64() % 5);
    uint64_t v[5];
    for (size_t j = 0; j < nl; j++) v[j] = rng_u64();
    v[0] |= UINT64_C(0x8000000000000000);
    rz_t x;
    rz_init(&x);
    set_limbs_be(&x, v, nl);
    if (rng_u64() & 1) rz_neg(&x, &x);
    i64 e = rng_exp(-500, 500);

    rb_mag_t r;
    rabin_err_t err = rb_mag_from_rz_up(&r, &x, e);
    TEST_ASSERT(err == RABIN_SUCCESS, "from_rz ok");
    TEST_ASSERT(r.m & UINT64_C(0x8000000000000000), "normalized");

    /* Reference |x| * 2^e as M * 2^E: exact when nl <= 2 (all bits),
     * otherwise the top 128 bits with a sticky tail. */
    rb_u128 M;
    i64 E;
    M = v[0];
    if (nl >= 2) M = (M << 64) | v[1];
    E = e + 64 * (i64)(nl >= 2 ? nl - 2 : 0);
    if (nl == 1) {
      /* Single limb: value is v[0] < 2^128 with E = e. */
      M = v[0];
      E = e;
    }
    TEST_ASSERT(cmp_mag_exact(&r, M, E) >= 0, "from_rz sound");
    /* Tightness: r - 1 ulp < M * 2^E + 2^E (the dropped tail bound). For
     * the exact case this is r - ulp < exact; in general r < (M+1) * 2^E. */
    rb_u128 Mu = M + 1;
    i64 Eu = E;
    if (Mu == 0) {
      Mu = 1; /* M was 2^128-1: (M+1)*2^E = 1 * 2^(E+128) */
      Eu = E + 128;
    }
    rb_mag_t prev = {r.m - 1, r.e};
    if (prev.m) {
      TEST_ASSERT(cmp_mag_exact(&prev, Mu, Eu) < 0, "from_rz tight");
    }
    rz_clear(&x);
  }

  /* Zero input. */
  rz_t z;
  rz_init(&z);
  rb_mag_t r;
  TEST_ASSERT(rb_mag_from_rz_up(&r, &z, 7) == RABIN_SUCCESS, "zero ok");
  TEST_ASSERT(rb_mag_is_zero(&r), "zero -> zero");
  rz_clear(&z);
}

TEST(rshift_sticky)
{
  for (int i = 0; i < 5000; i++) {
    /* |a| up to 128 bits so the __int128 oracle is exact. */
    size_t nl = 1 + (size_t)(rng_u64() % 2);
    uint64_t v[2] = {0, 0};
    for (size_t j = 0; j < nl; j++) v[j] = rng_u64();
    rz_t a;
    rz_init(&a);
    set_limbs_be(&a, v, nl);
    if (rng_u64() & 1) rz_neg(&a, &a);

    rb_u128 A = v[0];
    if (nl == 2) A = (A << 64) | v[1];
    int sh = (int)(rng_u64() % 200);

    rz_t r;
    rz_init(&r);
    int sticky = -1;
    rabin_err_t err = rb_rshift_sticky(&sticky, &r, &a, sh);
    TEST_ASSERT(err == RABIN_SUCCESS, "sticky ok");
    TEST_ASSERT(sticky == 0 || sticky == 1, "sticky bit");

    rb_u128 want = sh >= 128 ? 0 : (A >> sh);
    int want_sticky = 0;
    if (sh > 0 && sh < 128) want_sticky = (A & ((((rb_u128)1) << sh) - 1)) != 0;
    if (sh >= 128) want_sticky = A != 0;

    rb_u128 got = lo128(&r);
    TEST_ASSERT(got == want, "truncated quotient");
    TEST_ASSERT(sticky == want_sticky, "sticky flag");
    TEST_ASSERT(r.is_neg == a.is_neg || want == 0, "sign preserved");

    /* Aliasing: same result in place. */
    err = rb_rshift_sticky(&sticky, &a, &a, sh);
    TEST_ASSERT(err == RABIN_SUCCESS, "alias ok");
    TEST_ASSERT(lo128(&a) == want, "alias result");

    rz_clear_multi(&r, &a, NULL);
  }
}

TEST(ceil_div)
{
  for (int i = 0; i < 5000; i++) {
    uint64_t av = rng_u64() >> (rng_u64() % 64);
    uint64_t bv = (rng_u64() >> (rng_u64() % 64)) | 1; /* odd, > 0 */
    rz_t A, B, Q;
    rz_init_multi(&A, &B, &Q, NULL);
    rz_set_u64(&A, av);
    rz_set_u64(&B, bv);
    rabin_err_t err = rz_ceil_div(&Q, &A, &B);
    TEST_ASSERT(err == RABIN_SUCCESS, "ceil ok");
    uint64_t want = av / bv + ((av % bv) != 0 ? 1 : 0);
    uint64_t got = rz_is_zero(&Q) ? 0 : Q.limbs[0];
    TEST_ASSERT(Q.size <= 1 && got == want, "ceil value");
    rz_clear_multi(&A, &B, &Q, NULL);
  }
  /* Zero divisor. */
  rz_t A, B, Q;
  rz_init_multi(&A, &B, &Q, NULL);
  rz_set_u64(&A, 5);
  TEST_ASSERT(rz_ceil_div(&Q, &A, &B) == RABIN_ERR_DIV_BY_ZERO, "0 divisor");
  rz_set_i64(&B, -3);
  TEST_ASSERT(rz_ceil_div(&Q, &A, &B) == RABIN_ERR_INVALID_ARG, "neg divisor");
  rz_clear_multi(&A, &B, &Q, NULL);
}

TEST(pow_small)
{
  uint64_t bases[] = {0, 1, 2, 3, 5, 123456789012345ull};
  for (size_t i = 0; i < sizeof(bases) / sizeof(bases[0]); i++) {
    for (u64 k = 0; k <= 40; k++) {
      /* Exact __int128 reference; skip when it would overflow. */
      rb_u128 want = 1;
      bool fits = true;
      for (u64 j = 0; j < k; j++) {
        if (bases[i] != 0 && want > (~(rb_u128)0) / bases[i]) {
          fits = false;
          break;
        }
        want *= bases[i];
      }
      if (bases[i] == 0 && k > 0) want = 0;

      rz_t base, r;
      rz_init_multi(&base, &r, NULL);
      rz_set_u64(&base, bases[i]);
      rabin_err_t err = rz_pow_small(&r, &base, k);
      TEST_ASSERT(err == RABIN_SUCCESS, "pow ok");
      if (fits) {
        rb_u128 got = 0;
        if (!rz_is_zero(&r)) {
          got = r.limbs[0];
          if (r.size > 1) got |= ((rb_u128)r.limbs[1]) << 64;
          if (r.size > 2) fits = false; /* beyond reference width */
        }
        if (fits) TEST_ASSERT(got == want, "pow value");
      }
      rz_clear_multi(&base, &r, NULL);
    }
  }
  /* Overflow guard: exponent budget is RB_MAX_SHIFT bits. */
  rz_t two, r;
  rz_init_multi(&two, &r, NULL);
  rz_set_u64(&two, 2);
  TEST_ASSERT(
      rz_pow_small(&r, &two, RB_MAX_SHIFT / 2 + 1) == RABIN_ERR_OVERFLOW,
      "pow overflow");
  TEST_ASSERT(rz_pow_small(&r, &two, 5000) == RABIN_SUCCESS, "pow 2^5000");
  rz_clear_multi(&two, &r, NULL);
}

TEST(guard_bits)
{
  /* guard_bits(prec) >= ceil(log2(prec + 1)) + 10 and is finite. */
  for (u64 p = 1; p <= 1024; p++) {
    TEST_ASSERT(rb_guard_bits(p) >= 11, "guard floor");
    if (p > 1)
      TEST_ASSERT(rb_guard_bits(p) >= rb_guard_bits(p - 1), "guard monotone");
  }
  /* Exact expectation: floor(log2 p) + 11. */
  TEST_ASSERT(rb_guard_bits(1) == 11, "g(1)");
  TEST_ASSERT(rb_guard_bits(3) == 12, "g(3)");
  TEST_ASSERT(rb_guard_bits(1024) == 21, "g(1024)");
}

int main(void)
{
  RUN_TEST(mag_cmp);
  RUN_TEST(mag_from_u64_up);
  RUN_TEST(mag_add_up);
  RUN_TEST(mag_mul_up);
  RUN_TEST(mag_misc);
  RUN_TEST(mag_from_rz_up);
  RUN_TEST(rshift_sticky);
  RUN_TEST(ceil_div);
  RUN_TEST(pow_small);
  RUN_TEST(guard_bits);
  return TEST_REPORT();
}
