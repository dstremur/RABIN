/**
 * @file rb_util.c
 * @brief Implementation of the internal ball-layer helpers.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */
#include "rb_util.h"

#include <limits.h>

#include "../../include/rabin_errors.h"

bool i64_add_checked(i64 a, i64 b, i64* out)
{
  if (b > 0 && a > INT64_MAX - b) return false;
  if (b < 0 && a < INT64_MIN - b) return false;
  *out = a + b;
  return true;
}

bool i64_sub_checked(i64 a, i64 b, i64* out)
{
  if (b < 0 && a > INT64_MAX + b) return false;
  if (b > 0 && a < INT64_MIN + b) return false;
  *out = a - b;
  return true;
}

bool i64_mul_checked(i64 a, i64 b, i64* out)
{
  if (a == 0 || b == 0) {
    *out = 0;
    return true;
  }
  if (a == -1) {
    if (b == INT64_MIN) return false;
    *out = -b;
    return true;
  }
  if (b == -1) {
    if (a == INT64_MIN) return false;
    *out = -a;
    return true;
  }
  const i64 prod = a * b;
  if (prod / a != b) return false;
  *out = prod;
  return true;
}

i64 i64_add_clamped(i64 a, i64 i64_b)
{
  i64 out;
  if (i64_add_checked(a, i64_b, &out)) return out;
  return (i64_b > 0) ? INT64_MAX : INT64_MIN;
}

i64 i64_sub_clamped(i64 a, i64 i64_b)
{
  i64 out;
  if (i64_sub_checked(a, i64_b, &out)) return out;
  return (i64_b > 0) ? INT64_MIN : INT64_MAX;
}

/* --- rb_mag_t ------------------------------------------------------------- */

int rb_mag_cmp(const rb_mag_t* a, const rb_mag_t* b)
{
  if (a->m == 0 && b->m == 0) return 0;
  if (a->m == 0) return -1;
  if (b->m == 0) return 1;
  if (a->e != b->e) return a->e < b->e ? -1 : 1;
  if (a->m != b->m) return a->m < b->m ? -1 : 1;
  return 0;
}

void rb_mag_from_u64_up(rb_mag_t* r, uint64_t v, int64_t e)
{
  if (v == 0) {
    rb_mag_zero(r);
    return;
  }
  size_t bl = u64_bit_len(v);
  if (bl == 64) {
    r->m = v;
    r->e = e;
    return;
  }
  /* Normalize: place the top bit at bit 63 (exact, no rounding needed).
   * Shifting the mantissa up by (64 - bl) must drop the exponent by the
   * same amount to preserve the value m * 2^e == v * 2^e. */
  r->m = v << (64 - bl);
  r->e = i64_add_clamped(e, (int64_t)bl - 64);
}

/* Re-normalize a 129-bit result (1 followed by 64 bits) into a magnitude,
 * rounding up. */
static void mag_set_carry(rb_mag_t* r, uint64_t m, bool carry, int64_t e)
{
  if (carry) {
    if (e == INT64_MAX) {
      /* Exponent cannot grow: saturate the mantissa too so the result
       * stays the largest magnitude representable at this scale. */
      r->m = UINT64_MAX;
      r->e = INT64_MAX;
    } else {
      r->m = UINT64_C(0x8000000000000000);
      r->e = e + 1;
    }
  } else {
    r->m = m;
    r->e = e;
  }
}

void rb_mag_add_up(rb_mag_t* r, const rb_mag_t* a, const rb_mag_t* b)
{
  rb_mag_t t;
  const rb_mag_t *x = a, *y = b;
  if (rb_mag_cmp(a, b) < 0) {
    x = b;
    y = a;
  }
  if (rb_mag_is_zero(y)) {
    *r = *x;
    return;
  }
  /* x >= y > 0. Align y to x's exponent. */
  int64_t d = i64_sub_clamped(x->e, y->e);
  if (d >= 65) {
    /* y < 1 ulp of x: charging one extra ulp of x covers it. */
    mag_set_carry(r, x->m + 1, x->m == UINT64_MAX, x->e);
    return;
  }
  rb_u128 s = ((rb_u128)x->m << d) + y->m;
  size_t bl = u128_bit_len(s);
  size_t k = bl - 64; /* bl >= 64 because x is normalized */
  uint64_t m = (uint64_t)(s >> k);
  bool sticky = (s & ((((rb_u128)1) << k) - 1)) != 0;
  bool carry = sticky && m == UINT64_MAX;
  mag_set_carry(&t, m + (sticky ? 1 : 0), carry,
                i64_add_clamped(y->e, (int64_t)k));
  *r = t;
}

void rb_mag_mul_up(rb_mag_t* r, const rb_mag_t* a, const rb_mag_t* b)
{
  if (rb_mag_is_zero(a) || rb_mag_is_zero(b)) {
    rb_mag_zero(r);
    return;
  }
  rb_u128 p = (rb_u128)a->m * b->m;
  size_t bl = u128_bit_len(p);
  size_t k = bl - 64; /* normalized inputs: bl in [127, 128] */
  uint64_t m = (uint64_t)(p >> k);
  bool sticky = (p & ((((rb_u128)1) << k) - 1)) != 0;
  int64_t e = i64_add_clamped(i64_add_clamped(a->e, b->e), (int64_t)k);
  mag_set_carry(r, m + (sticky ? 1 : 0), sticky && m == UINT64_MAX, e);
}

void rb_mag_max(rb_mag_t* r, const rb_mag_t* a, const rb_mag_t* b)
{
  *r = (rb_mag_cmp(a, b) >= 0) ? *a : *b;
}

void rb_mag_mul_2exp(rb_mag_t* r, int64_t k)
{
  if (r->m == 0) return;
  r->e = i64_add_clamped(r->e, k);
}

int64_t rb_mag_upper_exp(const rb_mag_t* a)
{
  /* Only for nonzero magnitudes (normalized: bitlen(m) == 64). */
  return i64_add_clamped(a->e, 64);
}

rabin_err_t rb_mag_from_rz_up(rb_mag_t* r, const rz_t* x, int64_t x_exp)
{
  if (x == NULL || r == NULL) return RABIN_ERR_NULL_PTR;
  size_t n = rb_bits(x);
  if (n == 0) {
    rb_mag_zero(r);
    return RABIN_SUCCESS;
  }
  if (n <= 64) {
    rb_mag_from_u64_up(r, x->limbs[0], x_exp);
    return RABIN_SUCCESS;
  }
  /* Find the top nonzero limb, then extract bits [n-64, n-1]. */
  size_t hi = x->size;
  while (hi > 0 && x->limbs[hi - 1] == 0) hi--;
  if (hi == 0) {
    rb_mag_zero(r);
    return RABIN_SUCCESS;
  }
  int64_t s64 = (int64_t)n - 64; /* bits to drop, >= 1 */
  size_t s = (size_t)s64;
  size_t idx = s / 64;
  size_t sh = s % 64;
  uint64_t m;
  bool sticky;
  if (sh == 0) {
    m = x->limbs[idx]; /* idx == hi-1; m has all 64 bits */
    sticky = false;
  } else {
    m = (x->limbs[idx] >> sh) | (x->limbs[idx + 1] << (64 - sh));
    sticky = (x->limbs[idx] & (((u64)1 << sh) - 1)) != 0;
  }
  for (size_t i = 0; !sticky && i < idx; i++) {
    if (x->limbs[i] != 0) sticky = true;
  }
  /* m is normalized (bit 63 is bit n-1 of x); m = x >> s, so the weight
   * of its LSB is 2^(x_exp + s). Every dropped bit is below that, so one
   * ulp covers the sticky. */
  rb_mag_from_u64_up(r, m, i64_add_clamped(x_exp, s64));
  if (sticky) {
    rb_mag_t u;
    rb_mag_ulp(&u, r->e);
    rb_mag_add_up(r, r, &u);
  }
  return RABIN_SUCCESS;
}
