/**
 * @file rb_util.h
 * @brief Internal helpers for the ball (rb) layer: exponent-safe integer
 * arithmetic and a 64×2^e magnitude type with rounding-up semantics.
 *
 * Copyright (C) 2026 Diego Strebel
 * SPDX-License-Identifier: GPL-3.0-or-later
 */
#ifndef RB_UTIL_H
#define RB_UTIL_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "../../include/rz.h"

typedef __int128 i128;
typedef unsigned __int128 rb_u128;

/* --- checked / saturating integer helpers ---------------------------------
 * These make every exponent computation in the ball layer overflow-free:
 * the *_checked functions detect problems, the *_clamped ones saturate at
 * the i64 bounds (a saturated exponent is always "beyond everything" and
 * keeps interval reasoning conservative). */

bool i64_add_checked(i64 a, i64 b, i64* out);
bool i64_sub_checked(i64 a, i64 b, i64* out);
bool i64_mul_checked(i64 a, i64 b, i64* out);
i64 i64_add_clamped(i64 a, i64 b);
i64 i64_sub_clamped(i64 a, i64 b);

/* Number of significant bits (0 for a zero value). */
static inline size_t u64_bit_len(uint64_t v)
{
  return v ? 64u - (size_t)__builtin_clzll((unsigned long long)v) : 0u;
}

static inline size_t u128_bit_len(rb_u128 v)
{
  uint64_t hi = (uint64_t)(v >> 64);
  if (hi != 0) return 64u + u64_bit_len(hi);
  return u64_bit_len((uint64_t)v);
}

static inline size_t rb_bits(const rz_t* a) { return (size_t)rz_bit_length(a); }

/* --- rb_mag_t: unsigned magnitude m * 2^e, m fits in a u64 ---------------
 *
 * Invariant: either m == 0 (the value is exactly zero, e is then 0), or
 * bit 63 of m is set (normalized). Radii use this type and are always
 * rounded UP so that |true value - midpoint| <= magnitude holds rigorously.
 *
 * All operations are infallible: results are rounded up to the next
 * representable magnitude and exponents saturate at the i64 bounds, which
 * can only increase the magnitude (never lose rigor). */
typedef struct {
  uint64_t m;
  int64_t e;
} rb_mag_t;

static inline void rb_mag_zero(rb_mag_t* r)
{
  r->m = 0;
  r->e = 0;
}

/* Exact magnitude 2^e. */
static inline void rb_mag_ulp(rb_mag_t* r, int64_t e)
{
  r->m = UINT64_C(0x8000000000000000);
  r->e = e - 63;
}

static inline bool rb_mag_is_zero(const rb_mag_t* a) { return a->m == 0; }

/* Order two magnitudes exactly. Returns <0, 0, >0. */
int rb_mag_cmp(const rb_mag_t* a, const rb_mag_t* b);

/* r = smallest magnitude >= v * 2^e. */
void rb_mag_from_u64_up(rb_mag_t* r, uint64_t v, int64_t e);

/* r >= a + b, rounded up. */
void rb_mag_add_up(rb_mag_t* r, const rb_mag_t* a, const rb_mag_t* b);

/* r >= a * b, rounded up. */
void rb_mag_mul_up(rb_mag_t* r, const rb_mag_t* a, const rb_mag_t* b);

/* r = a (exact copy). */
static inline void rb_mag_copy(rb_mag_t* r, const rb_mag_t* a) { *r = *a; }

/* r = max(a, b). */
void rb_mag_max(rb_mag_t* r, const rb_mag_t* a, const rb_mag_t* b);

/* r = a * 2^k (exact for nonzero a; saturating exponent). */
void rb_mag_mul_2exp(rb_mag_t* r, int64_t k);

/* Smallest e with a < 2^e, for nonzero normalized a. Zero -> INT64_MIN. */
int64_t rb_mag_upper_exp(const rb_mag_t* a);

/* r >= |x| * 2^x_exp, rounded up. */
rabin_err_t rb_mag_from_rz_up(rb_mag_t* r, const rz_t* x, int64_t x_exp);

#endif /* RB_UTIL_H */
