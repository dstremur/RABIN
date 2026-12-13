#ifndef RB_INTERNAL_H
#define RB_INTERNAL_H

/*
 * rb_internal.h
 *
 * Internal helpers shared by the rb (ball) module translation units.
 * NOT part of the public RABIN API.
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

#include "../../include/rb.h"
#include "rb_util.h"

/* Working-precision guard bits charged by algorithms that chain many
 * operations: ceil(log2(prec + 1)) + 10. */
uint64_t rb_guard_bits(u64 prec);

/* e + bitlen(m): proven upper bound on log2 of |mid| (INT64_MIN if m==0). */
static inline i64 ball_upper_exp(const rb_t* a)
{
  size_t n = rb_bits(&a->m);
  return n == 0 ? INT64_MIN : i64_add_clamped(a->e, (i64)n);
}

/* Upper exponent of the radius (INT64_MIN when exact). */
static inline i64 ball_radius_upper_exp(const rb_t* a)
{
  if (a->rm == 0) return INT64_MIN;
  return i64_add_clamped(a->re, 64);
}

/* Exact comparison of the dyadic values a*2^ea and b*2^eb.
 * Returns -1, 0, 1 in *out, or an error code (*out undefined) when the
 * alignment shift cannot be allocated. Memory-bounded: alignment shifts
 * are bounded by the mantissa bit lengths. */
rabin_err_t ball_val_cmp(int* out, const rz_t* a, i64 ea, const rz_t* b,
                         i64 eb);

/* Compare ball bounds: side -1 = (mid - rad), +1 = (mid + rad).
 * Returns -1/0/1 in *out, or 2 when the comparison could not be
 * decided within the exponent-span limit. */
rabin_err_t ball_bound_cmp(int* out, const rb_t* a, int side_a,
                           const rb_t* b, int side_b);

/* Sign of one bound of a against zero: -1/0/1, or 2 when undecidable. */
int ball_bound_sign(const rb_t* a, int side);

/* Materialize one bound (side -1: mid - rad, +1: mid + rad) exactly as
 * (out * 2^*e). RABIN_ERR_OVERFLOW when the span is too large. */
rabin_err_t ball_bound_rz(rz_t* out, i64* e, const rb_t* a, int side);

/* Truncate the mantissa (value mid * 2^e) in place to prec bits toward
 * zero; discarded bits are charged to rad as one ulp at the new LSB.
 * *e_out is the exponent of the truncated mantissa (e + dropped bits). */
rabin_err_t ball_truncate(i64* e_out, rz_t* mid, rb_mag_t* rad, i64 e,
                          u64 prec);

/* r = a >> sh with sticky bit: *sticky is set iff any discarded bit
 * of |a| is nonzero. */
rabin_err_t rb_rshift_sticky(int* sticky, rz_t* r, const rz_t* a, int sh);

/* Store (mid * 2^e +/- radius) into r, taking ownership of mid via
 * rz_swap; the caller always clears its temp. Range-checks exponents. */
rabin_err_t ball_store(rb_t* r, rz_t* mid, i64 e, const rb_mag_t* rad);

/* Exact division rounded UP: q = ceil(a / b), requires b > 0, a >= 0. */
rabin_err_t rz_ceil_div(rz_t* q, const rz_t* a, const rz_t* b);

/* Allocation guards for exponent-driven shifts and for the growth budget
 * of rz_pow_small(). */
#define RB_MAX_SHIFT (1u << 24)

/* Exact integer power: r = base^k by square-and-multiply.
 * Fails with RABIN_ERR_OVERFLOW when the result exceeds RB_MAX_SHIFT bits
 * of growth budget (k * bits(base) cap). */
rabin_err_t rz_pow_small(rz_t* r, const rz_t* base, u64 k);

/* Poison a ball to the exact zero ball after a domain error. */
void ball_poison(rb_t* r);

#endif /* RB_INTERNAL_H */
