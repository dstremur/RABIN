/*
 * rb.c
 *
 * Ball (midpoint-radius) arithmetic on top of exact rz_t integers:
 * lifecycle, construction, comparisons, containment relations and output.
 * Arithmetic operations live in rb_arith.c.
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

#include <inttypes.h>
#include <limits.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rb_internal.h"

/* Guard for span-driven exact bound arithmetic: sums whose full
 * alignment needs more than this many bits report "undecidable"
 * (comparisons) or RABIN_ERR_OVERFLOW (materialization). */
#define RB_MAX_SPAN (1u << 20)

/* Powers of ten, 10^0 .. 10^19 (all fit in u64). */
static const u64 RB_POW10[20] = {
    1ULL,
    10ULL,
    100ULL,
    1000ULL,
    10000ULL,
    100000ULL,
    1000000ULL,
    10000000ULL,
    100000000ULL,
    1000000000ULL,
    10000000000ULL,
    100000000000ULL,
    1000000000000ULL,
    10000000000000ULL,
    100000000000000ULL,
    1000000000000000ULL,
    10000000000000000ULL,
    100000000000000000ULL,
    1000000000000000000ULL,
    10000000000000000000ULL,
};

uint64_t rb_guard_bits(u64 prec)
{
  uint64_t b = 0;
  while ((((uint64_t)1) << b) <= prec) b++;
  return b + 10; /* bitlen(prec) + 10 = floor(log2(prec)) + 11 */
}

/* --- dyadic comparison ---------------------------------------------------- */

/* Compare |a| * 2^ea and |b| * 2^eb with both operands nonzero; the
 * result lands in *out. Reports rz-layer failures (allocation) instead
 * of fabricating an answer: callers must not treat *out as valid then. */
static rabin_err_t mag_cmp_pow2(int* out, const rz_t* a, i64 ea, const rz_t* b,
                                i64 eb)
{
  if (ea == eb) {
    *out = rz_cmp_abs(a, b);
    return RABIN_SUCCESS;
  }
  const rz_t* lo;
  const rz_t* hi;
  i64 d; /* > 0 */
  int flip;
  if (ea < eb) {
    lo = a;
    hi = b;
    d = eb - ea;
    flip = -1; /* |hi| winning means b side larger */
  } else {
    lo = b;
    hi = a;
    d = ea - eb;
    flip = 1;
  }
  /* |lo| < 2^bitlen(lo) and |hi| >= 1: if 2^d >= 2^bitlen(lo) the
   * hi side strictly wins without any alignment. */
  size_t blo = rb_bits(lo);
  if (d >= (i64)blo) {
    *out = flip;
    return RABIN_SUCCESS;
  }
  /* Otherwise the alignment shift d is below blo, so the shifted hi
   * stays within the combined input sizes. */
  /* TLS scratch (warm limbs, never cleared; see ball_add_core). The
   * zero-initialized state is already an rz_init state and rz_lshift
   * fully overwrites the mantissa, so no re-init is needed. */
  static __thread rz_t t;
  rabin_err_t err = rz_lshift(&t, hi, (int)d);
  if (err != RABIN_SUCCESS) return err;
  int c = rz_cmp_abs(&t, lo);
  *out = flip * (c > 0 ? 1 : (c < 0 ? -1 : 0));
  return RABIN_SUCCESS;
}

rabin_err_t ball_val_cmp(int* out, const rz_t* a, i64 ea, const rz_t* b, i64 eb)
{
  /* ea/eb cannot change signs, so compare signs first, then magnitudes. */
  int sa = rz_is_zero(a) ? 0 : (a->is_neg ? -1 : 1);
  int sb = rz_is_zero(b) ? 0 : (b->is_neg ? -1 : 1);
  if (sa != sb) {
    *out = (sa < sb) ? -1 : 1;
    return RABIN_SUCCESS;
  }
  if (sa == 0) {
    *out = 0;
    return RABIN_SUCCESS;
  }
  int c;
  rabin_err_t err = mag_cmp_pow2(&c, a, ea, b, eb);
  if (err != RABIN_SUCCESS) return err;
  *out = (sa > 0) ? c : -c;
  return RABIN_SUCCESS;
}

/* --- exact bound accumulator ----------------------------------------------
 * Sum of dyadic terms kept exactly as acc * 2^acc_e. Terms that would
 * need more than RB_MAX_SPAN bits of alignment report
 * RABIN_ERR_OVERFLOW: callers either treat comparisons as undecidable
 * or fail. No silent truncation ever happens here. */
typedef struct {
  rz_t v;
  i64 e;
} bacc_t;

static rabin_err_t bacc_init(bacc_t* ac)
{
  rabin_err_t err = rz_init(&ac->v);
  ac->e = 0;
  return err;
}

static void bacc_clear(bacc_t* ac) { rz_clear(&ac->v); }

/* Reset to an exact zero accumulator without freeing storage: used at
 * the entry of TLS scratch accumulators, which must start clean but
 * keep their warm limbs. */
static void bacc_reset(bacc_t* ac)
{
  ac->v.size = 0;
  ac->v.is_neg = false;
  ac->e = 0;
}

/* acc += m * 2^e */
static rabin_err_t bacc_add(bacc_t* ac, const rz_t* m, i64 e)
{
  if (rz_is_zero(m)) return RABIN_SUCCESS;
  if (rz_is_zero(&ac->v)) {
    ac->e = e;
    return rz_copy(&ac->v, m);
  }
  i64 top_a = i64_add_clamped(ac->e, (i64)rb_bits(&ac->v));
  i64 top_m = i64_add_clamped(e, (i64)rb_bits(m));
  i64 top = (top_a > top_m) ? top_a : top_m;
  i64 bot = (ac->e < e) ? ac->e : e;
  if (i64_sub_clamped(top, bot) > (i64)RB_MAX_SPAN) return RABIN_ERR_OVERFLOW;

  /* TLS scratch: zero-initialized (rz_init state) and kept forever, so
   * its limb capacity stays warm across calls. Scratch objects are never
   * cleared; rz_swap below only exchanges ownership between scratch and
   * the accumulator, both of which stay live until reused. All rz_add /
   * rz_lshift calls take non-aliasing operands (the core allocates an
   * internal temp when r == a or r == b). */
  static __thread rz_t t, s;
  rabin_err_t err;
  if (ac->e == e) {
    err = rz_add(&s, &ac->v, m);
  } else if (ac->e > e) {
    err = rz_lshift(&t, &ac->v, (int)(ac->e - e));
    if (err == RABIN_SUCCESS) err = rz_add(&s, &t, m);
  } else {
    err = rz_lshift(&t, m, (int)(e - ac->e));
    if (err == RABIN_SUCCESS) err = rz_add(&s, &t, &ac->v);
  }
  if (err == RABIN_SUCCESS) {
    rz_swap(&ac->v, &s);
    ac->e = bot;
  }
  return err;
}

/* acc += sign * (rm * 2^e) with a u64 radius mantissa (rm == 0 skips). */
static rabin_err_t bacc_add_mag(bacc_t* ac, u64 rm, i64 e, bool neg)
{
  if (rm == 0) return RABIN_SUCCESS;
  /* TLS scratch: t = 0 + rm via rz_add_u64, which grows t's limbs
   * instead of freeing them the way rz_set_u64 would (warm reuse). */
  static __thread rz_t zero, t;
  rabin_err_t err = rz_add_u64(&t, &zero, rm);
  if (err == RABIN_SUCCESS) {
    if (neg && !rz_is_zero(&t)) t.is_neg = !t.is_neg;
    err = bacc_add(ac, &t, e);
  }
  return err;
}

/* --- bound comparisons ------------------------------------------------------
 * Convention: side -1 = lower bound (mid - rad), +1 = upper bound
 * (mid + rad). out gets -1/0/1, or 2 when undecidable. */

rabin_err_t ball_bound_cmp(int* out, const rb_t* a, int side_a, const rb_t* b,
                           int side_b)
{
  /* TLS scratch accumulators, kept warm across calls: zero-initialized
   * state already equals bacc_init/rz_init, so they are never re-init'd
   * (that would orphan a warm buffer) and never cleared. */
  static __thread bacc_t ac;
  static __thread rz_t t;
  bacc_reset(&ac);
  /* acc = (a.m*2^a.e + side_a*ra) - (b.m*2^b.e + side_b*rb) */
  rabin_err_t err = bacc_add(&ac, &a->m, a->e);
  if (err == RABIN_SUCCESS) err = bacc_add_mag(&ac, a->rm, a->re, side_a < 0);
  if (err == RABIN_SUCCESS) {
    err = rz_copy(&t, &b->m);
    if (err == RABIN_SUCCESS && !rz_is_zero(&t)) t.is_neg = !t.is_neg;
    if (err == RABIN_SUCCESS) err = bacc_add(&ac, &t, b->e);
  }
  if (err == RABIN_SUCCESS) err = bacc_add_mag(&ac, b->rm, b->re, side_b > 0);
  if (err == RABIN_ERR_OVERFLOW) {
    *out = 2;
    return RABIN_SUCCESS;
  }
  if (err != RABIN_SUCCESS) return err;
  *out = rz_is_zero(&ac.v) ? 0 : (ac.v.is_neg ? -1 : 1);
  return RABIN_SUCCESS;
}

int ball_bound_sign(const rb_t* a, int side)
{
  rb_t zero;
  if (rb_init(&zero) != RABIN_SUCCESS) return 2;
  int c = 2;
  rabin_err_t err = ball_bound_cmp(&c, a, side, &zero, 1);
  rb_clear(&zero);
  if (err != RABIN_SUCCESS) return 2;
  return c; /* -1/0/1, or 2 */
}

rabin_err_t ball_bound_rz(rz_t* out, i64* e, const rb_t* a, int side)
{
  /* TLS scratch accumulator (warm limbs; see ball_bound_cmp). The swap
   * transfers buffer ownership to out, which hands back its own. */
  static __thread bacc_t ac;
  bacc_reset(&ac);
  rabin_err_t err = bacc_add(&ac, &a->m, a->e);
  if (err == RABIN_SUCCESS) err = bacc_add_mag(&ac, a->rm, a->re, side < 0);
  if (err != RABIN_SUCCESS) return err;
  *e = ac.e;
  rz_swap(out, &ac.v);
  return RABIN_SUCCESS;
}

/* --- mantissa rounding ------------------------------------------------------
 * Sticky right shift: r = trunc(a >> sh) with *sticky set iff any
 * discarded bit of |a| is nonzero. Aliasing r == a is safe. */
rabin_err_t rb_rshift_sticky(int* sticky, rz_t* r, const rz_t* a, int sh)
{
  if (r == NULL || a == NULL || sticky == NULL) return RABIN_ERR_NULL_PTR;
  *sticky = 0;
  if (sh < 0) return RABIN_ERR_INVALID_ARG;
  if (sh == 0) return rz_copy(r, a);
  /* Write zero in place (rz_set_u64 would free r's limbs and defeat
   * warm reuse on hot paths). */
  if (rz_is_zero(a)) {
    r->size = 0;
    r->is_neg = false;
    return RABIN_SUCCESS;
  }

  size_t n = rb_bits(a);
  if ((size_t)sh >= n) {
    /* The whole magnitude is dropped: sticky is certain. */
    *sticky = 1;
    r->size = 0;
    r->is_neg = false;
    return RABIN_SUCCESS;
  }
  /* Sticky iff |a| is not a multiple of 2^sh. */
  {
    /* TLS scratch (warm limbs; never cleared, see ball_bound_cmp). */
    static __thread rz_t m, q, back;
    rabin_err_t err = rz_copy(&m, a);
    if (err == RABIN_SUCCESS) {
      m.is_neg = false;
      err = rz_rshift(&q, &m, sh);
      if (err == RABIN_SUCCESS) err = rz_lshift(&back, &q, sh);
      if (err == RABIN_SUCCESS) *sticky = (rz_cmp_abs(&back, &m) != 0);
    }
    /* The shifted value keeps a's sign. Copy through to r instead of
     * swapping: r is usually a hot-path scratch, and a swap would hand
     * it this function's smaller back-buffer, forcing a realloc on the
     * next call (rz_copy only grows when capacity actually falls short,
     * so the buffer layout self-stabilizes). Capture the sign first:
     * r may alias a (ball_truncate shifts in place). */
    if (err == RABIN_SUCCESS) {
      const bool neg = a->is_neg;
      err = rz_copy(r, &q);
      if (err == RABIN_SUCCESS && neg && !rz_is_zero(r)) r->is_neg = true;
    }
    return err;
  }
}

rabin_err_t ball_truncate(i64* e_out, rz_t* mid, rb_mag_t* rad, i64 e, u64 prec)
{
  size_t n = rb_bits(mid);
  if (n <= prec) {
    *e_out = e;
    return RABIN_SUCCESS;
  }
  u64 s = n - prec;
  if (s > RB_MAX_SHIFT) return RABIN_ERR_OVERFLOW;
  int sticky = 0;
  rabin_err_t err = rb_rshift_sticky(&sticky, mid, mid, (int)s);
  if (err != RABIN_SUCCESS) return err;
  if (sticky) {
    rb_mag_t u;
    rb_mag_ulp(&u, i64_add_clamped(e, (i64)s));
    rb_mag_add_up(rad, rad, &u);
  }
  *e_out = i64_add_clamped(e, (i64)s);
  return RABIN_SUCCESS;
}

/* --- exact rz helpers -------------------------------------------------------
 */

/* q = ceil(a / b) for a >= 0, b > 0. */
rabin_err_t rz_ceil_div(rz_t* q, const rz_t* a, const rz_t* b)
{
  if (q == NULL || a == NULL || b == NULL) return RABIN_ERR_NULL_PTR;
  if (rz_is_zero(b)) return RABIN_ERR_DIV_BY_ZERO;
  if (a->is_neg || b->is_neg) return RABIN_ERR_INVALID_ARG;
  /* TLS scratch quotients (warm limbs; see ball_bound_cmp). */
  static __thread rz_t qq, rr;
  rabin_err_t err = rz_divmod(&qq, &rr, a, b);
  if (err == RABIN_SUCCESS) {
    if (!rz_is_zero(&rr)) {
      /* Positive inexact division truncates down: add one. */
      err = rz_add_u64(q, &qq, 1);
    } else {
      err = rz_copy(q, &qq);
    }
  }
  return err;
}

rabin_err_t rz_pow_small(rz_t* r, const rz_t* base, u64 k)
{
  if (r == NULL || base == NULL) return RABIN_ERR_NULL_PTR;
  if (k == 0) return rz_set_u64(r, 1);
  i64 bb = rz_bit_length(base);
  if (bb <= 0) return rz_set_u64(r, 0);
  if (k > (u64)RB_MAX_SHIFT / (u64)bb) return RABIN_ERR_OVERFLOW;

  rz_t acc = {0}, p = {0};
  rabin_err_t err = rz_init_multi(&acc, &p, NULL);
  if (err != RABIN_SUCCESS) return err;
  err = rz_set_u64(&acc, 1);
  if (err == RABIN_SUCCESS) err = rz_copy(&p, base);
  while (err == RABIN_SUCCESS && k > 0) {
    if (k & 1) {
      rz_t t = {0};
      err = rz_init(&t);
      if (err == RABIN_SUCCESS) {
        err = rz_mul(&t, &acc, &p);
        if (err == RABIN_SUCCESS) err = rz_swap(&acc, &t);
        rz_clear(&t);
      }
    }
    k >>= 1;
    if (err == RABIN_SUCCESS && k > 0) {
      rz_t t = {0};
      err = rz_init(&t);
      if (err == RABIN_SUCCESS) {
        err = rz_mul(&t, &p, &p);
        if (err == RABIN_SUCCESS) err = rz_swap(&p, &t);
        rz_clear(&t);
      }
    }
  }
  if (err == RABIN_SUCCESS) err = rz_swap(r, &acc);
  rz_clear_multi(&acc, &p, NULL);
  return err;
}

/* --- lifecycle --------------------------------------------------------------
 */

rabin_err_t rb_init(rb_t* r)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  rabin_err_t err = rz_init(&r->m);
  if (err != RABIN_SUCCESS) return err;
  r->e = 0;
  r->rm = 0;
  r->re = 0;
  return RABIN_SUCCESS;
}

static rabin_err_t rb_init_va(rb_t* first, va_list* ap)
{
  rabin_err_t err = rb_init(first);
  if (err != RABIN_SUCCESS) return err;
  rb_t* next = va_arg(*ap, rb_t*);
  if (next != NULL) {
    err = rb_init_va(next, ap);
    if (err != RABIN_SUCCESS) rb_clear(first);
  }
  return err;
}

rabin_err_t rb_init_multi(rb_t* r, ...)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  va_list ap;
  va_start(ap, r);
  rabin_err_t err = rb_init_va(r, &ap);
  va_end(ap);
  return err;
}

rabin_err_t rb_clear(rb_t* r)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  return rz_clear(&r->m);
}

rabin_err_t rb_clear_multi(rb_t* r, ...)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  va_list ap;
  va_start(ap, r);
  rb_t* p = r;
  while (p != NULL) {
    rb_clear(p);
    p = va_arg(ap, rb_t*);
  }
  va_end(ap);
  return RABIN_SUCCESS;
}

rabin_err_t rb_swap(rb_t* a, rb_t* b)
{
  if (a == NULL || b == NULL) return RABIN_ERR_NULL_PTR;
  if (a == b) return RABIN_SUCCESS;
  rz_swap(&a->m, &b->m);
  {
    i64 t = a->e;
    a->e = b->e;
    b->e = t;
    t = a->re;
    a->re = b->re;
    b->re = t;
    u64 u = a->rm;
    a->rm = b->rm;
    b->rm = u;
  }
  return RABIN_SUCCESS;
}

/* --- construction ------------------------------------------------------------
 */

static bool exp_in_range(i64 e) { return e >= RB_EXP_MIN && e <= RB_EXP_MAX; }

/* Store (mid * 2^e +/- rad) into r via rz_swap; the caller clears mid.
 * Out-of-range midpoint or radius exponents report RABIN_ERR_OVERFLOW. */
rabin_err_t ball_store(rb_t* r, rz_t* mid, i64 e, const rb_mag_t* rad)
{
  if (rz_is_zero(mid)) {
    /* Zero mantissa: canonical form 0 * 2^0. */
    e = 0;
  } else if (!exp_in_range(e)) {
    return RABIN_ERR_OVERFLOW;
  }
  if (rad->m != 0 && !exp_in_range(rad->e)) return RABIN_ERR_OVERFLOW;
  rabin_err_t err = rz_swap(&r->m, mid);
  if (err != RABIN_SUCCESS) return err;
  r->e = e;
  r->rm = rad->m;
  r->re = (rad->m == 0) ? 0 : rad->e;
  return RABIN_SUCCESS;
}

void ball_poison(rb_t* r)
{
  if (r == NULL) return;
  rz_set_u64(&r->m, 0);
  r->e = 0;
  r->rm = 0;
  r->re = 0;
}

rabin_err_t rb_set(rb_t* r, const rb_t* a)
{
  if (r == NULL || a == NULL) return RABIN_ERR_NULL_PTR;
  rabin_err_t err = rz_copy(&r->m, &a->m);
  if (err != RABIN_SUCCESS) return err;
  r->e = a->e;
  r->rm = a->rm;
  r->re = a->re;
  return RABIN_SUCCESS;
}

rabin_err_t rb_round(rb_t* r, const rb_t* a, u64 prec)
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
  size_t n = rb_bits(&a->m);
  if (n <= prec) {
    rabin_err_t err = rb_set(r, a);
    if (err != RABIN_SUCCESS) ball_poison(r);
    return err;
  }

  /* TLS scratch mantissa (warm limbs; see ball_bound_cmp). */
  static __thread rz_t T;
  rb_mag_t rad = {a->rm, a->re};
  i64 e = a->e;
  rabin_err_t err = rz_copy(&T, &a->m);
  if (err == RABIN_SUCCESS) err = ball_truncate(&e, &T, &rad, e, prec);
  if (err == RABIN_SUCCESS) err = ball_store(r, &T, e, &rad);
  if (err != RABIN_SUCCESS) ball_poison(r);
  return err;
}

rabin_err_t rb_set_rz(rb_t* r, const rz_t* m)
{
  if (r == NULL || m == NULL) return RABIN_ERR_NULL_PTR;
  rabin_err_t err = rz_copy(&r->m, m);
  if (err != RABIN_SUCCESS) return err;
  r->e = 0;
  r->rm = 0;
  r->re = 0;
  return RABIN_SUCCESS;
}

rabin_err_t rb_set_i64(rb_t* r, i64 v)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  rabin_err_t err = rz_set_i64(&r->m, v);
  if (err != RABIN_SUCCESS) return err;
  r->e = 0;
  r->rm = 0;
  r->re = 0;
  return RABIN_SUCCESS;
}

rabin_err_t rb_set_u64(rb_t* r, u64 v)
{
  if (r == NULL) return RABIN_ERR_NULL_PTR;
  rabin_err_t err = rz_set_u64(&r->m, v);
  if (err != RABIN_SUCCESS) return err;
  r->e = 0;
  r->rm = 0;
  r->re = 0;
  return RABIN_SUCCESS;
}

rabin_err_t rb_set_str(rb_t* r, const char* s)
{
  if (r == NULL || s == NULL) return RABIN_ERR_NULL_PTR;
  const char* p = s;
  bool neg = false;
  if (*p == '+' || *p == '-') {
    neg = (*p == '-');
    p++;
  }
  const char* ip = p;
  while (*p >= '0' && *p <= '9') p++;
  size_t intdig = (size_t)(p - ip);
  const char* fp = NULL;
  size_t fracdig = 0;
  if (*p == '.') {
    p++;
    fp = p;
    while (*p >= '0' && *p <= '9') p++;
    fracdig = (size_t)(p - fp);
  }
  if (intdig == 0 && fracdig == 0) return RABIN_ERR_INVALID_ARG;
  if (intdig + fracdig > 4932000u) return RABIN_ERR_OVERFLOW;

  i64 expv = 0;
  if (*p == 'e' || *p == 'E') {
    p++;
    bool eneg = false;
    if (*p == '+' || *p == '-') {
      eneg = (*p == '-');
      p++;
    }
    const char* ep = p;
    while (*p >= '0' && *p <= '9') {
      if (expv < (INT64_C(1) << 24)) expv = expv * 10 + (i64)(*p - '0');
      p++;
    }
    if (p == ep) return RABIN_ERR_INVALID_ARG;
    if (eneg) expv = -expv;
  }
  if (*p != '\0') return RABIN_ERR_INVALID_ARG;

  /* value = M * 10^scale with M the integer formed by all digits. */
  i64 scale = i64_sub_clamped(expv, (i64)fracdig);
  if (scale < -(INT64_C(1) << 20) || scale > (INT64_C(1) << 20))
    return RABIN_ERR_OVERFLOW;

  /* Accumulate M in 19-digit chunks (10^19 fits in u64):
   * M = M * 10^cn + chunk. rz_mul requires non-aliasing buffers. */
  rz_t M = {0}, t = {0}, u = {0}, c = {0};
  rabin_err_t err = rz_init_multi(&M, &t, &u, &c, NULL);
  u64 chunk = 0;
  size_t cn = 0;
  for (int seg = 0; seg < 2 && err == RABIN_SUCCESS; seg++) {
    const char* q = (seg == 0) ? ip : fp;
    size_t nq = (seg == 0) ? intdig : fracdig;
    for (size_t i = 0; i < nq && err == RABIN_SUCCESS; i++) {
      chunk = chunk * 10u + (u64)(q[i] - '0');
      if (++cn < 19) continue;
      err = rz_set_u64(&c, chunk);
      if (err == RABIN_SUCCESS) err = rz_set_u64(&u, RB_POW10[cn]);
      if (err == RABIN_SUCCESS) err = rz_mul(&t, &M, &u);
      if (err == RABIN_SUCCESS) err = rz_add(&M, &t, &c);
      chunk = 0;
      cn = 0;
    }
  }
  if (err == RABIN_SUCCESS && cn > 0) {
    err = rz_set_u64(&c, chunk);
    if (err == RABIN_SUCCESS) err = rz_set_u64(&u, RB_POW10[cn]);
    if (err == RABIN_SUCCESS) err = rz_mul(&t, &M, &u);
    if (err == RABIN_SUCCESS) err = rz_add(&M, &t, &c);
  }
  if (err == RABIN_SUCCESS && neg && !rz_is_zero(&M)) M.is_neg = !M.is_neg;

  if (err == RABIN_SUCCESS && !rz_is_zero(&M)) {
    /* Midpoints are dyadic (mant * 2^e):
     *   scale >= 0: value = (M * 5^scale) * 2^scale           exact
     *   scale <  0: value = (M / 5^|scale|) * 2^scale, the division
     *               must be exact or the decimal is not dyadic. */
    i64 as = scale < 0 ? -scale : scale;
    rz_t five = {0}, p5 = {0};
    err = rz_init_multi(&five, &p5, NULL);
    if (err == RABIN_SUCCESS) {
      err = rz_set_u64(&five, 5);
      if (err == RABIN_SUCCESS) err = rz_pow_small(&p5, &five, (u64)as);
      if (err == RABIN_SUCCESS) {
        if (scale >= 0) {
          err = rz_mul(&t, &M, &p5);
          if (err == RABIN_SUCCESS) err = rz_swap(&M, &t);
        } else {
          rz_t q = {0}, rem = {0};
          err = rz_init_multi(&q, &rem, NULL);
          if (err == RABIN_SUCCESS) {
            err = rz_divmod(&q, &rem, &M, &p5);
            if (err == RABIN_SUCCESS && !rz_is_zero(&rem))
              err = RABIN_ERR_INVALID_ARG;
            if (err == RABIN_SUCCESS) err = rz_copy(&M, &q);
            rz_clear_multi(&q, &rem, NULL);
          }
        }
      }
      rz_clear_multi(&five, &p5, NULL);
    }
    if (err == RABIN_SUCCESS) {
      if (!exp_in_range(scale)) {
        err = RABIN_ERR_OVERFLOW;
      } else {
        r->e = scale;
        r->rm = 0;
        r->re = 0;
        err = rz_copy(&r->m, &M);
      }
    }
  } else if (err == RABIN_SUCCESS) {
    r->e = 0;
    r->rm = 0;
    r->re = 0;
    err = rz_set_u64(&r->m, 0);
  }
  rz_clear_multi(&M, &t, &u, &c, NULL);
  return err;
}

rabin_err_t rb_set_interval(rb_t* r, const rb_t* lo, const rb_t* hi, u64 prec)
{
  if (r == NULL || lo == NULL || hi == NULL) return RABIN_ERR_NULL_PTR;
  if (prec == 0) return RABIN_ERR_INVALID_ARG;

  rz_t L = {0}, H = {0};
  rabin_err_t err = rz_init_multi(&L, &H, NULL);
  if (err != RABIN_SUCCESS) {
    ball_poison(r);
    return err;
  }
  i64 eL = 0, eH = 0;
  if (err == RABIN_SUCCESS) err = ball_bound_rz(&L, &eL, lo, -1);
  if (err == RABIN_SUCCESS) err = ball_bound_rz(&H, &eH, hi, +1);
  if (err == RABIN_SUCCESS) {
    int c;
    err = ball_val_cmp(&c, &H, eH, &L, eL);
    if (err == RABIN_SUCCESS && c < 0) err = RABIN_ERR_INVALID_ARG;
  }

  /* S = L + H and D = H - L, each kept exact at its own scale; the
   * midpoint is (S / 2) * 2^eS and the radius must cover D / 2. */
  /* Zero-initialized: a failed or skipped rz_init_multi must still leave
   * the cleanup below safe. */
  rz_t S = {0}, D = {0};
  rabin_err_t einit = rz_init_multi(&S, &D, NULL);
  if (err == RABIN_SUCCESS) err = einit; /* keep earlier domain error */
  i64 eS = 0;
  i64 eD = 0;
  if (err == RABIN_SUCCESS) {
    bacc_t ac;
    err = bacc_init(&ac);
    if (err == RABIN_SUCCESS) {
      err = bacc_add(&ac, &L, eL);
      if (err == RABIN_SUCCESS) err = bacc_add(&ac, &H, eH);
      if (err == RABIN_SUCCESS) {
        rz_swap(&S, &ac.v);
        eS = ac.e;
      }
      bacc_clear(&ac);
    }
    if (err == RABIN_SUCCESS) {
      err = bacc_init(&ac);
      if (err == RABIN_SUCCESS) {
        rz_t NL = {0};
        err = rz_init(&NL);
        if (err == RABIN_SUCCESS) {
          err = rz_copy(&NL, &L);
          if (err == RABIN_SUCCESS && !rz_is_zero(&NL)) NL.is_neg = !NL.is_neg;
          if (err == RABIN_SUCCESS) err = bacc_add(&ac, &H, eH);
          if (err == RABIN_SUCCESS) err = bacc_add(&ac, &NL, eL);
          if (err == RABIN_SUCCESS) {
            rz_swap(&D, &ac.v);
            eD = ac.e;
          }
          rz_clear(&NL);
        }
      }
      bacc_clear(&ac);
    }
  }

  rb_mag_t rad;
  rb_mag_zero(&rad);
  if (err == RABIN_SUCCESS) {
    err = rb_mag_from_rz_up(&rad, &D, eD);
    if (err == RABIN_SUCCESS) rb_mag_mul_2exp(&rad, -1); /* >= (H-L)/2 */
  }
  if (err == RABIN_SUCCESS) {
    /* S * 2^eS is the doubled midpoint; exponent eS - 1 is exact. */
    i64 e = i64_sub_clamped(eS, 1);
    err = ball_truncate(&e, &S, &rad, e, prec);
    if (err == RABIN_SUCCESS) err = ball_store(r, &S, e, &rad);
  }
  rz_clear_multi(&L, &H, NULL);
  rz_clear_multi(&S, &D, NULL);
  if (err != RABIN_SUCCESS) ball_poison(r);
  return err;
}

/* --- exact operations --------------------------------------------------------
 */

rabin_err_t rb_neg(rb_t* r, const rb_t* a)
{
  if (r == NULL || a == NULL) return RABIN_ERR_NULL_PTR;
  rabin_err_t err = rz_copy(&r->m, &a->m);
  if (err != RABIN_SUCCESS) return err;
  if (!rz_is_zero(&r->m)) r->m.is_neg = !r->m.is_neg;
  r->e = a->e;
  r->rm = a->rm;
  r->re = a->re;
  return RABIN_SUCCESS;
}

rabin_err_t rb_abs(rb_t* r, const rb_t* a)
{
  if (r == NULL || a == NULL) return RABIN_ERR_NULL_PTR;
  rabin_err_t err = rz_copy(&r->m, &a->m);
  if (err != RABIN_SUCCESS) return err;
  r->m.is_neg = false;
  r->e = a->e;
  r->rm = a->rm;
  r->re = a->re;
  return RABIN_SUCCESS;
}

/* Shared exponent shift with range checking for mul_2exp / div_2exp. */
static rabin_err_t ball_shift_2exp(rb_t* r, const rb_t* a, i64 k)
{
  i64 e;
  if (!i64_add_checked(a->e, k, &e)) return RABIN_ERR_OVERFLOW;
  if (!exp_in_range(e)) return RABIN_ERR_OVERFLOW;
  i64 re = 0;
  if (a->rm != 0) {
    if (!i64_add_checked(a->re, k, &re)) return RABIN_ERR_OVERFLOW;
    if (!exp_in_range(re)) return RABIN_ERR_OVERFLOW;
  }
  rabin_err_t err = rz_copy(&r->m, &a->m);
  if (err != RABIN_SUCCESS) return err;
  r->e = e;
  r->rm = a->rm;
  r->re = re;
  return RABIN_SUCCESS;
}

rabin_err_t rb_mul_2exp(rb_t* r, const rb_t* a, u64 k)
{
  if (r == NULL || a == NULL) return RABIN_ERR_NULL_PTR;
  if (k > (u64)INT64_MAX) return RABIN_ERR_OVERFLOW;
  return ball_shift_2exp(r, a, (i64)k);
}

rabin_err_t rb_div_2exp(rb_t* r, const rb_t* a, u64 k)
{
  if (r == NULL || a == NULL) return RABIN_ERR_NULL_PTR;
  if (k > (u64)INT64_MAX) return RABIN_ERR_OVERFLOW;
  return ball_shift_2exp(r, a, -(i64)k);
}

/* --- predicates
 * --------------------------------------------------------------- All
 * predicates are conservative: results that cannot be proven with the exact
 * bound machinery answer false. */

bool rb_is_exact(const rb_t* a) { return a != NULL && a->rm == 0; }

bool rb_is_exact_zero(const rb_t* a)
{
  return a != NULL && a->rm == 0 && rz_is_zero(&a->m);
}

bool rb_contains_zero(const rb_t* a)
{
  if (a == NULL) return false;
  return ball_bound_sign(a, -1) <= 0 && ball_bound_sign(a, +1) >= 0;
}

bool rb_excludes_zero(const rb_t* a)
{
  if (a == NULL) return false;
  int lo = ball_bound_sign(a, -1);
  int hi = ball_bound_sign(a, +1);
  return lo == 1 || hi == -1;
}

bool rb_is_pos(const rb_t* a)
{
  if (a == NULL) return false;
  return ball_bound_sign(a, -1) == 1;
}

bool rb_is_nonneg(const rb_t* a)
{
  if (a == NULL) return false;
  int lo = ball_bound_sign(a, -1);
  return lo == 0 || lo == 1;
}

bool rb_is_neg(const rb_t* a)
{
  if (a == NULL) return false;
  return ball_bound_sign(a, +1) == -1;
}

bool rb_is_nonpos(const rb_t* a)
{
  if (a == NULL) return false;
  int hi = ball_bound_sign(a, +1);
  return hi == 0 || hi == -1;
}

bool rb_contains(const rb_t* a, const rb_t* b)
{
  if (a == NULL || b == NULL) return false;
  int c1, c2;
  if (ball_bound_cmp(&c1, b, -1, a, -1) != RABIN_SUCCESS) return false;
  if (ball_bound_cmp(&c2, b, +1, a, +1) != RABIN_SUCCESS) return false;
  /* c == 2 is undecidable: answer conservatively false. */
  return (c1 == 2 || c2 == 2) ? false : (c1 >= 0 && c2 <= 0);
}

bool rb_intersects(const rb_t* a, const rb_t* b)
{
  if (a == NULL || b == NULL) return false;
  int c1, c2;
  if (ball_bound_cmp(&c1, a, -1, b, +1) != RABIN_SUCCESS) return false;
  if (ball_bound_cmp(&c2, b, -1, a, +1) != RABIN_SUCCESS) return false;
  return c1 <= 0 && c2 <= 0;
}

bool rb_equal(const rb_t* a, const rb_t* b)
{
  if (a == NULL || b == NULL) return false;
  if (a->rm != 0 || b->rm != 0) return false;
  int c;
  if (ball_val_cmp(&c, &a->m, a->e, &b->m, b->e) != RABIN_SUCCESS) return false;
  return c == 0;
}

rabin_err_t rb_cmp(rb_cmp_t* out, const rb_t* a, const rb_t* b)
{
  if (out == NULL || a == NULL || b == NULL) return RABIN_ERR_NULL_PTR;
  *out = RB_CMP_UNKNOWN;
  int c;
  rabin_err_t err = ball_bound_cmp(&c, a, +1, b, -1);
  if (err != RABIN_SUCCESS) return err;
  if (c == -1) {
    *out = RB_CMP_LESS;
    return RABIN_SUCCESS;
  }
  err = ball_bound_cmp(&c, a, -1, b, +1);
  if (err != RABIN_SUCCESS) return err;
  if (c == 1) {
    *out = RB_CMP_GREATER;
    return RABIN_SUCCESS;
  }
  if (a->rm == 0 && b->rm == 0) {
    err = ball_val_cmp(&c, &a->m, a->e, &b->m, b->e);
    if (err != RABIN_SUCCESS) return err;
    if (c == 0) *out = RB_CMP_EQUAL;
  }
  return RABIN_SUCCESS;
}

/* --- diagnostics and output
 * ---------------------------------------------------- */

i64 rb_rel_accuracy_bits(const rb_t* a)
{
  if (a == NULL) return 0;
  if (a->rm == 0) return INT64_MAX;
  i64 ue = ball_upper_exp(a);
  i64 ru = ball_radius_upper_exp(a);
  i64 acc = i64_sub_clamped(ue, ru);
  return (acc < 0) ? 0 : acc;
}

rabin_err_t rb_to_string(const rb_t* a, u64 digits, char* out, size_t cap)
{
  (void)digits; /* debug rendering is exact and ignores any width hint */
  if (a == NULL || out == NULL) return RABIN_ERR_NULL_PTR;
  if (cap == 0) return RABIN_ERR_INVALID_ARG;

  char* ms = rz_to_string(&a->m);
  if (ms == NULL) return RABIN_ERR_OUT_OF_MEMORY;

  int n;
  if (a->rm == 0) {
    n = snprintf(out, cap, "%s*2^%" PRId64 " exact", ms, a->e);
  } else {
    n = snprintf(out, cap, "%s*2^%" PRId64 " +/- %" PRIu64 "*2^%" PRId64, ms,
                 a->e, a->rm, a->re);
  }
  free(ms);
  if (n < 0) return RABIN_ERR_INVALID_ARG;
  if ((size_t)n >= cap) {
    out[0] = '\0';
    return RABIN_ERR_INVALID_ARG;
  }
  return RABIN_SUCCESS;
}

/* --- decimal rendering (human-readable value + certified error) --------- */

/* Cap for rendered fractional digits; mantissa/exponent materialization is
 * capped at RB_DEC_MAX_BITS so a render never allocates more than a few MB.
 * Values beyond the caps report RABIN_ERR_OVERFLOW. */
#define RB_DEC_MAX_DIGITS 4096u
#define RB_DEC_MAX_BITS (1LL << 24)

/* Fractional digits to render from the relative accuracy. Display quality
 * only: the printed error bound is derived from the radius itself and
 * stays correct whatever this returns. */
static u64 rb_dec_digits(const rb_t* a)
{
  i64 acc = rb_rel_accuracy_bits(a);
  if (acc <= 0) return 0;
  if (acc > (1LL << 40)) acc = 1LL << 40;
  u64 d = ((u64)acc * 30103ULL) / 100000ULL; /* log10(2) ~= 0.30103 */
  return d < RB_DEC_MAX_DIGITS ? d : RB_DEC_MAX_DIGITS;
}

rabin_err_t rb_get_decimal(const rb_t* a, char* out, size_t cap)
{
  if (a == NULL || out == NULL) return RABIN_ERR_NULL_PTR;
  if (cap == 0) return RABIN_ERR_INVALID_ARG;
  out[0] = '\0';

  i64 mbits = rz_bit_length(&a->m);
  i64 epos = a->e > 0 ? a->e : 0;
  if (mbits + epos > RB_DEC_MAX_BITS ||
      (a->rm != 0 && a->re > 0 && a->re > RB_DEC_MAX_BITS))
    return RABIN_ERR_OVERFLOW;

  u64 d;
  if (a->rm == 0) {
    /* Exact ball: show the whole (finite) dyadic expansion. */
    i64 need = a->e < 0 ? -a->e : 0;
    if (need > RB_DEC_MAX_DIGITS) return RABIN_ERR_OVERFLOW;
    d = (u64)need;
  } else {
    d = rb_dec_digits(a);
  }

  rz_t N = {0}, REM = {0}, DEN = {0}, P10 = {0}, T = {0}, ONE = {0};
  rabin_err_t err = rz_init_multi(&N, &REM, &DEN, &P10, &T, &ONE, NULL);
  if (err != RABIN_SUCCESS) return err;
  char suf[64];
  suf[0] = '\0';

  /* P10 = 10^d. */
  err = rz_set_u64(&P10, 1);
  for (u64 i = 0; err == RABIN_SUCCESS && i < d; i++) {
    err = rz_set_u64(&ONE, 10);
    if (err == RABIN_SUCCESS) err = rz_mul(&P10, &P10, &ONE);
  }

  /* N = floor(mid * 10^d): exact integer scaling of the midpoint. */
  if (err == RABIN_SUCCESS) err = rz_mul(&N, &a->m, &P10);
  if (err == RABIN_SUCCESS && a->e > 0) err = rz_lshift(&N, &N, (int)a->e);
  if (err == RABIN_SUCCESS && a->e < 0) {
    i64 s = -a->e;
    if (s > rz_bit_length(&N)) {
      /* |value| < 1 after scaling: floor is 0, or -1 when negative. */
      if (!rz_is_zero(&N) && N.is_neg) {
        err = rz_set_u64(&N, 1);
        if (err == RABIN_SUCCESS) N.is_neg = true;
      }
    } else {
      err = rz_set_u64(&DEN, 1);
      if (err == RABIN_SUCCESS) err = rz_lshift(&DEN, &DEN, (int)s);
      /* Truncated division; push toward -inf when inexact and negative. */
      if (err == RABIN_SUCCESS) err = rz_divmod(&N, &REM, &N, &DEN);
      if (err == RABIN_SUCCESS && N.is_neg && !rz_is_zero(&REM)) {
        err = rz_set_u64(&ONE, 1);
        if (err == RABIN_SUCCESS) err = rz_sub(&N, &N, &ONE);
      }
    }
  }

  /* Suffix. For exact balls, " exact". Otherwise T = ceil(rad*10^d) + 1:
   * the true value is within T * 10^-d of the rendered digits, and
   * T < 10^L (L = decimal digits of T) makes "<1e-(d-L)" a strict bound. */
  if (err == RABIN_SUCCESS && a->rm == 0) {
    snprintf(suf, sizeof suf, " exact");
  } else if (err == RABIN_SUCCESS) {
    err = rz_set_u64(&T, a->rm);
    if (err == RABIN_SUCCESS) err = rz_mul(&T, &T, &P10);
    if (err == RABIN_SUCCESS) {
      if (a->re >= 0) {
        err = rz_lshift(&T, &T, (int)a->re);
      } else {
        i64 s = -a->re;
        if (s <= rz_bit_length(&T)) {
          err = rz_set_u64(&DEN, 1);
          if (err == RABIN_SUCCESS) err = rz_lshift(&DEN, &DEN, (int)s);
          if (err == RABIN_SUCCESS) err = rz_ceil_div(&T, &T, &DEN);
        } else {
          err = rz_set_u64(&T, 1); /* ceil(tiny positive) = 1 */
        }
      }
    }
    if (err == RABIN_SUCCESS) err = rz_add_u64(&T, &T, 1);
    if (err == RABIN_SUCCESS) {
      char* ts = rz_to_string(&T);
      if (ts == NULL) {
        err = RABIN_ERR_OUT_OF_MEMORY;
      } else {
        i64 L = (i64)strlen(ts);
        free(ts);
        /* E < T*10^-d < 10^(L-d); print "1e" followed by that exponent. */
        snprintf(suf, sizeof suf, " +/- <1e%" PRId64, L - (i64)d);
      }
    }
  }

  /* Assemble "[-]int.frac suffix" into out. */
  char* ns = NULL;
  if (err == RABIN_SUCCESS) {
    ns = rz_to_string(&N);
    if (ns == NULL) err = RABIN_ERR_OUT_OF_MEMORY;
  }
  if (err == RABIN_SUCCESS) {
    bool neg = ns[0] == '-';
    const char* dig = ns + (neg ? 1 : 0);
    size_t nd = strlen(dig);
    size_t sl = strlen(suf);
    size_t need = (neg ? 1u : 0u) + sl + 1;
    if (d == 0) {
      need += nd;
    } else if (nd > (size_t)d) {
      need += nd + 1; /* all digits plus decimal point */
    } else {
      need += d + 2; /* "0." plus (d-nd) pad plus nd digits */
    }
    if (need > cap) {
      err = RABIN_ERR_INVALID_ARG;
    } else {
      size_t w = 0;
      if (neg) out[w++] = '-';
      if (d == 0) {
        memcpy(out + w, dig, nd);
        w += nd;
      } else if (nd > (size_t)d) {
        memcpy(out + w, dig, nd - (size_t)d);
        w += nd - (size_t)d;
        out[w++] = '.';
        memcpy(out + w, dig + (nd - (size_t)d), (size_t)d);
        w += (size_t)d;
      } else {
        out[w++] = '0';
        out[w++] = '.';
        memset(out + w, '0', (size_t)d - nd);
        w += (size_t)d - nd;
        memcpy(out + w, dig, nd);
        w += nd;
      }
      memcpy(out + w, suf, sl);
      w += sl;
      out[w] = '\0';
    }
  }

  free(ns);
  rz_clear_multi(&N, &REM, &DEN, &P10, &T, &ONE, NULL);
  return err;
}

rabin_err_t rb_print(const rb_t* a)
{
  if (a == NULL) return RABIN_ERR_NULL_PTR;
  /* Size the buffer: mantissa digits + exponent growth + the 4096-digit
   * fractional cap + the error suffix. */
  char* ms = rz_to_string(&a->m);
  if (ms == NULL) return RABIN_ERR_OUT_OF_MEMORY;
  size_t need = strlen(ms) + 128;
  if (a->e > 0) need += (size_t)a->e / 3u + 8u;
  if (a->rm != 0) need += RB_DEC_MAX_DIGITS + 64;
  char* buf = malloc(need);
  if (buf == NULL) {
    free(ms);
    return RABIN_ERR_OUT_OF_MEMORY;
  }
  free(ms);
  rabin_err_t err = rb_get_decimal(a, buf, need);
  if (err == RABIN_ERR_INVALID_ARG || err == RABIN_ERR_OVERFLOW) {
    /* Extreme magnitude outside decimal rendering: raw debug form. */
    err = rb_to_string(a, 0, buf, need);
    if (err == RABIN_SUCCESS) printf("%s\n", buf);
    free(buf);
    return err;
  }
  if (err == RABIN_SUCCESS) printf("%s\n", buf);
  free(buf);
  return err;
}
