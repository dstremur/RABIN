/*
 * rz_exp_methods.c
 *
 * Exponentiation variants (rzexp.h): exponent recoding (NAF, SR(k)),
 * the generic recoding consumer, Montgomery-domain window methods
 * (sliding window, modified k-ary), addition-chain exponentiation,
 * and the fixed-base methods (windowing, Euclidean, comb).
 *
 * Algorithm references: Handbook of Applied Cryptography (Menezes,
 * van Oorschot, Vanstone), Chapter 14.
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

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

#include "../../include/rabin.h"

// Maximum window/chunk width for the Montgomery-domain methods: the
// precompute table holds 2^k Montgomery representatives, so k is capped
// to keep the table allocatable (k = 16 -> 65536 slots).
#define RZEXP_MAX_K 16

// Maximum SR(k) digit width: digits 2^k - 1 must fit in i64.
#define RZEXP_SR_MAX_K 63

// Maximum comb row count h: the table holds v * 2^h entries.
#define RZEXP_COMB_MAX_H 32

// 1 reduced modulo m (m == 1 maps to 0; invalid moduli surface as
// errors from the downstream reduction/exponentiation calls).
static inline u64 rzexp_one_mod(const rz_t* m)
{
  return rz_is_eq_i64(m, 1) ? 0 : 1;
}

rabin_err_t rz_recode_naf(rpol_t* d, const rz_t* e)
{
  if (d == NULL || e == NULL) return RABIN_ERR_NULL_PTR;

  // The NAF of a negative exponent is defined via the positive one;
  // this consumer rejects negative exponents like the rest of the
  // exponentiation family.
  if (e->is_neg) return RABIN_ERR_INVALID_ARG;

  i64 t = rz_bit_length(e);

  // Digits d_0..d_t of Algorithm 14.121 with e_t = 0 (t is the bit
  // length), so the carry recurrence runs over i = 0..t-1 and the top
  // digit is d_t = c_t. Digits land in {-1, 0, 1}: a carry-out of 1
  // always has a matching 1-bit or carry-in to pair with.
  i64* arr = (i64*)malloc((size_t)(t + 1) * sizeof(i64));
  if (arr == NULL) return RABIN_ERR_OUT_OF_MEMORY;

  i64 c = 0;  // c_0 = 0
  for (i64 i = 0; i < t; i++) {
    i64 ei = rz_get_bit(e, i);
    i64 ei1 = rz_get_bit(e, i + 1);  // 0 when i + 1 == t
    i64 c2 = (ei + ei1 + c) / 2;     // c_{i+1}
    arr[i] = ei + c - 2 * c2;        // d_i
    c = c2;
  }
  arr[t] = c;  // d_t = e_t + c_t

  rabin_err_t err = rpol_set_i64(d, arr, (u64)t);
  free(arr);
  return err;
}

rabin_err_t rz_recode_sr(rpol_t* f, const rz_t* e, u64 k)
{
  if (f == NULL || e == NULL) return RABIN_ERR_NULL_PTR;
  if (e->is_neg) return RABIN_ERR_INVALID_ARG;
  if (k < 1 || k > RZEXP_SR_MAX_K) return RABIN_ERR_INVALID_ARG;

  i64 t = rz_bit_length(e);

  // Digit positions 0..t-1 (t = 0 for e = 0: a single zero digit).
  i64* arr = (i64*)calloc((size_t)(t > 0 ? t : 1), sizeof(i64));
  if (arr == NULL) return RABIN_ERR_OUT_OF_MEMORY;

  if (t > 0) {
    // Value-preserving equivalent of the Algorithm 14.128 loop "for i
    // from k down to 2, replace each string of i ones": every maximal
    // run of 1-bits is cut from the top into chunks of k bits (each
    // chunk becomes the digit 2^k - 1 at its low position); a leftover
    // run of r < k bits becomes 2^r - 1 at the run's low position.
    // After the top-down chunking, no run longer than k remains, so
    // the per-length passes of the handbook loop act on exactly these
    // runs in this order.
    i64 i = t - 1;
    while (i >= 0) {
      if (!rz_get_bit(e, i)) {
        i--;
        continue;
      }

      // Run [lo .. i] of 1-bits.
      i64 lo = i;
      while (lo > 0 && rz_get_bit(e, lo - 1)) lo--;
      i64 run = i - lo + 1;

      // Chunks of k from the top: digit 2^k - 1 at each chunk's low
      // position (the chunk spans [pos .. pos + k - 1]).
      i64 j = 0;
      while (run - j * (i64)k >= (i64)k) {
        i64 pos = i - j * (i64)k - (i64)k + 1;
        arr[pos] = (i64)((1ULL << k) - 1);
        j++;
      }

      // Leftover run of rem < k bits: digit 2^rem - 1 at its low
      // position (rem == 1 leaves the plain digit 1).
      i64 rem = run - j * (i64)k;
      if (rem >= 1) arr[lo] = (i64)((1ULL << rem) - 1);

      i = lo - 1;  // the whole run is consumed
    }
  }

  rabin_err_t err = rpol_set_i64(f, arr, (u64)(t > 0 ? t - 1 : 0));
  free(arr);
  return err;
}

rabin_err_t rz_mod_exp_recode(rz_t* r, const rz_t* a, const rpol_t* e_digits,
                              const rz_t* m)
{
  if (r == NULL || a == NULL || e_digits == NULL || m == NULL)
    return RABIN_ERR_NULL_PTR;

  rz_t acc, av, gq, ainv;
  rz_init_multi(&acc, &av, &gq, &ainv, NULL);

  rvec_t vals = {0};   // distinct absolute digit values
  rvec_t pows = {0};   // a^|d| for each distinct value
  rvec_t ipows = {0};  // (a^{-1})^|d| when negative digits occur

  // acc = 1 mod m (an empty digit polynomial means e = 0).
  rabin_err_t err = rz_set_u64(&acc, rzexp_one_mod(m));

  bool has_neg = false;
  if (err == RABIN_SUCCESS && e_digits->coeff != NULL) {
    err = rvec_init_dynamic(&vals);
  }
  if (err == RABIN_SUCCESS) err = rvec_init_dynamic(&pows);
  if (err == RABIN_SUCCESS) err = rvec_init_dynamic(&ipows);

  // Collect the distinct absolute digit values (MSB-first order is
  // irrelevant here; the table is keyed by value).
  if (err == RABIN_SUCCESS) {
    for (u64 i = 0; i <= e_digits->deg; i++) {
      const rz_t* c = &e_digits->coeff[i];
      if (rz_is_zero(c)) continue;
      if (c->is_neg) has_neg = true;

      err = c->is_neg ? rz_neg(&av, c) : rz_copy(&av, c);
      if (err != RABIN_SUCCESS) break;

      bool seen = false;
      for (u64 j = 0; j < vals.size; j++) {
        if (rz_cmp(&vals.data[j], &av) == 0) {
          seen = true;
          break;
        }
      }
      if (seen) continue;

      err = rvec_append(&vals, &av);
      if (err != RABIN_SUCCESS) break;
    }
  }

  // Negative digits consume the modular inverse of the base; a
  // non-invertible base surfaces here as an error (gcd(a, m) = 1 is the
  // documented precondition).
  if (err == RABIN_SUCCESS && has_neg) {
    err = rz_mod_inverse(&ainv, a, m);
  }

  // One power entry per distinct digit value (Algorithm 14.130's
  // g_{2^i-1} table, generalized to arbitrary digit values).
  if (err == RABIN_SUCCESS) {
    for (u64 j = 0; j < vals.size && err == RABIN_SUCCESS; j++) {
      err = rz_mod_exp(&gq, a, &vals.data[j], m);
      if (err == RABIN_SUCCESS) err = rvec_append(&pows, &gq);
      if (err == RABIN_SUCCESS && has_neg) {
        err = rz_mod_exp(&gq, &ainv, &vals.data[j], m);
        if (err == RABIN_SUCCESS) err = rvec_append(&ipows, &gq);
      }
    }
  }

  // Left-to-right consumer: A <- A^2, then A <- A * a^{d_i} (with the
  // inverse power for negative digits), MSB to LSB.
  if (err == RABIN_SUCCESS && e_digits->coeff != NULL) {
    for (i64 i = (i64)e_digits->deg; i >= 0; i--) {
      if (err != RABIN_SUCCESS) break;
      const rz_t* c = &e_digits->coeff[i];

      err = rz_mul(&av, &acc, &acc);
      if (err == RABIN_SUCCESS) err = rz_mod(&acc, &av, m);
      if (err != RABIN_SUCCESS) break;
      if (rz_is_zero(c)) continue;

      // Locate the digit's table entry.
      err = c->is_neg ? rz_neg(&av, c) : rz_copy(&av, c);
      if (err != RABIN_SUCCESS) break;
      u64 j = 0;
      for (; j < vals.size; j++) {
        if (rz_cmp(&vals.data[j], &av) == 0) break;
      }
      if (j == vals.size) {
        err = RABIN_ERR_INVALID_ARG;  // unreachable: built from vals
        break;
      }

      const rz_t* mult = c->is_neg ? &ipows.data[j] : &pows.data[j];
      err = rz_mul(&av, &acc, mult);
      if (err == RABIN_SUCCESS) err = rz_mod(&acc, &av, m);
    }
  }

  if (err == RABIN_SUCCESS) err = rz_copy(r, &acc);

  rvec_clear(&vals);
  rvec_clear(&pows);
  rvec_clear(&ipows);
  rz_clear_multi(&acc, &av, &gq, &ainv, NULL);
  return err;
}

rabin_err_t rz_mod_exp_window(rz_t* r_bar, const rz_t* a_bar, const rz_t* e,
                              rz_mont_ctx* ctx, u64 k)
{
  if (r_bar == NULL || a_bar == NULL || e == NULL || ctx == NULL)
    return RABIN_ERR_NULL_PTR;
  if (k < 1 || k > RZEXP_MAX_K) return RABIN_ERR_INVALID_ARG;
  if (e->is_neg) return RABIN_ERR_INVALID_ARG;

  i64 bits = rz_bit_length(e);
  rabin_err_t err;

  // a^0 = 1 in the Montgomery domain
  if (bits == 0) return rz_copy(r_bar, &ctx->one_mont);

  // Windows never exceed the exponent's bit length (the MSB initializes
  // the accumulator, windows reach down to bit 0), so the table is
  // sized to min(k, bits).
  u64 k_eff = (k < (u64)bits) ? k : (u64)bits;
  u64 tab_size = (u64)1 << k_eff;

  rz_t* tab = (rz_t*)calloc(tab_size, sizeof(rz_t));
  if (tab == NULL) return RABIN_ERR_OUT_OF_MEMORY;

  // Precompute the odd powers (Algorithm 14.85 step 1): g_1 = a,
  // g_2 = a^2, g_{2i+1} = g_{2i-1} * g_2.
  TRY(rz_copy(&tab[1], a_bar));
  if (k_eff >= 2) {
    TRY(rz_mont_mul(&tab[2], a_bar, a_bar, ctx));
    for (u64 v = 3; v < tab_size; v += 2) {
      TRY(rz_mont_mul(&tab[v], &tab[v - 2], &tab[2], ctx));
    }
  }

  // MSB-initialized variant: A = a covers the top bit, then windows of
  // the remaining bits are consumed (Algorithm 14.85 step 3).
  TRY(rz_copy(r_bar, a_bar));
  i64 i = bits - 2;

  while (i >= 0) {
    if (!rz_get_bit(e, i)) {
      TRY(rz_mont_mul(r_bar, r_bar, r_bar, ctx));
      i--;
      continue;
    }

    // Longest window e_i ... e_l of length <= k_eff with e_l = 1: the
    // lowest set-bit position in [max(i - k_eff + 1, 0), i]. Bit i is
    // set, so l = i (window of one) is always a valid fallback.
    i64 lo = i - (i64)k_eff + 1;
    if (lo < 0) lo = 0;
    i64 l = i;
    for (i64 p = lo; p < i; p++) {
      if (rz_get_bit(e, p)) {
        l = p;
        break;
      }
    }

    i64 len = i - l + 1;

    // wval = (e_i e_{i-1} ... e_l)_2, MSB-first: odd (e_l = 1),
    // < 2^len.
    u64 wval = 0;
    for (i64 j = 0; j < len; j++) {
      wval = (wval << 1) | (u64)rz_get_bit(e, i - j);
    }

    // A <- A^{2^len} * g_wval
    for (i64 j = 0; j < len; j++) {
      TRY(rz_mont_mul(r_bar, r_bar, r_bar, ctx));
    }
    TRY(rz_mont_mul(r_bar, r_bar, &tab[wval], ctx));

    i = l - 1;
  }

  err = RABIN_SUCCESS;

cleanup:
  for (u64 v = 0; v < tab_size; v++) rz_clear(&tab[v]);
  free(tab);
  return err;
}

rabin_err_t rz_mod_exp_kary_mod(rz_t* r_bar, const rz_t* a_bar, const rz_t* e,
                                rz_mont_ctx* ctx, u64 k)
{
  if (r_bar == NULL || a_bar == NULL || e == NULL || ctx == NULL)
    return RABIN_ERR_NULL_PTR;
  if (k < 1 || k > RZEXP_MAX_K) return RABIN_ERR_INVALID_ARG;
  if (e->is_neg) return RABIN_ERR_INVALID_ARG;

  i64 bits = rz_bit_length(e);
  rabin_err_t err;

  // a^0 = 1 in the Montgomery domain
  if (bits == 0) return rz_copy(r_bar, &ctx->one_mont);

  u64 tab_size = (u64)1 << k;
  rz_t* tab = (rz_t*)calloc(tab_size, sizeof(rz_t));
  if (tab == NULL) return RABIN_ERR_OUT_OF_MEMORY;

  // Precompute (Algorithm 14.83 step 1): g_0 = 1, g_1 = a, g_2 = a^2,
  // odd g_{2i+1} = g_{2i-1} * g_2. Only g_0, g_1 and the odd powers
  // are ever referenced (chunk odd parts are 0 or odd).
  TRY(rz_copy(&tab[0], &ctx->one_mont));
  TRY(rz_copy(&tab[1], a_bar));
  if (k >= 2) {
    TRY(rz_mont_mul(&tab[2], a_bar, a_bar, ctx));
    for (u64 v = 3; v < tab_size; v += 2) {
      TRY(rz_mont_mul(&tab[v], &tab[v - 2], &tab[2], ctx));
    }
  }

  // A = 1, then consume the k-bit chunks from the top (Algorithm 14.83
  // step 3): chunk u = 2^h * u' with u' odd gives
  // A <- (A^{2^{k-h}} * g_{u'})^{2^h}; a zero chunk squares by 2^k.
  TRY(rz_copy(r_bar, &ctx->one_mont));
  i64 t = (bits + (i64)k - 1) / (i64)k - 1;  // top chunk index

  for (i64 ci = t; ci >= 0; ci--) {
    u64 u = 0;
    for (u64 j = 0; j < k; j++) {
      u |= ((u64)rz_get_bit(e, ci * (i64)k + (i64)j)) << j;
    }

    if (u == 0) {
      for (u64 j = 0; j < k; j++) {
        TRY(rz_mont_mul(r_bar, r_bar, r_bar, ctx));
      }
      continue;
    }

    u64 h = 0;
    while (((u >> h) & 1) == 0) h++;  // u != 0 terminates
    u64 up = u >> h;                  // odd part, in [1, 2^k - 1]

    for (u64 j = 0; j < k - h; j++) {
      TRY(rz_mont_mul(r_bar, r_bar, r_bar, ctx));
    }
    TRY(rz_mont_mul(r_bar, r_bar, &tab[up], ctx));
    for (u64 j = 0; j < h; j++) {
      TRY(rz_mont_mul(r_bar, r_bar, r_bar, ctx));
    }
  }

  err = RABIN_SUCCESS;

cleanup:
  for (u64 v = 0; v < tab_size; v++) rz_clear(&tab[v]);
  free(tab);
  return err;
}

rabin_err_t rz_mod_exp_addchain(rz_t* r, const rz_t* a, const rz_t* m,
                                const rz_chain_step_t* steps, u64 s)
{
  if (r == NULL || a == NULL || m == NULL) return RABIN_ERR_NULL_PTR;
  if (s > 0 && steps == NULL) return RABIN_ERR_NULL_PTR;
  if (s == UINT64_MAX) return RABIN_ERR_INVALID_ARG;  // s + 1 overflow

  rvec_t vs = {0};  // chain values v_0..v_s (mod m)
  rabin_err_t err = rvec_init(&vs, s + 1);

  rz_t tmp;
  rz_init(&tmp);

  // v_0 = a mod m (chain value u_0 = 1)
  if (err == RABIN_SUCCESS) err = rz_mod(&vs.data[0], a, m);

  // v_i = v_{i1} * v_{i2} mod m (Algorithm 14.98 step 2): indices must
  // reference earlier chain values.
  if (err == RABIN_SUCCESS) {
    for (u64 i = 1; i <= s; i++) {
      if (steps[i - 1].i1 >= i || steps[i - 1].i2 >= i) {
        err = RABIN_ERR_INVALID_ARG;
        break;
      }
      err = rz_mul(&tmp, &vs.data[steps[i - 1].i1], &vs.data[steps[i - 1].i2]);
      if (err == RABIN_SUCCESS) err = rz_mod(&vs.data[i], &tmp, m);
      if (err != RABIN_SUCCESS) break;
    }
  }

  if (err == RABIN_SUCCESS) err = rz_copy(r, &vs.data[s]);

  if (vs.data != NULL) rvec_clear(&vs);
  rz_clear(&tmp);
  return err;
}

// Locate M (largest digit, lowest index on ties) and N (largest digit
// among i != M, lowest index on ties). Any consistent tie-breaking
// preserves the Algorithm 14.113 invariant; the handbook leaves it
// open.
static void fixedeuclid_find_mn(const u64* x, u64 t, u64* m_idx, u64* n_idx)
{
  u64 mi = 0;
  for (u64 i = 1; i <= t; i++) {
    if (x[i] > x[mi]) mi = i;
  }

  u64 ni = (mi == 0) ? 1 : 0;
  for (u64 i = 0; i <= t; i++) {
    if (i == mi) continue;
    if (x[i] > x[ni]) ni = i;
  }

  *m_idx = mi;
  *n_idx = ni;
}

rabin_err_t rz_mod_exp_fixedeuclid(rz_t* r, const rz_t* table, u64 t,
                                   const u64* e_digits, const rz_t* m)
{
  if (r == NULL || table == NULL || e_digits == NULL || m == NULL)
    return RABIN_ERR_NULL_PTR;

  // Single precomputed power: g^{e_0}.
  if (t == 0) {
    rz_t er;
    rz_init(&er);
    rabin_err_t err = rz_set_u64(&er, e_digits[0]);
    if (err == RABIN_SUCCESS) err = rz_mod_exp(r, &table[0], &er, m);
    rz_clear(&er);
    return err;
  }

  u64* x = (u64*)malloc((size_t)(t + 1) * sizeof(u64));
  if (x == NULL) return RABIN_ERR_OUT_OF_MEMORY;
  for (u64 i = 0; i <= t; i++) x[i] = e_digits[i];

  rvec_t wg = {0};  // working copies of the powers (table is const)
  rabin_err_t err = rvec_init(&wg, t + 1);

  rz_t tmp, qr, gq;
  rz_init_multi(&tmp, &qr, &gq, NULL);

  if (err == RABIN_SUCCESS) {
    for (u64 i = 0; i <= t; i++) err = rz_copy(&wg.data[i], &table[i]);
  }

  u64 mi = 0, ni = 1;
  fixedeuclid_find_mn(x, t, &mi, &ni);

  // Euclidean-style reduction (Algorithm 14.113 step 3): with
  // q = floor(x_M / x_N) >= 1, g_N <- g_M^q * g_N and x_M <- x_M mod x_N
  // preserve prod_i g_i^{x_i} = g^e while strictly decreasing x_M, so
  // the loop terminates; x_N = 0 ends it with result g_M^{x_M}.
  while (err == RABIN_SUCCESS && x[ni] != 0) {
    u64 q = x[mi] / x[ni];
    err = rz_set_u64(&qr, q);
    if (err == RABIN_SUCCESS) err = rz_mod_exp(&gq, &wg.data[mi], &qr, m);
    if (err == RABIN_SUCCESS) err = rz_mul(&tmp, &gq, &wg.data[ni]);
    if (err == RABIN_SUCCESS) err = rz_mod(&wg.data[ni], &tmp, m);
    if (err == RABIN_SUCCESS) x[mi] %= x[ni];
    if (err == RABIN_SUCCESS) fixedeuclid_find_mn(x, t, &mi, &ni);
  }

  // Result: g_M^{x_M} (Algorithm 14.113 step 4).
  if (err == RABIN_SUCCESS) {
    err = rz_set_u64(&qr, x[mi]);
    if (err == RABIN_SUCCESS) err = rz_mod_exp(r, &wg.data[mi], &qr, m);
  }

  if (wg.data != NULL) rvec_clear(&wg);
  free(x);
  rz_clear_multi(&tmp, &qr, &gq, NULL);
  return err;
}

rabin_err_t rz_mod_exp_fixedwin(rz_t* r, const rz_t* table, u64 t,
                                const u64* e_digits, u64 h, const rz_t* m)
{
  if (r == NULL || table == NULL || e_digits == NULL || m == NULL)
    return RABIN_ERR_NULL_PTR;
  if (h == 0) return RABIN_ERR_INVALID_ARG;

  // Digits must satisfy 0 <= e_i < h.
  for (u64 i = 0; i <= t; i++) {
    if (e_digits[i] >= h) return RABIN_ERR_INVALID_ARG;
  }

  rz_t acc, running, tmp;
  rz_init_multi(&acc, &running, &tmp, NULL);

  rabin_err_t err = rz_set_u64(&acc, rzexp_one_mod(m));
  if (err == RABIN_SUCCESS) err = rz_set_u64(&running, rzexp_one_mod(m));

  // j descends h-1 ... 1 (Algorithm 14.109 step 2): B accumulates
  // g^{b_i} for all digits e_i = j and carries across j (after j,
  // B = prod_{e_i >= j} g^{b_i}); A picks up B once per j, giving
  // A = prod_j B_j = prod_i g^{b_i e_i} = g^e.
  if (err == RABIN_SUCCESS) {
    for (u64 j = h; j-- > 1;) {
      for (u64 i = 0; i <= t; i++) {
        if (e_digits[i] == j) {
          err = rz_mul(&tmp, &running, &table[i]);
          if (err == RABIN_SUCCESS) err = rz_mod(&running, &tmp, m);
          if (err != RABIN_SUCCESS) break;
        }
      }
      if (err != RABIN_SUCCESS) break;
      err = rz_mul(&tmp, &acc, &running);
      if (err == RABIN_SUCCESS) err = rz_mod(&acc, &tmp, m);
    }
  }

  if (err == RABIN_SUCCESS) err = rz_copy(r, &acc);

  rz_clear_multi(&acc, &running, &tmp, NULL);
  return err;
}

rabin_err_t rz_fixedcomb_precompute(rz_t* table, u64 t, u64 h, u64 v,
                                    const rz_t* g, const rz_t* m)
{
  if (table == NULL || g == NULL || m == NULL) return RABIN_ERR_NULL_PTR;
  if (h < 1 || h > RZEXP_COMB_MAX_H) return RABIN_ERR_INVALID_ARG;
  if (v < 1) return RABIN_ERR_INVALID_ARG;
  if (t > UINT64_MAX - h) return RABIN_ERR_INVALID_ARG;  // t + h overflow

  u64 a = (t + h) / h;  // a = ceil((t+1)/h)
  if (v > a) return RABIN_ERR_INVALID_ARG;
  if (a > UINT64_MAX - v + 1) return RABIN_ERR_INVALID_ARG;  // a+v-1 overflow

  u64 pow2h = (u64)1 << h;
  if (v > UINT64_MAX / pow2h) return RABIN_ERR_INVALID_ARG;  // slots overflow
  u64 b = (a + v - 1) / v;                                   // b = ceil(a/v)

  rvec_t rp = {0};  // rp[j] = g^{2^{ja}} mod m
  rabin_err_t err = rvec_init(&rp, h);

  rz_t tmp;
  rz_init(&tmp);

  // Step 1: g_i = g^{2^{ia}} by a squarings per row step.
  if (err == RABIN_SUCCESS) err = rz_mod(&rp.data[0], g, m);
  for (u64 j = 1; j < h && err == RABIN_SUCCESS; j++) {
    err = rz_copy(&rp.data[j], &rp.data[j - 1]);
    for (u64 s = 0; s < a && err == RABIN_SUCCESS; s++) {
      err = rz_mul(&tmp, &rp.data[j], &rp.data[j]);
      if (err == RABIN_SUCCESS) err = rz_mod(&rp.data[j], &tmp, m);
    }
  }

  // Step 2.1: G[0][i] = product of rp[j] over the set bits j of i,
  // built from G[0][i & (i-1)] (one multiplication per entry).
  // G[j][0] = 1: the natural extension of the product formula at
  // i = 0, which the consumer needs for zero-valued columns.
  if (err == RABIN_SUCCESS) err = rz_set_u64(&table[0], rzexp_one_mod(m));
  for (u64 i = 1; i < pow2h && err == RABIN_SUCCESS; i++) {
    u64 low = i & (i - 1);              // lowest set bit cleared
    u64 bit = (u64)__builtin_ctzll(i);  // that bit's index
    err = rz_mul(&tmp, &table[low], &rp.data[bit]);
    if (err == RABIN_SUCCESS) err = rz_mod(&table[i], &tmp, m);
  }

  // Step 2.2: G[j][i] = G[0][i]^{2^{jb}} by b squarings per row step.
  for (u64 j = 1; j < v && err == RABIN_SUCCESS; j++) {
    u64 base = (j - 1) * pow2h;
    u64 cur = j * pow2h;
    err = rz_set_u64(&table[cur], rzexp_one_mod(m));
    for (u64 i = 1; i < pow2h && err == RABIN_SUCCESS; i++) {
      err = rz_copy(&table[cur + i], &table[base + i]);
      for (u64 s = 0; s < b && err == RABIN_SUCCESS; s++) {
        err = rz_mul(&tmp, &table[cur + i], &table[cur + i]);
        if (err == RABIN_SUCCESS) err = rz_mod(&table[cur + i], &tmp, m);
      }
    }
  }

  if (rp.data != NULL) rvec_clear(&rp);
  rz_clear(&tmp);
  return err;
}

rabin_err_t rz_mod_exp_fixedcomb(rz_t* r, const rz_t* table, u64 t, u64 h,
                                 u64 v, const rz_t* e, const rz_t* m)
{
  if (r == NULL || table == NULL || e == NULL || m == NULL)
    return RABIN_ERR_NULL_PTR;
  if (e->is_neg) return RABIN_ERR_INVALID_ARG;
  if (h < 1 || h > RZEXP_COMB_MAX_H) return RABIN_ERR_INVALID_ARG;
  if (v < 1) return RABIN_ERR_INVALID_ARG;
  if (t > UINT64_MAX - h) return RABIN_ERR_INVALID_ARG;

  u64 a = (t + h) / h;  // a = ceil((t+1)/h), as at precompute time
  if (v > a) return RABIN_ERR_INVALID_ARG;
  if (a > UINT64_MAX - v + 1) return RABIN_ERR_INVALID_ARG;
  u64 b = (a + v - 1) / v;  // b = ceil(a/v)

  // The exponent must fit the precomputed range (higher bits would be
  // silently ignored otherwise).
  if (t < UINT64_MAX && (u64)rz_bit_length(e) > t + 1)
    return RABIN_ERR_INVALID_ARG;

  rz_t acc, tmp;
  rz_init_multi(&acc, &tmp, NULL);

  rabin_err_t err = rz_set_u64(&acc, rzexp_one_mod(m));

  u64 pow2h = (u64)1 << h;

  // Column groups k = b-1 ... 0, columns j = v-1 ... 0 (Algorithm
  // 14.117 step 2): the accumulator squares once per column group,
  // then multiplies in G[j][I_{j,k}] per column, where I_{j,k} reads
  // column (jb + k) of the exponent array (bit i of the column is
  // e_{ia + jb + k}; positions beyond t+1 read as the zero padding).
  if (err == RABIN_SUCCESS) {
    for (u64 k = b; k-- > 0;) {
      err = rz_mul(&tmp, &acc, &acc);
      if (err == RABIN_SUCCESS) err = rz_mod(&acc, &tmp, m);
      if (err != RABIN_SUCCESS) break;
      for (u64 j = v; j-- > 0;) {
        // Column (jb + k) of the exponent array. Columns beyond the
        // array's width (jb + k >= a; possible since b = ceil(a/v)
        // makes v*b >= a) are zero columns: I = 0 selects G[j][0] = 1,
        // a harmless no-op.
        u64 col = j * b + k;
        u64 cidx = 0;
        if (col < a) {
          for (u64 i = 0; i < h; i++) {
            cidx |= ((u64)rz_get_bit(e, i * a + col)) << i;
          }
        }
        err = rz_mul(&tmp, &acc, &table[j * pow2h + cidx]);
        if (err == RABIN_SUCCESS) err = rz_mod(&acc, &tmp, m);
        if (err != RABIN_SUCCESS) break;
      }
    }
  }

  if (err == RABIN_SUCCESS) err = rz_copy(r, &acc);

  rz_clear_multi(&acc, &tmp, NULL);
  return err;
}