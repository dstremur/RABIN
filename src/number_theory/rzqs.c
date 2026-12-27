/*
 * rzqs.c
 *
 * Quadratic sieve factorization (handbook algorithm 3.21).
 *
 * This file implements the relation collector (factor base via Jacobi
 * symbols, q(x) = (x+m)^2 - n smoothness by trial division, parity
 * vectors as bitsets), the GF(2) dependency search (forward-echelon
 * elimination with back-substitution over the free columns), and the
 * root assembly (x = prod a_i mod n, y = prod p_j^{l_j} mod n,
 * d = gcd(x - y, n)).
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
#include <string.h>

#include "../../include/rabin.h"
#include "../../include/rns_primes.h"

// Slack relations per collection round: guarantees a null space of at
// least QS_SLACK dependency vectors per round (rank <= t + 1 rows).
#define QS_SLACK 64
// Dependency retry rounds (handbook step 8: "find another subset").
#define QS_ROUNDS 2
// Total trial-division budget (shared by collection and assembly).
// Calibrated empirically: 87-bit semiprimes need ~5e8 divisions and 95-
// bit ones ~1e9 with the bound table below; the cap bounds the worst-
// case wall time to ~5 s and then reports failure instead of looping.
#define QS_DIV_CAP 1200000000ULL
// Defensive scan cap on x positions.
#define QS_XCAP 2147483648ULL

#define QS_SMALL_COUNT (sizeof(SMALL_PRIMES) / sizeof(SMALL_PRIMES[0]))

// Factor-base bound heuristic for the bit-length of n (trial-division
// collector; calibrated so the worst case stays inside QS_DIV_CAP up to
// ~2^95: measured 2^79 ~ 0.2 s, 2^87 ~ 1.6 s, 2^95 ~ 2.3 s). Capped at
// 25000: beyond that the elimination matrix (t^2/8 bytes) and the
// candidate count grow past practical bounds.
static u64 qs_bound(u64 bits)
{
  if (bits <= 16) return 100;
  if (bits <= 24) return 300;
  if (bits <= 32) return 700;
  if (bits <= 40) return 1200;
  if (bits <= 48) return 2000;
  if (bits <= 56) return 3500;
  if (bits <= 64) return 5000;
  if (bits <= 72) return 8000;
  if (bits <= 80) return 12000;
  if (bits <= 96) return 18000;
  return 25000;
}

// x sequence per the handbook: 0, +1, -1, +2, -2, ...
static i64 qs_x_value(u64 step)
{
  if (step == 0) return 0;
  i64 k = (i64)((step + 1) / 2);
  return (step & 1) ? k : -k;
}

static inline void qs_bs_set(u64* bs, u64 idx)
{
  bs[idx >> 6] |= 1ULL << (idx & 63);
}

static inline bool qs_bs_get(const u64* bs, u64 idx)
{
  return ((bs[idx >> 6] >> (idx & 63)) & 1ULL) != 0;
}

// Sieve state: factor base, bitset matrix, relation storage, budget.
typedef struct {
  u64* fb;        // factor base: fb[0] = 2, then odd primes with (n|p) = 1
  u64 t;          // |fb|
  u64* A;         // (t+1) x Wp bitset; row 0 = sign (-1), row 1+j = prime fb[j]
  u64 Wp;         // words per row
  u64* piv;       // pivot column per pivot row (size R_cap)
  u64* free;      // free columns in discovery order (size R_cap)
  u64 nfree;      // number of valid entries in free[]
  rz_t* rel_a;    // (x_i + m) mod n per relation (size R_cap, initialized)
  rz_t* rel_b;    // b_i = q(x_i), signed, per relation (size R_cap, init'd)
  u64* oddl;      // scratch: indices j with odd exponent for one candidate
  u64 R_cap;      // capacity of relation storage
  u64 R;          // relations collected so far
  u64 rk;         // rank after elimination
  u64 divisions;  // trial-division budget counter
  u64 xstep;      // current x-scan position
  rz_t m;         // m = floor(sqrt(n))
} qs_t;

// Build the factor base for odd n: {2} plus the odd primes p <= bound
// with Jacobi (n|p) = 1. Retries with a larger bound (x8, up to 200000)
// while fewer than two base primes are found (defensive; in practice the
// first bound always yields ~pi(bound)/2 primes).
static rabin_err_t qs_build_fb(const rz_t* n, u64** fb_out, u64* t_out)
{
  u64 bits = (u64)rz_bit_length(n);
  u64 bound = qs_bound(bits);
  u64* fb = NULL;
  u64 t = 0;
  rabin_err_t err = RABIN_SUCCESS;

  rz_t pp = {0};
  rz_init(&pp);

  for (int tries = 0; tries < 3 && err == RABIN_SUCCESS; tries++) {
    // pi(bound) <= bound/2 + 32 for every bound >= 4 reached here
    u64 cap = bound / 2 + 32;
    fb = (u64*)malloc(cap * sizeof(u64));
    if (fb == NULL) {
      err = RABIN_ERR_OUT_OF_MEMORY;
      break;
    }

    // 2 divides q(x) for half of all x (n odd); n === 1 (mod 2) makes it
    // a residue trivially, so it joins the base unconditionally.
    t = 0;
    fb[t++] = 2;
    for (u64 i = 0; i < QS_SMALL_COUNT && SMALL_PRIMES[i] <= bound; i++) {
      rz_set_u64(&pp, SMALL_PRIMES[i]);
      if (rz_jacobi(n, &pp) == 1) {
        fb[t++] = SMALL_PRIMES[i];
      }
    }

    if (t >= 2) break;

    free(fb);
    fb = NULL;
    bound *= 8;
    if (bound > 200000) err = RABIN_ERR_INVALID_ARG;
  }

  rz_clear(&pp);

  if (err != RABIN_SUCCESS) {
    free(fb);
    return err;
  }
  *fb_out = fb;
  *t_out = t;
  return RABIN_SUCCESS;
}

// Scan x = 0, +/-1, +/-2, ... collecting smooth q(x) relations until R
// reaches target or the budget is exhausted (partial collection is then
// returned with RABIN_SUCCESS; the caller decides). A candidate sharing
// a factor with n short-circuits to the factor itself (engineering
// enhancement over the handbook's discard-as-non-smooth behavior).
static rabin_err_t qs_collect(qs_t* S, const rz_t* n, u64 target, rz_t* f_out,
                              bool* found)
{
  rabin_err_t err = RABIN_SUCCESS;

  rz_t xz = {0}, am = {0}, sq = {0}, b = {0}, ab = {0}, g = {0};
  rz_init_multi(&xz, &am, &sq, &b, &ab, &g, NULL);

  while (S->R < target && !*found) {
    i64 xv = qs_x_value(S->xstep);
    u64 axv = (xv < 0) ? (u64)(-xv) : (u64)xv;

    err = rz_set_u64(&xz, axv);
    if (err != RABIN_SUCCESS) break;
    err = (xv >= 0) ? rz_add(&am, &S->m, &xz) : rz_sub(&am, &S->m, &xz);
    if (err != RABIN_SUCCESS) break;

    // b = (x + m)^2 - n
    err = rz_mul(&sq, &am, &am);
    if (err != RABIN_SUCCESS) break;
    err = rz_sub(&b, &sq, n);
    if (err != RABIN_SUCCESS) break;

    if (rz_is_zero(&b)) {
      // n a perfect square and x = 0: no relation (only reachable at x=0
      // since odd prime powers are rejected)
      S->xstep++;
      continue;
    }

    // Early gcd exit: a q(x) sharing a factor with n yields it directly
    err = rz_gcd(&g, &b, n);
    if (err != RABIN_SUCCESS) break;
    if (!rz_is_eq_i64(&g, 1) && rz_cmp(&g, n) < 0) {
      err = rz_copy(f_out, &g);
      if (err == RABIN_SUCCESS) *found = true;
      break;
    }

    // Smoothness of |b| over the factor base by trial division; record
    // the odd-exponent prime indices for the parity vector
    rz_copy(&ab, &b);
    ab.is_neg = false;

    u64 nodd = 0;
    bool smooth = false;
    for (u64 j = 0; j < S->t; j++) {
      u64 cnt = 0;
      for (;;) {
        S->divisions++;
        // probe with the non-destructive remainder; only divide when the
        // division is exact (rz_divmod_u64 overwrites q even on inexact
        // divisions, which would corrupt ab)
        if (rz_mod_u64(&ab, S->fb[j]) != 0) break;
        rz_divmod_u64(&ab, &ab, S->fb[j]);
        cnt++;
      }
      if (cnt & 1) S->oddl[nodd++] = j;
      if (rz_is_eq_i64(&ab, 1)) {
        smooth = true;
        break;
      }
    }

    if (smooth) {
      // Store the relation: a_i = (x_i + m) mod n canonically, b_i signed
      err = rz_mod(&S->rel_a[S->R], &am, n);
      if (err == RABIN_SUCCESS && S->rel_a[S->R].is_neg) {
        err = rz_add(&S->rel_a[S->R], &S->rel_a[S->R], n);
      }
      if (err == RABIN_SUCCESS) err = rz_copy(&S->rel_b[S->R], &b);
      if (err == RABIN_SUCCESS) {
        if (b.is_neg) qs_bs_set(&S->A[0], S->R);  // sign column (row 0)
        for (u64 o = 0; o < nodd; o++) {
          qs_bs_set(&S->A[(1 + S->oddl[o]) * S->Wp], S->R);
        }
        S->R++;
      }
      if (err != RABIN_SUCCESS) break;
    }

    // Budget: stop scanning when exhausted (partial collection)
    if (S->divisions > QS_DIV_CAP || S->xstep >= QS_XCAP) break;
    S->xstep++;
  }

  rz_clear_multi(&xz, &am, &sq, &b, &ab, &g, NULL);
  return err;
}

// Forward-echelon elimination of columns [from, R): pivot rows are
// packed at 0..rk-1, columns without a pivot are appended to free[].
// Row operations preserve the null space {z : A z = 0}.
static void qs_eliminate(qs_t* S, u64 from)
{
  const u64 Wp = S->Wp;
  for (u64 col = from; col < S->R; col++) {
    const u64 w = col >> 6;
    const u64 mask = 1ULL << (col & 63);

    u64 rf = (u64)(-1);  // no pivot row found
    for (u64 r = S->rk; r <= S->t; r++) {
      if (S->A[r * Wp + w] & mask) {
        rf = r;
        break;
      }
    }
    if (rf == (u64)(-1)) {
      S->free[S->nfree++] = col;
      continue;
    }

    if (rf != S->rk) {
      for (u64 k = 0; k < Wp; k++) {
        u64 tmp = S->A[S->rk * Wp + k];
        S->A[S->rk * Wp + k] = S->A[rf * Wp + k];
        S->A[rf * Wp + k] = tmp;
      }
    }
    for (u64 r = S->rk + 1; r <= S->t; r++) {
      if (S->A[r * Wp + w] & mask) {
        for (u64 k = 0; k < Wp; k++) {
          S->A[r * Wp + k] ^= S->A[S->rk * Wp + k];
        }
      }
    }
    S->piv[S->rk] = col;
    S->rk++;
  }
}

// Try the dependency vector seeded at free column fcol: back-substitute
// z[piv_r] = parity(A[r] AND z) (rows top-down are already resolved in
// descending order), then assemble x = prod a_i, y = prod p^(sum e / 2)
// and test d = gcd(x - y, n).
static rabin_err_t qs_attempt(qs_t* S, const rz_t* n, u64 fcol, u64* acc_e,
                              rz_t* f_out, bool* found)
{
  const u64 Wp = S->Wp;
  u64* z = (u64*)malloc(Wp * sizeof(u64));
  if (z == NULL) return RABIN_ERR_OUT_OF_MEMORY;
  memset(z, 0, Wp * sizeof(u64));
  qs_bs_set(z, fcol);

  // Back-substitution over the echelon rows (descending): each pivot
  // variable is the parity of its row against the already-resolved z.
  for (u64 r = S->rk; r-- > 0;) {
    const u64* row = &S->A[r * Wp];
    unsigned par = 0;
    for (u64 w = 0; w < Wp; w++) {
      par += (unsigned)__builtin_popcountll(row[w] & z[w]);
    }
    if (par & 1) qs_bs_set(z, S->piv[r]);
  }

  rabin_err_t err = RABIN_SUCCESS;
  bool bad = false;

  rz_t x_acc = {0}, y_acc = {0}, term = {0}, prod = {0}, xd = {0}, g = {0};
  rz_t one = {0}, pj = {0}, e = {0}, pjr = {0}, ab = {0};
  rz_init_multi(&x_acc, &y_acc, &term, &prod, &xd, &g, &one, &pj, &e, &pjr, &ab,
                NULL);

  // x = prod_{i in T} a_i mod n
  err = rz_set_u64(&x_acc, 1);

  // Refactor each b_i (i in T) over the factor base -> exponents
  if (err == RABIN_SUCCESS) err = rz_set_u64(&y_acc, 1);
  if (err == RABIN_SUCCESS) memset(acc_e, 0, S->t * sizeof(u64));

  for (u64 i = 0; i < S->R && err == RABIN_SUCCESS && !bad; i++) {
    if (!qs_bs_get(z, i)) continue;

    // x accumulator
    err = rz_mul(&term, &x_acc, &S->rel_a[i]);
    if (err == RABIN_SUCCESS) err = rz_mod(&x_acc, &term, n);
    if (err != RABIN_SUCCESS) break;

    // exponent refactorization of b_i
    err = rz_copy(&ab, &S->rel_b[i]);
    ab.is_neg = false;
    if (err != RABIN_SUCCESS) break;
    for (u64 j = 0; j < S->t; j++) {
      u64 cnt = 0;
      for (;;) {
        S->divisions++;
        if (rz_mod_u64(&ab, S->fb[j]) != 0) break;
        rz_divmod_u64(&ab, &ab, S->fb[j]); /* exact: q overwrite safe */
        cnt++;
      }
      acc_e[j] += cnt;
      if (rz_is_eq_i64(&ab, 1)) break;
    }
    // b_i was smooth at collection time; anything else is a logic bug
    if (!rz_is_eq_i64(&ab, 1)) bad = true;
  }

  // y = prod p_j^(acc_e[j]/2) mod n (acc_e[j] is even: z is in the null
  // space, so every prime column sums to zero over T)
  for (u64 j = 0; j < S->t && err == RABIN_SUCCESS && !bad; j++) {
    if (acc_e[j] == 0) continue;
    if (acc_e[j] & 1) {
      bad = true;  // parity invariant violated; treat as failed attempt
      break;
    }
    err = rz_set_u64(&pj, S->fb[j]);
    if (err == RABIN_SUCCESS) err = rz_mod(&pjr, &pj, n);  // base < n guard
    if (err == RABIN_SUCCESS) err = rz_set_u64(&e, acc_e[j] / 2);
    if (err == RABIN_SUCCESS) err = rz_mod_exp(&term, &pjr, &e, n);
    if (err == RABIN_SUCCESS) err = rz_mul(&prod, &y_acc, &term);
    if (err == RABIN_SUCCESS) err = rz_mod(&y_acc, &prod, n);
  }

  // d = gcd(x - y, n); non-trivial iff 1 < d < n
  if (err == RABIN_SUCCESS && !bad) {
    err = rz_set_u64(&one, 1);
    if (err == RABIN_SUCCESS) err = rz_sub(&xd, &x_acc, &y_acc);
    if (err == RABIN_SUCCESS) err = rz_gcd(&g, &xd, n);
    if (err == RABIN_SUCCESS && rz_cmp(&g, &one) > 0 && rz_cmp(&g, n) < 0) {
      err = rz_copy(f_out, &g);
      if (err == RABIN_SUCCESS) *found = true;
    }
  }

  rz_clear_multi(&x_acc, &y_acc, &term, &prod, &xd, &g, &one, &pj, &e, &pjr,
                 &ab, NULL);
  free(z);
  return err;
}

rabin_err_t rz_quadratic_sieve(rz_t* f, const rz_t* n)
{
  if (f == NULL || n == NULL) return RABIN_ERR_NULL_PTR;

  // n <= 3 (positive): no non-trivial factor exists
  rz_t four = {0};
  rz_init(&four);
  if (rz_set_u64(&four, 4) != RABIN_SUCCESS) {
    rz_clear(&four);
    return RABIN_ERR_OUT_OF_MEMORY;
  }
  if (n->is_neg || rz_cmp(n, &four) < 0) {
    rz_clear(&four);
    return RABIN_ERR_INVALID_ARG;
  }
  rz_clear(&four);

  // Trial-division pre-step: even n yields 2 immediately (also covers
  // n = 2^k, where the sieve itself could not guarantee success)
  if (rz_is_even(n)) {
    return rz_set_u64(f, 2);
  }

  // Handbook INPUT: composite, not a prime power
  if (rz_is_prime_mr_deterministic(n)) return RABIN_ERR_PRIME;

  rz_t p = {0};
  rz_init(&p);
  bool is_pp = rz_is_prime_power(&p, n);
  rz_clear(&p);
  if (is_pp) return RABIN_ERR_INVALID_ARG;

  // ---- sieve state ----
  rabin_err_t err = RABIN_SUCCESS;
  qs_t S;
  memset(&S, 0, sizeof(S));
  rz_init(&S.m);

  u64* acc_e = NULL;

  err = qs_build_fb(n, &S.fb, &S.t);

  if (err == RABIN_SUCCESS) {
    S.R_cap = S.t + 1 + QS_ROUNDS * QS_SLACK;
    S.Wp = (S.R_cap + 63) / 64;

    S.A = (u64*)calloc((S.t + 1) * S.Wp, sizeof(u64));
    S.piv = (u64*)malloc(S.R_cap * sizeof(u64));
    S.free = (u64*)malloc(S.R_cap * sizeof(u64));
    S.oddl = (u64*)malloc(S.t * sizeof(u64));
    acc_e = (u64*)calloc(S.t, sizeof(u64));
    S.rel_a = (rz_t*)calloc(S.R_cap, sizeof(rz_t));
    S.rel_b = (rz_t*)calloc(S.R_cap, sizeof(rz_t));

    if (S.A == NULL || S.piv == NULL || S.free == NULL || S.oddl == NULL ||
        acc_e == NULL || S.rel_a == NULL || S.rel_b == NULL) {
      err = RABIN_ERR_OUT_OF_MEMORY;
    }
  }

  if (err == RABIN_SUCCESS) {
    for (u64 i = 0; i < S.R_cap; i++) {
      rz_init(&S.rel_a[i]);
      rz_init(&S.rel_b[i]);
    }
    err = rz_isqrt(&S.m, n);
  }

  // ---- rounds: collect -> eliminate -> try dependencies ----
  bool found = false;
  u64 cols_done = 0;
  u64 free_done = 0;

  for (u64 round = 1; round <= QS_ROUNDS && err == RABIN_SUCCESS && !found;
       round++) {
    u64 target = S.t + 1 + round * QS_SLACK;
    if (target > S.R_cap) target = S.R_cap;

    err = qs_collect(&S, n, target, f, &found);
    if (err != RABIN_SUCCESS || found) break;

    if (S.R < S.t + 1) {
      // budget exhausted before the minimum relation count
      err = RABIN_ERR_INVALID_ARG;
      break;
    }
    if (S.divisions > QS_DIV_CAP) {
      err = RABIN_ERR_INVALID_ARG;  // nothing left to work with
      break;
    }

    qs_eliminate(&S, cols_done);
    cols_done = S.R;

    for (u64 fi = free_done; fi < S.nfree && err == RABIN_SUCCESS && !found;
         fi++) {
      err = qs_attempt(&S, n, S.free[fi], acc_e, f, &found);
      if (err == RABIN_SUCCESS && !found && S.divisions > QS_DIV_CAP) {
        err = RABIN_ERR_INVALID_ARG;
      }
    }
    free_done = S.nfree;
  }

  // rounds exhausted without resolving x === +/- y (handbook's "unlikely"
  // case): report failure rather than loop forever
  if (err == RABIN_SUCCESS && !found) err = RABIN_ERR_INVALID_ARG;

  // ---- cleanup ----
  if (S.rel_a != NULL) {
    for (u64 i = 0; i < S.R_cap; i++) {
      rz_clear(&S.rel_a[i]);
    }
  }
  if (S.rel_b != NULL) {
    for (u64 i = 0; i < S.R_cap; i++) {
      rz_clear(&S.rel_b[i]);
    }
  }
  rz_clear(&S.m);
  free(S.fb);
  free(S.A);
  free(S.piv);
  free(S.free);
  free(S.oddl);
  free(acc_e);
  free(S.rel_a);
  free(S.rel_b);

  return err;
}