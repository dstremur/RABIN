/*
 * rzdlp.c
 *
 * Discrete logarithm algorithms for the multiplicative group Z_p^*:
 *   - rz_dlp_bsgs()           (Handbook of Applied Cryptography,
 *                              Algorithm 3.56)
 *   - rz_dlp_rho()            (Algorithm 3.60)
 *   - rz_dlp_pohlig_hellman() (Algorithm 3.63)
 *
 * All three work modulo an odd prime p with group order n = p - 1 and
 * verify their answer (alpha^x == beta mod p) before returning.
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

#include <stdlib.h>
#include <string.h>

#include "../../include/rabin.h"

/* Cap on the number of solution-class candidates enumerated when the
 * collision difference r = b_i - b_2i is non-invertible modulo n. */
#define RZDLP_CLASS_CAP 64

// =============================================================================
// INTERNAL HELPERS
// =============================================================================

/* Sort key for the baby-step table: entries ordered by group element. */
typedef struct {
  rz_t v;  /* alpha^j mod p */
  u64 idx; /* baby-step exponent j */
} dlp_entry_t;

/* Distinct-prime/exponent pair for the Pohlig-Hellman reduction. */
typedef struct {
  rz_t q;
  u64 e;
} dlp_pp_t;

static int dlp_entry_cmp(const void* a, const void* b)
{
  const dlp_entry_t* ea = (const dlp_entry_t*)a;
  const dlp_entry_t* eb = (const dlp_entry_t*)b;
  i64 c = rz_cmp(&ea->v, &eb->v);
  return (c > 0) - (c < 0);
}

/*
 * Common input normalization for the three DLP entry points: p must be
 * odd and >= 3; alpha and beta are reduced into [0, p). alpha == 0 (not
 * in the group) is rejected. On success *alpha_mod and *beta_mod hold
 * the normalized values.
 */
static rabin_err_t dlp_normalize(const rz_t* alpha, const rz_t* beta,
                                 const rz_t* p, rz_t* alpha_mod, rz_t* beta_mod)
{
  if (rz_is_even(p)) return RABIN_ERR_INVALID_ARG;

  rz_t three;
  rabin_err_t err = rz_init(&three);
  if (err != RABIN_SUCCESS) return err;
  rz_set_i64(&three, 3);
  if (rz_cmp(p, &three) < 0) {
    rz_clear(&three);
    return RABIN_ERR_INVALID_ARG;
  }
  rz_clear(&three);

  TRY(rz_mod_pos(alpha_mod, alpha, p));
  if (rz_is_zero(alpha_mod)) {
    err = RABIN_ERR_INVALID_ARG;
    goto cleanup;
  }
  TRY(rz_mod_pos(beta_mod, beta, p));

cleanup:
  return err;
}

/*
 * Core baby-step giant-step in a cyclic group of known order: find x
 * with alpha^x == beta, where alpha has order dividing `order` and all
 * values are mod p. m = ceil(sqrt(order)); the baby-step table
 * (j, alpha^j) is sorted by value and binary-searched from the giant
 * steps gamma_i = beta * (alpha^{-m})^i. Any table hit yields a valid
 * x (alpha^{im+j} == beta); x is reduced mod order. Duplicates in the
 * table (when ord(alpha) < m) cannot produce a wrong answer: a hit at
 * (i, j) always satisfies alpha^{im+j} == beta by construction.
 *
 * Guards: order < 2^62 (m < 2^31 keeps i*m + j inside u64).
 */
static rabin_err_t dlp_bsgs_order(rz_t* x, const rz_t* alpha, const rz_t* beta,
                                  const rz_t* order, const rz_t* p)
{
  rabin_err_t err = RABIN_SUCCESS;
  rz_t root, chk, cur, tmp, am, am_inv, gamma, mm, xbig;
  if (rz_init_multi(&root, &chk, &cur, &tmp, &am, &am_inv, &gamma, &mm, &xbig,
                    NULL) != RABIN_SUCCESS)
    return RABIN_ERR_OUT_OF_MEMORY;

  // tab/built are cleanup-managed: declared before the first TRY so a
  // jump to cleanup always sees defined values.
  dlp_entry_t* tab = NULL;
  u64 built = 0;

  // m = ceil(sqrt(order))
  TRY(rz_isqrt(&root, order));
  if (rz_bit_length(&root) > 31) {
    err = RABIN_ERR_INVALID_ARG;  // order >= 2^62: table infeasible
    goto cleanup;
  }
  TRY(rz_sqr(&chk, &root));
  u64 m = root.limbs[0];
  if (rz_cmp(&chk, order) < 0) m++;

  // Baby-step table (sorted by value after construction).
  tab = (dlp_entry_t*)calloc((size_t)m, sizeof(dlp_entry_t));
  if (tab == NULL) {
    err = RABIN_ERR_OUT_OF_MEMORY;
    goto cleanup;
  }
  for (u64 j = 0; j < m; j++) {
    rabin_err_t ie = rz_init(&tab[j].v);
    if (ie != RABIN_SUCCESS) {
      err = ie;
      goto cleanup;
    }
    built++;
  }

  TRY(rz_set_u64(&cur, 1));
  for (u64 j = 0; j < m; j++) {
    TRY(rz_copy(&tab[j].v, &cur));
    tab[j].idx = j;
    TRY(rz_mul(&tmp, &cur, alpha));
    TRY(rz_mod(&cur, &tmp, p));
  }
  qsort(tab, (size_t)m, sizeof(dlp_entry_t), dlp_entry_cmp);

  // Giant steps: gamma_i = beta * (alpha^{-m})^i mod p.
  TRY(rz_set_u64(&mm, m));
  TRY(rz_mod_exp(&am, alpha, &mm, p));
  TRY(rz_mod_inverse(&am_inv, &am, p));
  TRY(rz_copy(&gamma, beta));

  bool found = false;
  u64 hit_i = 0, hit_j = 0;
  for (u64 i = 0; i < m && !found; i++) {
    // Binary search gamma in the sorted table.
    u64 lo = 0, hi = m;
    while (lo < hi) {
      u64 mid = lo + (hi - lo) / 2;
      i64 c = rz_cmp(&gamma, &tab[mid].v);
      if (c == 0) {
        found = true;
        hit_i = i;
        hit_j = tab[mid].idx;
        break;
      }
      if (c < 0)
        hi = mid;
      else
        lo = mid + 1;
    }
    if (found) break;
    TRY(rz_mul(&gamma, &gamma, &am_inv));
    TRY(rz_mod(&gamma, &gamma, p));
  }

  if (!found) {
    err = RABIN_ERR_INVALID_ARG;  // beta not in <alpha>
    goto cleanup;
  }

  // x = (i*m + j) mod order
  TRY(rz_set_u64(&xbig, hit_i * m + hit_j));
  TRY(rz_mod_pos(x, &xbig, order));

cleanup:
  if (tab != NULL) {
    for (u64 k = 0; k < built; k++) rz_clear(&tab[k].v);
    free(tab);
  }
  rz_clear_multi(&root, &chk, &cur, &tmp, &am, &am_inv, &gamma, &mm, &xbig,
                 NULL);
  return err;
}

/*
 * One step of the Pollard-rho walk, maintaining the invariant
 * x == alpha^a * beta^b (mod p) with a, b in [0, n):
 *   S1 (x <= t1):      x <- beta*x,   b <- b+1     (mod n)
 *   S2 (t1 < x <= t2): x <- x^2,      a, b <- 2a, 2b (mod n)
 *   S3 (x > t2):       x <- alpha*x,  a <- a+1     (mod n)
 * The mod-n updates use double-plus-conditional-subtract (values stay
 * below 2n) instead of a division.
 */
static rabin_err_t dlp_rho_step(rz_t* x, rz_t* a, rz_t* b, const rz_t* alpha,
                                const rz_t* beta, const rz_t* p, const rz_t* n,
                                const rz_t* t1, const rz_t* t2)
{
  rz_t tmp;
  rabin_err_t err = rz_init(&tmp);
  if (err != RABIN_SUCCESS) return err;

  if (rz_cmp(x, t1) <= 0) {
    // S1: multiply by beta, b += 1
    TRY(rz_mul(&tmp, beta, x));
    TRY(rz_mod(x, &tmp, p));
    TRY(rz_add_u64(b, b, 1));
    if (rz_cmp(b, n) >= 0) TRY(rz_sub(b, b, n));
  } else if (rz_cmp(x, t2) <= 0) {
    // S2: square, a *= 2, b *= 2
    TRY(rz_sqr(&tmp, x));
    TRY(rz_mod(x, &tmp, p));
    TRY(rz_lshift1(a));
    if (rz_cmp(a, n) >= 0) TRY(rz_sub(a, a, n));
    TRY(rz_lshift1(b));
    if (rz_cmp(b, n) >= 0) TRY(rz_sub(b, b, n));
  } else {
    // S3: multiply by alpha, a += 1
    TRY(rz_mul(&tmp, alpha, x));
    TRY(rz_mod(x, &tmp, p));
    TRY(rz_add_u64(a, a, 1));
    if (rz_cmp(a, n) >= 0) TRY(rz_sub(a, a, n));
  }

cleanup:
  rz_clear(&tmp);
  return err;
}

// =============================================================================
// PUBLIC API
// =============================================================================

rabin_err_t rz_dlp_bsgs(rz_t* x, const rz_t* alpha, const rz_t* beta,
                        const rz_t* p)
{
  if (x == NULL || alpha == NULL || beta == NULL || p == NULL)
    return RABIN_ERR_NULL_PTR;

  rabin_err_t err = RABIN_SUCCESS;
  rz_t alpha_mod, beta_mod, n, chk;
  if (rz_init_multi(&alpha_mod, &beta_mod, &n, &chk, NULL) != RABIN_SUCCESS)
    return RABIN_ERR_OUT_OF_MEMORY;

  TRY(dlp_normalize(alpha, beta, p, &alpha_mod, &beta_mod));
  TRY(rz_sub(&n, p, &RZ_ONE));
  TRY(dlp_bsgs_order(x, &alpha_mod, &beta_mod, &n, p));

  // Defensive verification: alpha^x == beta mod p.
  TRY(rz_mod_exp(&chk, &alpha_mod, x, p));
  if (rz_cmp(&chk, &beta_mod) != 0) err = RABIN_ERR_INVALID_ARG;

cleanup:
  rz_clear_multi(&alpha_mod, &beta_mod, &n, &chk, NULL);
  return err;
}

rabin_err_t rz_dlp_rho(rz_t* x, const rz_t* alpha, const rz_t* beta,
                       const rz_t* p)
{
  if (x == NULL || alpha == NULL || beta == NULL || p == NULL)
    return RABIN_ERR_NULL_PTR;

  rabin_err_t err = RABIN_SUCCESS;
  rz_t alpha_mod, beta_mod, n, t1, t2, three, xa, aa, ba, x2, a2, b2, nm1, tmp,
      tmp2, r, rinv, d, cand, gg, rem, dg, ng, rg, s0, chk, root, sq;
  if (rz_init_multi(&alpha_mod, &beta_mod, &n, &t1, &t2, &three, &xa, &aa, &ba,
                    &x2, &a2, &b2, &nm1, &tmp, &tmp2, &r, &rinv, &d, &cand, &gg,
                    &rem, &dg, &ng, &rg, &s0, &chk, &root, &sq,
                    NULL) != RABIN_SUCCESS)
    return RABIN_ERR_OUT_OF_MEMORY;

  TRY(dlp_normalize(alpha, beta, p, &alpha_mod, &beta_mod));

  // n = p - 1 must fit in 64 bits: the expected work is ~sqrt(n) steps.
  TRY(rz_sub(&n, p, &RZ_ONE));
  if (rz_bit_length(&n) > 64) {
    err = RABIN_ERR_INVALID_ARG;
    goto cleanup;
  }

  // Degenerate group of order 2 (p = 3): the three-class partition has
  // an empty class S1 and the walk gets stuck at x = 1 forever, so
  // solve directly. Z_3^* = {1, 2}.
  if (rz_is_eq_i64(&n, 2)) {
    if (rz_is_eq_i64(&beta_mod, 1)) {
      TRY(rz_set_u64(x, 0));
    } else if (rz_is_eq_i64(&alpha_mod, 2)) {
      TRY(rz_set_u64(x, 1));
    } else {
      err = RABIN_ERR_INVALID_ARG;  // alpha == 1, beta == 2: unsolvable
    }
    goto cleanup;
  }

  // Degenerate target beta == alpha: x = 1 directly. The collision
  // equation s*(b_i - b_2i) == a_2i - a_i has a systematically
  // non-invertible coefficient difference for this input (the
  // b-differences of the walk stay even modulo n), so restarts would
  // not help.
  if (rz_cmp(&alpha_mod, &beta_mod) == 0) {
    TRY(rz_set_u64(x, 1));
    goto cleanup;
  }

  // Step cap from m = ceil(sqrt(n)); n < 2^64 keeps m < 2^32.
  TRY(rz_isqrt(&root, &n));
  u64 m = root.limbs[0];
  TRY(rz_sqr(&sq, &root));
  if (rz_cmp(&sq, &n) < 0) m++;
  u64 cap = 8 * m + 1000;

  // Partition thresholds t1 = floor(n/3), t2 = floor(2n/3).
  TRY(rz_set_i64(&three, 3));
  TRY(rz_div(&t1, &n, &three));
  TRY(rz_mul_i64(&t2, &n, 2));
  TRY(rz_div(&t2, &t2, &three));
  TRY(rz_sub(&nm1, &n, &RZ_ONE));

  // Up to 8 runs; restarts 1..7 pick random a0, b0 (handbook Note
  // 3.61) after a failed run (collision with non-invertible r, failed
  // verification, or cap exhaustion).
  for (u64 restart = 0; restart < 8; restart++) {
    if (restart == 0) {
      // Handbook step 1: x0 = 1, a0 = 0, b0 = 0.
      TRY(rz_set_u64(&xa, 1));
      TRY(rz_set_u64(&aa, 0));
      TRY(rz_set_u64(&ba, 0));
    } else {
      TRY(rz_gen_random_range(&aa, &RZ_ONE, &nm1));
      TRY(rz_gen_random_range(&ba, &RZ_ONE, &nm1));
      TRY(rz_mod_exp(&tmp, &alpha_mod, &aa, p));
      TRY(rz_mod_exp(&tmp2, &beta_mod, &ba, p));
      TRY(rz_mul(&xa, &tmp, &tmp2));
      TRY(rz_mod(&xa, &xa, p));
    }
    TRY(rz_copy(&x2, &xa));
    TRY(rz_copy(&a2, &aa));
    TRY(rz_copy(&b2, &ba));

    u64 steps = 0;
    while (steps < cap) {
      // Floyd cycle detection: the tortoise (xa) takes one step per
      // iteration, the hare (x2) two, so after iteration i they sit at
      // walk positions i and 2i.
      TRY(dlp_rho_step(&xa, &aa, &ba, &alpha_mod, &beta_mod, p, &n, &t1, &t2));
      TRY(dlp_rho_step(&x2, &a2, &b2, &alpha_mod, &beta_mod, p, &n, &t1, &t2));
      TRY(dlp_rho_step(&x2, &a2, &b2, &alpha_mod, &beta_mod, p, &n, &t1, &t2));
      steps++;

      if (rz_cmp(&xa, &x2) == 0) {
        // Collision: alpha^{a} beta^{b} == alpha^{a2} beta^{b2}, so
        // with s = log_alpha beta the true log satisfies
        //   s * (b - b2) == a2 - a   (mod n).
        TRY(rz_sub(&r, &ba, &b2));
        TRY(rz_mod_pos(&r, &r, &n));
        TRY(rz_sub(&d, &a2, &aa));
        TRY(rz_mod_pos(&d, &d, &n));

        if (!rz_is_zero(&r)) {
          // g = gcd(r, n). For g == 1 the congruence has the unique
          // solution s = r^{-1} d. For g > 1 it has solutions iff
          // g | d, and then exactly g of them, forming the class
          // s0 (mod n/g); enumerate the class (bounded work) and
          // verify each candidate against beta. Every returned
          // answer is verified, so a wrong path only costs work.
          TRY(rz_gcd(&gg, &r, &n));
          bool solved = false;
          if (rz_is_eq_i64(&gg, 1)) {
            TRY(rz_mod_inverse(&rinv, &r, &n));
            TRY(rz_mul(&cand, &rinv, &d));
            TRY(rz_mod_pos(&cand, &cand, &n));
            TRY(rz_mod_exp(&chk, &alpha_mod, &cand, p));
            solved = rz_cmp(&chk, &beta_mod) == 0;
          } else {
            u64 g = gg.limbs[0];  // 0 < g < n < 2^64: single limb
            // Work bound for the class enumeration: for small group
            // orders (n < 2^16) the whole class is enumerated (g < n,
            // so this is exhaustive — and for valid inputs g | d
            // holds, making the first collision resolve the log
            // deterministically); for larger orders the work is
            // capped (a g > 64 collision is then rare: the systematic
            // failure mode — short all-squaring cycles that make r
            // 2-adically large — needs short cycles, which large
            // groups essentially never have).
            u64 gcap = (rz_bit_length(&n) < 16) ? n.limbs[0] : RZDLP_CLASS_CAP;
            if (g <= gcap) {
              TRY(rz_mod(&rem, &d, &gg));
              if (rz_is_zero(&rem)) {
                TRY(rz_div_exact(&dg, &d, &gg));
                TRY(rz_div_exact(&ng, &n, &gg));
                TRY(rz_div_exact(&rg, &r, &gg));
                TRY(rz_mod_inverse(&rinv, &rg, &ng));
                TRY(rz_mul(&s0, &dg, &rinv));
                TRY(rz_mod_pos(&s0, &s0, &ng));
                TRY(rz_copy(&cand, &s0));
                for (u64 kk = 0; kk < g; kk++) {
                  TRY(rz_mod_exp(&chk, &alpha_mod, &cand, p));
                  if (rz_cmp(&chk, &beta_mod) == 0) {
                    solved = true;
                    break;
                  }
                  TRY(rz_add(&cand, &cand, &ng));
                  TRY(rz_mod_pos(&cand, &cand, &n));
                }
              }
            }
          }
          if (solved) {
            TRY(rz_copy(x, &cand));
            goto cleanup;
          }
        }
        break;  // dead run: restart with new random a0, b0
      }
    }
  }

  // All rho restarts exhausted. The collision structure can be
  // degenerate for some (alpha, beta) pairs: the walk then enters a
  // state cycle whose windings vanish, so every Floyd collision
  // carries r == 0 and restarts cannot help. Fall back to baby-step
  // giant-step — deterministic and exhaustive within the group, at
  // the cost of O(sqrt(n)) memory — which fails only for the group
  // orders rz_dlp_bsgs itself deems infeasible (n >= 2^62) or for
  // beta outside <alpha>.
  TRY(dlp_bsgs_order(x, &alpha_mod, &beta_mod, &n, p));

cleanup:
  rz_clear_multi(&alpha_mod, &beta_mod, &n, &t1, &t2, &three, &xa, &aa, &ba,
                 &x2, &a2, &b2, &nm1, &tmp, &tmp2, &r, &rinv, &d, &cand, &gg,
                 &rem, &dg, &ng, &rg, &s0, &chk, &root, &sq, NULL);
  return err;
}

rabin_err_t rz_dlp_pohlig_hellman(rz_t* x, const rz_t* alpha, const rz_t* beta,
                                  const rz_t* p)
{
  if (x == NULL || alpha == NULL || beta == NULL || p == NULL)
    return RABIN_ERR_NULL_PTR;

  rabin_err_t err = RABIN_SUCCESS;

  // All temporaries and cleanup-managed resources are declared and
  // initialized up front: a goto cleanup from any TRY must see defined
  // values (jumping over an initializer would leave it indeterminate).
  // rz_init never allocates, so clearing untouched rz_t's is a no-op.
  rz_t alpha_mod, beta_mod, n;
  rz_t x_cur, M, pe, qpow, npow, xi_acc, alpha1, gamma, expo, base, t, lj, term,
      powj, tmpM, Minv, diff, w, tmp, chk;
  rvec_t factors;
  dlp_pp_t* pp = NULL;
  u64 k = 0, kcap = 0;
  bool factors_ok = false;
  bool pp_ok = false;
  if (rz_init_multi(&alpha_mod, &beta_mod, &n, &x_cur, &M, &pe, &qpow, &npow,
                    &xi_acc, &alpha1, &gamma, &expo, &base, &t, &lj, &term,
                    &powj, &tmpM, &Minv, &diff, &w, &tmp, &chk,
                    NULL) != RABIN_SUCCESS)
    return RABIN_ERR_OUT_OF_MEMORY;

  TRY(dlp_normalize(alpha, beta, p, &alpha_mod, &beta_mod));
  TRY(rz_sub(&n, p, &RZ_ONE));

  // Factor the group order n = prod q_i^e_i (one entry per factor,
  // with multiplicity). rvec_init reads a->data for its idempotency
  // check, so the struct must start zeroed.
  memset(&factors, 0, sizeof(factors));
  if (rvec_init_dynamic(&factors) != RABIN_SUCCESS) {
    err = RABIN_ERR_OUT_OF_MEMORY;
    goto cleanup;
  }
  factors_ok = true;

  rabin_err_t fe = rz_factorize(&factors, &n);
  if (fe != RABIN_SUCCESS) {
    err = fe;
    goto cleanup;
  }

  // Group the factor list into distinct primes with exponents.
  kcap = 8;
  pp = (dlp_pp_t*)calloc((size_t)kcap, sizeof(dlp_pp_t));
  if (pp == NULL) {
    err = RABIN_ERR_OUT_OF_MEMORY;
    goto cleanup;
  }
  pp_ok = true;  // calloc-zeroed slots are safe to rz_clear() as-is
  for (u64 j = 0; j < kcap; j++) rz_init(&pp[j].q);

  for (u64 j = 0; j < factors.size; j++) {
    u64 found = 0;
    for (u64 t = 0; t < k; t++) {
      if (rz_cmp(&factors.data[j], &pp[t].q) == 0) {
        found = 1;
        pp[t].e++;
        break;
      }
    }
    if (!found) {
      if (k == kcap) {
        u64 ncap = kcap * 2;
        dlp_pp_t* np = (dlp_pp_t*)realloc(pp, (size_t)ncap * sizeof(dlp_pp_t));
        if (np == NULL) {
          err = RABIN_ERR_OUT_OF_MEMORY;
          goto cleanup;
        }
        pp = np;
        // Raise kcap and zero the grown region BEFORE initializing the
        // new slots so the cleanup path can rz_clear() every slot
        // (realloc leaves new memory uninitialized).
        kcap = ncap;
        memset((uint8_t*)&pp[k], 0, (ncap - k) * sizeof(dlp_pp_t));
        for (u64 u = k; u < ncap; u++) rz_init(&pp[u].q);
      }
      rabin_err_t ce = rz_copy(&pp[k].q, &factors.data[j]);
      if (ce != RABIN_SUCCESS) {
        err = ce;
        goto cleanup;
      }
      pp[k].e = 1;
      k++;
    }
  }

  // Running CRT state: x == x_cur (mod M); each prime power folds in.
  TRY(rz_set_u64(&x_cur, 0));
  TRY(rz_set_u64(&M, 1));

  for (u64 i = 0; i < k; i++) {
    rz_t* q = &pp[i].q;
    u64 e = pp[i].e;

    // pe = q^e
    TRY(rz_set_u64(&pe, 1));
    for (u64 j = 0; j < e; j++) {
      TRY(rz_mul(&pe, &pe, q));
    }

    // alpha1 = alpha^(n/q) has order q (for a generator alpha).
    TRY(rz_div_exact(&expo, &n, q));
    TRY(rz_mod_exp(&alpha1, &alpha_mod, &expo, p));

    // gamma_j = alpha^{sum_{k<j} l_k q^k}; qpow = q^j; npow = q^{j+1}.
    TRY(rz_set_u64(&gamma, 1));
    TRY(rz_set_u64(&qpow, 1));
    TRY(rz_copy(&npow, q));
    TRY(rz_set_u64(&xi_acc, 0));

    for (u64 j = 0; j < e; j++) {
      // t = (beta * gamma^{-1})^{n/q^{j+1}} mod p (original beta each
      // time — the standard formulation of Algorithm 3.63).
      TRY(rz_mod_inverse(&tmp, &gamma, p));
      TRY(rz_mul(&base, &beta_mod, &tmp));
      TRY(rz_mod(&base, &base, p));
      TRY(rz_div_exact(&expo, &n, &npow));
      TRY(rz_mod_exp(&t, &base, &expo, p));

      // l_j = log_{alpha1} t in [0, q)
      TRY(dlp_bsgs_order(&lj, &alpha1, &t, q, p));

      // term = l_j * q^j folds into x_i and into gamma.
      TRY(rz_mul(&term, &lj, &qpow));
      TRY(rz_add(&xi_acc, &xi_acc, &term));
      TRY(rz_mod_pos(&xi_acc, &xi_acc, &pe));
      TRY(rz_mod_exp(&powj, &alpha_mod, &term, p));
      TRY(rz_mul(&gamma, &gamma, &powj));
      TRY(rz_mod(&gamma, &gamma, p));

      TRY(rz_mul(&qpow, &qpow, q));
      TRY(rz_mul(&npow, &npow, q));
    }

    // Fold x_i = xi_acc (mod pe) into the running CRT pair (x_cur, M).
    TRY(rz_mod(&tmpM, &M, &pe));
    TRY(rz_mod_inverse(&Minv, &tmpM, &pe));
    TRY(rz_sub(&diff, &xi_acc, &x_cur));
    TRY(rz_mod_pos(&diff, &diff, &pe));
    TRY(rz_mul(&w, &diff, &Minv));
    TRY(rz_mod_pos(&w, &w, &pe));
    TRY(rz_mul(&tmp, &M, &w));
    TRY(rz_add(&x_cur, &x_cur, &tmp));
    TRY(rz_mul(&M, &M, &pe));
  }

  // M == n now; x_cur in [0, n). Verify before returning.
  TRY(rz_mod_pos(x, &x_cur, &n));
  TRY(rz_mod_exp(&chk, &alpha_mod, x, p));
  if (rz_cmp(&chk, &beta_mod) != 0) err = RABIN_ERR_INVALID_ARG;

cleanup:
  if (pp_ok) {
    for (u64 j = 0; j < kcap; j++) rz_clear(&pp[j].q);
    free(pp);
  }
  if (factors_ok) rvec_clear(&factors);
  rz_clear_multi(&alpha_mod, &beta_mod, &n, &x_cur, &M, &pe, &qpow, &npow,
                 &xi_acc, &alpha1, &gamma, &expo, &base, &t, &lj, &term, &powj,
                 &tmpM, &Minv, &diff, &w, &tmp, &chk, NULL);
  return err;
}