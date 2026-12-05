/*
 * u64_mont.c
 *
 * Single-limb (u64) Montgomery multiplication.
 *
 * This file implements the Montgomery context and operations for a
 * 64-bit prime modulus p with R = 2^64: context initialization, the
 * REDC reduction, multiplication, domain conversion, and inversion.
 *
 * A value a_hat in the Montgomery domain represents a = a_hat * R^{-1}
 * mod p.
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

#include "../../include/rzlimb.h"
#include "../../include/u64.h"

void u64_mont_init(u64_mont_ctx_t* ctx, u64 p)
{
  ctx->p = p;

  ctx->p_inv = mod_inverse_u64(p);

  // Calculate 2^128 mod p
  unsigned __int128 r2 = ((unsigned __int128)1 << 64) % p;
  r2 = (r2 * r2) % p;
  ctx->r2_mod_p = (u64)r2;
}

u64 u64_mont_redc(unsigned __int128 T, const u64_mont_ctx_t* ctx)
{
  u64 p = ctx->p;

  // m = T * p_inv mod 2^64 makes T + m*p an exact multiple of 2^64
  u64 m = (u64)T * ctx->p_inv;

  if (p < ((u64)1 << 63)) {
    // Fast path: for p < 2^63 the sum T + m*p stays below 2p * 2^64 <
    // 2^128, so the u128 add cannot wrap and the high word is exact.
    // (Identical to the historical implementation; keeps the NTT / RNS
    // butterflies, whose primes are all < 2^62, at zero overhead.)
    unsigned __int128 t_wide = (T + (unsigned __int128)m * p);
    u64 t = (u64)(t_wide >> 64);

    return (t >= p) ? (t - p) : t;
  }

  // General path for p >= 2^63: T + m*p can reach 2p * 2^64 > 2^128 and
  // wrap a plain u128 add (the old code silently truncated there, giving
  // wrong residues for ~25% of random inputs near 2^64). Split the sum
  // into 64-bit halves so the full 129-bit value is tracked. For
  // canonical inputs (T < p^2) the quotient hi < 2p, so one conditional
  // subtract canonicalizes.
  unsigned __int128 mp = (unsigned __int128)m * p;
  unsigned __int128 hi = (T >> 64) + (mp >> 64);
  unsigned __int128 lo =
      (T & 0xFFFFFFFFFFFFFFFFULL) + (mp & 0xFFFFFFFFFFFFFFFFULL);
  if (lo >> 64) hi++;

  return (hi >= (unsigned __int128)p) ? (u64)(hi - (unsigned __int128)p)
                                      : (u64)hi;
}

u64 u64_mont_mul(u64 a, u64 b, const u64_mont_ctx_t* ctx)
{
  unsigned __int128 R = (unsigned __int128)a * b;

  return u64_mont_redc(R, ctx);
}

u64 u64_mont_in(u64 a, const u64_mont_ctx_t* ctx)
{
  return u64_mont_mul(a, ctx->r2_mod_p, ctx);
}

u64 u64_mont_out(u64 a_hat, const u64_mont_ctx_t* ctx)
{
  return u64_mont_mul(a_hat, 1, ctx);
}

u64 u64_mont_inverse(u64 a_mont, const u64_mont_ctx_t* ctx)
{
  u64 a = u64_mont_out(a_mont, ctx);

  u64 inv = u64_mod_inverse_euclid(a, ctx->p);

  return u64_mont_in(inv, ctx);
}
