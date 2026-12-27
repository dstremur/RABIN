/**
 * @file rzexp.h
 * @brief Exponentiation variants: recoding, window methods, addition
 * chains, and fixed-base methods.
 *
 * Alternative square-and-multiply strategies for \f$a^e \bmod m\f$ from
 * the Handbook of Applied Cryptography, Chapter 14. The window methods
 * operate in the Montgomery domain (rz_mont_in()/rz_mont_out() at the
 * boundary); the recoding and
 * fixed-base methods work directly modulo m.
 */

#ifndef RZEXP_H
#define RZEXP_H

#include "rabin_errors.h"
#include "rpol.h"
#include "rz.h"

// ---------------------------------------------------------------------------
// Exponent recoding (Handbook 14.7)
// ---------------------------------------------------------------------------

/**
 * @brief Recode a non-negative exponent into non-adjacent form (NAF).
 *
 * Let \f$e = (e_t e_{t-1} \cdots e_0)_2\f$ with \f$t\f$ the bit length of
 * \f$e\f$. The NAF digits \f$d_i \in \{-1, 0, 1\}\f$ satisfy
 * \f$e = \sum_{i=0}^{t} d_i 2^i\f$, contain no two adjacent nonzero
 * digits, and have the fewest nonzero digits of any signed-digit
 * representation. Digits are stored as the polynomial
 * \f$d(x) = \sum d_i x^i\f$ (evaluate at \f$x = 2\f$).
 *
 * Complexity:
 *   - Time: \f$O(t)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(t)\f$ coefficients
 *
 * @param[out] d Polynomial receiving the NAF digits (set, any prior
 * contents replaced).
 * @param[in]  e Exponent (must be non-negative).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$e\f$ negative), or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2],
 * Algorithm 14.121.
 *
 * @see rz_recode_sr(), rz_mod_exp_recode()
 */
rabin_err_t rz_recode_naf(rpol_t* d, const rz_t* e);

/**
 * @brief Recode a non-negative exponent into a \f$SR(k)\f$
 * (k-ary string-replacement) representation.
 *
 * Let \f$e = (e_{t-1} \cdots e_0)_2\f$ with \f$t\f$ the bit length of
 * \f$e\f$. The digits \f$f_i\f$ satisfy \f$e = \sum_{i=0}^{t-1} f_i 2^i\f$
 * with \f$f_i \in \{0\} \cup \{2^j - 1 : 1 \le j \le k\}\f$: every
 * maximal run of 1-bits is cut from the top into chunks of \f$k\f$ bits
 * (each becoming the digit \f$2^k - 1\f$ at the chunk's low position),
 * and a leftover run of \f$r < k\f$ bits becomes \f$2^r - 1\f$ at the
 * run's low position. This is value-preserving and equivalent to the
 * handbook's loop "for i from k down to 2, replace each string of i
 * ones"; the representation is generally not unique (the binary
 * representation is \f$SR(1)\f$). Digits are stored as a polynomial
 * (evaluate at \f$x = 2\f$).
 *
 * Complexity:
 *   - Time: \f$O(t)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(t)\f$ coefficients
 *
 * @param[out] f Polynomial receiving the SR(k) digits (set, any prior
 * contents replaced).
 * @param[in]  e Exponent (must be non-negative).
 * @param[in]  k Window width; \f$1 \le k \le 63\f$ (\f$k = 1\f$ gives the
 * plain binary digits).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$e\f$ negative or \f$k \notin [1, 63]\f$), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2],
 * Algorithm 14.128 (Gollmann, Han, Mitchell).
 *
 * @see rz_recode_naf(), rz_mod_exp_recode()
 */
rabin_err_t rz_recode_sr(rpol_t* f, const rz_t* e, u64 k);

/**
 * @brief Compute \f$a^e \bmod m\f$ from a signed-digit representation of
 * \f$e\f$ (left-to-right consumer).
 *
 * Evaluates \f$e = \sum_i d_i 2^i\f$ from the digit polynomial and
 * computes \f$a^e \bmod m\f$ by the generic left-to-right scheme
 * \f$A \leftarrow A^2\f$, \f$A \leftarrow A \cdot a^{|d_i|}\f$ per digit
 * position (MSB to LSB), using modular inverses of \f$a\f$ for negative
 * digits. The power \f$a^{|d|}\f$ is computed once per distinct digit
 * value. Any digit sequence whose weighted sum equals \f$e\f$ is
 * accepted — feed it rz_recode_naf() or rz_recode_sr() output, or a
 * hand-built representation.
 *
 * Complexity:
 *   - Time: \f$O(t)\f$ modular squarings/multiplications plus one
 *     exponentiation per distinct digit value
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(t)\f$ limbs for the digit-power table
 *
 * @param[out] r Result \f$a^e \bmod m\f$.
 * @param[in]  a Base.
 * @param[in]  e_digits Signed-digit polynomial of the exponent (empty
 * polynomial means \f$e = 0\f$).
 * @param[in]  m Modulus.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (a negative digit with \f$\gcd(a, m) \ne 1\f$),
 * or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre Negative digits require \f$\gcd(a, m) = 1\f$ (NAF recoding);
 * non-negative digits (SR(k)) need no condition.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2],
 * Algorithm 14.130 (generic-digit variant; the handbook's
 * \f$g_{2^i-1}\f$ table is replaced by per-distinct-value powers).
 *
 * @see rz_recode_naf(), rz_recode_sr(), rz_mod_exp()
 */
rabin_err_t rz_mod_exp_recode(rz_t* r, const rz_t* a, const rpol_t* e_digits,
                              const rz_t* m);

// ---------------------------------------------------------------------------
// Window methods in the Montgomery domain (Handbook 14.6.1)
// ---------------------------------------------------------------------------

/**
 * @brief Sliding-window exponentiation (window size k, Montgomery
 * domain).
 *
 * Computes \f$\bar{R} = \bar{a}^{\,e}\f$ where \f$\bar{a}\f$ is the
 * Montgomery representative of the base. Precomputes the odd powers
 * \f$g_1 = \bar{a}\f$, \f$g_{2i+1} = g_{2i-1} \cdot \bar{a}^2\f$ for
 * \f$i = 1 \ldots 2^{k-1}-1\f$, then walks the exponent: zero bits are
 * squared through; at a 1-bit \f$i\f$ the longest window
 * \f$e_i \ldots e_l\f$ of length at most \f$k\f$ with \f$e_l = 1\f$ is
 * consumed in one step \f$A \leftarrow A^{2^{i-l+1}} \cdot g_u\f$.
 * Equivalent to rz_mont_exp() with \f$k = 4\f$ but general in k and
 * faithful to the handbook's window selection (Lam–Hui scanning).
 *
 * The table holds \f$2^{\min(k, \text{bitlen}(e))}\f$ entries
 * (\f$\le 2^{16}\f$ Montgomery representatives).
 *
 * Complexity:
 *   - Time: \f$O(2^k)\f$ precomputation multiplications plus bitlen(e)
 *     squarings and one multiplication per nonzero window
 *   - Auxiliary memory: \f$O(2^{\min(k,\,\text{bitlen}(e))})\f$ table
 *   - Output memory: \f$O(1)\f$
 *
 * @param[out] r_bar Result in the Montgomery domain.
 * @param[in]  a_bar Base in the Montgomery domain.
 * @param[in]  e Exponent (must be non-negative).
 * @param[in]  ctx Montgomery context for the (odd, > 1) modulus.
 * @param[in]  k Window size; \f$1 \le k \le 16\f$ (\f$k = 1\f$ is the
 * plain binary method).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$e\f$ negative or \f$k \notin [1, 16]\f$), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre \f$\bar{a}\f$ and the output live in the Montgomery domain of
 * ctx (rz_mont_in()/rz_mont_out() at the boundary); ctx->n odd and > 1.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2],
 * Algorithm 14.85.
 *
 * @see rz_mod_exp_kary_mod(), rz_mont_exp(), rz_mod_exp()
 */
rabin_err_t rz_mod_exp_window(rz_t* r_bar, const rz_t* a_bar, const rz_t* e,
                              rz_mont_ctx* ctx, u64 k);

/**
 * @brief Modified left-to-right \f$2^k\f$-ary exponentiation (Montgomery
 * domain).
 *
 * Computes \f$\bar{R} = \bar{a}^{\,e}\f$ where \f$\bar{a}\f$ is the
 * Montgomery representative of the base. The exponent is split into
 * \f$k\f$-bit chunks; writing chunk \f$u = 2^h u'\f$ with \f$u'\f$ odd
 * (\f$h = u = 0\f$ for a zero chunk), each chunk is consumed as
 * \f$A \leftarrow (A^{2^{k-h}} \cdot g_{u'})^{2^h}\f$. Only the odd
 * powers \f$g_1, g_3, \ldots, g_{2^k-1}\f$ (plus \f$g_0 = 1\f$ and
 * \f$g_2 = \bar{a}^2\f$) are precomputed — half the table of the plain
 * k-ary method.
 *
 * The table holds \f$2^k \le 2^{16}\f$ entries.
 *
 * Complexity:
 *   - Time: \f$O(2^k)\f$ precomputation multiplications plus bitlen(e)
 *     squarings and one multiplication per nonzero chunk
 *   - Auxiliary memory: \f$O(2^k)\f$ table
 *   - Output memory: \f$O(1)\f$
 *
 * @param[out] r_bar Result in the Montgomery domain.
 * @param[in]  a_bar Base in the Montgomery domain.
 * @param[in]  e Exponent (must be non-negative).
 * @param[in]  ctx Montgomery context for the (odd, > 1) modulus.
 * @param[in]  k Chunk width; \f$1 \le k \le 16\f$ (\f$k = 1\f$ is the
 * plain binary method).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$e\f$ negative or \f$k \notin [1, 16]\f$), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre \f$\bar{a}\f$ and the output live in the Montgomery domain of
 * ctx (rz_mont_in()/rz_mont_out() at the boundary); ctx->n odd and > 1.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2],
 * Algorithm 14.83.
 *
 * @see rz_mod_exp_window(), rz_mont_exp(), rz_mod_exp()
 */
rabin_err_t rz_mod_exp_kary_mod(rz_t* r_bar, const rz_t* a_bar, const rz_t* e,
                                rz_mont_ctx* ctx, u64 k);

// ---------------------------------------------------------------------------
// Addition-chain exponentiation (Handbook 14.6.2)
// ---------------------------------------------------------------------------

/**
 * One step of an addition chain: the chain value produced at this step
 * is the sum of the values at indices i1 and i2 (both strictly smaller
 * than the step index).
 */
typedef struct {
  u64 i1; /**< Index of the first summand (chain value index). */
  u64 i2; /**< Index of the second summand (chain value index). */
} rz_chain_step_t;

/**
 * @brief Exponentiate along an addition chain.
 *
 * Computes \f$a^{u_s} \bmod m\f$ where \f$u_0 = 1\f$ and
 * \f$u_i = u_{i_1} + u_{i_2}\f$ for the given chain steps
 * \f$w_i = (i_1, i_2)\f$: the chain values are never materialized, only
 * the group elements \f$v_0 = a \bmod m\f$,
 * \f$v_i = v_{i_1} \cdot v_{i_2} \bmod m\f$. Exactly \f$s\f$
 * multiplications are performed (Note 14.101).
 *
 * Complexity:
 *   - Time: \f$O(s)\f$ modular multiplications
 *   - Auxiliary memory: \f$O(s)\f$ limbs for the intermediate values
 *   - Output memory: \f$O(1)\f$
 *
 * @param[out] r Result \f$a^{u_s} \bmod m\f$.
 * @param[in]  a Base.
 * @param[in]  m Modulus.
 * @param[in]  steps Array of s chain steps (each referencing earlier
 * chain values).
 * @param[in]  s Number of steps (\f$s = 0\f$ yields \f$a \bmod m\f$).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (a step referencing its own index or a later
 * one), or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre The steps must form a valid addition chain for the intended
 * exponent (u_0 = 1, indices strictly increasing in value); the chain
 * itself is not verified beyond the index bound.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2],
 * Algorithm 14.98.
 *
 * @see rz_mod_exp()
 */
rabin_err_t rz_mod_exp_addchain(rz_t* r, const rz_t* a, const rz_t* m,
                                const rz_chain_step_t* steps, u64 s);

// ---------------------------------------------------------------------------
// Fixed-base exponentiation (Handbook 14.6.3)
// ---------------------------------------------------------------------------

/**
 * @brief Fixed-base windowing method for exponentiation.
 *
 * Given precomputed \f$g_i = g^{b_i}\f$ (table[0..t]) and digits
 * \f$0 \le e_i < h\f$ with \f$e = \sum_{i=0}^{t} e_i b_i\f$, computes
 * \f$g^e \bmod m\f$ via \f$g^e = \prod_{j=1}^{h-1}
 * (\prod_{e_i \ge j} g^{b_i})\f$: the running product B accumulates
 * \f$g^{b_i}\f$ for all digits \f$e_i = j\f$ as j descends from h−1 to
 * 1, and A picks up B once per j.
 *
 * Complexity:
 *   - Time: at most \f$t + h - 2\f$ modular multiplications
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[out] r Result \f$g^e \bmod m\f$.
 * @param[in]  table Precomputed powers \f$g^{b_i}\f$, table[0..t]
 * (each already reduced modulo m).
 * @param[in]  t Largest basis index (table has \f$t + 1\f$ entries).
 * @param[in]  e_digits Digits \f$e_0 \ldots e_t\f$ of the exponent.
 * @param[in]  h Digit bound: every \f$e_i < h\f$ (\f$h = 1\f$ forces
 * \f$e = 0\f$).
 * @param[in]  m Modulus.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$h = 0\f$ or a digit \f$e_i \ge h\f$), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre \f$e = \sum_i e_i b_i\f$ for the bases behind the table (the
 * caller's contract); table entries reduced modulo m.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2],
 * Algorithm 14.109 (Brickell et al., De Rooij).
 *
 * @see rz_mod_exp_fixedeuclid(), rz_mod_exp_fixedcomb()
 */
rabin_err_t rz_mod_exp_fixedwin(rz_t* r, const rz_t* table, u64 t,
                                const u64* e_digits, u64 h, const rz_t* m);

/**
 * @brief Fixed-base Euclidean method for exponentiation.
 *
 * Given precomputed \f$g_i = g^{b_i}\f$ (table[0..t]) and digits
 * \f$x_i = e_i\f$ with \f$e = \sum_{i=0}^{t} e_i b_i\f$, computes
 * \f$g^e \bmod m\f$ by a Euclidean-style reduction: with M the index of
 * the largest digit and N the index of the largest remaining digit,
 * repeatedly \f$g_N \leftarrow g_M^{\lfloor x_M/x_N \rfloor} \cdot g_N\f$
 * and \f$x_M \leftarrow x_M \bmod x_N\f$ until \f$x_N = 0\f$; the result
 * is \f$g_M^{x_M}\f$. The invariant \f$\prod_i g_i^{x_i} = g^e\f$ is
 * preserved by every step.
 *
 * Complexity:
 *   - Time: Euclidean-like in the digit sizes (usually q = 1 per step,
 *     Note 14.115)
 *   - Auxiliary memory: \f$O(t)\f$ limbs for the digit and power copies
 *   - Output memory: \f$O(1)\f$
 *
 * @param[out] r Result \f$g^e \bmod m\f$.
 * @param[in]  table Precomputed powers \f$g^{b_i}\f$, table[0..t]
 * (each already reduced modulo m).
 * @param[in]  t Largest basis index (table has \f$t + 1\f$ entries).
 * @param[in]  e_digits Digits \f$e_0 \ldots e_t\f$ of the exponent.
 * @param[in]  m Modulus.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre \f$e = \sum_i e_i b_i\f$ for the bases behind the table (the
 * caller's contract); table entries reduced modulo m.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2],
 * Algorithm 14.113 (De Rooij).
 *
 * @see rz_mod_exp_fixedwin(), rz_mod_exp_fixedcomb()
 */
rabin_err_t rz_mod_exp_fixedeuclid(rz_t* r, const rz_t* table, u64 t,
                                   const u64* e_digits, const rz_t* m);

/**
 * @brief Precomputation for the fixed-base comb method.
 *
 * Fills table with \f$G[j][i]\f$ for \f$0 \le j < v\f$,
 * \f$0 \le i < 2^h\f$ (row-major: table[\f$j \cdot 2^h + i\f$]), where
 * \f$a = \lceil (t+1)/h \rceil\f$, \f$b = \lceil a/v \rceil\f$,
 * \f$g_i = g^{2^{ia}}\f$ (mod m), and
 * \f$G[0][i] = \prod_{j: i_j = 1} g_j\f$ for the bits \f$i_j\f$ of i,
 * \f$G[j][i] = G[0][i]^{2^{jb}}\f$. As a natural extension of the
 * product formula, \f$G[j][0] = 1\f$ (the consumer may index a
 * zero-valued column).
 *
 * Complexity:
 *   - Time: \f$h \cdot a\f$ squarings for the \f$g_i\f$, plus
 *     \f$(2^h - 1)(1 + (v-1)b)\f$ multiplications/squarings for the
 *     table
 *   - Auxiliary memory: \f$O(h)\f$ limbs for the intermediate \f$g_i\f$
 *   - Output memory: \f$v \cdot 2^h\f$ limbs for the table
 *
 * @param[out] table Initialized storage of \f$v \cdot 2^h\f$ rz_t slots
 * (e.g. via rvec_init() on a vector of that size; entries are
 * overwritten).
 * @param[in]  t Exponent bound: \f$e \le 2^{t+1} - 1\f$ (the exponent
 * passed to rz_mod_exp_fixedcomb() must fit).
 * @param[in]  h Number of comb rows; \f$1 \le h \le 32\f$.
 * @param[in]  v Number of comb columns; \f$1 \le v \le a\f$.
 * @param[in]  g Fixed base.
 * @param[in]  m Modulus.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$h \notin [1, 32]\f$, \f$v \notin [1, a]\f$,
 * or \f$v \cdot 2^h\f$ overflowing), or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre table provides \f$v \cdot 2^h\f$ initialized rz_t slots.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2],
 * Algorithm 14.116.
 *
 * @see rz_mod_exp_fixedcomb()
 */
rabin_err_t rz_fixedcomb_precompute(rz_t* table, u64 t, u64 h, u64 v,
                                    const rz_t* g, const rz_t* m);

/**
 * @brief Fixed-base comb method for exponentiation.
 *
 * Computes \f$g^e \bmod m\f$ from a table precomputed by
 * rz_fixedcomb_precompute() with the same \f$t, h, v\f$. The exponent
 * bits are viewed as an \f$h \times a\f$ array (\f$a = \lceil (t+1)/h
 * \rceil\f$, \f$b = \lceil a/v \rceil\f$); for each column group
 * \f$k = b-1 \ldots 0\f$ and column \f$j = v-1 \ldots 0\f$, the column
 * index \f$I_{j,k} = \sum_{i=0}^{h-1} e_{ia + jb + k} 2^i\f$ selects
 * \f$G[j][I_{j,k}]\f$, which multiplies into the accumulator once per
 * column after a squaring.
 *
 * Complexity:
 *   - Time: at most \f$a + b - 2\f$ non-trivial multiplications
 *     (Note 14.119)
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[out] r Result \f$g^e \bmod m\f$.
 * @param[in]  table Table of \f$v \cdot 2^h\f$ entries produced by
 * rz_fixedcomb_precompute().
 * @param[in]  t Exponent bound used at precompute time.
 * @param[in]  h Number of comb rows.
 * @param[in]  v Number of comb columns.
 * @param[in]  e Exponent (\f$e \le 2^{t+1} - 1\f$).
 * @param[in]  m Modulus.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$e\f$ negative, \f$h \notin [1, 32]\f$,
 * \f$v \notin [1, a]\f$, or \f$\text{bitlen}(e) > t + 1\f$), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre table was produced by rz_fixedcomb_precompute() with this
 * \f$t, h, v\f$ and the same base/modulus.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2],
 * Algorithm 14.117.
 *
 * @see rz_fixedcomb_precompute(), rz_mod_exp_fixedwin()
 */
rabin_err_t rz_mod_exp_fixedcomb(rz_t* r, const rz_t* table, u64 t, u64 h,
                                 u64 v, const rz_t* e, const rz_t* m);

#endif /* RZEXP_H */