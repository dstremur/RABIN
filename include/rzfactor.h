#ifndef RZFACTOR_H
#define RZFACTOR_H

#include "rabin_errors.h"
#include "rvec.h"
#include "rz.h"

/**
 * @brief Trial-divide n against the prime table up to the bound g.
 *
 * Returns false if any prime \f$p \le g\f$ (up to 50000 table entries)
 * divides \f$n\f$, true if no such divisor was found.
 *
 * Complexity:
 *   - Time: \f$O(\min(50000, \pi(g)) \cdot n)\f$ - one \f$O(n)\f$ modular
 * reduction per prime
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] n Number to trial-divide.
 * @param[in] g Upper bound on the trial primes.
 *
 * @return true  If no prime \f$p \le g\f$ divides \f$n\f$.
 * @return false If a prime \f$p \le g\f$ divides \f$n\f$.
 */
bool rz_trialdiv(const rz_t* n, u64 g);

/**
 * @brief Trial-divide \f$n\f$ against the prime table up to the bound \f$g\f$,
 * storing the first divisor found in \f$f\f$.
 *
 * Returns false and sets \f$f\f$ to the smallest prime \f$p < g\f$ (up to 70000
 * table entries) that divides \f$n\f$. Returns true if no such divisor was
 * found (\f$f\f$ is left unchanged).
 *
 * Complexity:
 *   - Time: \f$O(\min(70000, \pi(g)) \cdot n)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$ limbs for f
 *
 * @param[out] f Result storing the first divisor found.
 * @param[in]  n Number to trial-divide.
 * @param[in]  g Upper bound on the trial primes.
 *
 * @return true  If no prime \f$p < g\f$ divides \f$n\f$ (\f$f\f$ left
 * unchanged).
 * @return false If a prime \f$p < g\f$ divides \f$n\f$ (\f$f\f$ set to it).
 */
bool rz_trialdiv_factor(rz_t* f, const rz_t* n, u64 g);

/**
 * @brief One attempt at Pollard's rho with Floyd's cycle detection.
 *
 * Let \f$n =\f$ n->size, measured in 64-bit limbs.
 *
 * Iterates \f$x \leftarrow x^2 + c\f$ (\f$\bmod n\f$) with two pointers (one
 * step and two steps per round) and computes \f$\gcd(|x - y|, n)\f$ each round.
 * A nontrivial \f$\gcd\f$ (\f$1 < d < n\f$) is a factor of \f$n\f$.
 *
 * Returns true and stores the factor in \f$f\f$ on success. Returns false if
 * the cycle closes without a factor (\f$d = n\f$) or after 1000000
 * iterations.
 *
 * Complexity:
 *   - Time: \f$O(n^{1/4} \cdot n^2)\f$ expected - about \f$n^{1/4}\f$
 * iterations, each costing a few n-limb multiplications and a \f$\gcd\f$
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries
 *   - Output memory: \f$O(n)\f$ limbs for f
 *
 * @param[out] f Result storing the factor found.
 * @param[in]  n Number to factor.
 *
 * @return true  On success (a nontrivial factor is stored in f).
 * @return false If the cycle closes without a factor or after 1000000
 *               iterations.
 *
 * @par Algorithm Reference:
 * J. M. Pollard [4], "A Monte Carlo method for factorization," BIT 15
 * (1975), 331–334.
 * @see rz_pollard_rho()
 */
bool rz_pollard_rho_inner(rz_t* f, const rz_t* n);

/**
 * @brief Pollard's rho factorization of \f$n\f$.
 *
 * Let \f$n =\f$ n->size, measured in 64-bit limbs.
 *
 * Tries rz_pollard_rho_inner() up to 64 times with fresh random
 * constants. Returns true and stores a nontrivial factor in \f$f\f$ on
 * success, false if all attempts failed.
 *
 * Complexity:
 *   - Time: \f$O(n^{1/4} \cdot n^2)\f$ expected per attempt, up to 64 attempts
 *   - Auxiliary memory: \f$O(n)\f$ limbs
 *   - Output memory: \f$O(n)\f$ limbs for f
 *
 * @param[out] f Result storing the factor found.
 * @param[in]  n Number to factor.
 *
 * @return true  On success (a nontrivial factor is stored in f).
 * @return false If all 64 attempts failed.
 *
 * @par Algorithm Reference:
 * J. M. Pollard [4], "A Monte Carlo method for factorization," BIT 15
 * (1975), 331–334.
 * @see rz_pollard_rho_inner(), rz_factorize()
 */
bool rz_pollard_rho(rz_t* f, const rz_t* n);

/**
 * @brief Prime factorization of \f$n\f$ with multiplicity, appended to the
 * vector \f$v\f$.
 *
 * Let \f$n =\f$ n->size, measured in 64-bit limbs.
 *
 * The product of the appended factors equals \f$n\f$; each prime appears
 * once per occurrence in the factorization (e.g. \f$12 \to [2, 2, 3]\f$,
 * \f$98 \to [2, 7, 7]\f$). Factors are appended in no particular order.
 *
 * Strategy, applied recursively:
 *
 *   1. stop at \f$1\f$ (the empty product),
 *   2. append \f$2\f$ or \f$3\f$ directly,
 *   3. append \f$n\f$ if BPSW says it is prime,
 *   4. peel off every factor of \f$2\f$, one entry per factor,
 *   5. trial division up to 50000 (peel off all powers of the factor),
 *   6. Pollard's rho (up to 16 attempts), then Pollard \f$p - 1\f$,
 *   7. verify the found factor \f$f\f$ with BPSW: if prime, peel off all
 *      powers of \f$f\f$ and recurse on the cofactor; otherwise recurse on
 *      both \f$f\f$ and the cofactor.
 *
 * \f$n\f$ is not modified.
 *
 * Complexity:
 *   - Time: subexponential in practice; dominated by the Pollard rho /
 *           \f$p - 1\f$ attempts on the hardest composite branch
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries
 *   - Output memory: \f$O(n)\f$ limbs for the factor list
 *
 * @param[out] v Vector receiving the factors.
 * @param[in]  n Number to factorize; must be positive.
 * @return RABIN_SUCCESS on success (including \f$n = 1\f$, which appends
 * nothing), RABIN_ERR_NULL_PTR for NULL pointers, RABIN_ERR_INVALID_ARG
 * for \f$n \le 0\f$ or when the factorization heuristics fail to split a
 * composite, or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * J. M. Pollard [4], "A Monte Carlo method for factorization," BIT 15
 * (1975), 331–334 (rho); Handbook of Applied Cryptography [2],
 * Algorithm 3.14 (p-1).
 * @see rz_pollard_rho(), rz_pollard_p_minus_one()
 */
rabin_err_t rz_factorize(rvec_t* v, const rz_t* n);

/**
 * @brief Find a non-trivial factor of a composite \f$n\f$ with the
 * quadratic sieve.
 *
 * Let \f$b = 2^{64}\f$ and \f$n =\f$ n->size in limbs. Following the
 * handbook's algorithm 3.21:
 *
 *   \f$m = \lfloor\sqrt{n}\rfloor\f$; the factor base is
 *   \f$S = \{2\} \cup \{p \le B : (n \mid p) = 1\}\f$ plus a sign column
 *   for \f$-1\f$ (the prime 2 is included for odd \f$n\f$: it divides
 *   \f$q(x)\f$ for half of all \f$x\f$, and \f$n \equiv 1 \pmod 2\f$ makes
 *   it a residue trivially); \f$q(x) = (x + m)^2 - n\f$ for
 *   \f$x = 0, \pm 1, \pm 2, \ldots\f$; smooth \f$q(x) = \prod p_j^{e_j}\f$
 *   yield relations with parity vectors \f$v_i = (e_{ij} \bmod 2)_j\f$
 *   stored as bitsets; a GF(2) dependency \f$\sum_{i \in T} v_i = 0\f$
 *   from forward-echelon elimination gives
 *   \f$x = \prod_{i \in T} (x_i + m) \bmod n\f$ and
 *   \f$y = \prod_j p_j^{(\sum_{i \in T} e_{ij})/2} \bmod n\f$; the
 *   factor is \f$d = \gcd(x - y, n)\f$ when \f$1 < d < n\f$.
 *
 * Engineering choices beyond the handbook text:
 *   - even \f$n > 3\f$ returns \f$f = 2\f$ immediately (trial-division
 *     pre-step; also covers \f$n = 2^k\f$);
 *   - each candidate is additionally gcd-tested against \f$n\f$ before
 *     the smoothness test, so a \f$q(x)\f$ sharing a factor with \f$n\f$
 *     yields it immediately instead of being discarded as non-smooth;
 *   - instead of the handbook's pair replacement on \f$x \equiv \pm y\f$,
 *     a slack of 64 extra relations per round guarantees a null space of
 *     at least 64 dependency vectors, which are tried in order; up to two
 *     collection rounds run before giving up;
 *   - the factor base bound \f$B\f$ is chosen from a bit-length heuristic
 *     table (capped at 25000), and total trial divisions are budgeted;
 *     exhausting the budget returns RABIN_ERR_INVALID_ARG rather than
 *     looping forever.
 *
 * Domain: \f$n\f$ must be a positive composite that is not a prime
 * power, per the handbook INPUT. \f$n \le 3\f$ and odd prime powers are
 * rejected with RABIN_ERR_INVALID_ARG; prime \f$n\f$ with
 * RABIN_ERR_PRIME.
 *
 * Practical bounds (measured): 2^79 ≈ 0.2 s, 2^87 ≈ 1.6 s, 2^95 ≈ 2.3 s;
 * at ~2^99 and beyond the trial-division budget is exhausted and
 * RABIN_ERR_INVALID_ARG is returned. The 2^128 planning target would
 * need a sieving relation collector (future work).
 *
 * Complexity:
 *   - Time: relation collection \f$O(\text{candidates} \cdot t \cdot
 * n_l)\f$ (dominant), GF(2) elimination \f$O(t \cdot R^2 / 64)\f$ word
 * operations, root assembly \f$O(|T| \cdot t \cdot n_l + |T| \log n \cdot
 * n_l^2)\f$, where \f$t = |S|\f$, \f$R \le t + 1 + 128\f$ relations,
 * \f$n_l =\f$ n->size
 *   - Auxiliary memory: \f$O(t \cdot R / 8)\f$ bytes for the bitset
 *     matrix (≈ 1.5 MB at the bound cap) plus \f$O(R)\f$ limbs
 *   - Output memory: \f$O(n_l)\f$ limbs for \f$f\f$
 *
 * @param[out] f Non-trivial factor \f$d\f$ with \f$1 < d < n\f$ and
 * \f$d \mid n\f$.
 * @param[in]  n Number to factor (positive composite, not a prime
 * power; even \f$n\f$ short-circuits to \f$f = 2\f$).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$n \le 3\f$, odd prime power, or the trial
 * -division budget exhausted before a dependency resolved),
 * RABIN_ERR_PRIME (\f$n\f$ prime), or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre \f$n\f$ is a positive composite that is not a prime power (or
 * even, in which case \f$f = 2\f$ is returned immediately).
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 3.21 (quadratic
 * sieve).
 *
 * @see rz_factorize(), rz_pollard_rho(), rz_isqrt()
 */
rabin_err_t rz_quadratic_sieve(rz_t* f, const rz_t* n);

/**
 * @brief One stage of Pollard's \f$p - 1\f$ method.
 *
 * Let \f$n =\f$ n->size, measured in 64-bit limbs.
 *
 * Repeatedly (up to `iterations` times) picks a random base \f$a\f$ in
 * \f$[2, n - 1]\f$ and computes \f$a^M \bmod n\f$ where \f$M\f$ is the product
 * of the highest prime powers \f$q^e \le B\f$ for all primes \f$q \le B\f$. If
 * \f$p - 1\f$ is
 * \f$B\f$-smooth for some prime factor \f$p\f$ of \f$n\f$, then \f$a^M = 1
 * \bmod p\f$, so
 * \f$\gcd(a^M - 1, n)\f$ reveals \f$p\f$.
 *
 * Returns true and stores the factor in \f$f\f$ on success, false otherwise.
 *
 * Complexity:
 *   - Time: \f$O(iterations \cdot \pi(B) \cdot n^2)\f$ - one modular
 * exponentiation per
 *           \f$prime \le B\f$ per iteration
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries
 *   - Output memory: \f$O(n)\f$ limbs for f
 *
 * @param[out]         f          Result storing the factor found.
 * @param[in]          n          Number to factor.
 * @param[in]          B          Smoothness bound.
 * @param[in]          iterations Number of random-base attempts.
 *
 * @return true  On success (a nontrivial factor is stored in f).
 * @return false If no factor was found.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 3.14 (Pollard's
 * p-1 method).
 * @see rz_pollard_p_minus_one()
 */
bool rz_pollard_p_minus_one_stage_1(rz_t* f, const rz_t* n, u64 B,
                                    u64 iterations);

/**
 * @brief Pollard's \f$p - 1\f$ factorization of \f$n\f$, with three escalating
 * stages.
 *
 * Let \f$n =\f$ n->size, measured in 64-bit limbs.
 *
 * Runs rz_pollard_p_minus_one_stage_1() with increasing smoothness
 * bounds and iteration counts:
 *
 *   1. \f$B = 10000\f$, 1000 rounds
 *   2. \f$B = 10000\f$, 100 rounds
 *   3. \f$B = 70000\f$, 100 rounds
 *
 * Returns true and stores a nontrivial factor in \f$f\f$ as soon as any
 * stage succeeds.
 *
 * Complexity:
 *   - Time: sum of the three stages, \f$O(\pi(B) \cdot n^2)\f$ per iteration
 *   - Auxiliary memory: \f$O(n)\f$ limbs
 *   - Output memory: \f$O(n)\f$ limbs for f
 *
 * @param[out] f Result storing the factor found.
 * @param[in]  n Number to factor.
 *
 * @return true  On success (a nontrivial factor is stored in f).
 * @return false If all stages failed.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 3.14 (Pollard's
 * p-1 method).
 * @see rz_pollard_p_minus_one_stage_1(), rz_factorize()
 */
bool rz_pollard_p_minus_one(rz_t* f, const rz_t* n);

#endif
