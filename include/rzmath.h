#ifndef RZMATH_H
#define RZMATH_H

#include "rabin_errors.h"
#include "rz.h"

/**
 * @brief Compute the Jacobi symbol \f$\left(\frac{a}{m}\right)\f$.
 *
 * Wrapper around rz_kronecker()
 *
 * Complexity:
 *   - Time: \f$O(\ln(n)^2)\f$
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] a Numerator of the Jacobi symbol.
 * @param[in] m Denominator (must be positive and odd).
 *
 * @return 1 If \f$a\f$ is a quadratic residue \f$\bmod m\f$, \f$-1\f$ if a
 * nonresidue, \f$0\f$ if \f$\gcd(a, m) > 1\f$ or \f$m\f$ is not positive and
 * odd.
 * @see rz_kronecker()
 */
i64 rz_jacobi(const rz_t* a, const rz_t* m);

/**
 * @brief Compute the Kronecker symbol \f$\left(\frac{a}{b}\right)\f$.
 *
 * Uses the standard algorithm based around quadratic reciprocity.
 *
 * Complexity:
 *   - Time: \f$O(\ln(n)^2)\f$
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] a Numerator of the Kronecker symbol.
 * @param[in] b Denominator.
 *
 * @return 1 If \f$a\f$ is a quadratic residue \f$\bmod b\f$, \f$-1\f$ if a
 * nonresidue, \f$0\f$ if \f$\gcd(a, b) > 1\f$ or \f$b\f$ is not positive and
 * odd.
 *
 * @par Algorithm Reference:
 * H. Cohen [1], "A Course in Computational Algebraic Number Theory,"
 * Springer-Verlag, Berlin, 1993, p. 29, Algorithm 1.4.10.
 * @see rz_jacobi()
 */
i64 rz_kronecker(const rz_t* a, const rz_t* b);

/**
 * @brief Tonelli-Shanks: square root of \f$n\f$ modulo the prime \f$p\f$.
 *
 * Let \f$n_l =\f$ p->size, measured in 64-bit limbs.
 *
 * Inputs:
 * \f$p\f$, a prime
 * \f$n\f$, an element of \f$Z / p Z\f$ such that solutions to the congruence
 * \f$r^2 = n\f$ exist; when this is so we say that \f$n\f$ is a quadratic
 * residue \f$\bmod p\f$.
 *
 * Computes \f$r\f$ with \f$r^2 = n\f$ (\f$\bmod p\f$) and stores it in \f$r\f$.
 * The algorithm factors \f$p - 1 = Q \cdot 2^S\f$ with \f$Q\f$ odd, finds a
 * quadratic nonresidue \f$z\f$, and iteratively refines the candidate root
 * \f$R\f$ until \f$t = n^Q \cdot c^2\f$ reaches \f$1\f$.
 *
 * If \f$n\f$ is zero, \f$r\f$ is set to \f$0\f$. If \f$n\f$ is not a quadratic
 * residue \f$\bmod p\f$ (Jacobi symbol \f$\neq 1\f$), the call fails and
 * \f$r\f$ is left unchanged.
 *
 * Complexity:
 *   - Time: \f$O(n_l^2 \cdot S^2)\f$ worst case - \f$O(S)\f$ iterations, each
 * with \f$O(S)\f$ modular squarings, plus \f$O(n_l^2)\f$ for the initial
 *           exponentiations and the nonresidue search
 *   - Auxiliary memory: \f$O(n_l)\f$ limbs for temporaries
 *   - Output memory: \f$O(n_l)\f$ limbs
 *
 * @param[out] r Result storing a square root of \f$n \bmod p\f$ (if it exists).
 * @param[in]  n Value whose square root is computed (a quadratic
 *               residue \f$\bmod p\f$).
 * @param[in]  p Prime modulus.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (if \f$n\f$ is not a quadratic residue \f$\bmod
 * p\f$), or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * A. Tonelli [5], "Bemerkung über die Auflösung quadratischer
 * Congruenzen," Nachrichten von der Königl. Gesellschaft der
 * Wissenschaften zu Göttingen (1891), 344–346; D. Shanks [6], "Five
 * number-theoretic algorithms," Proc. Second Manitoba Conference on
 * Numerical Mathematics (1973), 51–70; Handbook of Applied
 * Cryptography [2], Algorithm 3.34.
 * @see rz_mod_exp(), rz_jacobi()
 */
rabin_err_t rz_tonelli_shanks(rz_t* r, const rz_t* n, const rz_t* p);

/**
 * @brief  Computes the greatest common divisor (GCD) of two bignums.
 *
 * @details Uses the classic Euclidean algorithm,
 *          \f$\gcd(a, b) = \gcd(b, a \bmod b)\f$, iterating until the remainder
 *          is zero; the last non-zero value is the GCD. The loop rotates
 *          three internal buffers by pointer swap, so no temporary
 *          bignums are allocated per iteration.
 *
 *          Zero handling follows the standard conventions:
 *          - @p a is zero  -> result is @p b
 *          - @p b is zero  -> result is @p a
 *          - both zero     -> result is zero, i.e. \f$\gcd(0, 0) = 0\f$
 *
 *          The result is the principal (non-negative) GCD; the sign of the
 *          inputs is ignored, so `rz_gcd(d, &a, &b) == rz_gcd(d, &a, &nb)`.
 *
 * @param[out] d  Receives \f$\gcd(a, b)\f$. Must be initialized before the
 * call. May alias @p a or @p b — both operands are copied into temporaries
 * before any work is done — so `rz_gcd(&a, &a, &b)` is valid.
 * @param[in]  a  First operand. Not modified. Must not be @c NULL.
 * @param[in]  b  Second operand. Not modified. Must not be @c NULL.
 *
 * @pre @p d, @p a and @p b are initialized (e.g. via rz_init() /
 *      rz_init_multi()) and have valid size fields.
 *
 * @note rz_mod() is only called with a non-zero divisor, which is
 *       guaranteed by the `while (!rz_is_zero(v))` loop condition.
 *
 * Complexity:
 *   - Time: \f$O(\log \min(a, b))\f$ modulo operations; each modulo is
 *     \f$O(n \cdot m)\f$ word divisions for \f$n\f$- and \f$m\f$-word operands
 *   - Auxiliary memory: \f$O(\max(a, b))\f$ limbs in three rotating buffers
 *   - Output memory: \f$O(\max(a, b))\f$ limbs
 *
 * @warning <b>Not constant-time.</b> The number and shape of divisions
 *          depend on the operand values, which leaks information through
 *          execution time. Do not use on secret inputs (e.g. private keys
 *          in `invmod`/key-derivation paths) without a constant-time
 *          variant such as binary GCD.
 *
 * @par Example
 * @code
 * rz_t a, b, g;
 * rz_init_multi(&a, &b, &g, NULL);
 *
 * rz_init_val(&a, "1071");      // 1071 = 3 * 3 * 7 * 17
 * rz_init_val(&b, "462");       //  462 = 2 * 3 * 7 * 11
 * rz_gcd(&g, &a, &b);           // g == 21
 *
 * rz_gcd(&a, &a, &b);           // also fine: a == 21, b unchanged
 *
 * rz_clear_multi(&a, &b, &g, NULL);
 * @endcode
 *
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 * @see rz_mod(), rz_copy(), rz_is_zero()
 */
rabin_err_t rz_gcd(rz_t* d, const rz_t* a, const rz_t* b);

/**
 * @brief Greatest common divisor of two bignums via the binary (Stein)
 * algorithm.
 *
 * A single preliminary \f$\bmod\f$ step reduces the operands, after which
 * only subtraction, comparison and powers of two are used: the common
 * power \f$2^k\f$ is factored out first, then
 * \f$\gcd(a, b) = \gcd(\max, \min)\f$ is driven by
 * \f$a \leftarrow (a - b) / 2^v\f$ until the operands agree; the result
 * is rescaled by \f$2^k\f$. Avoids division but performs \f$O(n)\f$
 * subtract steps per bit, so it is slower than rz_gcd() on large inputs.
 *
 * Zero handling follows rz_gcd(); the result is non-negative and the
 * signs of the inputs are ignored.
 *
 * Complexity:
 *   - Time: \f$O(n^2)\f$ word operations for \f$n\f$-word operands
 *   - Auxiliary memory: \f$O(\max(a, b))\f$ limbs
 *   - Output memory: \f$O(\max(a, b))\f$ limbs
 *
 * @param[out] d Receives \f$\gcd(a, b) \ge 0\f$. May alias @p a or @p b.
 * @param[in]  a First operand.
 * @param[in]  b Second operand.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * H. Cohen [1], "A Course in Computational Algebraic Number Theory,"
 * Springer-Verlag, Berlin, 1993, p. 15 (Algorithm 1.3.4).
 * @see rz_gcd(), rz_gcd_lehmer()
 */
rabin_err_t rz_gcd_binary(rz_t* d, const rz_t* a, const rz_t* b);

/**
 * @brief Greatest common divisor of two bignums via Lehmer's GCD.
 *
 * Euclid's algorithm accelerated by multi-precision steps: while both
 * operands have the same limb length, their truncated top limbs drive a
 * \f$2 \times 2\f$ unimodular transformation \f$[[A, B], [C, D]]\f$
 * accumulated in i64; one combined step replaces many remainder steps.
 * When the limb views are too small, disagree on the quotient, or the
 * exact transformed pair fails the \f$0 \le b' < b \le a'\f$ sanity
 * check, the routine falls back to a plain rz_mod() step.
 *
 * Zero handling follows rz_gcd(); the result is non-negative.
 *
 * Complexity:
 *   - Time: \f$O(n^2)\f$ word operations for \f$n\f$-word operands
 *   - Auxiliary memory: \f$O(\max(a, b))\f$ limbs
 *   - Output memory: \f$O(\max(a, b))\f$ limbs
 *
 * @param[out] d Receives \f$\gcd(a, b) \ge 0\f$. May alias @p a or @p b.
 * @param[in]  a First operand.
 * @param[in]  b Second operand.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * D. H. Lehmer [8], "Euclid's algorithm for large numbers," American
 * Mathematical Monthly 45 (1938), 227–233.
 * D. E. Knuth [3], "The Art of Computer Programming, Vol. 2:
 * Seminumerical Algorithms," 3rd ed., Addison-Wesley, 1997,
 * Algorithm 4.5.2B.
 * @see rz_gcd(), rz_gcd_extended_lehmer()
 */
rabin_err_t rz_gcd_lehmer(rz_t* d, const rz_t* a, const rz_t* b);

/**
 * @brief Least common multiple of two bignums.
 *
 * Computes \f$l = |a \cdot b| / \gcd(a, b)\f$ via rz_gcd(); the result
 * is the principal (non-negative) LCM and is zero when either operand
 * is zero.
 *
 * Complexity:
 *   - Time: one gcd, one multiply and one division, see rz_gcd()
 *   - Auxiliary memory: \f$O(a + b)\f$ limbs
 *   - Output memory: \f$O(a + b)\f$ limbs
 *
 * @param[out] l Receives \f$\mathrm{lcm}(a, b) \ge 0\f$.
 * @param[in]  a First operand.
 * @param[in]  b Second operand.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 * @see rz_gcd(), rz_div()
 */
rabin_err_t rz_lcm(rz_t* l, const rz_t* a, const rz_t* b);
/**
 * @brief Extended Euclidean algorithm: Bézout coefficients of a and b.
 *
 * Computes integers \f$u\f$ and \f$v\f$ with \f$u \cdot a + v \cdot b =
 * d = \gcd(a, b)\f$, with \f$d \ge 0\f$ (GMP convention). \p d is
 * initialized from \f$a\f$ before the iteration, \f$v\f$ is derived as
 * \f$v = (d - u \cdot a) / b\f$, and neither operand is modified.
 *
 * @pre @p u, @p v, and @p d must not alias @p a or @p b: the cofactors
 * are mutated during the iteration while @p a and @p b are still read
 * (aliasing silently corrupts the Bézout coefficients).
 *
 * Complexity:
 *   - Time: \f$O(\log \min(a, b))\f$ modulo operations, see rz_gcd()
 *   - Auxiliary memory: \f$O(\max(a, b))\f$ limbs
 *   - Output memory: \f$O(\max(a, b))\f$ limbs per result
 *
 * @param[out] u Receives the Bézout coefficient of \f$a\f$.
 * @param[out] v Receives the Bézout coefficient of \f$b\f$.
 * @param[out] d Receives \f$\gcd(a, b)\f$ (\f$\ge 0\f$).
 * @param[in]  a First operand.
 * @param[in]  b Second operand.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 * @see rz_gcd()
 */
rabin_err_t rz_gcd_extended(rz_t* u, rz_t* v, rz_t* d, const rz_t* a,
                            const rz_t* b);

/**
 * @brief Extended Lehmer GCD: Bézout coefficients via multi-precision steps.
 *
 * Same Lehmer loop as rz_gcd_lehmer(), but the accumulated
 * \f$2 \times 2\f$ matrix is also applied to the Bézout cofactor pair,
 * so several Euclidean steps cost one pair of rz_mul_i64() calls.
 * Whenever the truncated-limb quotient test is not justified, the
 * routine takes a full rz_divmod() step and updates the cofactors from
 * the quotient instead.
 *
 * Computes \f$u \cdot a + v \cdot b = d = \gcd(a, b) \ge 0\f$ (GMP
 * convention); operand signs are honoured in \f$u\f$ and \f$v\f$.
 *
 * @pre @p u, @p v, and @p d must not alias @p a or @p b: the cofactors
 * are mutated during the iteration while @p a and @p b are still read
 * (aliasing silently corrupts the Bézout coefficients).
 *
 * Complexity:
 *   - Time: \f$O(\log \min(a, b))\f$ multi-precision steps, see rz_gcd()
 *   - Auxiliary memory: \f$O(\max(a, b))\f$ limbs
 *   - Output memory: \f$O(\max(a, b))\f$ limbs per result
 *
 * @param[out] u Receives the Bézout coefficient of \f$a\f$.
 * @param[out] v Receives the Bézout coefficient of \f$b\f$.
 * @param[out] d Receives \f$\gcd(a, b) \ge 0\f$.
 * @param[in]  a First operand.
 * @param[in]  b Second operand.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * D. E. Knuth [3], "The Art of Computer Programming, Vol. 2:
 * Seminumerical Algorithms," 3rd ed., Addison-Wesley, 1997,
 * Algorithm 4.5.2B.
 * @see rz_gcd_extended(), rz_gcd_lehmer(), rz_mod_inverse()
 */
rabin_err_t rz_gcd_extended_lehmer(rz_t* u, rz_t* v, rz_t* d, const rz_t* a,
                                   const rz_t* b);

/**
 * @brief Extended GCD via the binary (Stein + Bézout) algorithm.
 *
 * Algorithm 14.61: the common power of two is factored out first, then
 * the pair \f$(u, v)\f$ is driven by halving (with parity-corrected
 * coefficient updates \f$(A+y)/2, (B-x)/2\f$, exact whenever the update
 * branch is taken) and subtraction until \f$u = 0\f$; the Bézout
 * cofactors of the reduced pair are \f$(C, D)\f$ and
 * \f$\gcd = 2^k v\f$. Operates on magnitudes like rz_gcd_binary(); the
 * signs of the inputs are re-applied to the cofactors so that
 * \f$u \cdot a + v \cdot b = d \ge 0\f$ holds for the original signed
 * inputs (GMP convention).
 *
 * Zero handling follows rz_gcd_extended(): \f$\gcd(0, 0) = 0\f$ with
 * \f$(u, v) = (1, 0)\f$; \f$\gcd(a, 0) = |a|\f$ with
 * \f$(u, v) = (\operatorname{sgn} a, 0)\f$; symmetric for
 * \f$(0, b)\f$.
 *
 * Complexity:
 *   - Time: \f$O(n^2)\f$ word operations for \f$n\f$-word operands (same
 *     order as rz_gcd_binary(), plus the cofactor updates)
 *   - Auxiliary memory: \f$O(\max(a, b))\f$ limbs
 *   - Output memory: \f$O(\max(a, b))\f$ limbs per result
 *
 * @param[out] u Receives the Bézout coefficient of \f$a\f$.
 * @param[out] v Receives the Bézout coefficient of \f$b\f$.
 * @param[out] d Receives \f$\gcd(a, b) \ge 0\f$.
 * @param[in]  a First operand.
 * @param[in]  b Second operand.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre @p u, @p v, and @p d must not alias @p a or @p b (the outputs
 *      are written while @p a and @p b are still read).
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 14.61 (binary extended
 * GCD).
 * @see rz_gcd_extended(), rz_gcd_binary(), rz_gcd_extended_lehmer()
 */
rabin_err_t rz_gcd_extended_binary(rz_t* u, rz_t* v, rz_t* d, const rz_t* a,
                                   const rz_t* b);

/**
 * @brief Compute a solution to the Diophantine equation \f$x^2 + d \cdot y^2
 * = p\f$.
 *
 * Uses the algorithm of Cornacchia: finds \f$x_0 = \sqrt{-d} \bmod p\f$
 * (via rz_tonelli_shanks()), runs the Euclidean algorithm on
 * \f$(p, x_0)\f$ down to \f$\lfloor\sqrt{p}\rfloor\f$, and checks that
 * \f$d \mid (p - b^2)\f$ and that \f$(p - b^2)/d\f$ is a perfect square.
 *
 * Complexity:
 *   - Time: \f$O(\log(n)^2)\f$
 *   - Auxiliary memory: \f$O(n)\f$ limbs
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] x Receives the solution \f$x\f$.
 * @param[out] y Receives the solution \f$y\f$.
 * @param[in]  p Prime modulus.
 * @param[in]  d Coefficient \f$d\f$ with \f$0 < d < p\f$.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (if \f$d \notin (0, p)\f$, \f$-d\f$ is a quadratic
 * nonresidue \f$\bmod p\f$, or no solution exists), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * H. Cohen [1], "A Course in Computational Algebraic Number Theory,"
 * Springer-Verlag, Berlin, 1993, p. 34, Algorithm 1.3.5.
 * @see rz_tonelli_shanks()
 */
rabin_err_t rz_cornacchia(rz_t* x, rz_t* y, const rz_t* p, const rz_t* d);

/**
 * @brief Both square roots of \f$a\f$ modulo the prime \f$p\f$ via the
 * Lucas-sequence variant of Cipollas' algorithm.
 *
 * Let \f$n_l =\f$ p->size, measured in 64-bit limbs.
 *
 * Picks a random \f$b \in [1, p - 1]\f$ until the discriminant
 * \f$b^2 - 4a\f$ is a quadratic nonresidue modulo \f$p\f$ (Jacobi symbol
 * \f$-1\f$), which puts the roots of \f$x^2 - bx + a\f$ in the quadratic
 * extension \f$\GF{p^2}\f$. With \f$n = (p - 1)/2\f$ it then computes the
 * Lucas pair \f$(U_n, V_n)\f$ for \f$P = b\f$, \f$Q = a\f$ modulo \f$p\f$
 * via rz_lucas_mod(). Since \f$a^{(p-1)/2} \equiv 1\f$ (Euler's criterion
 * for a quadratic residue), the identity
 * \f$V_n^2 - (b^2 - 4a)\,U_n^2 = 4\,a^n \equiv 4\f$ together with the
 * nonresidue discriminant forces \f$r = -a \cdot U_n \bmod p\f$ to satisfy
 * \f$r^2 \equiv a \pmod p\f$; the conjugate root is \f$-r \bmod p\f$.
 * Which of the two roots is returned in @p r depends on the random \f$b\f$
 * drawn, so the result is not canonical.
 *
 * Complexity:
 *   - Time: expected 2 draws for the nonresidue search, each one
 *     \f$O(n_l^2)\f$ Jacobi symbol; the rz_lucas_mod() chain is
 *     \f$O(\log p)\f$ modular multiplications
 *   - Auxiliary memory: \f$O(n_l)\f$ limbs for temporaries
 *   - Output memory: \f$O(n_l)\f$ limbs per root
 *
 * @param[out] r     A square root of \f$a \bmod p\f$ in \f$[0, p)\f$.
 * @param[out] neg_r The conjugate root \f$-r \bmod p\f$ in \f$[0, p)\f$.
 * @param[in]  p     Odd prime modulus, \f$p \ge 5\f$.
 * @param[in]  a     Value whose square root is computed; must be a
 *                   quadratic residue in \f$[0, p)\f$.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$p\f$ even or \f$p < 5\f$, or the nonresidue
 * search exhausts its trial cap — a sign the inputs violate the
 * preconditions), or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre @p r and @p neg_r must not alias @p p or @p a (the roots are
 *      derived from intermediates while @p p and @p a are still read).
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 3.39 (Cipollas' algorithm for
 * square roots modulo a prime, Lucas-sequence form).
 * @see rz_jacobi(), rz_lucas_mod()
 */
rabin_err_t rz_sqrt_mod_p(rz_t* r, rz_t* neg_r, const rz_t* p, const rz_t* a);

/**
 * @brief Square roots of \f$a\f$ modulo the prime \f$p\f$ using the
 * fast case analysis for \f$p \equiv 3 \pmod 4\f$ and
 * \f$p \equiv 5 \pmod 8\f$.
 *
 * Let \f$n_l =\f$ p->size, measured in 64-bit limbs.
 *
 * Dispatches on \f$p \bmod 8\f$:
 *
 *   - \f$p \equiv 3 \pmod 4\f$: \f$r = a^{(p+1)/4} \bmod p\f$ (one
 *     modular exponentiation);
 *   - \f$p \equiv 5 \pmod 8\f$: \f$d = a^{(p-1)/4} \bmod p \in \{1,
 *     p-1\}\f$; if \f$d = 1\f$ then \f$r = a^{(p+3)/8} \bmod p\f$, else
 *     \f$r = (2a) \cdot (4a)^{(p-5)/8} \bmod p\f$;
 *   - otherwise (\f$p \equiv 1 \pmod 4\f$): falls back to
 *     rz_tonelli_shanks().
 *
 * The conjugate root \f$-r \bmod p\f$ is returned in @p neg_r; which of
 * the two roots lands in @p r depends on the algorithm path, so the
 * result is not canonical.
 *
 * Complexity:
 *   - Time: \f$O(n_l^2 \log p)\f$ for the modular exponentiations of the
 *     fast paths (the fallback costs what rz_tonelli_shanks() costs)
 *   - Auxiliary memory: \f$O(n_l)\f$ limbs for temporaries
 *   - Output memory: \f$O(n_l)\f$ limbs per root
 *
 * @param[out] r     A square root of \f$a \bmod p\f$ in \f$[0, p)\f$.
 * @param[out] neg_r The conjugate root \f$-r \bmod p\f$ in \f$[0, p)\f$.
 * @param[in]  p     Odd prime modulus, \f$p \ge 3\f$.
 * @param[in]  a     Value whose square root is computed; a quadratic
 *                   residue modulo \f$p\f$.
 * @return RABIN_SUCCESS on success (including \f$a = 0\f$, which yields
 * \f$r = \text{neg\_r} = 0\f$), or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$p\f$ even or \f$p < 3\f$, or \f$a\f$ is not
 * a quadratic residue — Jacobi symbol \f$\ne 1\f$), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre @p r and @p neg_r must not alias @p p or @p a.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithms 3.36 (\f$p \equiv 3 \pmod
 * 4\f$) and 3.37 (\f$p \equiv 5 \pmod 8\f$).
 * @see rz_tonelli_shanks(), rz_sqrt_mod_p(), rz_jacobi()
 */
rabin_err_t rz_sqrt_mod_p_fast(rz_t* r, rz_t* neg_r, const rz_t* p,
                               const rz_t* a);

/**
 * @brief The four square roots of \f$a\f$ modulo \f$n = p \cdot q\f$
 * given the prime factors \f$p\f$ and \f$q\f$.
 *
 * Let \f$n_l =\f$ n->size, measured in 64-bit limbs.
 *
 * Computes the two roots \f$(r, -r)\f$ of \f$a\f$ modulo \f$p\f$ and the
 * two roots \f$(s, -s)\f$ modulo \f$q\f$ (each via rz_sqrt_mod_p_fast()),
 * finds \f$c p + d q = 1\f$ with rz_gcd_extended(), and combines:
 * \f$x = (r\,d\,q + s\,c\,p) \bmod n\f$ solves \f$x \equiv r \pmod p\f$,
 * \f$x \equiv s \pmod q\f$, and \f$y = (r\,d\,q - s\,c\,p) \bmod n\f$
 * solves \f$y \equiv r \pmod p\f$, \f$y \equiv -s \pmod q\f$. The four
 * roots of \f$a\f$ modulo \f$n\f$ are \f$\pm x, \pm y\f$.
 *
 * Complexity:
 *   - Time: two rz_sqrt_mod_p_fast() calls plus one extended GCD and a
 *     constant number of \f$O(n_l^2)\f$ multiplications
 *   - Auxiliary memory: \f$O(n_l)\f$ limbs for temporaries
 *   - Output memory: \f$O(n_l)\f$ limbs per root
 *
 * @param[out] x Receives one pair of conjugate roots (\f$\pm x\f$).
 * @param[out] y Receives the other pair (\f$\pm y\f$).
 * @param[in]  a Value whose square root is computed; a quadratic residue
 *               modulo \f$n\f$.
 * @param[in]  n Modulus; must equal \f$p \cdot q\f$.
 * @param[in]  p First prime factor of \f$n\f$.
 * @param[in]  q Second prime factor of \f$n\f$ (coprime to \f$p\f$).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$n \ne p \cdot q\f$, \f$\gcd(p, q) \ne 1\f$,
 * or a nonresidue input reaching the root computations), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre @p x and @p y must not alias @p a, @p n, @p p, or @p q.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 3.44.
 * @see rz_sqrt_mod_p_fast(), rz_tonelli_shanks(), rz_gcd_extended()
 */
rabin_err_t rz_sqrt_mod_crt(rz_t* x, rz_t* y, const rz_t* a, const rz_t* n,
                            const rz_t* p, const rz_t* q);

#endif
