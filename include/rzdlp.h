#ifndef RZDLP_H
#define RZDLP_H

#include "rabin_errors.h"
#include "rz.h"

/**
 * @brief Discrete logarithm \f$x = \log_{\alpha} \beta \bmod p\f$ by
 * baby-step giant-step (BSGS).
 *
 * Let \f$n_l =\f$ p->size, measured in 64-bit limbs.
 *
 * Works in the cyclic group \f$\Z_p^*\f$ of order \f$n = p - 1\f$. With
 * \f$m = \lceil\sqrt{n}\rceil\f$ it builds the baby-step table
 * \f$(j, \alpha^j \bmod p)\f$ for \f$0 \le j < m\f$ (sorted by value),
 * then walks the giant steps \f$\gamma_i = \beta \cdot (\alpha^{-m})^i
 * \bmod p\f$ for \f$i = 0 \ldots m-1\f$, searching each \f$\gamma_i\f$ in
 * the table; a hit at index \f$j\f$ yields \f$x = im + j \bmod n\f$.
 * Expected time \f$O(\sqrt{n})\f$ group operations and \f$O(\sqrt{n})\f$
 * memory, so it is practical only for group orders up to a few tens of
 * bits; the table size is guarded against overflow.
 *
 * The result satisfies \f$\alpha^x \equiv \beta \pmod p\f$; for a
 * generator \f$\alpha\f$ it is the unique \f$x \in [0, n)\f$, otherwise
 * it is one representative of the solution class modulo
 * \f$\operatorname{ord}(\alpha)\f$.
 *
 * Complexity:
 *   - Time: \f$O(\sqrt{n} \cdot n_l^2)\f$ - \f$O(\sqrt{n})\f$ table
 *     builds and searches, each an \f$O(n_l^2)\f$ modular operation
 *   - Auxiliary memory: \f$O(\sqrt{n} \cdot n_l)\f$ limbs for the table
 *   - Output memory: \f$O(n_l)\f$ limbs
 *
 * @param[out] x     Receives the discrete logarithm in \f$[0, n)\f$.
 * @param[in]  alpha Base; must lie in \f$\Z_p^*\f$ (order \f$n = p-1\f$
 *                   for a unique answer).
 * @param[in]  beta  Target; must lie in \f$\langle \alpha \rangle\f$.
 * @param[in]  p     Odd prime modulus, \f$p \ge 3\f$.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$p\f$ even or \f$p < 3\f$, \f$\alpha \equiv
 * 0\f$, \f$\beta \notin \langle \alpha \rangle\f$, or the table size
 * \f$m \ge 2^{31}\f$ makes the computation infeasible), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 3.56.
 * @see rz_dlp_rho(), rz_dlp_pohlig_hellman()
 */
rabin_err_t rz_dlp_bsgs(rz_t* x, const rz_t* alpha, const rz_t* beta,
                        const rz_t* p);

/**
 * @brief Discrete logarithm \f$x = \log_{\alpha} \beta \bmod p\f$ by
 * Pollard's rho method.
 *
 * Let \f$n_l =\f$ p->size, measured in 64-bit limbs.
 *
 * Walks the pseudorandom sequence \f$x_{i+1} = f(x_i)\f$ in
 * \f$\Z_p^*\f$ while tracking the representation
 * \f$x_i = \alpha^{a_i} \beta^{b_i} \bmod p\f$ (mod \f$n = p - 1\f$):
 * the group element is split into three near-equal classes
 * \f$S_1, S_2, S_3\f$ by size, and
 *
 *   - \f$x_i \in S_1\f$: \f$x \leftarrow \beta x\f$,
 *     \f$(a, b) \leftarrow (a, b+1)\f$;
 *   - \f$x_i \in S_2\f$: \f$x \leftarrow x^2\f$,
 *     \f$(a, b) \leftarrow (2a, 2b)\f$;
 *   - \f$x_i \in S_3\f$: \f$x \leftarrow \alpha x\f$,
 *     \f$(a, b) \leftarrow (a+1, b)\f$,
 *
 * all modulo \f$n\f$. Floyd cycle detection compares the \f$i\f$-th and
 * \f$2i\f$-th positions; on a collision \f$x_i = x_{2i}\f$ the true
 * log \f$s\f$ satisfies \f$s r \equiv a_{2i} - a_i \pmod n\f$ with
 * \f$r = b_i - b_{2i}\f$. The handbook assumes prime group order, so
 * \f$r \ne 0\f$ implies invertible; here \f$n = p - 1\f$ is composite:
 * with \f$g = \gcd(r, n) > 1\f$ the congruence has solutions iff
 * \f$g \mid a_{2i} - a_i\f$, and then exactly \f$g\f$ of them, the
 * class \f$s_0 \pmod{n/g}\f$, which is enumerated (work bounded:
 * exhaustively for \f$n < 2^{16}\f$, at most 64 candidates otherwise,
 * each verified against \f$\beta\f$). Runs with
 * \f$r = 0\f$, \f$g \nmid a_{2i} - a_i\f$, \f$g > 64\f$, or a failed
 * verification restart from random \f$a_0, b_0 \in [1, n-1]\f$ with
 * \f$x_0 = \alpha^{a_0}\beta^{b_0} \bmod p\f$ (up to 8 restarts, each
 * capped at \f$8\lceil\sqrt{n}\rceil + 1000\f$ steps). Expected time
 * \f$O(\sqrt{n})\f$ with \f$O(1)\f$ memory; the group order must fit
 * in 64 bits (feasibility guard). The degenerate cases \f$p = 3\f$
 * (group order 2) and \f$\beta = \alpha\f$ (then \f$x = 1\f$) are
 * solved directly. For some \f$(\alpha, \beta)\f$ pairs every Floyd
 * collision carries \f$r = 0\f$ (vanishing cycle windings), which
 * restarts cannot fix; on exhaustion the search falls back to
 * baby-step giant-step, so a valid input only fails for group orders
 * \f$n \ge 2^{62}\f$ (the BSGS table limit) or \f$\beta \notin
 * \langle\alpha\rangle\f$.
 *
 * The result satisfies \f$\alpha^x \equiv \beta \pmod p\f$; for a
 * generator \f$\alpha\f$ it is the unique \f$x \in [0, n)\f$.
 *
 * Complexity:
 *   - Time: \f$O(\sqrt{n} \cdot n_l^2)\f$ expected - about
 *     \f$1.5\sqrt{n}\f$ steps until collision, each a few
 *     \f$O(n_l^2)\f$ modular operations
 *   - Auxiliary memory: \f$O(n_l)\f$ limbs (constant space)
 *   - Output memory: \f$O(n_l)\f$ limbs
 *
 * @param[out] x     Receives the discrete logarithm in \f$[0, n)\f$.
 * @param[in]  alpha Base; must lie in \f$\Z_p^*\f$ (order \f$n = p-1\f$
 *                   for a unique answer).
 * @param[in]  beta  Target; must lie in \f$\langle \alpha \rangle\f$.
 * @param[in]  p     Odd prime modulus, \f$p \ge 3\f$, \f$p - 1 < 2^{64}\f$.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$p\f$ even or \f$p < 3\f$, \f$n \ge 2^{64}\f$,
 * \f$\alpha \equiv 0\f$, trivial group with \f$\beta \ne 1\f$, or
 * \f$\beta \notin \langle\alpha\rangle\f$ — the rho walk itself falls
 * back to baby-step giant-step on exhaustion), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 3.60.
 * @see rz_dlp_bsgs(), rz_dlp_pohlig_hellman()
 */
rabin_err_t rz_dlp_rho(rz_t* x, const rz_t* alpha, const rz_t* beta,
                       const rz_t* p);

/**
 * @brief Discrete logarithm \f$x = \log_{\alpha} \beta \bmod p\f$ by the
 * Pohlig–Hellman reduction.
 *
 * Let \f$n_l =\f$ p->size, measured in 64-bit limbs.
 *
 * Works in \f$\Z_p^*\f$ of order \f$n = p - 1\f$. Factors \f$n =
 * \prod_i q_i^{e_i}\f$ with rz_factorize(), then for each prime power
 * computes \f$x \bmod q_i^{e_i}\f$ digit by digit: with
 * \f$\alpha_1 = \alpha^{n/q_i}\f$ (order \f$q_i\f$) and the partial
 * reconstruction \f$\gamma_j = \alpha^{\sum_{k<j} l_k q_i^k}\f$, the
 * \f$j\f$-th digit is
 *
 * \f$l_j = \log_{\alpha_1}\left((\beta\,\gamma_j^{-1})^{n/q_i^{j+1}}
 * \bmod p\right) \in [0, q_i)\f$,
 *
 * each a baby-step giant-step call in a group of order \f$q_i\f$. The
 * digits use the ORIGINAL \f$\beta\f$ at every \f$j\f$ (the standard
 * formulation of Algorithm 3.63). The residues \f$x \bmod q_i^{e_i}\f$
 * are combined by iterated CRT (rz_gcd_extended() inverses) to
 * \f$x \bmod n\f$. The final result is verified against \f$\beta\f$, so
 * inconsistent inputs are reported rather than returning a wrong
 * answer.
 *
 * Efficient exactly when \f$n = p-1\f$ is smooth: the cost is dominated
 * by the largest prime factor \f$q_{\max}\f$ via its \f$O(\sqrt{q_{\max}})
 * \f$ BSGS table.
 *
 * Complexity:
 *   - Time: factorization of \f$n\f$ plus
 *     \f$O(\sqrt{q_{\max}} \cdot n_l^2)\f$ for the largest prime-power
 *     subgroup
 *   - Auxiliary memory: \f$O(\sqrt{q_{\max}} \cdot n_l)\f$ limbs for the
 *     largest BSGS table
 *   - Output memory: \f$O(n_l)\f$ limbs
 *
 * @param[out] x     Receives the discrete logarithm in \f$[0, n)\f$.
 * @param[in]  alpha Base; a generator of \f$\Z_p^*\f$ (order \f$n = p-1\f$)
 *                   for a unique answer.
 * @param[in]  beta  Target; must lie in \f$\langle \alpha \rangle\f$.
 * @param[in]  p     Odd prime modulus, \f$p \ge 3\f$.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (\f$p\f$ even or \f$p < 3\f$, \f$\alpha \equiv
 * 0\f$, \f$\beta \notin \langle \alpha \rangle\f$, a non-generator
 * \f$\alpha\f$ making the reduction inconsistent, or an infeasible
 * subgroup size), or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 3.63.
 * @see rz_dlp_bsgs(), rz_dlp_rho(), rz_factorize()
 */
rabin_err_t rz_dlp_pohlig_hellman(rz_t* x, const rz_t* alpha, const rz_t* beta,
                                  const rz_t* p);

#endif /* RZDLP_H */