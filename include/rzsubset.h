#ifndef RZSUBSET_H
#define RZSUBSET_H

#include "rabin_errors.h"
#include "rq.h"
#include "rvec.h"
#include "rz.h"

/* rq.h includes rabin.h, so a TU that includes rq.h first reaches this
 * header before rq_t is typedef'd; a forward declaration (rq_t is only
 * used as a pointer here) breaks that cycle. C11 allows the redundant
 * typedef when rq.h completes the struct. */
typedef struct rq_t rq_t;

/**
 * @brief Solve the subset-sum problem by exhaustive enumeration (naive).
 *
 * Given a knapsack set \f$a = (a_0, \ldots, a_{n-1})\f$ of positive
 * integers and a target \f$s \ge 0\f$, determine whether some subcollection
 * sums to \f$s\f$ and, if so, return one: find \f$x_i \in \{0,1\}\f$ with
 * \f$\sum_i a_i x_i = s\f$ (Handbook Definition 3.90).
 *
 * Implements Algorithm 3.92: every \f$x \in \{0,1\}^n\f$ is visited exactly
 * once. The implementation walks the candidates in Gray-code order, flipping
 * one bit per step and updating the running sum with a single bignum
 * addition or subtraction, so the work is \f$O(2^n)\f$ sum steps rather
 * than \f$O(n\,2^n)\f$. The enumeration is exhaustive, so a returned
 * RABIN_ERR_INVALID_ARG proves that no solution exists.
 *
 * The solution is returned as a bitmask: bit \f$i\f$ of \f$x\f$ (bit 0 the
 * least significant) is set iff \f$x_i = 1\f$, i.e. iff \f$a_i\f$ belongs
 * to the subset; thus \f$\sum_i a_i \cdot \mathrm{bit}_i(x) = s\f$.
 *
 * Complexity:
 *   - Time: \f$O(2^n \cdot n_l)\f$ where \f$n_l\f$ is the size of the
 *     \f$a_i\f$ in limbs; practical only for \f$n \lesssim 25\f$
 *   - Auxiliary memory: \f$O(n_l)\f$ limbs
 *   - Output memory: \f$O(n_l)\f$ limbs
 *
 * @pre The knapsack entries must be positive (\f$a_i \ge 1\f$), \f$s \ge
 *      0\f$, and \f$x\f$ must be in the empty state (as produced by
 *      rz_init() or rz_clear()). Violations are reported as errors.
 * @param[out] x Receives the solution bitmask on success.
 * @param[in]  a Knapsack set; must be non-empty with positive entries.
 * @param[in]  s Target sum; \f$s = 0\f$ is solved by the empty subset.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (empty \f$a\f$, non-positive entry, negative
 * \f$s\f$, \f$n > 63\f$, or no solution exists), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 3.92 (naive subset sum);
 * Fact 3.93 (\f$O(2^n)\f$ steps).
 *
 * @see rz_subset_mitm(), rz_subset_lll()
 */
rabin_err_t rz_subset_naive(rz_t* x, const rvec_t* a, const rz_t* s);

/**
 * @brief Solve the subset-sum problem by meet-in-the-middle.
 *
 * Given a knapsack set \f$a = (a_0, \ldots, a_{n-1})\f$ of positive
 * integers and a target \f$s \ge 0\f$, find \f$x_i \in \{0,1\}\f$ with
 * \f$\sum_i a_i x_i = s\f$.
 *
 * Implements Algorithm 3.94: with \f$t = \lfloor n/2 \rfloor\f$ the
 * \f$2^t\f$ partial sums of the first half are enumerated, stored as
 * (sum, bitmask) pairs, and sorted by sum; then the \f$2^{n-t}\f$ partial
 * sums of the second half are enumerated and each target
 * \f$s - \sum_{i \ge t} a_i x_i\f$ is located in the sorted table by
 * binary search. The enumeration is exhaustive over both halves, so a
 * returned RABIN_ERR_INVALID_ARG proves that no solution exists.
 *
 * The solution is returned as a bitmask (bit \f$i\f$ set iff \f$a_i\f$ is
 * in the subset), as for rz_subset_naive().
 *
 * Complexity:
 *   - Time: \f$O(n \cdot 2^{n/2})\f$ comparisons and sum steps (Fact 3.95)
 *   - Auxiliary memory: \f$O(2^{n/2})\f$ table entries — practical only
 *     for \f$n \lesssim 48\f$; the half-masks are u64, so \f$n \le 64\f$
 *     is a hard limit
 *   - Output memory: \f$O(n_l)\f$ limbs
 *
 * @pre The knapsack entries must be positive (\f$a_i \ge 1\f$) and
 *      \f$s \ge 0\f$; violations are reported as errors. \f$x\f$ must be
 *      in the empty state (as produced by rz_init() or rz_clear()).
 * @param[out] x Receives the solution bitmask on success.
 * @param[in]  a Knapsack set; must be non-empty with positive entries and
 *               at most 64 elements.
 * @param[in]  s Target sum; \f$s = 0\f$ is solved by the empty subset.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (empty \f$a\f$, non-positive entry, negative
 * \f$s\f$, \f$n > 64\f$, or no solution exists), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 3.94 (meet-in-the-middle
 * subset sum, described by Odlyzko); Fact 3.95 (\f$O(n\,2^{n/2})\f$ steps).
 *
 * @see rz_subset_naive(), rz_subset_lll()
 */
rabin_err_t rz_subset_mitm(rz_t* x, const rvec_t* a, const rz_t* s);

/**
 * @brief Solve the subset-sum problem via LLL lattice reduction.
 *
 * Given a knapsack set \f$a = (a_0, \ldots, a_{n-1})\f$ of positive
 * integers and a target \f$s \ge 0\f$, find \f$x_i \in \{0,1\}\f$ with
 * \f$\sum_i a_i x_i = s\f$.
 *
 * Implements Algorithm 3.105. With \f$m = \lceil \sqrt{n}/2 \rceil\f$ the
 * (n+1)-dimensional lattice spanned by the rows \f$(e_i \mid m a_i)\f$
 * (\f$i = 0 \ldots n-1\f$) and \f$(1/2 \ldots 1/2 \mid m s)\f$
 * is built in integer-scaled form (all rows multiplied by 2, so the
 * entries are integers): columns \f$j < n\f$ carry \f$2\f$ at row
 * \f$j\f$ and \f$2 m a_j\f$ at row \f$n\f$; column \f$n\f$ carries
 * \f$1\f$ at rows \f$0 \ldots n-1\f$ and \f$2 m s\f$ at row \f$n\f$.
 * rmat_lll() with \f$\delta = 0.99\f$ reduces it, and each reduced column
 * \f$v\f$ with \f$v_n = 0\f$ and all other entries \f$\pm 1\f$ yields two
 * candidate solutions \f$x_i = (v_i + 1)/2\f$ and \f$x_i = (1 - v_i)/2\f$
 * (the two sign conventions of handbook step 4.1); a candidate is
 * returned only after exact verification \f$\sum_i a_i x_i = s\f$.
 *
 * The algorithm is not guaranteed to succeed: assuming the reduction
 * always yields the shortest nonzero vector, it succeeds with high
 * probability when the knapsack density \f$n / \max_i \lfloor\log_2 a_i
 * \rfloor\f$ is below 0.9408. A returned RABIN_ERR_INVALID_ARG means
 * either that no solution exists or that the reduction missed it. When
 * \f$\sum_i a_i = 2s\f$ the lattice is singular and rmat_lll() reports
 * RABIN_ERR_INVALID_ARG (propagated unchanged).
 *
 * The solution is returned as a bitmask (bit \f$i\f$ set iff \f$a_i\f$ is
 * in the subset), as for rz_subset_naive().
 *
 * Complexity:
 *   - Time: dominated by rmat_lll() on an \f$(n+1) \times (n+1)\f$ integer
 *     lattice with \f$O(\log(m \max_i a_i))\f$-bit entries
 *   - Auxiliary memory: \f$O(n^2)\f$ bignums for the lattice
 *   - Output memory: \f$O(n_l)\f$ limbs
 *
 * @pre The knapsack entries must be positive (\f$a_i \ge 1\f$) and
 *      \f$s \ge 0\f$; violations are reported as errors. \f$x\f$ must be
 *      in the empty state (as produced by rz_init() or rz_clear()).
 * @param[out] x Receives the solution bitmask on success.
 * @param[in]  a Knapsack set; must be non-empty with positive entries.
 * @param[in]  s Target sum; \f$s = 0\f$ is solved by the empty subset.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (invalid input, singular lattice, or no solution
 * found), or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 3.105 (subset sum via the
 * \f$L^3\f$-algorithm); density bound 0.9408 (Lagarias-Odlyzko).
 *
 * @see rz_subset_naive(), rz_subset_mitm(), rmat_lll()
 */
rabin_err_t rz_subset_lll(rz_t* x, const rvec_t* a, const rz_t* s);

/**
 * @brief Find a \f$\delta\f$-quality simultaneous Diophantine approximation.
 *
 * Given a vector \f$w = (q_0/q, \ldots, q_{n-1}/q)\f$ of rationals with
 * \f$0 \le q_i < q\f$ and a rational \f$\delta > 0\f$, find rationals
 * \f$p_i/p\f$ with \f$0 < p < q\f$ approximating \f$q_i/q\f$ such that
 * \f$|q_i/q - p_i/p| \le q^{-\delta}\f$ for all \f$i\f$
 * (Handbook Definition 3.106).
 *
 * Implements Algorithm 3.108. With \f$\delta = a/b\f$ (sign-normalized,
 * \f$b > 0\f$) the scaling is \f$\lambda = \lfloor q^{a/b} \rfloor\f$,
 * computed as the integer \f$b\f$-th root of \f$q^a\f$. The
 * (n+1)-dimensional lattice is generated by the rows
 * \f$(\lambda q\, e_i \mid 0)\f$ (\f$i = 0 \ldots n-1\f$) and
 * \f$(-\lambda q_0, \ldots, -\lambda q_{n-1} \mid 1)\f$; rmat_lll() with
 * \f$\delta = 0.99\f$ reduces it. For every reduced column \f$v\f$ with
 * \f$v_n \ne 0\f$ the
 * column is sign-normalized to \f$p = v_n > 0\f$ (which leaves every
 * \f$p_i/p\f$ invariant), \f$0 < p < q\f$ is enforced per Definition
 * 3.106, and
 * \f$p_i = \mathrm{round}\big((v_i/\lambda + p\,q_i)/q\big)\f$
 * is evaluated in exact integer arithmetic. A column is accepted when
 * the quality bound holds for all \f$i\f$, checked exactly as
 * \f$|q_i p - p_i q|^b \cdot q^a \le (q p)^b\f$
 * (the \f$b\f$-th power clears the root in \f$q^{-\delta}\f$).
 *
 * The handbook prints the step-3 filter as \f$v_n \ne q\f$; since
 * \f$p = v_n\f$ serves as a denominator, this is read as \f$v_n \ne 0\f$
 * here, and the Definition 3.106 requirement \f$0 < p < q\f$ is enforced
 * by skipping columns that violate it. The algorithm is heuristic: a
 * returned RABIN_ERR_INVALID_ARG means either that no \f$\delta\f$-quality
 * approximation exists or that the reduction missed one.
 *
 * The results are written only on success: \f$p\f$ receives the numerators
 * \f$(p_0, \ldots, p_{n-1})\f$ and \f$pden\f$ the common denominator
 * \f$p\f$.
 *
 * Complexity:
 *   - Time: \f$O(M(\mathrm{bitlen}(q)\cdot a))\f$ for \f$q^a\f$ plus
 *     Newton iterations for \f$\lambda\f$, then the rmat_lll() reduction
 *     and \f$O(n)\f$ exact quality checks
 *   - Auxiliary memory: \f$O(n^2)\f$ bignums for the lattice
 *   - Output memory: \f$O(n)\f$ bignums
 *
 * @pre \f$\delta\f$ must be a valid rational with \f$\delta > 0\f$ whose
 *      numerator and denominator fit in 64 bits; \f$q_i \in [0, q)\f$ and
 *      \f$q > 0\f$. \f$p\f$ may be in any valid rvec state (it is cleared
 *      and re-initialized); \f$pden\f$ must be in the empty state (as
 *      produced by rz_init() or rz_clear()).
 * @param[out] p    Receives the numerators \f$p_0, \ldots, p_{n-1}\f$.
 * @param[out] pden Receives the common denominator \f$p\f$ (\f$0 < p < q\f$).
 * @param[in]  q    Vector of numerators \f$q_0, \ldots, q_{n-1}\f$.
 * @param[in]  qden Common denominator \f$q\f$; must be positive.
 * @param[in]  delta Quality exponent \f$\delta\f$ as a rational; must be
 *                   positive.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (invalid input or no \f$\delta\f$-quality
 * approximation found), or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 3.108 (finding a
 * \f$\delta\f$-quality simultaneous Diophantine approximation, after
 * Shamir); Definition 3.106, Fact 3.107.
 *
 * @see rz_subset_lll(), rq_normalize()
 */
rabin_err_t rz_simul_dioph(rvec_t* p, rz_t* pden, const rvec_t* q,
                           const rz_t* qden, const rq_t* delta);

#endif /* RZSUBSET_H */