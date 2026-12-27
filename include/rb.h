#ifndef RB_H
#define RB_H

/**
 * @file rb.h
 * @brief Midpoint–radius ball arithmetic (`rb_t`) on top of `rz_t`.
 *
 * A ball represents the set of reals x with
 * \f$|x - m \cdot 2^e| \le r_m \cdot 2^{r_e}\f$, where the midpoint
 * mantissa \f$m\f$ is an arbitrary-precision integer (`rz_t`) and the
 * radius is a compact `uint64_t` mantissa with its own binary exponent,
 * always rounded up. All arithmetic is rigorous: the exact mathematical
 * value provably stays inside \f$[\text{mid} - \text{rad},\;
 * \text{mid} + \text{rad}]\f$ at every step (radius = propagated input
 * radii + one conservative truncation charge per operation). Because the
 * integer layer (`rz_t`) is exact, no hardware rounding modes are used
 * or needed; truncation charges are always exact powers of two.
 *
 * @warning This is not constant-time and not intended for cryptography.
 *
 * Conventions (matching the rest of RABIN):
 *   - Every function returns `rabin_err_t`; result arguments come first.
 *   - All operations allow aliasing (`r == a` or `r == b`).
 *   - `prec` (working precision in bits for the midpoint) is the last
 *     parameter on every lossy operation.
 *   - `rb_set`, `rb_set_rz`, `rb_set_i64/u64`, `rb_neg`, `rb_abs`,
 *     `rb_mul_2exp`, `rb_div_2exp` are exact (radius grows only through
 *     input radii). `rb_round()` is the only explicitly lossy primitive.
 *   - No function prints; `rb_print()`/`rb_to_string()` are the only
 *     output APIs.
 *
 * @see rb_round(), rb_add(), rb_mul(), rb_div(), rb_sqrt(), rb_exp(),
 * rb_ln(), rb_agm()
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "rabin_errors.h"
#include "rz.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Midpoint–radius ball over the reals.
 *
 * Invariant: the represented value set contains every real x with
 * \f$|x - m \cdot 2^e| \le r_m \cdot 2^{r_e}\f$. A zero radius
 * (\f$r_m = 0\f$) means the ball is exact.
 */
typedef struct {
  rz_t m;       ///< Midpoint mantissa (sign-magnitude), value = m * 2^e.
  int64_t e;    ///< Midpoint binary exponent.
  uint64_t rm;  ///< Radius mantissa, always rounded up; 0 means exact.
  int64_t re;   ///< Radius binary exponent.
} rb_t;

/**
 * @brief Tri-state comparison result for balls.
 *
 * `RB_CMP_EQUAL` is only returned for two exact balls holding the same
 * value. Overlapping balls with undetermined order yield
 * `RB_CMP_UNKNOWN` (a result, not an error).
 */
typedef enum {
  RB_CMP_LESS = -1,    ///< Every element of a is below every element of b.
  RB_CMP_GREATER = 1,  ///< Every element of a is above every element of b.
  RB_CMP_EQUAL = 0,    ///< Both balls exact and equal.
  RB_CMP_UNKNOWN = 2   ///< Order not determined (intervals overlap).
} rb_cmp_t;

/**
 * @brief Admissible range of midpoint and radius binary exponents.
 *
 * Exponent arithmetic outside \f$[\texttt{RB\_EXP\_MIN},
 * \texttt{RB\_EXP\_MAX}]\f$ reports `RABIN_ERR_OVERFLOW` rather than
 * wrapping or allocating astronomically large mantissas.
 */
#define RB_EXP_MIN (-(INT64_C(1) << 53))
#define RB_EXP_MAX (INT64_C(1) << 53)

/* --- lifecycle ---------------------------------------------------------- */

/**
 * @brief Initialize a ball to the exact zero (\f$0 \pm 0\f$).
 *
 * @param[out] r Ball to initialize.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_init_multi(), rb_clear()
 */
rabin_err_t rb_init(rb_t* r);

/**
 * @brief Initialize multiple balls to the exact zero.
 *
 * Takes a NULL-terminated list of `rb_t*` pointers; the list must end
 * with NULL.
 *
 * @param[out] r First ball; further balls follow as variadic arguments,
 *               terminated by NULL.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_init(), rb_clear_multi()
 */
rabin_err_t rb_init_multi(rb_t* r, ...);

/**
 * @brief Free the midpoint mantissa storage of a ball.
 *
 * The exponent and radius fields are plain integers and need no freeing;
 * the ball must not be used afterwards without re-initialization.
 *
 * @param[in,out] r Ball to free.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR.
 * @see rb_init(), rb_clear_multi()
 */
rabin_err_t rb_clear(rb_t* r);

/**
 * @brief Free multiple balls.
 *
 * Takes a NULL-terminated list of `rb_t*` pointers; the list must end
 * with NULL.
 *
 * @param[in,out] r First ball; further balls follow as variadic arguments,
 *                  terminated by NULL.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR.
 * @see rb_init_multi(), rb_clear()
 */
rabin_err_t rb_clear_multi(rb_t* r, ...);

/**
 * @brief Swap two balls by exchanging their fields.
 *
 * \f$O(1)\f$: only the struct fields are exchanged (`rz_swap()` on the
 * midpoint mantissa plus plain integer swaps). Swapping a ball with
 * itself is a no-op.
 *
 * @param[in,out] a First ball.
 * @param[in,out] b Second ball.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR.
 * @see rz_swap()
 */
rabin_err_t rb_swap(rb_t* a, rb_t* b);

/* --- construction and conversion (exact unless noted) ------------------- */

/**
 * @brief Copy a ball exactly (mantissa, both exponents and radius).
 *
 * @param[out]   r Result ball; aliasing @p a is allowed.
 * @param[in]    a Input ball.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_set_rz(), rb_round()
 */
rabin_err_t rb_set(rb_t* r, const rb_t* a);

/**
 * @brief Copy rounded to `prec` midpoint bits (the only explicitly lossy
 * primitive).
 *
 * Every discarded bit is charged into the radius (rounded up), so the
 * output interval contains the input interval.
 *
 * @param[out]   r    Result ball.
 * @param[in]    a    Input ball.
 * @param[in]    prec Target midpoint precision in bits (>= 1).
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG for prec == 0, or RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rb_round(rb_t* r, const rb_t* a, u64 prec);

/**
 * @brief Exact ball from an integer: midpoint \f$m\f$, radius 0.
 *
 * @param[out] r Result ball (exact).
 * @param[in]  m Integer to wrap.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_set_i64(), rb_set_u64()
 */
rabin_err_t rb_set_rz(rb_t* r, const rz_t* m);

/**
 * @brief Exact ball from a 64-bit signed integer.
 *
 * @param[out] r Result ball (exact).
 * @param[in]  v Value to wrap.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_set_rz(), rb_set_u64()
 */
rabin_err_t rb_set_i64(rb_t* r, i64 v);

/**
 * @brief Exact ball from a 64-bit unsigned integer.
 *
 * @param[out] r Result ball (exact).
 * @param[in]  v Value to wrap.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_set_rz(), rb_set_i64()
 */
rabin_err_t rb_set_u64(rb_t* r, u64 v);

/**
 * @brief Parse a terminating decimal exactly (`-1.5`, `+3.14159e-4`).
 *
 * The value is stored exactly with radius 0. Midpoints are dyadic, so a
 * decimal with fraction digits is accepted only when it is exactly a
 * dyadic rational (e.g. `0.5`, `1.25`, `255e-2`); other terminating
 * decimals such as `0.1` have no exact dyadic representation and fail
 * with RABIN_ERR_INVALID_ARG. Size limits (roughly 5e6 digits, decimal
 * scale within \f$10^{\pm 2^{20}}\f$) report RABIN_ERR_OVERFLOW.
 *
 * @param[out] r Result ball (exact, radius 0); left untouched on error.
 * @param[in]  s NUL-terminated decimal string.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (no digits, malformed exponent, trailing
 * garbage, or not exactly representable as a dyadic rational), or
 * RABIN_ERR_OVERFLOW (beyond the size limits above).
 * @see rb_set_interval() to enclose an arbitrary decimal by a ball.
 */
rabin_err_t rb_set_str(rb_t* r, const char* s);

/**
 * @brief Smallest ball (within 1 ulp at `prec`) covering the interval
 * \f$[\text{lo}, \text{hi}]\f$.
 *
 * Encloses the interval bounds as balls, computes their smallest common
 * covering ball at `prec` midpoint bits.
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  lo   Lower interval bound.
 * @param[in]  hi   Upper interval bound.
 * @param[in]  prec Target midpoint precision in bits (>= 1).
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG (prec == 0, or @p hi provably below
 *         @p lo), or RABIN_ERR_OUT_OF_MEMORY.
 * @pre lo, hi must intersect or be ordered lo <= hi as interval bounds;
 *      RABIN_ERR_INVALID_ARG when hi < lo is provable.
 * @see rb_set(), rb_contains()
 */
rabin_err_t rb_set_interval(rb_t* r, const rb_t* lo, const rb_t* hi, u64 prec);

/* --- arithmetic (prec = target midpoint bits) ---------------------------- */

/**
 * @brief Addition \f$a + b\f$.
 *
 * The midpoint sum is computed exactly on integers; the radius is
 * \f$\rho_a + \rho_b\f$ plus one sticky truncation charge when the
 * midpoint is rounded to `prec` bits. When one midpoint is negligible
 * relative to the other, its magnitude is folded into the radius
 * instead of being aligned into the mantissa sum (conservative).
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a    First addend.
 * @param[in]  b    Second addend.
 * @param[in]  prec Target midpoint precision in bits (>= 1). Uncapped,
 *                  but an alignment shift past 2^24 bits reports
 *                  `RABIN_ERR_OVERFLOW`.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG for prec == 0, RABIN_ERR_OVERFLOW, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_sub(), rb_round()
 */
rabin_err_t rb_add(rb_t* r, const rb_t* a, const rb_t* b, u64 prec);

/**
 * @brief Subtraction \f$a - b\f$ (same radius rule as rb_add()).
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a    Minuend.
 * @param[in]  b    Subtrahend.
 * @param[in]  prec Target midpoint precision in bits (>= 1).
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG for prec == 0, RABIN_ERR_OVERFLOW, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_add(), rb_round()
 */
rabin_err_t rb_sub(rb_t* r, const rb_t* a, const rb_t* b, u64 prec);

/**
 * @brief Multiplication \f$a \cdot b\f$.
 *
 * The midpoint product is exact; the radius bounds
 * \f$|\mu_a| \rho_b + |\mu_b| \rho_a + \rho_a \rho_b\f$ plus one
 * sticky truncation charge when rounded to `prec` bits.
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a    First factor.
 * @param[in]  b    Second factor.
 * @param[in]  prec Target midpoint precision in bits (>= 1).
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG for prec == 0, RABIN_ERR_OVERFLOW, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_sqr(), rb_round()
 */
rabin_err_t rb_mul(rb_t* r, const rb_t* a, const rb_t* b, u64 prec);

/**
 * @brief Square \f$a^2\f$ (via rb_mul()).
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a    Operand.
 * @param[in]  prec Target midpoint precision in bits (>= 1).
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG for prec == 0, RABIN_ERR_OVERFLOW, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_mul()
 */
rabin_err_t rb_sqr(rb_t* r, const rb_t* a, u64 prec);

/**
 * @brief Division.
 * @pre b must exclude zero (`rb_excludes_zero()`), otherwise
 *      RABIN_ERR_DIV_BY_ZERO is returned and r is poisoned to 0 ± 0.
 */
/**
 * @brief Division \f$a / b\f$.
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a    Dividend.
 * @param[in]  b    Divisor.
 * @param[in]  prec Target midpoint precision in bits (>= 1).
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG for prec == 0, RABIN_ERR_DIV_BY_ZERO when
 *         @p b cannot be proven to exclude zero, RABIN_ERR_OVERFLOW, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @pre b must exclude zero (`rb_excludes_zero()`), otherwise
 *      RABIN_ERR_DIV_BY_ZERO is returned and r is poisoned to 0 ± 0.
 * @see rb_inv(), rb_round()
 */
rabin_err_t rb_div(rb_t* r, const rb_t* a, const rb_t* b, u64 prec);

/**
 * @brief Reciprocal \f$1 / a\f$; same precondition as rb_div().
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a    Operand.
 * @param[in]  prec Target midpoint precision in bits (>= 1).
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG for prec == 0, RABIN_ERR_DIV_BY_ZERO when
 *         @p a cannot be proven to exclude zero, RABIN_ERR_OVERFLOW, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @pre a must exclude zero (`rb_excludes_zero()`), otherwise
 *      RABIN_ERR_DIV_BY_ZERO is returned and r is poisoned to 0 ± 0.
 * @see rb_div()
 */
rabin_err_t rb_inv(rb_t* r, const rb_t* a, u64 prec);

/**
 * @brief Square root of a provably nonnegative ball.
 *
 * Computes rigorous bounds \f$[\lfloor\sqrt{lo}\rfloor,
 * \lceil\sqrt{hi}\rceil]\f$ on scaled integer bounds and stores their
 * midpoint with a covering radius.
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a    Operand.
 * @param[in]  prec Target midpoint precision in bits (>= 1).
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG (prec == 0 or @p a not provably
 *         nonnegative), RABIN_ERR_OVERFLOW, or RABIN_ERR_OUT_OF_MEMORY.
 * @pre a must be nonnegative (`rb_is_nonneg()`), otherwise
 *      RABIN_ERR_INVALID_ARG is returned and r is poisoned to 0 ± 0.
 * @see rb_is_nonneg(), rb_round()
 */
rabin_err_t rb_sqrt(rb_t* r, const rb_t* a, u64 prec);

/**
 * @brief Integer power \f$a^k\f$ by repeated squaring.
 *
 * \f$k = 0\f$ yields the exact ball 1; \f$k = 1\f$ is a rounding of @p a
 * to `prec` bits. Intermediate working precision grows with
 * \f$\lfloor\log_2 k\rfloor\f$ guard bits to keep the result accurate at
 * `prec`.
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a    Base.
 * @param[in]  k    Exponent (any nonnegative `u64`).
 * @param[in]  prec Target midpoint precision in bits (>= 1).
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG for prec == 0, RABIN_ERR_OVERFLOW, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_mul(), rb_sqr()
 */
rabin_err_t rb_pow_u64(rb_t* r, const rb_t* a, u64 k, u64 prec);

/* --- exact operations ---------------------------------------------------- */

/**
 * @brief Negation \f$-a\f$ (exact: midpoint sign flips, radius unchanged).
 *
 * @param[out] r Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a Operand.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_abs()
 */
rabin_err_t rb_neg(rb_t* r, const rb_t* a);

/**
 * @brief Absolute value \f$\lvert a \rvert\f$ (exact: midpoint sign
 * cleared, radius unchanged).
 *
 * @param[out] r Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a Operand.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_neg()
 */
rabin_err_t rb_abs(rb_t* r, const rb_t* a);

/**
 * @brief Scale by \f$2^k\f$: both midpoint and radius exponents shift by
 * \f$+k\f$ (exact — no rounding, radius unchanged).
 *
 * @param[out] r Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a Operand.
 * @param[in]  k Shift amount; values above \f$\texttt{INT64\_MAX}\f$ or a
 *               shifted exponent leaving \f$[\texttt{RB\_EXP\_MIN},
 *               \texttt{RB\_EXP\_MAX}]\f$ report RABIN_ERR_OVERFLOW.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_OVERFLOW, or RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_div_2exp()
 */
rabin_err_t rb_mul_2exp(rb_t* r, const rb_t* a, u64 k);

/**
 * @brief Scale by \f$2^{-k}\f$ (exact inverse of rb_mul_2exp(): both
 * exponents shift by \f$-k\f$, radius unchanged).
 *
 * @param[out] r Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a Operand.
 * @param[in]  k Shift amount; same overflow rules as rb_mul_2exp().
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_OVERFLOW, or RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_mul_2exp()
 */
rabin_err_t rb_div_2exp(rb_t* r, const rb_t* a, u64 k);

/* --- relations and predicates -------------------------------------------- */

/* All predicates are conservative and NULL-safe: anything that cannot be
 * proven from the exact bound machinery (including NULL input) answers
 * false. */

/**
 * @brief True iff the radius is zero — the ball denotes a single exact
 * real value.
 *
 * @param[in] a Ball to test.
 * @return true iff \f$a\f$ is exact (\f$r_m = 0\f$), false otherwise
 * (including NULL).
 * @see rb_is_exact_zero(), rb_rel_accuracy_bits()
 */
bool rb_is_exact(const rb_t* a);

/**
 * @brief True iff the ball is the exact zero (\f$0 \pm 0\f$).
 *
 * @param[in] a Ball to test.
 * @return true iff \f$a\f$ is exact with zero midpoint, false otherwise
 * (including NULL).
 * @see rb_is_exact(), rb_contains_zero()
 */
bool rb_is_exact_zero(const rb_t* a);

/**
 * @brief True iff zero is not provably excluded — the interval
 * \f$[\text{mid} - \text{rad},\ \text{mid} + \text{rad}]\f$ may contain
 * 0 (its lower bound is not provably positive and its upper bound not
 * provably negative).
 *
 * @param[in] a Ball to test.
 * @return true iff zero may lie inside \f$a\f$, false if zero is proven
 * excluded or @p a is NULL.
 * @see rb_excludes_zero(), rb_is_pos()
 */
bool rb_contains_zero(const rb_t* a);

/**
 * @brief True iff zero is provably outside the ball (lower bound strictly
 * positive or upper bound strictly negative).
 *
 * @param[in] a Ball to test.
 * @return true iff \f$a\f$ provably excludes zero, false otherwise
 * (including NULL).
 * @see rb_contains_zero(), rb_div()
 */
bool rb_excludes_zero(const rb_t* a);

/**
 * @brief True iff every real in the ball is strictly positive (lower
 * bound provably \f$> 0\f$).
 *
 * @param[in] a Ball to test.
 * @return true iff \f$a\f$ is provably positive, false otherwise
 * (including NULL).
 * @see rb_is_nonneg(), rb_is_neg()
 */
bool rb_is_pos(const rb_t* a);

/**
 * @brief True iff every real in the ball is nonnegative (lower bound
 * provably \f$\ge 0\f$).
 *
 * @param[in] a Ball to test.
 * @return true iff \f$a\f$ is provably nonnegative, false otherwise
 * (including NULL).
 * @see rb_is_pos(), rb_sqrt()
 */
bool rb_is_nonneg(const rb_t* a);

/**
 * @brief True iff every real in the ball is strictly negative (upper
 * bound provably \f$< 0\f$).
 *
 * @param[in] a Ball to test.
 * @return true iff \f$a\f$ is provably negative, false otherwise
 * (including NULL).
 * @see rb_is_neg(), rb_is_nonpos()
 */
bool rb_is_neg(const rb_t* a);

/**
 * @brief True iff every real in the ball is nonpositive (upper bound
 * provably \f$\le 0\f$).
 *
 * @param[in] a Ball to test.
 * @return true iff \f$a\f$ is provably nonpositive, false otherwise
 * (including NULL).
 * @see rb_is_neg(), rb_is_nonneg()
 */
bool rb_is_nonpos(const rb_t* a);

/**
 * @brief True iff the ball \f$b\f$ is provably contained in \f$a\f$
 * (both endpoint comparisons decided in favor).
 *
 * Undecidable endpoint comparisons answer conservatively false.
 *
 * @param[in] a Outer ball.
 * @param[in] b Inner ball.
 * @return true iff \f$b \subseteq a\f$ is provable, false otherwise
 * (including NULL arguments).
 * @see rb_intersects(), rb_cmp()
 */
bool rb_contains(const rb_t* a, const rb_t* b);

/**
 * @brief True iff the two balls provably overlap (\f$a\f$'s lower bound
 * at or below \f$b\f$'s upper bound, and vice versa).
 *
 * Undecidable endpoint comparisons answer conservatively false.
 *
 * @param[in] a First ball.
 * @param[in] b Second ball.
 * @return true iff \f$a \cap b \ne \emptyset\f$ is provable, false
 * otherwise (including NULL arguments).
 * @see rb_contains(), rb_cmp()
 */
bool rb_intersects(const rb_t* a, const rb_t* b);

/**
 * @brief True iff both balls are exact and hold the same value.
 *
 * Overlapping non-exact balls with equal midpoints are NOT equal here;
 * use rb_cmp() (RB_CMP_UNKNOWN) or rb_contains() for those.
 *
 * @param[in] a First ball.
 * @param[in] b Second ball.
 * @return true iff \f$a = b\f$ exactly, false otherwise (including NULL
 * arguments or non-exact operands).
 * @see rb_is_exact(), rb_cmp()
 */
bool rb_equal(const rb_t* a, const rb_t* b);

/**
 * @brief Tri-state comparison of two balls.
 *
 * Compares endpoint bounds: @p a provably above @p b gives
 * RB_CMP_GREATER, provably below gives RB_CMP_LESS, both exact and equal
 * gives RB_CMP_EQUAL, and anything else (including overlapping balls)
 * gives RB_CMP_UNKNOWN — a result, not an error.
 *
 * @param[out] out Comparison verdict; set to RB_CMP_UNKNOWN before any
 *                 work, so it stays UNKNOWN on error.
 * @param[in]  a   First ball.
 * @param[in]  b   Second ball.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR, or
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @see rb_contains(), rb_equal()
 */
rabin_err_t rb_cmp(rb_cmp_t* out, const rb_t* a, const rb_t* b);

/* --- diagnostics and output ----------------------------------------------- */

/**
 * @brief Certified relative precision in bits, approximately
 *        \f$\text{bits}(|m|) - \lceil \log_2(\text{radius}) \rceil\f$;
 *        INT64_MAX for the exact zero ball.
 *
 * @param[in] a Ball to measure.
 * @return The certified relative precision in bits (0 for NULL input,
 * INT64_MAX for an exact ball, clamped at 0 when the radius dominates
 * the midpoint).
 * @see rb_is_exact(), rb_get_decimal()
 */
i64 rb_rel_accuracy_bits(const rb_t* a);

/**
 * @brief Exact debug rendering "m*2^e ± rm*2^re" into a caller buffer.
 *
 * Nothing is rounded: the decimal strings are the exact integers m and rm
 * with their binary exponents. `digits` is accepted for API symmetry but
 * ignored.
 *
 * @param[in]  a     Ball to render.
 * @param[in]  digits Unused width hint (kept for API symmetry).
 * @param[out] out   Output buffer (NUL-terminated on success).
 * @param[in]  cap   Size of `out` in bytes.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR, or
 *         RABIN_ERR_INVALID_ARG if `cap` is too small.
 * @see rb_get_decimal(), rb_print()
 */
rabin_err_t rb_to_string(const rb_t* a, u64 digits, char* out, size_t cap);

/**
 * @brief Human-readable decimal rendering with a certified error bound.
 *
 * Writes "[-]integer.frac +/- <1e-k" (or "... exact" for an exact ball),
 * where the rendered decimal is the midpoint rounded down (floored) to `d`
 * fractional digits and the true value provably lies within \f$10^{-k}\f$
 * of the rendered decimal (radius plus the discarded fraction of the
 * midpoint, so the bound holds for the strict "<" as printed).
 *
 * `d` is derived automatically from the ball's relative accuracy
 * (\f$\approx\f$ accuracy_bits \f$\cdot \log_{10} 2\f$, capped at 4096
 * digits); exact balls print their complete finite expansion. The error
 * bound is computed from the radius by exact integer arithmetic and stays
 * valid regardless of how `d` was chosen.
 *
 * @param[in]  a    Ball to render.
 * @param[out] out  Output buffer (NUL-terminated on success).
 * @param[in]  cap  Size of `out` in bytes.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG if `cap` is too small, or
 *         RABIN_ERR_OVERFLOW for magnitudes beyond the render caps.
 * @see rb_print(), rb_to_string(), rb_rel_accuracy_bits()
 */
rabin_err_t rb_get_decimal(const rb_t* a, char* out, size_t cap);

/**
 * @brief Print the decimal value with certified error bound to stdout
 *        (same rendering as rb_get_decimal()); falls back to the raw
 *        `m*2^e +/- rm*2^re` debug form when the magnitude exceeds the
 *        decimal render caps.
 *
 * @param[in] a Ball to print.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR, or
 *         RABIN_ERR_OUT_OF_MEMORY (buffer allocation failure).
 * @see rb_get_decimal(), rb_to_string()
 */
rabin_err_t rb_print(const rb_t* a);

/* --- constants and transcendentals ----------------------------------------
 * All certified: series/loops stop only when the rigorous remainder bound
 * is below the guard target; guard bits scale with prec internally. */

/**
 * @brief \f$\pi\f$ cached in the lazily-initialized global registry.
 *
 * Constants are computed on demand and cached; a request at or below the
 * cached precision is served from the cache, a higher one recomputes. Not
 * thread-safe; call rb_clear_constants() to free the registry (required
 * for leak-clean runs).
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  prec Midpoint precision in bits, 1 .. 2^40.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG (prec == 0 or above the cap),
 *         RABIN_ERR_OUT_OF_MEMORY, or RABIN_ERR_OVERFLOW.
 * @see rb_set_ln2(), rb_set_gamma(), rb_set_e(), rb_clear_constants()
 */
rabin_err_t rb_set_pi(rb_t* r, u64 prec);

/**
 * @brief \f$\ln 2\f$ cached in the global constant registry (same
 * caching and thread-safety rules as rb_set_pi()).
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  prec Midpoint precision in bits, 1 .. 2^40.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG (prec == 0 or above the cap),
 *         RABIN_ERR_OUT_OF_MEMORY, or RABIN_ERR_OVERFLOW.
 * @see rb_set_pi(), rb_ln(), rb_clear_constants()
 */
rabin_err_t rb_set_ln2(rb_t* r, u64 prec);

/**
 * @brief Euler's constant \f$\gamma\f$ cached in the global constant
 * registry (same caching rules as rb_set_pi()). The rigorous accuracy is
 * capped at about 230 bits (Euler-Maclaurin remainder); the returned
 * ball states the achieved accuracy.
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  prec Midpoint precision in bits, 1 .. 2^40 (effective cap
 *                  ~230 bits).
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG (prec == 0 or above the cap),
 *         RABIN_ERR_OUT_OF_MEMORY, or RABIN_ERR_OVERFLOW.
 * @see rb_set_pi(), rb_clear_constants()
 */
rabin_err_t rb_set_gamma(rb_t* r, u64 prec);

/**
 * @brief Euler's number \f$e\f$ cached in the global constant registry
 * (same caching and thread-safety rules as rb_set_pi()).
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  prec Midpoint precision in bits, 1 .. 2^40.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG (prec == 0 or above the cap),
 *         RABIN_ERR_OUT_OF_MEMORY, or RABIN_ERR_OVERFLOW.
 * @see rb_set_pi(), rb_exp(), rb_clear_constants()
 */
rabin_err_t rb_set_e(rb_t* r, u64 prec);

/**
 * @brief Free the lazily-initialized global constant registry.
 *
 * The registry is rebuilt on the next rb_set_pi() / rb_set_ln2() /
 * rb_set_gamma() / rb_set_e() call. Required for leak-clean runs.
 *
 * @return RABIN_SUCCESS always.
 * @see rb_set_pi(), rb_set_ln2(), rb_set_gamma(), rb_set_e()
 */
rabin_err_t rb_clear_constants(void);

/**
 * @brief Exponential \f$e^x\f$ of a ball.
 *
 * Argument reduction \f$x = k\ln 2 + y\f$ with \f$|y| < 1\f$, then a
 * Taylor series evaluated with ball semantics and a ratio-test tail
 * bound; \f$2^k\f$ is applied exactly.
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  x    Exponent ball. Its radius must be modest: after
 *                  reduction the ball \f$y\f$ must be provably inside
 *                  \f$(-1, 1)\f$, else RABIN_ERR_INVALID_ARG.
 * @param[in]  prec Working precision in bits, 1 .. 2^16 (the series is
 *                  superlinear; larger requests are rejected, not hung).
 * @return RABIN_SUCCESS on success; RABIN_ERR_NULL_PTR;
 *         RABIN_ERR_INVALID_ARG (prec == 0, prec over cap, or radius
 *         too large);
 *         RABIN_ERR_OVERFLOW (|mid(x)| beyond 2^24 scale, or internal
 *         series bound hit); RABIN_ERR_OUT_OF_MEMORY.
 * @par Algorithm Reference:
 * Standard binary reduction plus \f$e^y = \sum y^n/n!\f$ with tail
 * \f$\le |t_n|/n\f$.
 * @see rb_ln(), rb_set_ln2(), rb_round()
 */
rabin_err_t rb_exp(rb_t* r, const rb_t* x, u64 prec);

/**
 * @brief Natural logarithm \f$\ln x\f$ of a strictly positive ball.
 *
 * Splits \f$x = 2^k p\f$, \f$p \in [1,2)\f$, then
 * \f$\ln p = 2\,\mathrm{atanh}\,z\f$, \f$z = (p-1)/(p+1) \in
 * [0,\tfrac13)\f~, with a ratio-test tail bound; \f$k\ln 2\f$ is added
 * from the cached ln2 ball.
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a    Strictly positive ball (`rb_is_pos()`); the band must
 *                  be multiplicatively narrow (|z| < 3/4 after mapping),
 *                  else RABIN_ERR_INVALID_ARG.
 * @param[in]  prec Working precision in bits, 1 .. 2^16 (the series is
 *                  superlinear; larger requests are rejected, not hung).
 * @return RABIN_SUCCESS on success; RABIN_ERR_NULL_PTR;
 *         RABIN_ERR_INVALID_ARG (prec == 0, prec over cap, a not
 *         strictly positive, or band too wide);
 *         RABIN_ERR_OVERFLOW (exponent beyond 2^24 scale);
 *         RABIN_ERR_OUT_OF_MEMORY.
 * @par Algorithm Reference:
 * \f$\ln x = k\ln 2 + 2\,\mathrm{atanh}\,z\f$ series transform.
 * @see rb_exp(), rb_set_ln2(), rb_is_pos()
 */
rabin_err_t rb_ln(rb_t* r, const rb_t* a, u64 prec);

/**
 * @brief Arithmetic-geometric mean \f$M(a, b)\f$ of two strictly positive
 * balls.
 *
 * Runs the AGM iteration \f$a_{n+1} = (a_n + b_n)/2\f$,
 * \f$b_{n+1} = \sqrt{a_n b_n}\f$ with ball semantics until the enclosure
 * \f$[b_n, a_n]\f$ is tighter than `prec`; the certified enclosure of the
 * true AGM is returned.
 *
 * @param[out] r    Result ball; poisoned to 0 ± 0 on error.
 * @param[in]  a    First operand (strictly positive).
 * @param[in]  b    Second operand (strictly positive).
 * @param[in]  prec Target midpoint precision in bits (>= 1).
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR,
 *         RABIN_ERR_INVALID_ARG (prec == 0 or an operand not provably
 *         positive), RABIN_ERR_OVERFLOW, or RABIN_ERR_OUT_OF_MEMORY.
 * @pre rb_is_pos(a) && rb_is_pos(b); RABIN_ERR_INVALID_ARG otherwise.
 * @par Algorithm Reference:
 * Gauss's arithmetic-geometric mean iteration; the certified enclosure
 * of AGM(a,b) is the interval [b_n, a_n] returned here.
 * @see rb_sqrt(), rb_mul()
 */
rabin_err_t rb_agm(rb_t* r, const rb_t* a, const rb_t* b, u64 prec);

#ifdef __cplusplus
}
#endif

#endif /* RB_H */
