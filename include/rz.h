#ifndef RZ_H
#define RZ_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

#include "rabin_errors.h"

typedef uint64_t u64;
typedef int64_t i64;

typedef struct rz_t {
  uint64_t* limbs;  // 64-bit limbs (Base 2^64)
  size_t size;
  size_t capacity;
  bool is_neg;
} rz_t;

typedef struct {
  rz_t n;         /* modulus (odd, > 1)               */
  uint64_t n_inv; /* -n^{-1} mod 2^64                  */
  rz_t r_square;  /* R^2 mod N   (R = 2^{64 * n.limbs})*/
  rz_t one_mont;  /* R   mod N   (representation of 1) */
  rz_t tmp;       // scratchpad
  /*
   * Threading: the scratchpad tmp is mutable shared state, so one
   * rz_mont_ctx must not be used by two threads at once. Give each
   * thread its own context (rz_mont_ctx_init() per thread); the contexts
   * themselves are otherwise read-only after initialization.
   */
} rz_mont_ctx;

typedef struct {
  rz_t m;  /* modulus (m >= 2, exactly k = m.size limbs) */
  rz_t mu; /* mu = floor(b^(2k) / m), b = 2^64           */
  /*
   * Threading: the context is read-only after initialization, so one
   * rz_barrett_ctx_t may be shared by any number of threads (rz_barrett_redc()
   * uses only caller-local scratch).
   */
} rz_barrett_ctx_t;

extern rz_t RZ_ONE;
extern rz_t RZ_TWO;
extern rz_t RZ_ZERO;

#define RZ_MAX(a, b) ((a) > (b) ? (a) : (b))
#define RZ_MIN(a, b) ((a) < (b) ? (a) : (b))

// bigconst.c
/**
 * @brief Initialize the global constants RZ_ZERO, RZ_ONE, and RZ_TWO.
 *
 * Must be called once before any of the constants is used. Calling it
 * more than once without an intervening rz_clear_constants() leaks the
 * previously allocated limb storage.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$ limbs
 * @return RABIN_SUCCESS on success, or RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_init_constants();

/**
 * @brief Free the limb storage of the global constants.
 *
 * After this call the constants are uninitialized and must not be used
 * until rz_init_constants() is called again.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 * @return RABIN_SUCCESS on success.
 */
rabin_err_t rz_clear_constants();

// bnscratch.c
/**
 * @brief Reserve n u64s of thread-local scratch space.
 *
 * Returns a pointer to at least n u64s. The memory is NOT zeroed.
 * The block stays valid until rz_scratch_release() is called.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$ amortized, \f$O(1)\f$ realloc on arena growth
 *   - Auxiliary memory: \f$O(n)\f$ u64s (grow-only per thread)
 *   - Output memory: \f$O(n)\f$ u64s
 *
 * @param[in] n Number of u64s to reserve.
 *
 * @return A pointer to at least n u64s of scratch (not zeroed).
 */
u64* rz_scratch_get(u64 n);

/**
 * @brief Release the current thread's scratch block(s) by rewinding the bump
 * pointer. The arena memory itself is kept for reuse.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 * @return RABIN_SUCCESS on success.
 */
rabin_err_t rz_scratch_release(void);

// rz_t.c
/**
 * @brief Initialize a rz_t to zero, releasing no memory (r must not have
 * been allocated yet).
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[out] r Bignum to initialize to zero.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_init(rz_t* r);

/**
 * @brief Initialize multiple bignums to zero.
 *
 * Takes a NULL-terminated list of rz_t pointers; the first argument
 * is the first rz_t and the variadic arguments continue the list.
 * IMPORTANT: the list must be terminated with NULL.
 *
 * Complexity:
 *   - Time: \f$O(k)\f$ for k bignums
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[out] r First rz_t to initialize; further bignums follow as
 *               variadic arguments, terminated by NULL.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_init_multi(rz_t* r, ...);

/**
 * @brief Swap the contents of two bignums by exchanging their structs.
 *
 * Only the struct fields (pointers, sizes, sign) are swapped, so this
 * is \f$O(1)\f$ regardless of size.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in,out] a First rz_t.
 * @param[in,out] b Second rz_t.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_swap(rz_t* a, rz_t* b);

/**
 * @brief Test whether a rz_t is even.
 *
 * Returns 1 if n is even (including zero), 0 otherwise. Only the least
 * significant bit of the lowest limb is inspected.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] n Bignum to test.
 *
 * @return 1 If n is even (including zero), 0 otherwise.
 */
int rz_is_even(const rz_t* n);

/**
 * @brief Test whether a rz_t is zero.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] a Bignum to test.
 *
 * @return true If a is zero, false otherwise.
 */
bool rz_is_zero(const rz_t* a);

/**
 * @brief Store the smaller of two bignums in \f$m\f$: \f$m = \min(a, b)\f$.
 *
 * Compares @p a and @p b with the signed comparison rz_cmp() and copies
 * the smaller one into @p m; on a tie, @p a is copied.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$ for the comparison of \f$n\f$-limb operands, plus
 *     the copy
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] m Receives \f$\min(a, b)\f$. May alias @p a or @p b.
 * @param[in]  a First operand.
 * @param[in]  b Second operand.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 * @see rz_cmp(), rz_copy()
 */
rabin_err_t rz_min(rz_t* m, const rz_t* a, const rz_t* b);

/**
 * @brief Test whether a rz_t equals a 64-bit signed integer.
 *
 * Returns true iff n equals a (single limb, sign considered), so
 * \f$rz\_is\_eq\_i64(n, -1)\f$ matches -1 but not 1.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] n Bignum to test.
 * @param[in] a 64-bit signed integer to compare against.
 *
 * @return true If n equals a, false otherwise.
 */
bool rz_is_eq_i64(const rz_t* n, i64 a);

/**
 * @brief Test whether a rz_t is one.
 *
 * Inspects only the sign flag, the size, and the single limb, so no
 * temporary rz_t needs to be allocated. Unlike rz_is_eq_i64(n, 1) this
 * does NOT match -1, which is also stored as a single limb of 1.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] a Bignum to test.
 *
 * @return true If a is one, false otherwise.
 */
bool rz_is_one(const rz_t* a);

/**
 * @brief Parse a base-10 decimal string into a rz_t.
 *
 * Let \f$d =\f$ number of decimal digits in str.
 *
 * Frees any previous contents of n and sets it to the value of str,
 * which may start with a '-' sign. Non-digit characters are skipped.
 * Digits are processed one at a time with a multiply-by-10-and-add
 * carry loop over the limbs.
 *
 * A string containing no digits at all is a parse error, not zero. A
 * zero result never carries a sign: "-0" parses to +0.
 *
 * Complexity:
 *   - Time: \f$O(d \cdot n)\f$ where \f$n =\f$ the number of limbs, i.e.
 * \f$O(d^2 / 64)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] n   Bignum to set (previous contents are freed).
 * @param[in]  str Base-10 decimal string to parse (may start with '-').
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR for NULL
 * arguments, RABIN_ERR_INVALID_ARG if str contains no digits, or
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_init_val(rz_t* n, const char* str);

/**
 * @brief Convert a rz_t to a base-10 decimal string.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 *
 * Returns a newly allocated string (caller must free it) containing
 * the decimal representation of n, with a leading '-' for negative
 * values. The magnitude is reduced repeatedly by \f$10^{19}\f$ (which fits in
 * a u64), collecting 19-digit chunks; the most significant chunk is
 * printed without padding and the rest with zero padding.
 *
 * Returns NULL on allocation failure.
 *
 * Complexity:
 *   - Time: \f$O(n^2)\f$ - \f$O(n)\f$ divisions by a 64-bit divisor, each
 * \f$O(n)\f$
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries, \f$O(n)\f$ for the
 * chunk array and the output string
 *   - Output memory: \f$O(n)\f$ characters
 *
 * @param[in] n Bignum to convert.
 *
 * @return A newly allocated decimal string (caller must free it), or
 *         NULL on allocation failure.
 */
char* rz_to_string(const rz_t* n);

/**
 * @brief Print a rz_t to stdout in base 10.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 *
 * Same chunking strategy as rz_to_string(): the magnitude is reduced
 * repeatedly by \f$10^{19}\f$ and the chunks are printed most-significant
 * first, with a leading '-' for negative values.
 *
 * Complexity:
 *   - Time: \f$O(n^2)\f$ - \f$O(n)\f$ divisions by a 64-bit divisor, each
 * \f$O(n)\f$
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries, \f$O(n)\f$ for the
 * chunk array
 *   - Output memory: \f$O(n)\f$ characters written
 *
 * @param[in] n Bignum to print.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_print(const rz_t* n);

/**
 * @brief Print a rz_t to stdout in base 10 followed by a newline.
 *
 * Complexity:
 *   - Time: \f$O(n^2)\f$, see rz_print()
 *   - Auxiliary memory: \f$O(n)\f$
 *   - Output memory: \f$O(n)\f$ characters written
 *
 * @param[in] n Bignum to print.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR.
 */
rabin_err_t rz_println(const rz_t* n);

/**
 * @brief Free the limb storage of a rz_t and reset it to the zero state.
 *
 * Safe to call on a NULL pointer or on an already-freed rz_t.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in,out] r Bignum to free (may be NULL).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR.
 */
rabin_err_t rz_clear(rz_t* r);

/**
 * @brief Free multiple bignums.
 *
 * Takes a NULL-terminated list of rz_t pointers; the first argument
 * is the first rz_t and the variadic arguments continue the list.
 * IMPORTANT: the list must be terminated with NULL.
 *
 * Complexity:
 *   - Time: \f$O(k)\f$ for k bignums
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in,out] r First rz_t to free; further bignums follow as
 *                  variadic arguments, terminated by NULL.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR.
 */
rabin_err_t rz_clear_multi(rz_t* r, ...);

/**
 * @brief Remove trailing zero limbs from a rz_t.
 *
 * Reduces r->size so that the most significant limb is nonzero (or
 * size is 1). The capacity is left unchanged.
 *
 * Complexity:
 *   - Time: \f$O(number of trimmed limbs)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in,out] r Bignum to trim.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR.
 */
rabin_err_t rz_trim(rz_t* r);

/**
 * @brief Return the value of the i-th bit of a (0 or 1).
 *
 * Bit 0 is the least significant bit. Bits beyond the current size
 * read as 0.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] a Bignum to read the bit from.
 * @param[in] i Bit index (\f$0 =\f$ least significant).
 *
 * @return The value of bit i (0 or 1).
 */
i64 rz_get_bit(const rz_t* a, i64 i);

/**
 * @brief Compare two signed bignums.
 *
 * Returns 1 if \f$a > b\f$, -1 if \f$a < b\f$, 0 if \f$a = b\f$.
 *
 * Signs are handled first; for equal signs the magnitudes are compared, most
 * significant limb first, and the result is negated when both
 * operands are negative.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$ worst case, where \f$n =\f$ max(a->size, b->size)
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] a First rz_t.
 * @param[in] b Second rz_t.
 *
 * @return 1 If \f$a > b\f$, -1 if \f$a < b\f$, 0 if \f$a = b\f$.
 */
int rz_cmp(const rz_t* a, const rz_t* b);

/**
 * @brief Compare two signed bignums in constant time with respect to the
 * limb \f$values\f$.
 *
 * Returns 1 if \f$a > b\f$, -1 if \f$a < b\f$, 0 if \f$a = b\f$.
 *
 * Same semantics as rz_cmp(). All max(a->size, b->size) limb positions are
 * always visited and the verdict is accumulated in branchless masks, so the
 * runtime does not depend on where (or whether) the limbs differ.
 *
 * @warning The runtime still leaks the operand \f$sizes\f$ (the loop bound)
 * and the signs; only limb values are hidden. Pair-wise equal-length
 * operands are required to hide length entirely. Compilers may also
 * reintroduce branches around the sign logic; this is best-effort, not
 * formally verified constant time.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$ always, where \f$n =\f$ max(a->size, b->size)
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] a First rz_t.
 * @param[in] b Second rz_t.
 *
 * @return 1 If \f$a > b\f$, -1 if \f$a < b\f$, 0 if \f$a = b\f$.
 *
 * @see rz_cmp(), rz_cmp_abs()
 */
int rz_cmp_const_time(const rz_t* a, const rz_t* b);

/**
 * @brief Compare the absolute values (magnitudes) of two bignums.
 *
 * Returns 1 if \f$|a| > |b|\f$, -1 if \f$|a| < |b|\f$, 0 if \f$|a| = |b|\f$.
 * Signs are ignored. The comparison is by size first, then most significant
 * limb first.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$ worst case, where \f$n =\f$ max(a->size, b->size)
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] a First rz_t.
 * @param[in] b Second rz_t.
 *
 * @return 1 If \f$|a| > |b|\f$, -1 if \f$|a| < |b|\f$, 0 if \f$|a| = |b|\f$.
 */
int rz_cmp_abs(const rz_t* a, const rz_t* b);

/**
 * @brief Deep copy a rz_t: \f$r = a\f$.
 *
 * Copies the limb storage and the sign. r may alias a (a no-op in
 * that case). If a is zero-sized, r is reset to size 0.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$ where \f$n =\f$ a->size
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] r Destination of the copy.
 * @param[in]  a Source rz_t.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_copy(rz_t* r, const rz_t* a);

/**
 * @brief Set a rz_t to an unsigned 64-bit value.
 *
 * Frees any previous contents and stores val in a single limb with a
 * positive sign.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$ limbs
 *
 * @param[out] n   Bignum to set.
 * @param[in]  val Unsigned 64-bit value to store.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_set_u64(rz_t* n, uint64_t val);

/**
 * @brief Set a rz_t to a signed 64-bit value.
 *
 * For negative val the magnitude is computed as -val (with overflow
 * protection for INT64_MIN) and the sign flag is set.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$ limbs
 *
 * @param[out] n   Bignum to set.
 * @param[in]  val Signed 64-bit value to store.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_set_i64(rz_t* n, int64_t val);

/**
 * @brief Set the i-th bit of a to 1.
 *
 * Bit 0 is the least significant bit. If the bit lies beyond the
 * current size, the rz_t is grown (with zeroed limbs) to reach it.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$ amortized (\f$O(limb)\f$ for the zero-fill on growth)
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$ limbs, possibly grown
 *
 * @param[in,out] a Bignum to modify.
 * @param[in]     i Bit index (\f$0 =\f$ least significant).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG, or RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_set_bit(rz_t* a, int i);

/**
 * @brief Clear the i-th bit of a to 0.
 *
 * Bit 0 is the least significant bit. Bits beyond the current size
 * are already 0 and are left untouched.
 *
 * The result is re-normalized afterwards: clearing the most significant
 * set bit shrinks the limb count (so rz_bit_length() stays exact), and
 * a fully cleared value becomes zero without a sign.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in,out] a Bignum to modify.
 * @param[in]     i Bit index (\f$0 =\f$ least significant).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_INVALID_ARG.
 */
rabin_err_t rz_clear_bit(rz_t* a, int i);

/**
 * @brief Return the bit length of a: the index of the highest set bit plus
 * one (0 for zero).
 *
 * Only the most significant limb is inspected.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] a Bignum to measure.
 *
 * @return The bit length of \f$a\f$ (index of highest set bit + \f$1\f$, or
 * \f$0\f$).
 */
i64 rz_bit_length(const rz_t* a);

/**
 * @brief Return the number of trailing zero bits of a.
 *
 * Counts whole zero limbs (64 bits each) plus the trailing zeros of
 * the first nonzero limb. Returns 0 for \f$a = 0\f$.
 *
 * Complexity:
 *   - Time: \f$O(number of zero limbs)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] a Bignum to count trailing zero bits of.
 *
 * @return The number of trailing zero bits (0 if a is zero).
 */
u64 rz_cnt_trailing_zeros(const rz_t* a);

// bigadd.c
/**
 * @brief Add two signed bignums.
 *
 * Let \f$n =\f$ max(a->size, b->size), measured in 64-bit limbs.
 *
 * If a and b have the same sign, their magnitudes are added.
 *
 * If a and b have different signs, the smaller magnitude is subtracted
 * from the larger magnitude, and the result takes the sign of the operand
 * with the larger magnitude.
 *
 * If the magnitudes are equal, the result is normalized to positive zero.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$
 *   - Auxiliary memory: \f$O(1)\f$, except for any temporary storage used by
 *                       rz_add_abs(), rz_sub_abs(), or rz_copy()
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] r Result of the signed addition \f$a + b\f$.
 * @param[in]  a First operand.
 * @param[in]  b Second operand.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_add(rz_t* r, const rz_t* a, const rz_t* b);

/**
 * @brief Add the absolute values of a and b into r.
 *
 * Let \f$n =\f$ max(a->size, b->size), measured in 64-bit limbs.
 *
 * This function only adds magnitudes. It does not interpret or modify
 * the sign of the operands or the result. The caller is responsible for
 * setting r->is_neg.
 *
 * r may alias a or b.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$
 *   - Auxiliary memory: \f$O(1)\f$ in the normal case,
 *                       \f$O(n)\f$ if r aliases a or b and a temporary is used
 *   - Output memory: \f$O(n)\f$ limbs, at most \f$n + 1\f$ limbs
 *
 * @param[out] r Result storing the magnitude sum \f$|a| + |b|\f$.
 * @param[in]  a First operand (magnitude only).
 * @param[in]  b Second operand (magnitude only).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_add_abs(rz_t* r, const rz_t* a, const rz_t* b);

/**
 * @brief Add an unsigned 64-bit value to a signed rz_t.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$r = a + b\f$
 *
 * where \f$b\f$ is a nonnegative u64.
 *
 * If a is positive, this is ordinary magnitude addition.
 *
 * If a is negative, this is magnitude subtraction:
 *
 *   \f$r = -|a| + b\f$
 *
 * which is equivalent to subtracting \f$b\f$ from \f$|a|\f$ and preserving the
 * correct sign.
 *
 * r may alias a, assuming rz_copy() supports aliasing.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$ worst case.
 *           The carry/borrow loop may stop early if propagation ends
 *           before reaching the most significant limb.
 *   - Auxiliary memory: \f$O(1)\f$, except for any temporary storage used by
 *                       rz_copy()
 *   - Output memory: \f$O(n)\f$ limbs, or \f$O(n + 1)\f$ if a new carry limb is
 * created
 *
 * @param[out] r Result of the addition \f$a + b\f$.
 * @param[in]  a Signed rz_t operand.
 * @param[in]  b Nonnegative 64-bit value to add.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_add_u64(rz_t* r, const rz_t* a, u64 b);

/**
 * @brief Add a to r at the given limb offset.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 * Let \f$o =\f$ offset.
 * Let \f$m =\f$ o + n + 1 be the maximum resulting size in limbs.
 *
 * This effectively performs:
 *
 *   \f$r = r + (a \ll (offset \cdot 64))\f$
 *
 * for unsigned magnitudes.
 *
 * The addition loop itself only touches about \f$n + 1\f$ limbs, but allocation
 * and trimming may need to consider the full output range up to m limbs.
 *
 * Complexity:
 *   - Time: \f$O(m)\f$ worst case, where \f$m =\f$ offset + a->size + 1.
 *           The inner addition loop is \f$O(n)\f$, but internal
 *           reallocation and rz_trim() may make the total worst case
 *           proportional to the output size.
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(m)\f$ limbs
 *
 * Note:
 *   The current implementation does not explicitly handle \f$r = a\f$ safely
 *   for all nonzero offsets.
 *
 * @param[out] r Accumulator; receives \f$r + (a \ll (offset \cdot 64))\f$.
 * @param[in]  a Value to add.
 * @param[in]  offset Limb offset at which a is added.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR, RABIN_ERR_OVERFLOW,
 * or RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_add_at_offset(rz_t* r, const rz_t* a, u64 offset);

// bigsub.c

/**
 * @brief Subtract two signed bignums: \f$r = a - b\f$.
 *
 * Let \f$n =\f$ max(a->size, b->size), measured in 64-bit limbs.
 *
 * Subtraction is reduced to magnitude addition or subtraction:
 *
 *   \f$a - (-b) = a + b\f$          (opposite signs, \f$b\f$ negative)
 *   \f$(-a) - b = -(a + b)\f$       (opposite signs, \f$a\f$ negative)
 *   same signs: subtract the smaller magnitude from the larger one and
 *               take the sign of the operand with the larger magnitude
 *
 * If the magnitudes are equal, the result is zero.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$
 *   - Auxiliary memory: \f$O(1)\f$, except for any temporary storage used by
 *                       rz_add_abs() or rz_sub_abs()
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] r Result of the signed subtraction \f$a - b\f$.
 * @param[in]  a Minuend.
 * @param[in]  b Subtrahend.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_sub(rz_t* r, const rz_t* a, const rz_t* b);

/**
 * @brief Subtract the absolute value of b from the absolute value of a into r.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$r = |a| - |b|\f$
 *
 * and requires \f$|a| \ge |b|\f$; if \f$|b| > |a|\f$ the result wraps around
 * (two's-complement style) and is meaningless. It does not interpret or
 * modify the sign of the operands or the result. The caller is
 * responsible for setting r->is_neg.
 *
 * r may alias a or b.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$
 *   - Auxiliary memory: \f$O(1)\f$ in the normal case,
 *                       \f$O(n)\f$ if r aliases a or b and a temporary is used
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] r Result storing \f$|a| - |b|\f$ (requires \f$|a| \ge |b|\f$).
 * @param[in]  a Minuend (magnitude only).
 * @param[in]  b Subtrahend (magnitude only).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_sub_abs(rz_t* r, const rz_t* a, const rz_t* b);

// bigmul.c

/**
 * @brief Multiply two signed bignums: \f$r = a \cdot b\f$.
 *
 * Let \f$n =\f$ max(a->size, b->size), measured in 64-bit limbs.
 *
 * This computes the signed product of a and b. The sign of the result
 * is the xor of the operand signs; the magnitude is computed with:
 *
 *   - the squaring path (rz_sqr()) when \f$a = b\f$
 *   - the u64 NTT path (Kronecker substitution with 32-bit chunks over
 *     the pair of primes \f$q_1 = 5 \cdot 2^{55} + 1\f$ and
 *     \f$q_2 = 69 \cdot 2^{55} + 1\f$, merged with CRT) when
 *     \f$n \ge\f$ RZ_NTT_LIMIT and the fitted cost model in rz_mul.c
 *     predicts the transform (\f$O(N \log N)\f$, \f$N\f$ the transform
 *     length in chunks) beats padded Karatsuba for the size pair;
 *     both operands need at least RZ_KARATSUBA_LIMIT limbs. The CRT
 *     reconstruction is exact for every operand reachable under the
 *     transform cap (\f$2^{54}\f$ chunks); beyond that cap it falls
 *     back to Karatsuba
 *   - Karatsuba (\f$O(n^{1.585})\f$) when both operands have at least
 *     RZ_KARATSUBA_LIMIT limbs
 *   - schoolbook (\f$O(n^2)\f$) otherwise
 *
 * r may alias a or b.
 *
 * Complexity:
 *   - Time: \f$O(n \log n)\f$ for large balanced operands,
 *           \f$O(n^{1.585})\f$ for medium ones, \f$O(n^2)\f$ for small ones
 *   - Auxiliary memory: \f$O(n)\f$ limbs of scratch, plus \f$O(n)\f$ for the
 *                       zero-padding buffers on the Karatsuba path and
 *                       \f$O(n)\f$ if r aliases an operand
 *   - Output memory: \f$O(n)\f$ limbs (at most a->size + b->size)
 *
 * @param[out] r Result of the signed product \f$a \cdot b\f$.
 * @param[in]  a First operand.
 * @param[in]  b Second operand.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mul(rz_t* r, const rz_t* a, const rz_t* b);

/**
 * @brief Multiply a bignum by a signed 64-bit integer: \f$r = a \cdot c\f$.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 *
 * Multiplies the magnitude of \f$a\f$ by \f$|c|\f$ with a single carry
 * chain; the sign of the result is the xor of the operand signs.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(n)\f$ limbs, at most \f$n + 1\f$ limbs
 *
 * @param[out] r Result storing \f$a \cdot c\f$. May alias \p a.
 * @param[in]  a First operand.
 * @param[in]  c 64-bit integer factor.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mul_i64(rz_t* r, const rz_t* a, const i64 c);

/**
 * @brief Multiply two signed bignums with the schoolbook (grade-school)
 * algorithm: \f$r = a \cdot b\f$.
 *
 * Let \f$n =\f$ a->size and \f$m =\f$ b->size, measured in 64-bit limbs.
 *
 * Each limb of a is multiplied by the whole of b and accumulated into
 * r at the corresponding offset (rz_mul_add_inner()), skipping zero
 * limbs. The sign of the result is the xor of the operand signs.
 *
 * Complexity:
 *   - Time: \f$O(n \cdot m)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(n + m)\f$ limbs
 *
 * @param[out] r Result of the schoolbook product \f$a \cdot b\f$.
 * @param[in]  a First operand.
 * @param[in]  b Second operand.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mul_school(rz_t* r, const rz_t* a, const rz_t* b);

/**
 * @brief Multiply two bignums with the explicit u64-NTT fast path:
 * \f$res = a \cdot b\f$.
 *
 * Let \f$n =\f$ max(a->size, b->size), measured in 64-bit limbs.
 *
 * This computes the product of the magnitudes of a and b with a flat
 * two-prime u64 Number Theoretic Transform (no rpol_t intermediates):
 *
 *   1. unpacking each operand into 32-bit chunks (base \f$2^{32}\f$, two
 *      chunks per limb),
 *   2. for each of the primes \f$q_1 = 5 \cdot 2^{55} + 1\f$ and
 *      \f$q_2 = 69 \cdot 2^{55} + 1\f$: running u64_ntt_cyclic_forward()
 *      on both chunk arrays, multiplying pointwise in the Montgomery
 *      domain, and running u64_ntt_cyclic_inverse_montgomery_in(),
 *   3. merging each chunk's residue pair with the CRT, propagating
 *      carries between the 32-bit coefficient slots,
 *   4. repacking two chunks per limb into the result.
 *
 * Unlike rz_mul() this path is not gated by RZ_NTT_LIMIT; it is always
 * used. The CRT merge reconstructs every chunk exactly while the
 * transform cap holds: with chunk counts \f$n_a, n_b\f$ the coefficient
 * sums stay below \f$q_1 \cdot q_2 \approx 2^{118.4}\f$ for all
 * \f$\min(n_a, n_b) \le 2^{54}\f$. Only operand sizes past that cap
 * (transform length beyond \f$2^{54}\f$ chunks) return
 * RABIN_ERR_OVERFLOW.
 *
 * Complexity:
 *   - Time: \f$O(n \log n)\f$ for the two-prime NTT, plus \f$O(n)\f$ for
 *           unpack/CRT/carry/repack
 *   - Auxiliary memory: \f$O(n)\f$ u64s of scratch (five arrays of
 *                       transform length)
 *   - Output memory: \f$O(n)\f$ limbs (at most a->size + b->size)
 *
 * @param[out] res Result of the NTT-based product \f$a \cdot b\f$.
 * @param[in]  a   First operand.
 * @param[in]  b   Second operand.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY / RABIN_ERR_OVERFLOW.
 *
 * @par Algorithm Reference:
 * C. M. Cooley and J. W. Tukey [20], "An Algorithm for the Machine
 * Calculation of Complex Fourier Series," Mathematics of Computation
 * 19 (1965), 297–301.
 * @see rz_mul(), rz_sqr()
 */
rabin_err_t rz_mul_fast(rz_t* res, const rz_t* a, const rz_t* b);

/**
 * @brief Square a rz_t: \f$r = a \cdot a\f$.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 *
 * This computes the square of the magnitude of a. For \f$n \ge\f$
 * RZ_NTT_LIMIT limbs and where the fitted cost model in rz_mul.c
 * predicts it pays off, the dedicated u64 NTT squaring kernel is used
 * (one forward transform per prime; see rz_mul()), unless the square
 * exceeds the u64 NTT transform-size cap; below that threshold or
 * beyond the cap the
 * Karatsuba squaring kernel (limbs_sqr_karatsuba()) exploits the
 * symmetry of squaring to save about a quarter of the multiplications.
 * The result is always nonnegative.
 *
 * If a is zero, r is set to zero.
 *
 * Complexity:
 *   - Time: \f$O(n \log n)\f$ for \f$n \ge\f$ RZ_NTT_LIMIT,
 *           \f$O(n^1.585)\f$ for \f$n \ge\f$ RZ_KARATSUBA_LIMIT, \f$O(n^2)\f$
 * below it
 *   - Auxiliary memory: \f$O(n)\f$ limbs of scratch
 *   - Output memory: \f$O(n)\f$ limbs (at most 2n)
 *
 * @param[out] r Result storing \f$a \cdot a\f$.
 * @param[in]  a Value to square.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_sqr(rz_t* r, const rz_t* a);

// bigdiv.c

/**
 * @brief \f$q = a / b\f$ (truncated division, C semantics).
 *
 * Let \f$n =\f$ a->size and \f$m =\f$ b->size, measured in 64-bit limbs.
 *
 * Thin wrapper around rz_divmod() that discards the remainder.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$ for a single-limb divisor, \f$O((n - m + 1) \cdot m)\f$
 * otherwise
 *   - Auxiliary memory: \f$O(n + m)\f$ limbs
 *   - Output memory: \f$O(n - m + 1)\f$ limbs
 *
 * @param[out] q Quotient \f$a / b\f$.
 * @param[in]  a Dividend.
 * @param[in]  b Divisor (must be nonzero).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_DIV_BY_ZERO, or RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_div(rz_t* q, const rz_t* a, const rz_t* b);

/**
 * @brief Euclidean (floor) quotient: \f$q = \lfloor a / b \rfloor\f$.
 *
 * Let \f$n =\f$ a->size and \f$m =\f$ b->size, measured in 64-bit limbs.
 *
 * Unlike rz_div() (truncation toward 0), the quotient is rounded toward
 * \f$-\infty\f$ so that the implicit remainder satisfies \f$0 \le r < |b|\f$.
 *
 * Complexity:
 *   - Time: \f$O(n \cdot m \log m)\f$
 *   - Auxiliary memory: \f$O(m)\f$ limbs
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] q Result storing the quotient.
 * @param[in]  a Dividend.
 * @param[in]  b Divisor; must be nonzero.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_DIV_BY_ZERO, or RABIN_ERR_OUT_OF_MEMORY.
 * @see rz_div(), rz_divmod()
 */
rabin_err_t rz_div_euclid(rz_t* q, const rz_t* a, const rz_t* b);

/**
 * @brief \f$q = a / b\f$, \f$r = a \% b\f$  (either result may be NULL).
 *
 * Let \f$n =\f$ a->size and \f$m =\f$ b->size, measured in 64-bit limbs.
 *
 * Truncated division (C semantics): \f$q\f$ truncates toward 0 and
 * \f$sign(r) = sign(a)\f$.
 *
 * If \f$|a| < |b|\f$ the result is \f$q = 0\f$, \f$r = a\f$. Otherwise the
 * magnitude division dispatches to the single-limb path (limbs_divrem_1()) or
 * to Knuth's Algorithm D (the internal rz_divmod_limbs kernel). \f$q\f$ and
 * \f$r\f$ may each
 * alias \f$a\f$ or \f$b\f$ (handled via temporaries); \f$q\f$ and \f$r\f$ must
 * not alias each other.
 *
 * Scratch for the multi-limb path is taken from the stack when it fits
 * in RZ_DIV_STACK_LIMBS limbs, otherwise from the heap.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$ for a single-limb divisor, \f$O((n - m + 1) \cdot m)\f$
 * for a multi-limb divisor
 *   - Auxiliary memory: \f$O(n + m)\f$ limbs of scratch (stack or heap), plus
 *                       \f$O(n)\f$ if \f$q\f$ or \f$r\f$ aliases an operand
 *   - Output memory: \f$O(n - m + 1)\f$ limbs for \f$q\f$, \f$O(m)\f$ for
 * \f$r\f$
 *
 * @param[out] q Quotient \f$a / b\f$ (may be NULL).
 * @param[out] r Remainder \f$a \% b\f$ (may be NULL).
 * @param[in]  a Dividend.
 * @param[in]  b Divisor (must be nonzero).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_DIV_BY_ZERO, RABIN_ERR_INVALID_ARG (\f$q\f$ aliasing \f$r\f$),
 * or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * D. E. Knuth [3], "The Art of Computer Programming, Vol. 2:
 * Seminumerical Algorithms," 3rd ed., Addison-Wesley, 1997,
 * Algorithm 4.3.1D.
 */
rabin_err_t rz_divmod(rz_t* q, rz_t* r, const rz_t* a, const rz_t* b);

/**
 * @brief Computes the division \f$a / d\f$ using a Newton-iterated
 * reciprocal: \f$q = a / d\f$.
 *
 * Let \f$n =\f$ a->size and \f$m =\f$ d->size, measured in 64-bit limbs.
 *
 * Works with \f$P =\f$ bit_length(a) + 32 bits of precision. The reciprocal
 * \f$x = 2^P / d\f$ is seeded with one real division, then refined with the
 * Newton iteration
 *
 *   \f$x \leftarrow x + (x \cdot (2^P - d \cdot x)) \gg P\f$
 *
 * which roughly doubles the correct bits each step. The quotient is
 * then \f$q = (a \cdot x) \gg P\f$, followed by a rare off-by-one fix-up using
 * the remainder \f$r = a - q \cdot d\f$.
 *
 * Works for any signs of \f$a\f$ and \f$d\f$: the quotient is truncated
 * toward zero (like C integer division), the remainder satisfies
 * \f$r = a - q \cdot d\f$ with \f$|r| < |d|\f$, and if \f$|a| < |d|\f$ then
 * \f$q = 0\f$. If \f$d\f$ is zero, RABIN_ERR_DIV_BY_ZERO is returned and
 * \f$q\f$ is left unchanged.
 *
 * Complexity:
 *   - Time: \f$O(n^2)\f$ - \f$O(\log m)\f$ Newton iterations of n-limb
 * multiplications plus one seeding division
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] q Quotient \f$a / d\f$, truncated toward zero.
 * @param[in]  a Dividend (any sign).
 * @param[in]  d Divisor (any sign, must be nonzero).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_DIV_BY_ZERO, or RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_newton_div(rz_t* q, const rz_t* a, const rz_t* d);

/**
 * @brief \f$q = a / b\f$, assuming \f$b\f$ divides \f$a\f$ exactly (Jebelean's
 * exact division).
 *
 * Let \f$n =\f$ a->size and \f$m =\f$ b->size, measured in 64-bit limbs.
 *
 * Strips the common power of two from a and b (so the low limb of the
 * divisor becomes odd), then computes the quotient limbs from the
 * bottom up: with \f$D[0]\f$ odd, each quotient limb \f$q_i = A[i] \cdot
 * D[0]^{-1}\f$
 * (\f$\bmod 2^{64}\f$) is forced, because it must cancel limb \f$i\f$ of the
 * running remainder. No estimation or correction steps are needed, which makes
 * this about 2x faster than a real division.
 *
 * The result is unspecified if \f$b\f$ does not divide \f$a\f$ (some
 * degenerate non-exact inputs are rejected with
 * \f$\text{RABIN_ERR_INVALID_ARG}\f$). If \f$b\f$ is zero, \f$q\f$ is
 * left unchanged. If \f$a\f$ is zero, \f$q\f$ is set to 0. \f$q\f$ may
 * alias \f$a\f$ or \f$b\f$.
 *
 * Complexity:
 *   - Time: \f$O(n \cdot m)\f$ - one \f$O(m)\f$ submul per quotient limb
 *   - Auxiliary memory: \f$O(n + m)\f$ limbs for the shifted copies
 *   - Output memory: \f$O(n - m + 1)\f$ limbs
 *
 * @param[out] q Quotient \f$a / b\f$ (requires \f$b \mid a\f$).
 * @param[in]  a Dividend.
 * @param[in]  b Divisor (must divide \f$a\f$ exactly).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_DIV_BY_ZERO, RABIN_ERR_INVALID_ARG, or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * T. Jebelean [27], "An algorithm for exact division," Journal of
 * Symbolic Computation 15 (1993), 169–180.
 */
rabin_err_t rz_div_exact(rz_t* q, const rz_t* a, const rz_t* b);

// bigmod.c

/**
 * @brief \f$r = a \% b\f$ (truncated remainder, C semantics: \f$sign(r) =
 * sign(a)\f$).
 *
 * Let \f$n =\f$ a->size and \f$m =\f$ b->size, measured in 64-bit limbs.
 *
 * Thin wrapper around rz_divmod() that discards the quotient.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$ for a single-limb divisor, \f$O((n - m + 1) \cdot m)\f$
 * otherwise
 *   - Auxiliary memory: \f$O(n + m)\f$ limbs
 *   - Output memory: \f$O(m)\f$ limbs
 *
 * @param[out] r Remainder \f$a \% b\f$.
 * @param[in]  a Dividend.
 * @param[in]  b Divisor (must be nonzero).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_DIV_BY_ZERO, or RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mod(rz_t* r, const rz_t* a, const rz_t* b);

/**
 * @brief Divide a by a 64-bit divisor d, storing the quotient in q and
 * returning the remainder.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$q = a / d\f$,  return value = \f$a \bmod d\f$
 *
 * by processing the limbs of a most-significant-first with a running
 * 128-bit dividend: each step yields one quotient limb and the new
 * remainder. The quotient is truncated toward zero (C semantics) for
 * negative \f$a\f$.
 *
 * \f$q\f$ may alias \f$a\f$.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$
 *   - Auxiliary memory: \f$O(1)\f$ in the normal case,
 *                       \f$O(n)\f$ if \f$q\f$ aliases \f$a\f$ and a temporary
 * is used
 *   - Output memory: \f$O(n)\f$ limbs for \f$q\f$
 *
 * @param[out] q Quotient \f$a / d\f$ (truncated toward zero).
 * @param[in]  a Dividend.
 * @param[in]  d 64-bit divisor.
 *
 * @return The remainder \f$a \bmod d\f$; \f$0\f$ if any pointer is NULL,
 * \f$d\f$ is zero, or the quotient allocation fails.
 */
uint64_t rz_divmod_u64(rz_t* q, const rz_t* a, uint64_t d);

/**
 * @brief Nonnegative remainder: \f$r = a \bmod b\f$ normalized to
 * \f$[0, |b|)\f$.
 *
 * Computes the truncated remainder via rz_mod() (whose sign follows the
 * dividend) and, when that remainder is negative, adjusts it by \f$+b\f$
 * (for \f$b > 0\f$) or \f$-b\f$ (for \f$b < 0\f$) so the result is
 * nonnegative. For \f$b > 0\f$ this matches the floor-style congruence
 * representative in \f$[0, b)\f$.
 *
 * Complexity:
 *   - Time: same as rz_mod(), plus at most one addition or subtraction
 *   - Auxiliary memory: \f$O(n + m)\f$ limbs for the shifted copies
 *   - Output memory: \f$O(m)\f$ limbs
 *
 * @param[out] r Nonnegative remainder in \f$[0, |b|)\f$.
 * @param[in]  a Dividend.
 * @param[in]  b Divisor (must be nonzero).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_DIV_BY_ZERO, or RABIN_ERR_OUT_OF_MEMORY.
 * @see rz_mod(), rz_divmod()
 */
rabin_err_t rz_mod_pos(rz_t* r, const rz_t* a, const rz_t* b);

/**
 * @brief Reduce a modulo a 64-bit divisor d.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$a \bmod d\f$
 *
 * by processing the limbs of \f$a\f$ most-significant-first with a running
 * 128-bit remainder: \f$rem = (rem \cdot 2^{64} + limb) \bmod d\f$. The result
 * is returned in \f$[0, d)\f$.
 *
 * For negative \f$a\f$ the result is the nonnegative residue: if \f$a < 0\f$
 * and the magnitude remainder is nonzero, \f$d - rem\f$ is returned (C-style
 * truncating remainder mapped into \f$[0, d)\f$).
 *
 * Complexity:
 *   - Time: \f$O(n)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in] a Bignum to reduce.
 * @param[in] d 64-bit divisor.
 *
 * @return The residue \f$a \bmod d\f$, in the range \f$[0, d)\f$; \f$0\f$
 * if \f$a\f$ is NULL or \f$d\f$ is zero.
 */
uint64_t rz_mod_u64(const rz_t* a, uint64_t d);

/**
 * @brief Compute the modular multiplicative inverse of a modulo m.
 *
 * Let \f$n =\f$ m->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$res = a^{-1} \bmod m\f$
 *
 * i.e. the value in \f$[0, m)\f$ such that \f$(a \cdot res) \bmod m = 1\f$,
 * using the extended Lehmer GCD with Bézout coefficient tracking. The
 * final coefficient is reduced \f$\bmod m\f$ into the output range.
 *
 * Stores the inverse in \f$res\f$ if it exists (i.e. \f$\gcd(a, m) = 1\f$).
 * If no inverse exists, \f$res\f$ is set to zero and an error is returned.
 *
 * Complexity:
 *   - Time: \f$O(n^2)\f$ - Lehmer steps replace many Euclidean
 *           iterations, see rz_gcd_extended_lehmer()
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] res Receives \f$a^{-1} \bmod m\f$ if the inverse exists.
 * @param[in]  a   Value to invert.
 * @param[in]  m   Modulus.
 *
 * @return RABIN_SUCCESS if the inverse exists (\f$\gcd(a, m) = 1\f$); \f$res\f$
 * is set. RABIN_ERR_INVALID_ARG if \f$a\f$ and \f$m\f$ are not coprime
 * (\f$res\f$ is set to zero), or RABIN_ERR_OUT_OF_MEMORY /
 * RABIN_ERR_NULL_PTR on failure.
 */
rabin_err_t rz_mod_inverse(rz_t* res, const rz_t* a, const rz_t* m);

// bigexp.c
/**
 * @brief Calculate \f$a^b\f$ into \f$r\f$ using binary exponentiation.
 *
 * Let \f$n =\f$ a->size and \f$e =\f$ b->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$r = a^b\f$
 *
 * using left-to-right square-and-multiply over the bits of \f$b\f$. The
 * result has roughly \f$e \cdot n\f$ limbs, so this is only practical for small
 * exponents; use rz_mod_exp() for large ones.
 *
 * If \f$b\f$ is zero, \f$r\f$ is set to 1 (including \f$0^0\f$).
 *
 * Complexity:
 *   - Time: \f$O(e \cdot n^2)\f$ - one squaring per exponent bit (\f$64 \cdot
 * e\f$ of them) plus one multiplication per set bit, each an \f$O(n^2)\f$
 * rz_t multiply of growing operands
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries
 *   - Output memory: \f$O(e \cdot n)\f$ limbs
 *
 * @param[out] r Result of \f$a^b\f$.
 * @param[in]  a Base.
 * @param[in]  b Exponent (must be nonnegative).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_INVALID_ARG (negative \f$b\f$) / RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_pow(rz_t* r, const rz_t* a, const rz_t* b);

/**
 * @brief Calculate \f$a_{bar}^d\f$ in the Montgomery domain.
 *
 * Let \f$n =\f$ ctx->n.size and \f$e =\f$ d->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$r_{bar} = a_{bar}^d \bmod n\f$
 *
 * where \f$a_{bar}\f$ is already in Montgomery form (\f$a_{bar} = a \cdot R
 * \bmod n\f$) and \f$r_{bar}\f$ is returned in Montgomery form.
 *
 * For short exponents (fewer than 64 bits) it uses plain left-to-right
 * square-and-multiply with rz_mont_mul(). For longer exponents it uses
 * a fixed window of width \f$w = 4\f$: the odd powers \f$a^1, a^3, \ldots,
 * a^{15}\f$ are precomputed in Montgomery form, then the exponent is scanned
 * from the most significant bit; each run is consumed as a window of up to
 * \f$w\f$ bits ending in a 1-bit, costing \f$w\f$ squarings plus one
 * multiplication by the
 * precomputed window value. This uses roughly 15-20% fewer Montgomery
 * multiplications than plain binary.
 *
 * Complexity:
 *   - Time: \f$O(e \cdot n^2)\f$ - one Montgomery squaring per exponent bit
 * plus one Montgomery multiplication per window (plus the \f$O(1)\f$ precompute
 * for the window table)
 *   - Auxiliary memory: \f$O(n)\f$ limbs for the window table
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] r_bar Result in Montgomery form: \f$a_{bar}^d \bmod n\f$.
 * @param[in]  a_bar Base in Montgomery form (\f$a \cdot R \bmod n\f$).
 * @param[in]  d     Exponent (must be nonnegative).
 * @param[in,out] ctx Initialized Montgomery context for the modulus \f$n\f$
 *                    (uses ctx->tmp as scratch).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_INVALID_ARG (negative \f$d\f$) / RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mont_exp(rz_t* r_bar, const rz_t* a_bar, const rz_t* d,
                        rz_mont_ctx* ctx);

/**
 * @brief Calculate \f$a^b \bmod m\f$ into \f$r\f$ using plain (non-Montgomery)
 * arithmetic.
 *
 * Let \f$n =\f$ m->size and \f$e =\f$ b->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$r = a^b \bmod m\f$
 *
 * using right-to-left binary exponentiation: the base is squared and
 * reduced modulo m for every bit of b, and the accumulator is
 * multiplied by the base and reduced for every set bit.
 *
 * This is the slow path: every step costs a full rz_t multiplication
 * plus a full Knuth division. rz_mod_exp() uses Montgomery arithmetic
 * for odd moduli and is much faster.
 *
 * Complexity:
 *   - Time: \f$O(e \cdot n^2)\f$ multiplications plus \f$O(e \cdot n^2)\f$
 * divisions, i.e.
 *           \f$O(e \cdot n^2)\f$ with a large constant
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] r Result of \f$a^b \bmod m\f$.
 * @param[in]  a Base.
 * @param[in]  b Exponent; must be non-negative.
 * @param[in]  m Modulus.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR for NULL pointers,
 * RABIN_ERR_INVALID_ARG for a negative exponent, or
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mod_exp_slow(rz_t* r, const rz_t* a, const rz_t* b,
                            const rz_t* m);

/**
 * @brief Calculate \f$a^b \bmod m\f$ into \f$r\f$.
 *
 * Let \f$n =\f$ m->size and \f$e =\f$ b->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$r = a^b \bmod m\f$
 *
 * For odd \f$m\f$ it uses the fast Montgomery path (rz_mod_exp_mont()) with a
 * freshly initialized context. For even \f$m\f$ it falls back to
 * rz_mod_exp_slow(), since Montgomery reduction requires an odd
 * modulus.
 *
 * Negative exponents have no integer result here and are rejected by
 * both paths with RABIN_ERR_INVALID_ARG.
 *
 * Complexity:
 *   - Time: \f$O(e \cdot n^2)\f$ - \f$O(e)\f$ Montgomery multiplications (or
 * plain multiply+divide pairs for even \f$m\f$)
 *   - Auxiliary memory: \f$O(n)\f$ limbs for the context and temporaries
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] r Result of \f$a^b \bmod m\f$.
 * @param[in]  a Base.
 * @param[in]  b Exponent; must be non-negative.
 * @param[in]  m Modulus.
 * @return RABIN_SUCCESS on success, RABIN_ERR_NULL_PTR for NULL pointers,
 * RABIN_ERR_INVALID_ARG for a negative exponent, or
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mod_exp(rz_t* r, const rz_t* a, const rz_t* b, const rz_t* m);

/**
 * @brief Calculate \f$a^b \bmod m\f$ into \f$r\f$ using a caller-provided
 * Montgomery context.
 *
 * Let \f$n =\f$ m->size and \f$e =\f$ b->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$r = a^b \bmod m\f$
 *
 * by converting a into the Montgomery domain (rz_mont_in()), exponentiating
 * with rz_mont_exp(), and converting the result back (rz_mont_out()).
 *
 * Precondition: \f$m\f$ is nonzero and odd, and ctx was initialized with
 * rz_mont_ctx_init() for this \f$m\f$.
 *
 * Complexity:
 *   - Time: \f$O(e \cdot n^2)\f$ - \f$O(e)\f$ Montgomery multiplications plus
 * two conversions, each one Montgomery multiplication
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] r     Result of \f$a^b \bmod m\f$.
 * @param[in]  a     Base.
 * @param[in]  b     Exponent.
 * @param[in]  m     Modulus (nonzero and odd).
 * @param[in,out] ctx Montgomery context initialized for \f$m\f$ (uses
 *                    ctx->tmp as scratch).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mod_exp_mont(rz_t* r, const rz_t* a, const rz_t* b,
                            const rz_t* m, rz_mont_ctx* ctx);

// bigshift.c
/**
 * @brief Shift \f$r\f$ left by one bit, in place: \f$r = r \cdot 2\f$.
 *
 * Let \f$n =\f$ r->size, measured in 64-bit limbs.
 *
 * The bits are propagated from the least significant limb to the most
 * significant one; if the top bit overflows, a new limb is appended.
 * The sign is preserved.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(n)\f$ limbs, or \f$O(n + 1)\f$ if a carry limb is
 * created
 *
 * @param[in,out] r Value to shift left by one bit (modified in place).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_lshift1(rz_t* r);

/**
 * @brief Shift \f$r\f$ right by one bit, in place: \f$r = r / 2\f$ (truncated).
 *
 * Let \f$n =\f$ r->size, measured in 64-bit limbs.
 *
 * The bits are propagated from the most significant limb to the least
 * significant one; leading zero limbs are trimmed afterwards. The sign
 * is preserved.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[in,out] r Value to shift right by one bit (modified in place).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR.
 */
rabin_err_t rz_rshift1(rz_t* r);

/**
 * @brief Shift \f$a\f$ left by \f$shift\f$ bits into \f$r\f$: \f$r = a \ll
 * shift\f$.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 * Let \f$w =\f$ shift / 64 (whole limbs) and \f$b =\f$ shift % 64 (remaining
 * bits).
 *
 * Each limb of \f$a\f$ is shifted left by \f$b\f$ bits and placed \f$w\f$ limbs
 * higher in \f$r\f$, with the overflow bits carried into the next limb. The
 * sign is preserved.
 *
 * r may alias a.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$
 *   - Auxiliary memory: \f$O(1)\f$ in the normal case,
 *                       \f$O(n)\f$ if \f$r\f$ aliases \f$a\f$ and a temporary
 * is used
 *   - Output memory: \f$O(n)\f$ limbs, at most \f$n + w + 1\f$ limbs
 *
 * @param[out] r     Result of \f$a \ll shift\f$.
 * @param[in]  a     Value to shift.
 * @param[in]  shift Number of bits to shift left (must be nonnegative).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_INVALID_ARG (negative \f$shift\f$) / RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_lshift(rz_t* r, const rz_t* a, int shift);

/**
 * @brief Shift \f$a\f$ right by \f$shift\f$ bits into \f$r\f$: \f$r = a \gg
 * shift\f$ (truncated).
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 * Let \f$w =\f$ shift / 64 (whole limbs) and \f$b =\f$ shift % 64 (remaining
 * bits).
 *
 * The top \f$w\f$ limbs are dropped and the remaining limbs are shifted
 * right by \f$b\f$ bits, pulling in the low bits of the next limb. If the
 * shift is at least the size of \f$a\f$, the result is zero. The sign is
 * preserved.
 *
 * r may alias a.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$
 *   - Auxiliary memory: \f$O(1)\f$ in the normal case,
 *                       \f$O(n)\f$ if \f$r\f$ aliases \f$a\f$ and a temporary
 * is used
 *   - Output memory: \f$O(n)\f$ limbs, at most \f$n - w\f$ limbs
 *
 * @param[out] r     Result of \f$a \gg shift\f$.
 * @param[in]  a     Value to shift.
 * @param[in]  shift Number of bits to shift right (must be nonnegative).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_INVALID_ARG (negative \f$shift\f$) / RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_rshift(rz_t* r, const rz_t* a, int shift);

/**
 * @brief Shift \f$r\f$ left by one bit and add \f$bit\f$ (0 or 1), in place:
 * \f$r = (r \ll 1) + bit\f$.
 *
 * Let \f$n =\f$ r->size, measured in 64-bit limbs.
 *
 * This is the primitive used when building numbers bit by bit (e.g.
 * during parsing or in exponentiation loops). The added bit enters at
 * the least significant position and the carry propagates upward; if
 * the top bit overflows, a new limb is appended. The sign is
 * preserved.
 *
 * @warning The operation is on the magnitude: for negative \f$r\f$ it
 * computes \f$\mathrm{sign}(r) \cdot (2 \cdot |r| + bit)\f$, which equals
 * \f$2r + bit\f$ only for \f$r \ge 0\f$ or \f$bit = 0\f$.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(n)\f$ limbs, or \f$O(n + 1)\f$ if a carry limb is
 * created
 *
 * @param[in,out] r   Value to shift and add into (modified in place).
 * @param[in]     bit Bit (0 or 1) to add at the least significant position.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_lshift1_add(rz_t* r, int bit);

// bigsqrt.c
/**
 * @brief Calculate the integer square root of a using Heron's method.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$r = \lfloor\sqrt{a}\rfloor\f$
 *
 * The iteration starts at \f$x_0 = 2^{\lceil k/2 \rceil + 1}\f$ where \f$k\f$
 * is the bit length of \f$a\f$, and repeatedly applies:
 *
 *   \f$x_{i+1} = (x_i + a / x_i) / 2\f$
 *
 * until the sequence stops decreasing. Each iteration roughly doubles
 * the number of correct bits, so \f$O(\log n)\f$ iterations suffice.
 *
 * If \f$a\f$ is negative, \f$r\f$ is left unchanged (no real square root
 * exists).
 *
 * Complexity:
 *   - Time: \f$O(n^2 \log n)\f$ - \f$O(\log n)\f$ iterations, each dominated by
 * a division of an n-limb value by an n-limb value
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries
 *   - Output memory: \f$O(n)\f$ limbs (at most \f$n/2 + 1\f$ limbs)
 *
 * @param[out] r Result storing \f$\lfloor\sqrt{a}\rfloor\f$.
 * @param[in]  a Value to take the square root of.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_isqrt_heron(rz_t* r, const rz_t* a);

/**
 * @brief Calculate the integer square root of a.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$r = \lfloor\sqrt{a}\rfloor\f$
 *
 * Currently a thin wrapper around rz_isqrt_heron().
 *
 * Complexity:
 *   - Time: \f$O(n^2 \log n)\f$, see rz_isqrt_heron()
 *   - Auxiliary memory: \f$O(n)\f$ limbs
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] r Result storing \f$\lfloor\sqrt{a}\rfloor\f$.
 * @param[in]  a Value to take the square root of.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_isqrt(rz_t* r, const rz_t* a);

// biglog.c
/**
 * @brief Calculate the integer natural logarithm of a, truncated.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$r = \lfloor\ln(a)\rfloor\f$
 *
 * using the identity \f$\ln(a) = \ln(2) \cdot \log_2(a)\f$. The base-2
 * logarithm is exact (see rz_log_2()), and \f$\ln(2)\f$ is approximated by the
 * fixed-point rational 69314718 / 100000000 (8 decimal digits), so the result
 * is accurate to within roughly 1 for large \f$a\f$.
 *
 * If \f$a\f$ is zero, \f$r\f$ is left unchanged (\f$\ln(0)\f$ is undefined).
 *
 * Complexity:
 *   - Time: \f$O(n)\f$ for the bit length, plus \f$O(n^2)\f$ for the rz_mul()
 * and
 *           \f$O(n^2)\f$ for the rz_div() of two n-limb values
 *   - Auxiliary memory: \f$O(n)\f$ limbs for temporaries
 *   - Output memory: \f$O(1)\f$ limbs (the result fits in a few limbs)
 *
 * @param[out] r Result storing \f$\lfloor\ln(a)\rfloor\f$.
 * @param[in]  a Value to take the natural logarithm of.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_ln(rz_t* r, rz_t* a);

/**
 * @brief Calculate the integer base-2 logarithm of a.
 *
 * Let \f$n =\f$ a->size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$r = \lfloor\log_2(a)\rfloor\f$
 *
 * which is exact and equals the bit length of \f$a\f$ minus one.
 *
 * If \f$a\f$ is zero, \f$r\f$ is left unchanged (\f$\log_2(0)\f$ is undefined).
 *
 * Complexity:
 *   - Time: \f$O(1)\f$ (only the most significant limb is inspected)
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$ limbs
 *
 * @param[out] r Result storing \f$\lfloor\log_2(a)\rfloor\f$.
 * @param[in]  a Value to take the base-2 logarithm of.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_log_2(rz_t* r, rz_t* a);

// bigmont.c
/**
 * @brief Initialize a Montgomery context for the modulus \f$n\f$.
 *
 * Let \f$n_l =\f$ n->size, measured in 64-bit limbs.
 *
 * Computes the context fields:
 *
 *   ctx->n        = \f$n\f$
 *   ctx->n_inv    = \f$-n^{-1} \bmod 2^{64}\f$   (from the low limb of \f$n\f$)
 *   ctx->one_mont = \f$R \bmod n\f$            (\f$R = 2^{64 \cdot n_l}\f$)
 *   ctx->r_square = \f$R^2 \bmod n\f$
 *
 * and preallocates ctx->tmp with \f$2 \cdot n_l + 1\f$ limbs of scratch space.
 *
 * Precondition: \f$n\f$ is odd and greater than \f$1\f$.
 *
 * Complexity:
 *   - Time: \f$O(n_l^2)\f$ - one_mont = \f$R \bmod n\f$ costs one division,
 * r_square = \f$R^2 \bmod n\f$ costs one multiply plus one division
 *   - Auxiliary memory: \f$O(n_l)\f$ limbs
 *   - Output memory: \f$O(n_l)\f$ limbs per context field
 *
 * @param[out] ctx Context to initialize.
 * @param[in]  n   Modulus (odd and greater than 1).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG, or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * P. L. Montgomery [17], "Modular multiplication without trial
 * division," Mathematics of Computation 44 (1985), 519–521.
 */
rabin_err_t rz_mont_ctx_init(rz_mont_ctx* ctx, const rz_t* n);

/**
 * @brief Free all rz_t storage held by a Montgomery context.
 *
 * After this call the context must not be used until re-initialized.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in,out] ctx Context to free.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR.
 */
rabin_err_t rz_mont_ctx_clear(rz_mont_ctx* ctx);

/**
 * @brief Montgomery reduction (REDC).
 *
 * Let \f$n_l =\f$ ctx->n.size, measured in 64-bit limbs.
 *
 * Given \f$t\f$ with \f$0 \le t < n \cdot 2^{64 \cdot n_l}\f$, this computes:
 *
 *   \f$r = t \cdot R^{-1} \bmod n\f$
 *
 * in \f$O(n_l^2)\f$ time. For each limb \f$i\f$ it forms the multiple
 * \f$m = t[i] \cdot (-n^{-1} \bmod 2^{64})\f$ and adds \f$m \cdot n\f$ shifted
 * by \f$i\f$ limbs to \f$t\f$, which zeroes out limb \f$i\f$ (\f$\bmod
 * 2^{64}\f$). After \f$n_l\f$ steps the lower half of \f$t\f$ is zero, so the
 * result is the upper half, followed by a final conditional subtraction of
 * \f$n\f$ to bring \f$r\f$ into \f$[0, n)\f$.
 *
 * \f$t\f$ is destroyed (overwritten) and must have at least \f$2 \cdot n_l +
 * 1\f$ limbs of capacity. \f$r\f$ may alias \f$t\f$.
 *
 * Complexity:
 *   - Time: \f$O(n_l^2)\f$ for the reduction loop, plus \f$O(n_l)\f$ for the
 * final correction
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(n_l)\f$ limbs
 *
 * @param[out]    r   Result \f$t \cdot R^{-1} \bmod n\f$, in \f$[0, n)\f$;
 * may alias \f$t\f$.
 * @param[in,out] t   Value to reduce (destroyed; needs \f$2 \cdot n_l + 1\f$
 * limbs).
 * @param[in]     ctx Initialized Montgomery context.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mont_redc(rz_t* r, rz_t* t, const rz_mont_ctx* ctx);

/**
 * @brief Convert a value from the normal domain into the Montgomery domain.
 *
 * Let \f$n_l =\f$ ctx->n.size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$A_{bar} = A \cdot R \bmod n\f$
 *
 * as one Montgomery multiplication of \f$A\f$ by \f$R^2 \bmod n\f$:
 * REDC(\f$A \cdot R^2\f$) = \f$A \cdot R \bmod n\f$.
 *
 * \f$A\f$ may be any integer (negative or \f$\ge n\f$); it is first
 * canonicalized into \f$[0, n)\f$, because REDC operates on magnitudes only.
 *
 * Complexity:
 *   - Time: \f$O(n_l^2)\f$
 *   - Auxiliary memory: \f$O(n_l)\f$ limbs (ctx->tmp)
 *   - Output memory: \f$O(n_l)\f$ limbs
 *
 * @param[out] A_bar Result in Montgomery form: \f$A \cdot R \bmod n\f$.
 * @param[in]  A     Value in the normal domain.
 * @param[in,out] ctx Initialized Montgomery context (uses ctx->tmp as
 *                    scratch).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mont_in(rz_t* A_bar, const rz_t* A, rz_mont_ctx* ctx);

/**
 * @brief Convert a value from the Montgomery domain back to the normal domain.
 *
 * Let \f$n_l =\f$ ctx->n.size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$A = A_{bar} \cdot R^{-1} \bmod n\f$
 *
 * as one Montgomery multiplication of \f$A_{bar}\f$ by 1.
 *
 * Complexity:
 *   - Time: \f$O(n_l^2)\f$
 *   - Auxiliary memory: \f$O(n_l)\f$ limbs (ctx->tmp and a temporary for 1)
 *   - Output memory: \f$O(n_l)\f$ limbs
 *
 * @param[out] A     Result in the normal domain: \f$A_{bar} \cdot R^{-1} \bmod
 * n\f$.
 * @param[in]  A_bar Value in the Montgomery domain.
 * @param[in,out] ctx Initialized Montgomery context (uses ctx->tmp as
 *                    scratch).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mont_out(rz_t* A, const rz_t* A_bar, rz_mont_ctx* ctx);

/**
 * @brief Montgomery multiplication of two values in the Montgomery domain.
 *
 * Let \f$n_l =\f$ ctx->n.size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$r = a_{bar} \cdot b_{bar} \cdot R^{-1} \bmod n\f$
 *
 * so that if \f$a_{bar} = A \cdot R \bmod n\f$ and \f$b_{bar} = B \cdot R \bmod
 * n\f$, then
 * \f$r = A \cdot B \cdot R \bmod n\f$ (the Montgomery form of \f$A \cdot B\f$).
 *
 * Thin wrapper around rz_mont_mul_raw().
 *
 * Complexity:
 *   - Time: \f$O(n_l^2)\f$
 *   - Auxiliary memory: \f$O(n_l)\f$ limbs (ctx->tmp)
 *   - Output memory: \f$O(n_l)\f$ limbs
 *
 * @param[out] r     Result \f$a_{bar} \cdot b_{bar} \cdot R^{-1} \bmod n\f$.
 * @param[in]  a_bar First operand in Montgomery form.
 * @param[in]  b_bar Second operand in Montgomery form.
 * @param[in,out] ctx Initialized Montgomery context (uses ctx->tmp as
 *                    scratch).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mont_mul(rz_t* r, const rz_t* a_bar, const rz_t* b_bar,
                        rz_mont_ctx* ctx);

/**
 * @brief Montgomery multiplication using the context's scratch buffer.
 *
 * Let \f$n_l =\f$ ctx->n.size, measured in 64-bit limbs.
 *
 * This computes:
 *
 *   \f$result = A_{bar} \cdot B_{bar} \cdot R^{-1} \bmod n\f$
 *
 * by first forming the full product \f$T = A_{bar} \cdot B_{bar}\f$ (at most
 * \f$2 \cdot n_l\f$ limbs) in ctx->tmp, zero-padding it to \f$2 \cdot n_l +
 * 1\f$ limbs, and applying rz_mont_redc().
 *
 * Note: uses ctx->tmp as scratch, so it is not reentrant and must not
 * be called with \f$A_{bar}\f$ or \f$B_{bar}\f$ aliasing ctx->tmp.
 *
 * Complexity:
 *   - Time: \f$O(n_l^2)\f$ - one rz_t multiply plus one REDC
 *   - Auxiliary memory: \f$O(n_l)\f$ limbs (ctx->tmp)
 *   - Output memory: \f$O(n_l)\f$ limbs
 *
 * @param[out] result  Result \f$A_{bar} \cdot B_{bar} \cdot R^{-1} \bmod n\f$.
 * @param[in]  A_bar   First operand in Montgomery form.
 * @param[in]  B_bar   Second operand in Montgomery form.
 * @param[in,out] ctx  Initialized Montgomery context (provides scratch).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_mont_mul_raw(rz_t* result, const rz_t* A_bar, const rz_t* B_bar,
                            rz_mont_ctx* ctx);

/**
 * @brief Initialize a Barrett reduction context for the modulus \f$m\f$.
 *
 * Let \f$k =\f$ m->size, measured in 64-bit limbs (\f$b = 2^{64}\f$). This
 * stores a copy of \f$m\f$ and precomputes
 *
 *   \f$\mu = \lfloor b^{2k} / m \rfloor\f$
 *
 * with one division. Unlike rz_mont_ctx_init(), \f$m\f$ need NOT be odd —
 * any \f$m \ge 2\f$ is accepted.
 *
 * Complexity:
 *   - Time: \f$O(k^2)\f$ for the single division forming \f$\mu\f$
 *   - Auxiliary memory: \f$O(k)\f$ limbs
 *   - Output memory: \f$O(k)\f$ limbs per context field
 *
 * @param[out] ctx Context to initialize.
 * @param[in]  m   Modulus (\f$m \ge 2\f$; any parity).
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG, or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * P. D. Barrett [18], "Implementing the Rivest–Shamir–Adleman public
 * key encryption algorithm on a standard digital signal processor,"
 * Advances in Cryptology — CRYPTO '86, LNCS 263, Springer, 1987,
 * 311–323.
 *
 * @see rz_barrett_redc(), rz_mont_ctx_init()
 */
rabin_err_t rz_barrett_ctx_init(rz_barrett_ctx_t* ctx, const rz_t* m);

/**
 * @brief Free all rz_t storage held by a Barrett context.
 *
 * After this call the context must not be used until re-initialized.
 *
 * Complexity:
 *   - Time: \f$O(1)\f$
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(1)\f$
 *
 * @param[in,out] ctx Context to free.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR.
 */
rabin_err_t rz_barrett_ctx_clear(rz_barrett_ctx_t* ctx);

/**
 * @brief Barrett modular reduction: \f$r = x \bmod m\f$.
 *
 * Let \f$k =\f$ ctx->m.size, measured in 64-bit limbs (\f$b = 2^{64}\f$).
 *
 * Following the handbook's algorithm verbatim:
 *
 *   \f$q_1 = \lfloor x / b^{k-1} \rfloor,\quad q_2 = q_1 \cdot \mu,\quad
 *   q_3 = \lfloor q_2 / b^{k+1} \rfloor\f$
 *   \f$r_1 = x \bmod b^{k+1},\quad r_2 = (q_3 \cdot m) \bmod b^{k+1},\quad
 *   r = r_1 - r_2\f$
 *
 * then \f$r \gets r + b^{k+1}\f$ if \f$r < 0\f$, and finally \f$r \gets
 * r - m\f$ while \f$r \ge m\f$.
 *
 * For \f$b = 2^{64}\f$ and \f$x < b^{2k}\f$ one has
 * \f$0 \le x - q_3 m < 3m < b^{k+1}\f$, so \f$r_1 - r_2\f$ equals
 * \f$x - q_3 m\f$ exactly, the conditional add never fires, and the final
 * correction loop runs at most twice. The precondition \f$0 \le x <
 * b^{2k}\f$ is enforced (it bounds the correction loop); \f$x\f$ outside
 * this range is rejected rather than reduced slowly.
 *
 * \f$r\f$ may alias \f$x\f$ but must not alias any field of \f*ctx\f$.
 * The context is read-only, so it may be shared across threads.
 *
 * Complexity:
 *   - Time: \f$O(k^2)\f$ for the two multiplications, \f$O(k)\f$ for the
 * rest — no division
 *   - Auxiliary memory: \f$O(k)\f$ limbs (caller-local scratch)
 *   - Output memory: \f$O(k)\f$ limbs
 *
 * @param[out]    r   Result \f$x \bmod m\f$, in \f$[0, m)\f$; may alias
 * \f$x\f$.
 * @param[in]     x   Value to reduce (\f$0 \le x < b^{2k}\f$).
 * @param[in]     ctx Initialized Barrett context.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (negative \f$x\f$ or \f$x \ge b^{2k}\f$), or
 * RABIN_ERR_OUT_OF_MEMORY.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 14.42 (Barrett
 * reduction).
 *
 * @see rz_barrett_ctx_init(), rz_mod()
 */
rabin_err_t rz_barrett_redc(rz_t* r, const rz_t* x,
                            const rz_barrett_ctx_t* ctx);

/**
 * @brief Reduction modulo a special modulus \f$m = b^t - c\f$ or
 * \f$m = b^t + c\f$.
 *
 * Let \f$b = 2^{64}\f$, \f$t \ge 1\f$ the limb count of \f$b^t\f$, and
 * \f$0 \le c < b^t\f$ an \f$l\f$-limb offset (\f$l \le t\f$). With
 * \f$\mathrm{sign} < 0\f$ the modulus is \f$m = b^t - c\f$; with
 * \f$\mathrm{sign} > 0\f$ it is \f$m = b^t + c\f$ (Note 14.52).
 *
 * The reduction folds the high part back in: with
 * \f$q_0 = \lfloor x / b^t \rfloor\f$ and \f$r_0 = x \bmod b^t\f$, each
 * step forms \f$q_{i+1} = \lfloor q_i c / b^t \rfloor\f$ and
 * \f$r_{i+1} = (q_i c) \bmod b^t\f$ and accumulates
 * \f$r \gets r + r_{i+1}\f$ for \f$m = b^t - c\f$ (all terms positive,
 * since \f$b^t \equiv c\f$) or \f$r \gets r + (-1)^i r_{i+1}\f$ for
 * \f$m = b^t + c\f$ (alternating, since \f$b^t \equiv -c\f$).
 *
 * The precondition \f$2c \le b^t\f$ is enforced: it gives the geometric
 * decay \f$q_{i+1} \le q_i / 2\f$, so the fold loop runs
 * \f$O(\log q_0)\f$ times. Without it (c close to \f$b^t\f$, i.e. m tiny
 * relative to \f$b^t\f$) the quotients would shrink by only a
 * constant-ish additive amount per step and the loop would run
 * \f$O(q_0)\f$ times.
 *
 * The final normalization to \f$[0, m)\f$ is done with a single rz_mod()
 * instead of the handbook's repeated-subtraction loop — mathematically
 * identical, but bounded independently of how small \f$m\f$ is relative
 * to the accumulated \f$r\f$. For \f$m = b^t + c\f$ the accumulator may
 * be negative; the sign is normalized into \f$[0, m)\f$ as well.
 *
 * This generalizes the Goldilocks fold \f$2^{64} \equiv 2^{32} - 1\f$
 * used by u64_goldilock_red() (\f$t = 1\f$, \f$c = 2^{32} - 1\f$) to
 * arbitrary limb counts and signs.
 *
 * \f$r\f$ may alias \f*x\f$ or \f*c\f$ (all inputs are read before the
 * result is written).
 *
 * Complexity:
 *   - Time: \f$O(n \cdot l)\f$ for the fold multiplications plus one
 * rz_mod() for normalization (\f$n =\f$ x->size); the fold loop runs
 * \f$O(\log q_0)\f$ times by the \f$2c \le b^t\f$ decay
 *   - Auxiliary memory: \f$O(n)\f$ limbs
 *   - Output memory: \f$O(t)\f$ limbs
 *
 * @param[out] r      Result \f$x \bmod m\f$, in \f$[0, m)\f$; may alias
 * x or c.
 * @param[in]  x      Value to reduce (\f$x \ge 0\f$, any size).
 * @param[in]  c      Offset (\f$0 \le c < b^t\f$).
 * @param[in]  t      Limb count of \f$b^t\f$ (\f$t \ge 1\f$).
 * @param[in]  sign   \f$-1\f$ for \f$m = b^t - c\f$, \f$+1\f$ for
 * \f$m = b^t + c\f$.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR,
 * RABIN_ERR_INVALID_ARG (negative \f$x\f$ or \f$c\f$, \f$t = 0\f$,
 * \f$c \ge b^t\f$, \f$2c > b^t\f$, \f$m < 2\f$, or
 * \f$\mathrm{sign} = 0\f$), or RABIN_ERR_OUT_OF_MEMORY.
 *
 * @pre \f$x \ge 0\f$, \f$c \ge 0\f$, \f$c < b^t\f$, \f$2c \le b^t\f$,
 * \f$t \ge 1\f$, \f$b^t \mp c \ge 2\f$.
 *
 * @par Algorithm Reference:
 * Handbook of Applied Cryptography [2], Algorithm 14.47 and Note
 * 14.52.
 *
 * @see rz_mod(), rz_barrett_redc()
 */
rabin_err_t rz_mod_pow2c(rz_t* r, const rz_t* x, const rz_t* c, u64 t,
                         int sign);

/**
 * @brief Test whether a is a perfect square; if so, store the root in q.
 *
 * Applies cheap residue filters (mod 64, 63, 65, 11) before verifying
 * with an exact integer square root: \f$a\f$ is a square iff
 * \f$\lfloor\sqrt{a}\rfloor^2 = a\f$.
 *
 * @param[out] q Receives the square root (may be NULL).
 * @param[in]  a Value to test.
 *
 * @return true  If \f$a\f$ is a perfect square.
 * @return false If \f$a\f$ is not a square or \p a is NULL.
 *
 * @pre a > 0.
 *
 * @par Algorithm Reference:
 * H. Cohen [1], "A Course in Computational Algebraic Number Theory,"
 * Springer-Verlag, Berlin, 1993, p. 40, Algorithm 1.7.3.
 * @see rz_isqrt()
 */
bool rz_is_square(rz_t* q, const rz_t* a);

/**
 * @brief Test whether n is a prime power \f$p^k\f$ with \f$k \ge 1\f$; if so,
 * store the prime \f$p\f$ in \p p.
 *
 * Searches for \f$p\f$ among the prime divisors of
 * \f$\gcd(a^i - a, n)\f$ for increasing \f$i\f$, accepting a candidate that
 * passes the BPSW test (rz_bpsw()) and divides \f$n\f$ down to \f$1\f$.
 *
 * The search is capped at 10000 trials: a composite for which no
 * BPSW-verified prime divisor shows up within that many trials fails
 * closed (false) instead of looping forever.
 *
 * @param[out] p Receives the prime base (may be NULL).
 * @param[in]  n Value to test.
 *
 * @return true  If \f$n\f$ is a prime power.
 * @return false If \f$n\f$ is not a prime power, \f$n \le 1\f$, or \p n is
 * NULL.
 *
 * @par Algorithm Reference:
 * H. Cohen [1], "A Course in Computational Algebraic Number Theory,"
 * Springer-Verlag, Berlin, 1993, p. 40, Algorithm 1.7.4.
 * @see rz_bpsw()
 */
bool rz_is_prime_power(rz_t* p, const rz_t* n);

/**
 * @brief Negate a bignum: \f$r = -a\f$.
 *
 * Flips the sign flag; zero is always kept positive.
 *
 * Complexity:
 *   - Time: \f$O(n)\f$ where \f$n =\f$ a->size, \f$O(1)\f$ if \p r aliases
 * \p a
 *   - Auxiliary memory: \f$O(1)\f$
 *   - Output memory: \f$O(n)\f$ limbs
 *
 * @param[out] r Result storing \f$-a\f$. May alias \p a.
 * @param[in]  a Operand.
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR /
 * RABIN_ERR_OUT_OF_MEMORY.
 */
rabin_err_t rz_neg(rz_t* r, const rz_t* a);

#endif
