#ifndef RZ_INTERNAL_H
#define RZ_INTERNAL_H

/*
 * Internal helpers for the rz (integer) module.
 *
 * These are NOT part of the public RABIN API. Public mathematical
 * functions never allocate the outer rz_t struct (Caller Allocates);
 * they only grow the limb buffer of an already-initialized output
 * through rz_alloc().
 */

#include <stddef.h>

#include "../../include/rz.h"

/**
 * @brief Grow the limb buffer of an initialized rz_t in place.
 *
 * Grows exponentially (doubling capacity) unless a larger capacity is
 * requested. Newly allocated limbs are zeroed. The logical size is not
 * changed.
 *
 * @param[in,out] r rz_t whose limb buffer grows.
 * @param[in]     capacity Minimum number of limbs to hold.
 *
 * @return RABIN_SUCCESS on success, or RABIN_ERR_NULL_PTR if r is NULL,
 *         or RABIN_ERR_OUT_OF_MEMORY if the realloc fails.
 */
rabin_err_t rz_alloc(rz_t* r, u64 capacity);

/**
 * @brief Read exactly len bytes from fd, retrying on EINTR and short reads.
 *
 * A single read() from /dev/urandom or a pipe may return fewer bytes than
 * requested (or fail with EINTR); callers that need a full buffer would
 * otherwise silently read uninitialized memory. Implemented in
 * src/utils/rzrand.c.
 *
 * @param[in]    fd  Open file descriptor to read from.
 * @param[out]   buf Buffer of at least len bytes.
 * @param[in]    len Number of bytes to read.
 *
 * @return RABIN_SUCCESS if all len bytes were read, otherwise
 *         RABIN_ERR_INVALID_ARG (error or EOF before len bytes).
 */
rabin_err_t rz_read_full(int fd, void* buf, size_t len);

#endif
