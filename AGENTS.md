# Project Overview
RABIN is a low-level C11 bignum library (arbitrary-precision integers, rationals, matrices, vectors, polynomials, number theory). High performance, zero external dependencies in the library itself. It is also a learning project aiming to implement as many algorithms as possible. `PLAN.md` is the active roadmap; phases are referenced from code and allowlists.

# Build & Test Commands
- **Build:** `make` → static lib `build/libbignum.a` + demo binary `build/bignum` (from `cmd/main.c`). Requires `nasm` (assembler kernels in `src/arch/`). `make clean` deletes all of `build/`.
- **Single test:** `make test_mul` (pattern rule `test_%` builds and runs one suite from `tests/`).
- **Fast suite (what to run after changes):** `make test_quick` — dependency-free subset, mirrors CI. `make test_complete` runs every available suite (~15 min).
- **API drift check:** `make check-api` — every `rz*`/`rq*`/`rmat*`/`rvec*`/`rpol*`/`u64*` identifier written call-style (`name(`) in `include/*.h` — including Doxygen cross-references — must be defined in the library, or listed in `tests/api_allow.txt` with a PLAN.md phase. Mentioning an unimplemented function as `foo()` in a header comment fails CI.
- **Sanitizers:** `make test-san` (ASan+UBSan, quick suite, separate build in `build/san`) or single: `make test-san TEST=test_mul`.
- **Valgrind:** `make test-valgrind TEST=test_mul` (separate no-AVX-512 build in `build/vg`; valgrind cannot emulate AVX-512).
- **Format:** `./format.sh` (clang-format over `src/`, `tests/`, `cmd/`, `include/` only). CI enforces it via `git diff --exit-code`, so run it before committing.
- **Dev shell:** `nix develop` provides gcc, gmp, flint, doxygen, openssl (`flake.nix`).

# CI (`.github/workflows/c-cpp.yml`)
Order: `make` → `make check-api` → `make test_quick` → GMP/OpenSSL cross-check tests; separate jobs for clang (`CC=clang`, needs libomp), format check, and `make test-san`. Code must build under both gcc and clang.

# Dependencies
- The library (`src/`, `include/`) and main binary must link with **zero external dependencies** (no GMP/FLINT/OpenSSL ever).
- Tests MAY cross-check against GMP, FLINT, and the `openssl` CLI when present; the Makefile probes for them and auto-skips those suites when absent (`test_openssl` shells out to `openssl prime`, never links libssl).

# Naming Conventions
- **Types:** `_t` suffix. Integers: `rz_t`; rationals: `rq_t`; integer matrices: `rmat_t`; rational matrices: `rmatq_t`.
- **Functions:** lowercase `snake_case` with domain prefixes (`rz_add`, `rmatq_invert`). Prefixes recognized by check-api: `rz`, `rmatq`, `rmat`, `rvec`, `rpol`, `rq`, `ec`, `u64`, `u128`.
- **Macros/Constants:** UPPERCASE with prefixes (`RABIN_SUCCESS`, `RZ_MAX`).
- **Signatures:** result/output arguments first, then inputs — Intel assembly order.

# Code Style & Architecture
- **Formatting:** Google-based clang-format with `BreakBeforeBraces: Linux` (Allman for functions, same-line for control statements). Use the formatter, don't hand-style.
- **Structure:** `include/` public API headers, `src/` implementation, `tests/` one binary per suite (`test_*.c`, shared `test_util.h`). Do not expose internal helpers in public headers (internal headers live in `src/`, e.g. `src/core/rz_internal.h`).
- **`src/` layout:** `core` (rz_t/rq_t core), `arch` (NASM elf64 kernels), `u64` (fixed-limb/Montgomery/NTT fast paths), `rns` (RNS arithmetic), `matrix`, `vector`, `poly`, `number_theory` (primality, factoring, Lucas, certificates), `utils`, `diag`.
- **AVX-512:** enabled at build time only when CPU + compiler support it; runtime dispatch via `__builtin_cpu_supports`. Sanitizer/valgrind builds force `-mno-avx512f`.
- **Aliasing:** many limb/u64-level functions require non-aliasing buffers ("must not alias"); check each function's `@pre` before assuming in-place is safe.

# C Coding & Safety Guidelines
- **Memory:** always check allocations; never leak on early returns or error paths.
- **Pointers:** validate all public API pointer inputs against NULL and return error codes.
- **Integers:** explicitly check overflow before allocations/buffer manipulation.
- **Errors:** report status via `rabin_err_t` return codes, never via printing. Printing belongs only in explicit output APIs (e.g., `rz_print()`-style functions).

# Doxygen Documentation Standards
- **Placement:** Doxygen comments live exclusively in `include/*.h`, not in `.c` files.
- **Structure:** `/** ... */` blocks; punchy descriptions; skip redundant lifecycle prose if standard-library rules apply.
- **Tags:** `@brief`; `@param[in]`/`@param[out]` for every parameter; `@return` must name the `rabin_err_t` outcome (e.g., "RABIN_SUCCESS on success, or RABIN_ERR_OUT_OF_MEMORY"); group preconditions into one `@pre` block.
- **Math:** `\f$ ... \f$` inline LaTeX; proper spacing (`\cdot a`, never `\cdota`).
- **References:** `@par Algorithm Reference:` at the bottom of a block to cite papers/algorithms/standards.
- **Cross-refs:** write function mentions with trailing `()` (e.g., `rz_add()`) for auto-linking — note this also makes check-api require the symbol. End blocks with `@see` for related functions.

# Agent Workflow Requirements
- Run `make test_quick` (and `make check-api` if headers changed) after any modification.
- If a test hangs or times out, STOP and ask the user for help — do not work around it.
- Keep changes scoped strictly to the requested feature or bug fix.
- `BUGS.md` holds a standing full-library audit task; treat its invariants (canonical residues in `[0, m)`, modular vs. integer division by two) as known bug-prone areas when touching modular arithmetic.
