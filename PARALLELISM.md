# PARALLELISM.md — RABIN parallelization audit

**Status:** audit only — no code changes made. This file inventories every
module of the library and classifies each operation family by parallelization
potential: **OpenMP** (single node, within one call or across independent
items), **MPI** (across processes/nodes, batch sharding only), **GPU**
(optional separate build, batched kernels only), or **keep sequential**
(inherent dependence chain).

**Method:** every public function in `include/*.h` was traced to its
implementation in `src/`; loop structures were inspected directly (not just
docs). Line-level facts below were verified against the tree at the time of
this audit; function names are the stable reference.

**Scope note:** the library core must stay dependency-free. OpenMP is already
a hard build flag (`CFLAGS += -fopenmp`), so OpenMP work adds no new
dependency. GPU and MPI must remain **optional** build targets.

---

## 1. Current state

### 1.1 Existing OpenMP (4 sites, all in matrix/RNS code)

| Site | File | What it parallelizes | Notes |
|---|---|---|---|
| `rmat_mul` | `src/matrix/rmat_mul.c` | output elements, `collapse(2) schedule(dynamic)`, per-thread `rz_t` temps | The B→B_T transpose **before** the region is sequential — and `rmat_transpose` (already parallel) exists; quick win |
| `rmat_det_bareiss` | `src/matrix/rmat_det.c` | fraction-free elimination steps, per-thread temps, `omp_err` capture for in-region failures | `rmat_det` dispatches here when the RNS prime table is too small |
| `rmat_transpose` | `src/matrix/rmat_ops.c` | element scatter, `collapse(2)` | — |
| `rmat_det_rns` | `src/rns/rns.c` | one prime per iteration (`schedule(dynamic)`), per-thread aligned scratch, `u64_mat_det_optimized` per prime | `rmat_det`'s fast path |

The `omp_err` capture pattern in `rmat_det_bareiss` (errors cannot propagate
out of a region via `return`) is the house style for new parallel code —
reuse it.

### 1.2 GPU

`experimental/gpu/gpu_rns_math.cu` (71 lines, dormant, not built):
`gpu_mont_mul` (device-side u64 Montgomery reduction) and
`batched_rns_matmul_kernel` (grid.z = prime/batch index). Its README already
prescribes the right policy: separate `librabin_gpu`, never linked into the
core lib.

### 1.3 MPI

Nothing. No distribution layer exists; none is planned. See §5 for what
would actually be worth distributing.

### 1.4 Thread-aware infrastructure (already in place)

- **Scratch arena** (`src/core/rz_scratch.c`): `__thread` bump allocator —
  OpenMP threads get their own arena on first `rz_scratch_get()`. Safe by
  design; discipline: one block per call, release before re-entering.
- **Cached NTT contexts** (`src/u64/u64_ntt.c`): built lazily under a mutex,
  read-only after warmup — shareable across threads.
- **`rz_mont_ctx`** (`include/rz.h`): documented per-thread (mutable `tmp`
  scratchpad). Any parallel modexp/MR code must give each thread its own
  context (`rz_rabin_mont_ctx` already accepts one).
- **Global constants** `RZ_ZERO/ONE/TWO`: `rz_init_constants()` once, before
  spawning threads (documented in `include/rabin.h`).
- **Nested OpenMP**: existing regions are top-level; nested calls run
  single-threaded by default (documented). Keep new regions top-level.
- **RNG** (`src/utils/rzrand.c`): `rz_gen_random*` opens `/dev/urandom`
  *per call* — no shared state (thread-safe) but syscall-heavy. Parallel
  candidate generation should use per-thread fds or a userspace PRNG seeded
  from urandom.

### 1.5 Determinism rules (important for this library specifically)

- Exact integer `+`, `−`, `×` and `gcd` are associative/commutative →
  parallel reductions of exact `rz_t` values (e.g. `rvec_dot`, `rvec_norm`,
  `rmat_trace`, batched gcd) are **order-independent and safe**.
- `rq_t` normalization (gcd per pair) is order-independent per pair, but a
  *tree* reduction changes intermediate values — keep pair-wise semantics or
  verify equivalence before relying on it.
- **Ball arithmetic** (`rb_t`): radius rounding is per-op and charged;
  changing the *association order* of a series changes the accumulated
  charges. Parallelize only across independent items; if term-level
  parallelism is ever wanted for `rb_exp`/`rb_ln`/constants, compute terms
  in parallel but accumulate in a **fixed order**.
- Tests assert exact values → any parallel refactor must be
  bit-identical. Run suites with `OMP_NUM_THREADS` varied (1/2/4/8).

---

## 2. Classification criteria

| Approach | Use when | Never for |
|---|---|---|
| **OpenMP** | data-parallel work inside one call (rows, coeffs, limbs, butterflies) **or** independent items within one call (bases, candidates, primes, minors) | a single dependence chain (division digit loop, Euclid, square-and-multiply) unless operands are huge |
| **MPI** | campaigns: the *same* batch op over disjoint ranges across machines (prime searches, factor lists) | per-operation calls; anything needing shared bignums |
| **GPU** | batches ≥ ~10³–10⁴ items with enough arithmetic intensity to amortize PCIe (batched modexp, RNS-per-prime work, large NTT) | single small bignum ops; latency-bound one-offs |
| **Keep sequential** | inherent chain, or work below the overhead threshold (~1–10 µs per OpenMP region; parallelize only when single-threaded work ≳ 50 µs — *measure, don't guess*) | — |

---

## 3. Module inventory

Gain: H = high, M = medium, L = low. Effort: S = small, M = medium, L = large.

### 3.1 Core bignums (`src/core`) — mostly keep sequential; win at batch level

| Family | Functions | Axis | Rec | Gain | Effort | Notes |
|---|---|---|---|---|---|---|
| Add/sub/shift | `rz_add*`, `rz_sub*`, `rz_lshift*`, `rz_rshift*` | limb loops (some AVX-512 in logic only) | keep sequential | L | – | per-op work is small; OpenMP per limb only pays for ≳100k-limb operands |
| Bitwise logic | `rz_and/or/xor/not(+_scalar,+_avx512)` | limb chunks | keep sequential (already vectorized) | L | – | AVX-512 path already the right tool; OpenMP on top only for huge operands |
| Multiplication | `rz_mul`, `rz_sqr`, `rz_mul_school`, `rz_mul_fast`, `limbs_mul_karatsuba`, `limbs_sqr_karatsuba` | dispatch already: schoolbook → Karatsuba (`RZ_KARATSUBA_LIMIT`) → NTT (`RZ_NTT_LIMIT`, `rz_ntt_beats_karat`) | **threshold task-parallelism**: Karatsuba sub-products are independent (tasks) only above ~64k+ bits; NTT butterfly layers parallel for large n | M (huge operands only) | L | for normal sizes, win comes from *batching* many muls (RNS pipeline, modexp batches), not one mul |
| Division | `rz_divmod`, `rz_div`, `rz_mod`, `rz_div_exact`, `rz_newton_div` | quotient-digit chain / Newton iterations | **keep sequential** | – | – | Knuth D digits are dependent; Jebelean/Newton too. Batch many divisions by one divisor instead (RNS/primality paths) |
| Exponentiation | `rz_pow`, `rz_mont_exp`, `rz_mod_exp*` | square-and-multiply chain (fixed window w=4) | **keep sequential per op**; parallelize across bases/candidates (see §3.8) | – | – | the 16-entry window table precompute is trivially parallel but not worth it |
| sqrt / log | `rz_isqrt_heron`, `rz_ln`, `rz_log_2` | Heron / series iterations | keep sequential | – | – | batch across requests only |
| Modular inverse | `rz_mod_inverse` | Euclid chain | keep sequential | – | – | batch across candidates |
| Rationals | `rq_*` (add/sub/mul/div/inv/normalize/cmp) | per-op rz + gcd normalize | keep sequential per op; batch across rationals | L | S | normalization is the expensive part; no intra-op parallelism |
| Scratch / constants | `rz_scratch_*`, `rz_init_constants` | already thread-aware | none needed | – | – | — |

### 3.2 u64 fast paths (`src/u64`) — batch level + GPU

| Family | Functions | Axis | Rec | Gain | Effort | Notes |
|---|---|---|---|---|---|---|
| u64 modular arith | `u64_mod_pow`, `u64_mod_inverse`, `u64_barrett`, `u64_goldilock_red`, `u64_mul_goldilocks` | independent (base, exp, p) tuples | **OpenMP batch** over tuples; **GPU batch** (prototype exists) | H (batches ≥10⁴) | S/M | prime-gen candidates and MR bases are exactly this workload |
| u64 matrix det | `u64_mat_det`, `u64_mat_det_optimized` | batch over many small matrices | already parallelized one level up (`rmat_det_rns` per-prime loop); GPU candidate | M | S | — |
| u64 Montgomery | `u64_mont_*` | per-prime ctx | keep (ctx per thread) | – | – | — |
| u64 NTT | `u64_ntt_*` (Harvey DIF/DIT, golden/goldilocks/proth2) | butterfly stages (len=2..n, j<half); batch over transforms | **OpenMP per butterfly stage** only for large n; **GPU** for large n or transform batches; contexts already cache-friendly | M | M | TODO in `u64_ntt.c` (Gentleman–Sande forward) is orthogonal |

### 3.3 RNS (`src/rns`)

| Family | Functions | Axis | Rec | Gain | Effort | Notes |
|---|---|---|---|---|---|---|
| Transforms | `rmat_det_rns` | per prime | **already parallel** | – | – | model for the rows below |
| Import/export | `rns_import`, `rns_export`, `rns_add` | per prime loop | **OpenMP** per prime (same pattern as `rmat_det_rns`) | M | S | straightforward extension of existing code |
| Estimation | `rns_estimate_primes`, `rns_estimate_det` | per prime scan | keep sequential (cheap scans) | L | – | — |

### 3.4 Matrices over ℤ (`src/matrix`) — the richest OpenMP target

| Family | Functions | Axis | Rec | Gain | Effort | Notes |
|---|---|---|---|---|---|---|
| Mul | `rmat_mul` | output elements | **already parallel**; also fix its sequential B-transpose (call `rmat_transpose`) | – | S | quick win |
| Mul-adjacent | `rmat_mv`, `rmat_vm`, `rmat_hadamard` | output elements | **OpenMP** `collapse(2)` above size threshold (n ≳ 64–128) | M | S | same pattern as `rmat_mul` |
| Det | `rmat_det`, `rmat_det_bareiss` | — | **already parallel** (both routes) | – | – | — |
| Elimination | `rmat_elim_core`, `rmat_rank`, `rmat_rref`, `rmat_lu`, `rmat_is_singular` | per pivot column: pivot search (reduction) + **row updates below pivot** (`collapse(2)` over rows×cols) | **OpenMP row updates**; pivot search as parallel max/first reduction | H (n ≳ 64) | M | `rmat_rref` converts to `rmatq` (rq ops = heavy division per element) → biggest absolute win, but also biggest correctness surface; do `rmat_lu`/`rmat_elim_core` first |
| Solve | `rmat_solve` | elimination phase + **back-substitution per RHS column** (B is a matrix → columns independent) | **OpenMP** both phases | H | M | — |
| Cofactor family | `rmat_cofactor`, `rmat_adj`, `rmat_charpoly_adj`, `rmat_inv_unimodular` | n² independent minors/determinants | **OpenMP batch** over (i,j) — each is a self-contained det | H | S | embarrassingly parallel; per-thread `rmat_det`/Bareiss temps |
| Element-wise | `rmat_add`, `rmat_sub`, `rmat_scalar`, `rmat_div_exact_scalar`, `rmat_id`, `rmat_swap`, `rmat_hstack`, `rmat_vstack`, `rmat_swap_rows/cols` | elements | **OpenMP** above threshold | M | S | mirror `rmat_transpose` |
| Reductions | `rmat_trace`, `rmat_gcd_all`, predicates (`rmat_is_zero/identity/diagonal/symmetric/upper/lower`, `rmat_equal`) | elements; exact sums/gcds are order-independent | **OpenMP reduction** (trace/gcd_all safe per §1.5); predicates low priority (memory-bound, early-exit) | L–M | S | — |
| Pow | `rmat_pow` | repeated squaring — each squaring is a parallel `rmat_mul` | inherits (few iterations) | M | S | — |
| HNF | `rmat_hermite`, `hnf_euclid_step`, `rmat_hermite_mod_d`, `rmat_hermite_gcd` | column-sequential, but per-step **row loops** (m rows, Bezout/GCD per row) | **OpenMP row loops** within each column step | M | M | column order is fixed; parallelize inside steps only |
| HNF checks | `rmat_hnf_check_structure/transformation/unimodular`, `rmat_hnf_verify` | element-wise / batch dets | **OpenMP** | M | S | verification is batch-friendly |
| Smith | `rmat_smith` | diagonalization: sequential entry ops; inner row/col update loops | partial **OpenMP on row/col update loops**; batch across matrices | L–M | M | algorithm is inherently entry-sequential; don't oversell |
| LLL | `rmat_lll`, `rmat_lll_run`, `lll_*`, `hnf_with_transform`, `rmat_mlll` | size-reduction/GSO chain is sequential | **keep single-matrix sequential**; **OpenMP batch across many bases**; `hnf_with_transform` row loops parallelizable; deep-insertion/SSLLL variants = future research, not planned | M (batch) | M | `rmat_mlll` block element-wise ops parallelizable |
| Kernel | `rmat_kernel`, `rmat_kernel_lll`, `rmat_kernel_image` | elimination column loop + row updates | **OpenMP row updates** (same as elimination) | M | M | shares structure with `rmat_lll` internals |
| Float-ish | `rmat_linear_dependence`, `rmat_algebraic_relation` | elimination-based | same as elimination family | M | M | — |
| Lifecycle/I-O | `rmat_init/clear/copy/get/set/print*/to_string` | — | keep sequential (copy could parallelize for huge matrices; low value) | L | – | — |

### 3.5 Matrices over ℚ (`src/matrix`, `rmatq*`)

| Family | Functions | Axis | Rec | Gain | Effort | Notes |
|---|---|---|---|---|---|---|
| Det | `rmatq_det` | routes through `rmat_det_bareiss` on numerator matrix | **already parallel** (inherits) | – | – | verify at runtime |
| Element-wise | `rmatq_add/sub/mul/scalar/normalize/copy`, `rmatq_basic` constructors | elements (rq ops per element) | **OpenMP** above threshold | M | S | rq ops are heavy → good parallel payoff |
| Elimination | `rmatq_rank/rref/lu/solve` | per column: pivot + row updates (rq arithmetic) | **OpenMP row updates**; solve: per-RHS-column independence | H | M | same pattern as ℤ side; rq division dominates |
| Decompositions | `rmatq_cholesky`, `rmatq_inv` | sequential outer k, inner updates parallel | **OpenMP inner updates** | M | M | Cholesky inner triangle update is the target |
| Fincke–Pohst | `rmatq_fincke_pohst`, `fp_enum`, `fp_gram_entry`, `fp_column_norms`, `fp_permuted_gram`, `fp_cholesky_coeffs` | **enumeration tree**: `fp_enum` recurses per coordinate and scans candidate ranges linearly (`for (; lo<=hi; lo+=1)`) | **OpenMP tasks over subtrees** + **split range scans across threads** (each branch's [lo,hi] interval is independent) | H (large searches) | M | the linear range scan is a real hotspot for wide bounds; grammar/entry helpers are batch element-wise |

### 3.6 Vectors (`src/vector`)

| Family | Functions | Axis | Rec | Gain | Effort | Notes |
|---|---|---|---|---|---|---|
| Element-wise | `rvec_add/sub/neg/copy/set/append` | elements | **OpenMP** only above large sizes (vectors are usually small) | L | S | low priority; do it only if benchmarks show need |
| Reductions | `rvec_dot`, `rvec_norm` | elements; exact integer sum → order-independent | **OpenMP reduction safe** (§1.5) | L–M | S | same threshold caveat |
| I-O | `rvec_print*`, `rvec_to_string` | — | keep sequential | – | – | — |

### 3.7 Polynomials (`src/poly`)

| Family | Functions | Axis | Rec | Gain | Effort | Notes |
|---|---|---|---|---|---|---|
| Add/sub/derive | `rpol_add`, `rpol_sub`, `rpol_derive` | coefficient loops | **OpenMP** above degree threshold (~10³ coeffs) | L–M | S | — |
| Schoolbook mul | `rpol_mul_school` | double coeff loop | **OpenMP** over output coeffs / k-loops | M | S | — |
| NTT mul | `rpol_mul_ntt`, `rpol_mul_ntt_u64`, `rntt_cyclic_forward/inverse*` | butterfly stages; batch over polynomials | **OpenMP per stage** for large n; batch across polys (CRT/RNS paths) | M | M | see also §3.2 u64 NTT |
| GCD family | `rpol_gcd`, `rpol_xgcd`, `rpol_pseudo_div`, `rpol_div_exact`, `rpol_divmod` (rzfield) | Euclid/quotient chains | **keep sequential**; batch across polynomial pairs (e.g. content of many polys) | – | – | — |
| Content | `rpol_content`, `rpol_primitive_part`, `rpol_make_primitive` | per-coefficient gcd | **OpenMP batch** gcd per coeff + fixed-order tree reduce (gcd associative → safe) | M | S | — |
| Eval | `rpol_eval` | Horner chain | keep sequential per poly; **batch across points** (multi-eval) | M (batch) | S | — |
| CRT helpers | `rz_decompose`, `rz_recompose`, `rz_carry_propagation` | per chunk/prime | **OpenMP** per chunk (rides §3.3) | M | S | — |
| Lifecycle/I-O | init/clear/copy/trim/print/set | — | keep sequential | – | – | — |

### 3.8 Number theory (`src/number_theory`) — the biggest batch-parallel wins

| Family | Functions | Axis | Rec | Gain | Effort | Notes |
|---|---|---|---|---|---|---|
| Prime generation | `rz_gen_prime`, `rz_gen_safe_prime`, `rz_provable_prime(_inner)`, `rz_gen_provable_arithmetic`, `rz_gen_proth_primes`, `rns_gen_primes` | `while(true)`/`while(found<count)` candidate loops — **independent streams** | **OpenMP parallel candidate streams**: per-thread RNG (per-thread `/dev/urandom` fd or seeded PRNG), per-thread mont/BPSW ctx, collect+merge results (dedup for tables) | **H** | M | the single highest-value OpenMP target in the library; also the natural MPI shard unit (§5). Note `rz_gen_proth_primes` prints generated C source — keep that behavior at the merge point only |
| Primality tests | `rz_bpsw`, `rz_stronglucas`, `rz_is_prime_mr_deterministic`, `rz_rabin(_mont/_mont_ctx)`, `rz_lucas(_mod)`, `rz_check_lemma1`, `rz_is_prime_qft` | **bases/witnesses are independent** (each is a modexp/Lucas chain); lists of n independent | **OpenMP over bases** (per-thread `rz_mont_ctx` — `rz_rabin_mont_ctx` already takes one); batch over n for campaigns | **H** | M | BPSW = small-prime trial (sequential, cheap) + strong Lucas + MR bases → parallelize the base loops; `rz_gen_provable_arithmetic`'s `num_bases` loop likewise |
| QFT / Frobenius | `qft_select_parameters`, `rz_qft_core`, `rz_qft_deterministic`, `rz_is_prime_qft` | `c_val`/`b_val` search loops; batch over candidates | **OpenMP over search values / candidates** | M | M | `rz_qft_core` inner Lucas chain stays sequential per candidate |
| Generator search | `rz_find_gen(_fp/_proth)`, `rz_gen_proth_ntt` | candidate loops | **OpenMP over candidates** | M | S | — |
| NTT context build | `rntt_ctx_init*`, `rz_check_ntt_safety` | O(n) table builds | keep sequential (init-time cost); batch across contexts if ever needed | L | – | — |
| Factorization | `rz_factorize`, `rz_pollard_rho(_inner)`, `rz_trialdiv(_factor)`, `rz_pollard_p_minus_one(_stage_1)` | across numbers; **rho multi-seed** (`for attempt<iterations` — seeds independent), p-1 across B-bounds | **OpenMP**: batch over numbers + rho seed tasks; trial-division prime table scans stay sequential (early-exit dependent) | **H** (campaigns) | M | also the natural MPI shard unit (§5) |
| Certificates | `rzcert_verify`, `rzcert_verify_node` | **factor branches independent** (recursion per `q_cert`) | **OpenMP tasks over factors** when tree is large (depth/width above threshold); per-node work is small — don't task-parallelize tiny nodes | M | M | `rzcert_add_elem/get_*` trivial; `print_pocklington_cert` is output — sequential |
| Modular sqrt / CRT solve | `rz_tonelli_shanks`, `rz_cornacchia` | sequential per request; batch over requests | batch-level OpenMP | M (batch) | S | — |
| GCD family | `rz_gcd(_binary/_lehmer/_extended/_extended_lehmer)`, `rz_lcm` | Euclid chains sequential; **batches of pairs** independent (gcd associative → tree reduce safe) | batch OpenMP + fixed-order tree reduce | M | S | — |
| Field / poly-ring | `field_*`, `poly_ring_*`, `rpol_divmod`, `rpol_xgcd` | element-wise over coeffs for large polys; batch over field elements | coefficient-parallel OpenMP for large polys; batch otherwise | L–M | M | `field_inv` (Euclid) sequential; `field_pow` sequential per op |

### 3.9 Ball arithmetic (`src/ball`) — per-op sequential by design; batch only

| Family | Functions | Axis | Rec | Gain | Effort | Notes |
|---|---|---|---|---|---|---|
| Arithmetic | `rb_add/sub/mul/sqr/inv/div/sqrt/pow_u64` | exact rz core + rigor charges per op | **keep sequential per op** (charge order matters, §1.5); batch across independent evaluations | L | M | parallelizing association order would change radii — do not |
| Comparisons/relations | `rb_cmp`, `ball_*_cmp`, containment/predicate family | per-op | keep sequential | L | – | — |
| Constants | `rb_set_pi/ln2/e/gamma`, `pi_fixed`, `ln2_fixed`, `e_fixed`, `gamma_fixed`, `pack_units`, `const_get` | series term loops | term-level OpenMP **only with fixed-order accumulation** (terms independent, sum order must not change charges); cache (`const_get`) must stay thread-safe | M | M | lazy cache is shared mutable state — audit before any threading |
| AGM | `rb_agm` | convergence loop (sequential by nature) | keep sequential; batch across (a,b) pairs | L | S | — |
| Transcendentals | `rb_exp`, `rb_ln` | series + argument reduction | keep sequential per call; batch across points | L–M | M | same charge-order rule |
| I-O | `rb_print`, `rb_to_string`, `rb_get_decimal` | — | keep sequential | – | – | — |

### 3.10 Utils / misc (`src/utils`, `src/core/strparse*`, `src/diag`)

| Family | Functions | Rec | Notes |
|---|---|---|---|
| RNG | `rz_gen_random*`, `rz_read_full` | keep sequential per call, but **fix the per-call `open("/dev/urandom")`** before parallel prime-gen: per-thread cached fd or seeded userspace PRNG | prerequisite for §3.8 streams |
| String parse | `strpx_*`, `rq_parse_*` | keep sequential | — |
| Limb helpers | `rzlimb`, `limbs_*_raw` | internal; ride their callers | — |
| diag | `src/diag/perf_out.c`, `include/perf_out.h` | — | **both files are empty** — delete or land the POC before any perf work builds on it |

---

## 4. Explicit "do NOT parallelize" list (with reasons)

So future contributors don't re-derive this:

1. **`rz_divmod` / `rz_div` / `rz_mod`** — Knuth D quotient digits form a
   dependence chain (each digit's correction depends on the previous
   remainder); Newton reciprocal iterations likewise.
2. **`rz_pow` / `rz_mont_exp` / `rz_mod_exp*` / `u64_mod_pow`** —
   square-and-multiply chains. (Batch across bases instead.)
3. **`rz_gcd*` / `rz_lcm` single pair** — Euclid/binary-GCD chains.
   (Batch across pairs; gcd is associative so tree reduction is safe.)
4. **`rz_isqrt_heron`** — Heron iteration is a fixed-point chain.
5. **`rpol_gcd` / `rpol_xgcd` / `rpol_divmod` / `rpol_pseudo_div`** —
   Euclidean / quotient chains over coefficients.
6. **`field_inv`** — extended-Euclid chain.
7. **`rmat_lll` core loop** — size reduction and swaps depend on live GSO
   state (`dv`, `lam`); parallel variants (deep insertions) are research,
   not a pragma.
8. **`rmat_smith` entry operations** — inherently entry-sequential
   diagonalization (only the inner row/col update loops qualify).
9. **`rpol_eval` Horner** — sequential chain (multi-point batching instead).
10. **`rb_agm` / ball constant series convergence** — sequential dependence;
    ball charge accounting must keep a fixed association order.
11. **Any single small op** — OpenMP region overhead (~µs) exceeds the work
    for small matrices/polynomials/bignums. Thresholds in §2; measure first.
12. **Per-op GPU** — PCIe transfer dominates for anything below batch scale.

---

## 5. MPI — what would actually be worth distributing

RABIN has no distribution layer, and per-operation MPI is meaningless here.
The only sensible MPI usage is **sharding batch campaigns** across ranks:

| Campaign | Shard axis | Notes |
|---|---|---|
| Prime generation campaigns (`rz_gen_prime`, Proth, provable) | disjoint candidate ranges (k/c intervals) per rank; gather primes | needs a new range-based batch API first |
| Factorization campaigns (`rz_factorize` over a list) | one (or a few) numbers per rank | natural fit; rho is CPU-bound per number |
| Batched primality / certificate generation & verification | list of n per rank | pairs with Pocklington workflows |
| Batched RNS linear algebra | block-distribute matrices across ranks | **speculative** — heavy (CRT needs all residues), not recommended |

Prerequisites if ever pursued: thin batch entry points
(`rz_gen_prime_range(lo, hi, ...)`, `rz_factorize_list`, `rz_bpsw_list`) —
these are useful for OpenMP too, so build them in the OpenMP phase first;
an optional MPI build target that wraps them; no MPI in the core lib.

**Honest priority:** MPI is last. Single-node OpenMP captures ~all of the
realistic speedup for this library's workload sizes.

---

## 6. GPU — what to graduate from `experimental/gpu`

Policy (already stated in `experimental/gpu/README.md`): separate
`librabin_gpu` built with `nvcc`/`hipcc`, never linked into `libbignum.a`,
core stays dependency-free.

| Target | Basis | Batch requirement | Priority |
|---|---|---|---|
| Batched u64 Montgomery / `u64_mod_pow` / `u64_mod_inverse` | prototype `gpu_mont_mul` exists | ≥10⁴ (base,exp,p) tuples — prime-gen candidates, MR bases | **1** |
| Batched RNS matrix ops (det/matmul per prime) | prototype `batched_rns_matmul_kernel` exists (grid.z = prime) | ≥10² primes × n² elements | **2** |
| Large NTT (`rntt`/`u64_ntt` butterflies) | no prototype | n ≥ ~2¹⁶ coefficients, or transform batches | 3 |
| Multi-limb `rz_t` Montgomery REDC / mul | none | very large operands only; custom kernels needed | 4 (research) |

Requirements for any of these: batch APIs that keep data on device (or
pinned-memory staging), size thresholds to amortize PCIe, per-device context
management, and correctness cross-checks against the CPU path (extend the
GMP/FLINT cross-check test pattern).

---

## 7. Suggested phasing (when implementation is greenlit)

- **Phase A — cheap OpenMP wins (no API changes, no new headers):**
  1. `rmat_mul`: replace sequential B-transpose with `rmat_transpose` call.
  2. Element-wise matrix family: `rmat_mv/vm/hadamard/add/sub/scalar/
     div_exact_scalar/id/swap/hstack/vstack`, `rmatq_*` element-wise —
     `collapse(2)` above size thresholds, per-thread temps, `omp_err`
     pattern.
  3. `rmat_trace`, `rmat_gcd_all`, `rvec_dot/norm` parallel reductions
     (order-safe per §1.5).
  4. `rpol_add/sub/derive`, `rpol_content` (fixed-order gcd reduce).
- **Phase B — structural parallelism (bigger, needs care + benchmarks):**
  1. Elimination family: `rmat_lu`, `rmat_elim_core`, `rmat_rank`,
     `rmat_rref`, `rmat_solve` (incl. per-RHS-column), ℚ siblings,
     `rmatq_cholesky/inv` inner updates.
  2. Cofactor batch: `rmat_cofactor/adj/charpoly_adj/inv_unimodular`.
  3. HNF row-step loops; `rmat_kernel*` row updates; `rmat_hnf_verify`.
  4. Prime-gen parallel streams + RNG fd fix (§3.10) + merge/dedup.
  5. Primality base loops (BPSW/MR/strong Lucas/QFT/generator search) with
     per-thread mont ctx.
  6. Factorization: batch over numbers + rho seed tasks.
  7. `rzcert_verify` factor-branch tasks; Fincke–Pohst subtree tasks +
     range-split scans; RNS `import/export` per-prime loops; NTT batch
     transforms.
  8. New batch APIs (`*_list`/`*_range`) — **these touch `include/*.h`, so
     `make check-api` and the allowlist apply**.
- **Phase C — GPU:** optional `librabin_gpu` target, targets 1→2 above.
- **Phase D — MPI (optional, only if campaigns are actually wanted):**
  shard the Phase-B batch APIs.

Validation for every phase: `make test_quick` + `make test-san` +
`make test-valgrind` on touched suites; `OMP_NUM_THREADS` sweep (1/2/4/8)
with bit-identical output; benchmarks via `tests/bench_plot.h` + GMP/FLINT
ratio checks; `make check-api` if headers changed; `./format.sh` before
commit.

---

## 8. Open questions for the maintainer

1. Track this file in git, or gitignore it like `PLAN.md`/`BUGS.md`?
   (Default here: commit.)
2. Are batch APIs (`rz_gen_prime_range`, `rz_factorize_list`, …) wanted as
   public API? They unlock Phases B/D but grow the surface checked by
   `check-api`.
3. Is GPU (Phase C) actually desired, or is the prototype meant to stay
   dormant? Same for MPI (Phase D).
4. Should `rz_gen_proth_primes`' code-generation printing move out of the
   library into a tool (independent of parallelization, but it touches the
   same functions)?
