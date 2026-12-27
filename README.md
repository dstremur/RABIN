# RABIN

**RABIN** (Rapid Arithmetic for Big Integers and Number Theory) is a C library designed for arbitrary-precision arithmetic and number-theoretic algorithms.



> [!WARNING]
> This library is not safe for cryptography. It doesn't even attempt to be constant-time. If you seriously think about using this, you are definitely not smart enough to write your own crypto code.



## Features

- Arbitrary-precision integers and rationals
- Higher-level structs for arbitrary-precision matrices over $\mathbb{Z}$ and $\mathbb{Q}$, polynomials, and vectors
- Various number theory algorithms and primality tests
- Implementation of a provable prime generation algorithm including Pocklington certificate



## Plan

- [ ] Finish implementation of rationals
- [ ] General hardening of the library
- [ ] Implement all algorithms in [1]
- [ ] Optimize u64 NTT, add negacyclic variant, and implement Schönhage-Strassen
- [ ] Rename functions to `rbn_` ($\mathbb{Z}$), `rbq_` ($\mathbb{Q}$)
- [ ] Implement Frobenius primality test
- [ ] Write CUDA/HIP kernels for highly parallel operations
- ...



## Getting Started

### Prerequisites

- A C compiler, preferably `gcc`
- `make`
- `nasm` for the assembly kernels
- Optional: `gmp`, `flint` and the `openssl` CLI for cross-checking tests
  (tests requiring them are skipped when absent)

### Building from Source

```bash
git clone https://github.com/dstremur/RABIN.git
cd RABIN
make
```

## References

The `[1]`, `[2]`, … numbers cited in the Doxygen comments are listed in
[REFERENCES.md](REFERENCES.md) — the two textbooks up top, the original
papers behind them below.
