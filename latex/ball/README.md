# Ball Arithmetic Treatise

A mathematical treatise on the ball arithmetic layer (`rb_t`) of the
RABIN bignum library: rigorous midpoint–radius real arithmetic built
on the exact integer core (`rz_t`).

## Layout

| File | Content |
|---|---|
| `ball.tex` | main document: preamble, title, TOC, bibliography |
| `ch01`–`ch11` | chapters (introduction → policy) |
| `appA-api.tex` | API summary |
| `appB-usage.tex` | build, first program, figure regeneration |
| `treatise_demo.c` | regenerates every captured demo output |
| `muller_trace.c` | regenerates the Muller-recurrence trace |
| `Makefile` | `make` / `make clean` / `make demo` |

Note: `latex/` itself is git-ignored Doxygen output; this folder is
kept separate so the treatise can be committed independently.

## Build

Requires LuaLaTeX (texlive) and a C compiler for the demos.

```sh
make            # -> ball.pdf (run latexmk twice for TOC/refs; make handles it)
make demo       # compile the demo programs against ../../build/libbignum.a
```

All numerical output quoted in the PDF is produced by `treatise_demo`
and `muller_trace` (Appendix B), or by the repository's own suite:

```sh
make test_rump  # from the repository root
```