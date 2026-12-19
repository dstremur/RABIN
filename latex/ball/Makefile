# ball.tex — typeset the ball-arithmetic treatise (LuaLaTeX required)
#
#   make        build ball.pdf
#   make clean  remove all build artifacts
#   make demo   compile the treatise demo programs against the library

PDF  = ball.pdf
TEX  = ball.tex
SRC  = $(TEX) $(wildcard *.tex)

.PHONY: all clean demo

all: $(PDF)

$(PDF): $(SRC)
	latexmk -lualatex -interaction=nonstopmode -halt-on-error $(TEX)

clean:
	latexmk -C $(TEX) 2>/dev/null || true
	rm -f ball.pdf *.aux *.bbl *.toc *.lof *.log *.fls *.fdb_latexmk *.out

# Regenerate the captured outputs quoted in the treatise.
# Run from the repository root (paths assume latex/ball/).
demo: treatise_demo.c muller_trace.c
	cc -O2 -std=c11 -I ../../include -o /tmp/treatise_demo \
	   treatise_demo.c ../../build/libbignum.a -lm
	cc -O2 -std=c11 -I ../../include -o /tmp/muller_trace \
	   muller_trace.c ../../build/libbignum.a -lm
	@echo "built /tmp/treatise_demo and /tmp/muller_trace"