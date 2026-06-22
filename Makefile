# sml-ode build
#
#   make            build the test binary with MLton (default)
#   make test       build + run tests under MLton
#   make test-poly  run tests under Poly/ML (use-and-run; no link step)
#   make all-tests  run the suite under both compilers
#   make example    integrate the Lorenz attractor + render assets/lorenz.png
#   make clean      remove build artifacts
#
# Layout B (dependent only for the demo): the core integrators in src/ are
# basis-library-only and have NO dependencies.  The example/demo additionally
# vendors sml-plot (+ its sml-font/raster/image/color/inflate stack) under lib/
# to render the trajectory to PNG; that stack is referenced ONLY by the example
# build, never by the core library or the test suite.

MLTON      ?= mlton
POLY       ?= poly
BIN        := bin
LIBDIR     := lib/github.com/sjqtentacles
INFLATEDIR := $(LIBDIR)/sml-inflate
COLORDIR   := $(LIBDIR)/sml-color
IMAGEDIR   := $(LIBDIR)/sml-image
RASTERDIR  := $(LIBDIR)/sml-raster
FONTDIR    := $(LIBDIR)/sml-font
PLOTDIR    := $(LIBDIR)/sml-plot
TEST_MLB   := test/sources.mlb
SRCS       := $(wildcard src/* test/*.sml) $(TEST_MLB)
EXSRCS     := $(wildcard $(INFLATEDIR)/* $(COLORDIR)/* $(IMAGEDIR)/* \
                $(RASTERDIR)/* $(FONTDIR)/* $(PLOTDIR)/*)

.PHONY: all test poly test-poly all-tests example clean

all: $(BIN)/test-mlton

example: $(BIN)/demo
	mkdir -p assets
	./$(BIN)/demo

$(BIN)/demo: $(SRCS) $(EXSRCS) examples/demo.sml examples/sources.mlb | $(BIN)
	$(MLTON) -output $@ examples/sources.mlb

$(BIN)/test-mlton: $(SRCS) | $(BIN)
	$(MLTON) -output $@ $(TEST_MLB)

test: $(BIN)/test-mlton
	$(BIN)/test-mlton

# Poly/ML has no native .mlb support; the suite runs at top level and exits on
# its own.  The core library is basis-only, so we just load the ode sources,
# then the harness/helpers, then the test driver, in dependency order.
poly test-poly:
	printf 'use "src/ode.sig";\nuse "src/ode.sml";\nuse "test/harness.sml";\nuse "test/support.sml";\nuse "test/test_euler.sml";\nuse "test/test_rk4.sml";\nuse "test/test_rk45.sml";\nuse "test/entry.sml";\nuse "test/main.sml";\n' | $(POLY) -q --error-exit

all-tests: test test-poly

$(BIN):
	mkdir -p $(BIN)

clean:
	rm -f $(BIN)/test-mlton $(BIN)/demo
