CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
LIB = build/liblco.a
SRCS = src/lco_core.c src/lco_controllability.c src/lco_observability.c src/lco_gramian.c src/lco_canonical.c src/lco_decomposition.c src/lco_discrete.c src/lco_balanced.c
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_lco.c
TEST_BIN = build/test_lco
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(patsubst examples/%.c,build/%,$(EXAMPLE_SRCS))

.PHONY: all clean test examples demo

all: builddir $(LIB)

builddir:
	mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -llco $(LDFLAGS)
	./$(TEST_BIN)

examples: all $(EXAMPLE_BINS)
	@echo "All examples built."

build/%: examples/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -llco $(LDFLAGS)

demo: examples
	@echo "=== Running example1_controllability ==="
	./build/example1_controllability
	@echo ""
	@echo "=== Running example2_observability ==="
	./build/example2_observability
	@echo ""
	@echo "=== Running example3_kalman ==="
	./build/example3_kalman

clean:
	rm -rf build
