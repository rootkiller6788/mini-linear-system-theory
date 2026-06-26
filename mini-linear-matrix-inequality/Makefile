CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_lmi.c
TEST_BIN = build/test_lmi
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(patsubst examples/%.c,build/%,$(EXAMPLE_SRCS))

.PHONY: all builddir clean test examples demo

all: builddir build/liblmi.a

builddir:
	@mkdir -p build

build/liblmi.a: $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) build/*.o $(LDFLAGS)
	./$(TEST_BIN)

examples: all $(EXAMPLE_BINS)
	@echo All examples built.

build/%: examples/%.c
	$(CC) $(CFLAGS) -o $@ $< build/*.o $(LDFLAGS)

demo: examples
	@echo === Running lmi_demo ===
	./build/lmi_demo
	@echo === Running example2_schur ===
	./build/example2_schur
	@echo === Running example3_robust ===
	./build/example3_robust

clean:
	rm -rf build
