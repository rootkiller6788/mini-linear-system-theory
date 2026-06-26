CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -Wno-misleading-indentation -O2 -Iinclude
LDFLAGS = -lm
AR = ar
LIB = build/liblqr.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_lqr.c
TEST_BIN = build/test_lqr
EXAMPLE_SRCS = $(wildcard src/*.c)
EXAMPLE_BINS = $(patsubst examples/%.c,build/%,$(EXAMPLE_SRCS))

.PHONY: all builddir clean test examples demo

all: builddir $(LIB)

builddir:
	mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -llqr $(LDFLAGS)
	./$(TEST_BIN)

examples: all $(EXAMPLE_BINS)
	@echo All examples built.

build/%: examples/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -llqr $(LDFLAGS)

demo: examples
	for f in $(EXAMPLE_BINS); do echo "=== $$f ==="; ./$$f; echo; done

clean:
	rm -rf build
