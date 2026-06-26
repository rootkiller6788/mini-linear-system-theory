CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
LIB = build/libpoleplacement.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_pole_placement.c
TEST_BIN = build/test_pole_placement
EXAMPLES_SRC = $(wildcard examples/*.c)
EXAMPLES_BIN = $(patsubst examples/%.c,build/ex_%,$(EXAMPLES_SRC))

all: builddir $(LIB)

builddir:
	@mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: builddir $(LIB)
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -lpoleplacement $(LDFLAGS)
	./$(TEST_BIN)

examples: builddir $(LIB) $(EXAMPLES_BIN)

build/ex_%: examples/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lpoleplacement $(LDFLAGS)
	@echo "Running $@"
	@./$@

demos: builddir $(LIB)
	$(CC) $(CFLAGS) -o build/demo demos/demo.c -Lbuild -lpoleplacement $(LDFLAGS)
	./build/demo

clean:
	rm -rf build
