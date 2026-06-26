CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude -I../../include
LDFLAGS = -lm
LIB = build/libtransfer_function_matrix.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))

.PHONY: all builddir clean test demo examples

all: builddir $(LIB)

builddir:
	@mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c | builddir
	$(CC) $(CFLAGS) -c $< -o $@

test: $(LIB)
	$(CC) $(CFLAGS) tests/test_tfm.c -Lbuild -ltransfer_function_matrix $(LDFLAGS) -o build/test_tfm.exe
	./build/test_tfm.exe

examples: ex1 ex2 ex3

ex1: $(LIB)
	$(CC) $(CFLAGS) examples/example1_siso.c -Lbuild -ltransfer_function_matrix $(LDFLAGS) -o build/ex1.exe
ex2: $(LIB)
	$(CC) $(CFLAGS) examples/example2_mimo.c -Lbuild -ltransfer_function_matrix $(LDFLAGS) -o build/ex2.exe
ex3: $(LIB)
	$(CC) $(CFLAGS) examples/example3_interconnect.c -Lbuild -ltransfer_function_matrix $(LDFLAGS) -o build/ex3.exe

demo: examples
	@echo "=== Ex1: SISO ===" && ./build/ex1.exe
	@echo "=== Ex2: MIMO ===" && ./build/ex2.exe
	@echo "=== Ex3: Interconnect ===" && ./build/ex3.exe

clean:
	rm -rf build
