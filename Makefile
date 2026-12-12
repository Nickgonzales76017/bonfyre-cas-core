CC ?= cc
CFLAGS ?= -O2 -Wall -Wextra -Werror -std=c11
CFLAGS += -D_POSIX_C_SOURCE=200809L -Ilib/libbonfyre/include

LIB := lib/libbonfyre
OBJS := bf_cas.o bf_kin.o bf_seg.o bf_sig.o bf_sha256.o
TEST := cas_test

.PHONY: all test clean
all: libbfcas.a

bf_%.o: $(LIB)/bf_%.c
	$(CC) $(CFLAGS) -c $< -o $@

bf_sha256.o: $(LIB)/src/bf_sha256.c
	$(CC) $(CFLAGS) -c $< -o $@

libbfcas.a: $(OBJS)
	ar rcs $@ $(OBJS)

$(TEST): tests/cas_test.c libbfcas.a
	$(CC) $(CFLAGS) -o $@ tests/cas_test.c libbfcas.a

test: $(TEST)
	d=$$(mktemp -d) && ./$(TEST) "$$d"; rc=$$?; rm -rf "$$d"; exit $$rc

clean:
	rm -f $(OBJS) libbfcas.a $(TEST)
