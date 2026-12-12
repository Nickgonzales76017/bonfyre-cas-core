/*
 * cas_test.c: round-trip and integrity tests for the .bfcas chunk store.
 *
 * Covers: SHA-256 known-answer vectors, deterministic chunking, put/get
 * byte-exactness, copy-on-write snapshots, deduplication, and rejection of
 * a corrupted store file.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "bf_cas.h"

static int failures;

#define CHECK(cond, msg)                                                       \
    do {                                                                       \
        if (!(cond)) {                                                         \
            fprintf(stderr, "cas: FAIL: %s (line %d)\n", msg, __LINE__);       \
            failures++;                                                        \
        }                                                                      \
    } while (0)

/* Deterministic pseudo-random bytes (xorshift), so chunk cuts are stable. */
static void fill(uint8_t *buf, size_t n, uint64_t seed) {
    uint64_t x = seed ? seed : 88172645463325252ull;
    for (size_t i = 0; i < n; i++) {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        buf[i] = (uint8_t)(x >> 24);
    }
}

static void test_sha256(void) {
    char hex[65];
    bf_cas_hex((const uint8_t *)"", 0, hex);
    CHECK(strcmp(hex, "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855") == 0,
          "sha256 of empty input");
    bf_cas_hex((const uint8_t *)"abc", 3, hex);
    CHECK(strcmp(hex, "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad") == 0,
          "sha256 of abc");
    const char *two =
        "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq";
    bf_cas_hex((const uint8_t *)two, strlen(two), hex);
    CHECK(strcmp(hex, "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1") == 0,
          "sha256 of 448-bit message");
}

static void test_split(void) {
    size_t n = 200000;
    uint8_t *data = malloc(n);
    fill(data, n, 1);
    uint64_t count = bf_cas_split(data, n, NULL, NULL, 0);
    CHECK(count > 20, "200 KB splits into many chunks");
    uint64_t *offs = malloc(count * sizeof *offs);
    uint64_t *lens = malloc(count * sizeof *lens);
    uint64_t again = bf_cas_split(data, n, offs, lens, count);
    CHECK(again == count, "split is deterministic");
    uint64_t total = 0, expect_off = 0;
    int ok = 1;
    for (uint64_t i = 0; i < count; i++) {
        if (offs[i] != expect_off) ok = 0;
        if (lens[i] > BF_CAS_MAX_CHUNK) ok = 0;
        if (i + 1 < count && lens[i] < BF_CAS_MIN_CHUNK) ok = 0;
        total += lens[i];
        expect_off += lens[i];
    }
    CHECK(ok, "chunks are contiguous and within min/max bounds");
    CHECK(total == n, "chunk lengths sum to input length");
    CHECK(bf_cas_split(data, 0, NULL, NULL, 0) == 0, "empty input yields zero chunks");
    free(offs);
    free(lens);
    free(data);
}

static void test_store(const char *dir) {
    char path[512], err[256] = "";
    snprintf(path, sizeof path, "%s/test.bfcas", dir);

    size_t n = 100000;
    uint8_t *a = malloc(n);
    fill(a, n, 7);

    uint64_t snap1 = 0, snap2 = 0, snap3 = 0;
    bf_cas_put_stats_t st1, st2, st3;
    CHECK(bf_cas_put(path, "first", a, n, &snap1, &st1, err, sizeof err) == 0, "put first");
    CHECK(st1.fresh == st1.chunks && st1.reused == 0, "first put stores every chunk fresh");

    /* Same bytes again: new snapshot id, zero fresh chunks (dedup proof). */
    CHECK(bf_cas_put(path, "again", a, n, &snap2, &st2, err, sizeof err) == 0, "put duplicate");
    CHECK(snap2 != snap1, "duplicate put mints a new snapshot id");
    CHECK(st2.fresh == 0 && st2.reused == st2.chunks, "duplicate put stores no new chunks");

    /* Different bytes: older snapshot must still read back exactly. */
    uint8_t *b = malloc(n);
    fill(b, n, 99);
    CHECK(bf_cas_put(path, "other", b, n, &snap3, &st3, err, sizeof err) == 0, "put different");

    uint8_t *out = NULL;
    size_t out_len = 0;
    CHECK(bf_cas_get(path, "first", &out, &out_len, NULL, err, sizeof err) == 0, "get by name");
    CHECK(out_len == n && memcmp(out, a, n) == 0, "old snapshot reads back byte-exact after later writes");
    free(out);

    char idbuf[32];
    snprintf(idbuf, sizeof idbuf, "%llu", (unsigned long long)snap3);
    CHECK(bf_cas_get(path, idbuf, &out, &out_len, NULL, err, sizeof err) == 0, "get by id");
    CHECK(out_len == n && memcmp(out, b, n) == 0, "snapshot by id returns its own bytes");
    free(out);

    bf_cas_snap_t *snaps = NULL;
    uint64_t nsnaps = 0, nchunks = 0;
    CHECK(bf_cas_list(path, &snaps, &nsnaps, &nchunks, err, sizeof err) == 0, "list");
    CHECK(nsnaps == 3, "three snapshots recorded");
    bf_cas_snaps_free(snaps, nsnaps);

    /* Corrupt one byte in the middle: the reader must refuse the file. */
    FILE *f = fopen(path, "r+b");
    CHECK(f != NULL, "reopen store for corruption");
    if (f) {
        fseek(f, 0, SEEK_END);
        long size = ftell(f);
        fseek(f, size / 2, SEEK_SET);
        int c = fgetc(f);
        fseek(f, size / 2, SEEK_SET);
        fputc(c ^ 0x01, f);
        fclose(f);
        out = NULL;
        CHECK(bf_cas_get(path, "first", &out, &out_len, NULL, err, sizeof err) != 0,
              "corrupted store is rejected");
        free(out);
    }

    free(a);
    free(b);
}

int main(int argc, char **argv) {
    const char *dir = argc > 1 ? argv[1] : ".";
    test_sha256();
    test_split();
    test_store(dir);
    if (failures) {
        fprintf(stderr, "cas: %d check(s) failed\n", failures);
        return 1;
    }
    printf("cas: PASS (sha256 vectors, chunking, put/get, dedup, copy-on-write, corruption)\n");
    return 0;
}
