#ifndef BF_STR_H
#define BF_STR_H

/* Compare a C string with a string literal without strcmp, strncmp or a
 * hand-counted length.
 *
 *   BF_EQ(s, "get")          s is exactly "get"           (BF_EQ(s, "get"))
 *   BF_PREFIX(s, "--db=")    s starts with "--db="        (BF_PREFIX(s, "--db="))
 *   BF_EQN(p, n, "get")      the n bytes at p are "get"   (n == 3 && !memcmp(p, "get", 3))
 *
 * The literal's length is a compile-time constant, so the comparison is a
 * fixed-size memcmp that the compiler expands into one or two word loads and
 * a compare: no call, no loop, no strlen.  A fixed-size compare may read past
 * the end of a shorter `s`; that read is only taken when it stays inside the
 * page `s` starts on (a read that does not cross a page cannot fault), and it
 * is still exact: a shorter `s` has its terminator where the literal has a
 * non-zero byte, a longer one has a non-zero byte where the literal ends.
 * Strings near a page end, and builds under AddressSanitizer, use the scalar
 * compare.  A NULL `s` is simply not equal (strcmp would crash).
 *
 * The literal must be a string literal (the "" lit concatenation refuses
 * anything else at compile time) without embedded NUL bytes. */

#include <stddef.h>
#include <stdint.h>
#include <string.h>

#if defined(__has_feature)
#if __has_feature(address_sanitizer)
#define BF_STR_NO_OVERREAD 1
#endif
#endif
#if defined(__SANITIZE_ADDRESS__)
#define BF_STR_NO_OVERREAD 1
#endif

#define BF_STR_PAGE 4096u

/* Equality of len bytes, len a compile-time constant: overlapping word loads
 * XORed and ORed, so `len` 9..16 is two loads per side and no ordering work
 * (memcmp() == 0 still byte-reverses to compute an order it then discards). */
static inline __attribute__((always_inline)) uint64_t bf_str_ld8_(const char *p) { uint64_t v; memcpy(&v, p, 8); return v; }
static inline __attribute__((always_inline)) uint32_t bf_str_ld4_(const char *p) { uint32_t v; memcpy(&v, p, 4); return v; }
static inline __attribute__((always_inline)) uint16_t bf_str_ld2_(const char *p) { uint16_t v; memcpy(&v, p, 2); return v; }
static inline __attribute__((always_inline)) int bf_str_same_(const char *a, const char *b, size_t len) {
    if (len >= 8) {
        uint64_t d = 0;
        size_t i = 0;
        for (; i + 8 < len; i += 8) d |= bf_str_ld8_(a + i) ^ bf_str_ld8_(b + i);
        return (d | (bf_str_ld8_(a + len - 8) ^ bf_str_ld8_(b + len - 8))) == 0;
    }
    if (len >= 4) return ((bf_str_ld4_(a) ^ bf_str_ld4_(b)) | (bf_str_ld4_(a + len - 4) ^ bf_str_ld4_(b + len - 4))) == 0;
    if (len >= 2) return ((bf_str_ld2_(a) ^ bf_str_ld2_(b)) | (bf_str_ld2_(a + len - 2) ^ bf_str_ld2_(b + len - 2))) == 0;
    return len == 0 || a[0] == b[0];
}

static inline __attribute__((always_inline)) int bf_str_eq_(const char *s, const char *lit, size_t n) {
    if (!s) return 0;
#if !BF_STR_NO_OVERREAD
    if (n < 256 && __builtin_expect(((uintptr_t)s & (BF_STR_PAGE - 1)) <= BF_STR_PAGE - (n + 1), 1))
        return bf_str_same_(s, lit, n + 1);   /* n + 1: the terminator must match too */
#endif
    (void)n;
    return strcmp(s, lit) == 0;
}

static inline __attribute__((always_inline)) int bf_str_prefix_(const char *s, const char *lit, size_t n) {
    if (!s) return 0;
#if !BF_STR_NO_OVERREAD
    if (n < 256 && __builtin_expect(((uintptr_t)s & (BF_STR_PAGE - 1)) <= BF_STR_PAGE - n, 1))
        return bf_str_same_(s, lit, n);
#endif
    return strncmp(s, lit, n) == 0;
}

/* Bounded concatenation with snprintf's contract and none of its format
 * engine:
 *
 *   BF_CAT(buf, sizeof buf, root, "/", name, ".json")
 *     == snprintf(buf, sizeof buf, "%s/%s.json", root, name)
 *
 * Writes at most cap-1 bytes plus a terminator (nothing when cap is 0) and
 * returns the length the whole result needs, so `n >= cap` still means
 * "truncated".  A NULL piece is written as "(null)", as Darwin and glibc
 * printf do, so a lifted call produces the same bytes.  Each argument is
 * evaluated once.  Most of the estate's snprintf calls are this: a "%s"
 * copy or %s joins (7.4k of 8.9k on 2026-12-01). */
static inline __attribute__((always_inline)) int bf_cat_(char *dst, size_t cap, const void *const *v, size_t k) {
    size_t at = 0;
    for (size_t i = 0; i < k; i++) {
        const char *p = v[i] ? (const char *)v[i] : "(null)";
        size_t n = strlen(p);
        if (at + 1 < cap) {
            size_t room = cap - 1 - at;
            memcpy(dst + at, p, n < room ? n : room);
        }
        at += n;
    }
    if (cap) dst[at < cap ? at : cap - 1] = 0;
    return at > (size_t)0x7fffffff ? -1 : (int)at;
}
#define BF_CAT(dst, cap, ...) \
    bf_cat_((dst), (cap), (const void *const[]){__VA_ARGS__}, \
            sizeof((const void *const[]){__VA_ARGS__}) / sizeof(const void *))

#define BF_EQ(s, lit) bf_str_eq_((s), "" lit, sizeof(lit) - 1)
#define BF_PREFIX(s, lit) bf_str_prefix_((s), "" lit, sizeof(lit) - 1)
#define BF_EQN(p, n, lit) ((size_t)(n) == sizeof(lit) - 1 && bf_str_same_((p), "" lit, sizeof(lit) - 1))
/* The byte after a matched prefix: `if (BF_PREFIX(a, "--db=")) path = BF_AFTER(a, "--db=");` */
#define BF_AFTER(s, lit) ((s) + sizeof(lit) - 1)

#endif
