/*
 * bf_binfile.h — the Bonfyre binary-format family registry.
 *
 * Every file in the binary-format program shares one 32-byte header, all
 * fields little-endian:
 *
 *   [0-3]   u32 magic        one of the BF_MAGIC_* codes below
 *   [4-5]   u16 version      format version (1 for every live format)
 *   [6-7]   u16 flags        bit 0: body CRC-32 present (always 1 in v1)
 *   [8-11]  u32 header_len   32
 *   [12-19] u64 body_len     bytes after the header
 *   [20-23] u32 body_crc     IEEE CRC-32 of the body bytes
 *   [24-31] u32 reserved[2]  zero
 *
 * Readers must check, in order: file holds 32 bytes, magic is the expected
 * code, version is supported, header_len is 32, file holds header+body_len,
 * body CRC matches. Any failure is a refusal, never a partial read.
 */
#ifndef BF_BINFILE_H
#define BF_BINFILE_H

#include <stddef.h>
#include <stdint.h>
#include <string.h>

#include "bf_format_registry.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Live formats (.bfsig/.bfann from the second slice, .bfkin/.bfcas from
 * the third, .bfsp from the fourth — all five read and write through this
 * 32-byte header; no magics stay reserved). Codes come from the registry;
 * these names stay so no reader changes. */
#define BF_MAGIC_BSIG BF_FORMAT_U32_BFSIG
#define BF_MAGIC_BANN BF_FORMAT_U32_BFANN
#define BF_MAGIC_BKIN BF_FORMAT_U32_BFKIN
#define BF_MAGIC_BCAS BF_FORMAT_U32_BFCAS
#define BF_MAGIC_BFSP BF_FORMAT_U32_BFSP

/* "BFSG" is the exception that proves the framing split: .bfseg files exist
 * and read through bf_seg.c, but on the 12-byte prefix (bf_format.h), so
 * this parser still refuses the magic. */
#define BF_MAGIC_BFSG BF_FORMAT_U32_BFSEG

#define BF_BINFILE_VERSION 1u
#define BF_BINFILE_HDRLEN  32u
#define BF_BINFILE_FLAG_CRC 1u

static inline uint16_t bf_bin_rd16(const uint8_t *p) {
    return (uint16_t)((uint16_t)p[0] | ((uint16_t)p[1] << 8));
}
static inline uint32_t bf_bin_rd32(const uint8_t *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
           ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}
static inline uint64_t bf_bin_rd64(const uint8_t *p) {
    return (uint64_t)bf_bin_rd32(p) | ((uint64_t)bf_bin_rd32(p + 4) << 32);
}
static inline void bf_bin_wr16(uint8_t *p, uint16_t v) {
    p[0] = (uint8_t)v; p[1] = (uint8_t)(v >> 8);
}
static inline void bf_bin_wr32(uint8_t *p, uint32_t v) {
    p[0] = (uint8_t)v; p[1] = (uint8_t)(v >> 8);
    p[2] = (uint8_t)(v >> 16); p[3] = (uint8_t)(v >> 24);
}
static inline void bf_bin_wr64(uint8_t *p, uint64_t v) {
    bf_bin_wr32(p, (uint32_t)v); bf_bin_wr32(p + 4, (uint32_t)(v >> 32));
}

/* IEEE CRC-32 (poly 0xEDB88320), table built on first call. */
static inline uint32_t bf_bin_crc32(const uint8_t *data, size_t len) {
    static uint32_t tab[256];
    static int ready = 0;
    if (!ready) {
        for (uint32_t i = 0; i < 256; i++) {
            uint32_t c = i;
            for (int k = 0; k < 8; k++)
                c = (c & 1) ? (0xEDB88320u ^ (c >> 1)) : (c >> 1);
            tab[i] = c;
        }
        ready = 1;
    }
    uint32_t c = 0xFFFFFFFFu;
    for (size_t i = 0; i < len; i++)
        c = tab[(c ^ data[i]) & 0xFF] ^ (c >> 8);
    return c ^ 0xFFFFFFFFu;
}

/* Parsed header. body points into the caller's buffer. */
typedef struct {
    uint32_t magic;
    uint16_t version;
    uint16_t flags;
    uint64_t body_len;
    const uint8_t *body;
} bf_bin_header_t;

/*
 * Parse and verify a whole-file image. expected_magic is the format the
 * caller reads; the 12-byte-prefix sibling is refused even when expected.
 * Returns 0 on success, -1 on refusal with a reason in err.
 */
static inline int bf_bin_parse(const uint8_t *img, size_t img_len,
                               uint32_t expected_magic, bf_bin_header_t *out,
                               char *err, size_t err_size) {
#define BF_BIN_FAIL(msg) do { \
        if (err && err_size) { \
            strncpy(err, (msg), err_size - 1); err[err_size - 1] = 0; \
        } \
        return -1; \
    } while (0)
    if (!img || img_len < BF_BINFILE_HDRLEN)
        BF_BIN_FAIL("truncated file: shorter than the 32-byte header");
    uint32_t magic = bf_bin_rd32(img);
    if (magic != expected_magic)
        BF_BIN_FAIL("bad magic: not this format");
    if (magic == BF_MAGIC_BFSG)
        BF_BIN_FAIL("wrong framing: BFSG reads on the 12-byte prefix, not here");
    if (bf_bin_rd16(img + 4) != BF_BINFILE_VERSION)
        BF_BIN_FAIL("unsupported version");
    if (!(bf_bin_rd16(img + 6) & BF_BINFILE_FLAG_CRC))
        BF_BIN_FAIL("missing CRC flag: v1 files always carry a body CRC");
    if (bf_bin_rd32(img + 8) != BF_BINFILE_HDRLEN)
        BF_BIN_FAIL("bad header_len: must be 32");
    uint64_t body_len = bf_bin_rd64(img + 12);
    if (body_len > img_len - BF_BINFILE_HDRLEN)
        BF_BIN_FAIL("truncated file: body shorter than body_len");
    if (img_len != (size_t)(BF_BINFILE_HDRLEN + body_len))
        BF_BIN_FAIL("trailing bytes: file longer than header+body_len");
    uint32_t want = bf_bin_rd32(img + 20);
    uint32_t got = bf_bin_crc32(img + BF_BINFILE_HDRLEN, (size_t)body_len);
    if (want != got)
        BF_BIN_FAIL("CRC mismatch: body bytes do not match the header");
    out->magic = magic;
    out->version = bf_bin_rd16(img + 4);
    out->flags = bf_bin_rd16(img + 6);
    out->body_len = body_len;
    out->body = img + BF_BINFILE_HDRLEN;
    return 0;
#undef BF_BIN_FAIL
}

/* Fill a 32-byte header for a body the caller already holds. */
static inline void bf_bin_emit(uint8_t hdr[BF_BINFILE_HDRLEN],
                               uint32_t magic, uint16_t flags,
                               const uint8_t *body, uint64_t body_len) {
    memset(hdr, 0, BF_BINFILE_HDRLEN);
    bf_bin_wr32(hdr, magic);
    bf_bin_wr16(hdr + 4, BF_BINFILE_VERSION);
    bf_bin_wr16(hdr + 6, (uint16_t)(flags | BF_BINFILE_FLAG_CRC));
    bf_bin_wr32(hdr + 8, BF_BINFILE_HDRLEN);
    bf_bin_wr64(hdr + 12, body_len);
    bf_bin_wr32(hdr + 20, bf_bin_crc32(body, (size_t)body_len));
}

/* Human-readable 4cc name for a magic, for `info` output. */
static inline void bf_bin_magic_name(uint32_t magic, char out[5]) {
    out[0] = (char)(magic & 0xFF); out[1] = (char)((magic >> 8) & 0xFF);
    out[2] = (char)((magic >> 16) & 0xFF); out[3] = (char)((magic >> 24) & 0xFF);
    out[4] = 0;
}

#ifdef __cplusplus
}
#endif

#endif
