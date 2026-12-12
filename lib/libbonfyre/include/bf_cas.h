/*
 * bf_cas.h — .bfcas: the content-addressed chunk store.
 *
 * The estate keeps whole copies of things it already holds: cms.db copies
 * pile up beside the live database and crawled archives are never pruned.
 * This file keeps each distinct byte run once. Writes split input with
 * content-defined chunking (a documented FastCDC equivalent: Gear hash,
 * two-level normalized masks, fixed v1 sizes below), address every chunk
 * by the SHA-256 of its bytes, and record snapshots — immutable, ordered
 * chunk lists — over the shared chunk table. A snapshot is copy-on-write
 * by construction: later puts add chunks and snapshot records, never edit
 * or move a byte an older snapshot names, so reading an old snapshot after
 * newer writes returns its exact bytes.
 *
 * Chunker (frozen by v1): min 512 B, average 2 KiB, max 8 KiB; a cut lands
 * past min when the normalized Gear hash fires, and unconditionally at max.
 * Empty input yields zero chunks. Chunking is pure (bf_cas_split) and
 * deterministic: same bytes in, same cuts out, on any host.
 *
 * File body (after the bf_binfile.h header, magic "BCAS", version 1):
 *   u64 n_chunks, u64 n_snaps, u64 data_bytes, u64 flags(0)
 *   chunk table: n * { u8 hash[32], u64 offset, u64 len }
 *     offsets are from the body start; rows sort by hash bytes
 *   data region: the chunk bytes, concatenated in table order
 *   u64 snap_count (= n_snaps), then per snapshot, in id order:
 *     u64 snap_id, u64 total_len, u64 nchunks, u64 name_len,
 *     name bytes, zero pad to 8, then nchunks * u8 hash[32]
 *
 * v1 keeps the whole store in one file and rewrites it through path.tmp +
 * rename on every put; there is no garbage collection (unreferenced chunks
 * stay) and chunks are stored raw — trained zstd dictionaries were
 * considered for this slice and deliberately left out (see known_gap in the
 * atlas entry): fitting them means a dictionary record and a per-chunk
 * codec byte the format does not have yet.
 *
 * cannot infer: shared chunks -> shared meaning (bytes coincide, subjects
 * may not); a snapshot -> the live source (it is a reading at put time);
 * an address -> secrecy (content addressing is deduplication, not hiding).
 */
#ifndef BF_CAS_H
#define BF_CAS_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define BF_CAS_VERSION 1u
#define BF_CAS_HASH_SIZE 32
#define BF_CAS_MIN_CHUNK 512
#define BF_CAS_AVG_CHUNK 2048
#define BF_CAS_MAX_CHUNK 8192
#define BF_CAS_MAX_FILE (512u << 20) /* readers refuse bigger stores */
#define BF_CAS_MAX_BLOB (128u << 20) /* one put refuses bigger inputs */

/*
 * Split data into content-defined chunks. Writes up to cap (offset, length)
 * pairs and returns the full chunk count (call once with cap 0 to size).
 * Pure and deterministic.
 */
uint64_t bf_cas_split(const uint8_t *data, size_t len, uint64_t *offs,
                      uint64_t *lens, size_t cap);

typedef struct {
    uint64_t chunks;  /* chunks the input split into */
    uint64_t fresh;   /* chunks the store did not already hold */
    uint64_t reused;  /* chunks deduplicated against the store */
    uint64_t bytes;   /* input bytes */
} bf_cas_put_stats_t;

/*
 * Put a blob under name, creating the store when missing. Always mints a
 * new snapshot id, even for bytes an older snapshot already names (fresh
 * stays 0 then: the dedup proof). The store is rewritten through path.tmp
 * + rename. stats and snap_out may be NULL. Returns 0, or -1 with err.
 */
int bf_cas_put(const char *store_path, const char *name, const uint8_t *data,
               size_t len, uint64_t *snap_out, bf_cas_put_stats_t *stats,
               char *err, size_t err_size);

typedef struct {
    uint64_t id;
    uint64_t total_len;
    uint64_t nchunks;
    char *name; /* malloc'd */
} bf_cas_snap_t;

void bf_cas_snaps_free(bf_cas_snap_t *snaps, uint64_t n);

/*
 * Reassemble a snapshot. snap_ref is a decimal id or a name (a name takes
 * the newest snapshot carrying it). snap_out takes the resolved id unless
 * NULL. The bytes are malloc'd (1 byte, never NULL, for empty snapshots).
 * Returns 0, or -1 with err; refuses bad magic, version, truncation,
 * trailing bytes and CRC mismatch like every family reader.
 */
int bf_cas_get(const char *store_path, const char *snap_ref, uint8_t **data_out,
               size_t *len_out, uint64_t *snap_out, char *err, size_t err_size);

/* List snapshots in id order. *n_chunks takes the chunk-table size unless
 * NULL. Returns 0, or -1 with err. */
int bf_cas_list(const char *store_path, bf_cas_snap_t **out, uint64_t *n_out,
                uint64_t *n_chunks, char *err, size_t err_size);

/* SHA-256 of bytes, for CLI digests (lowercase hex, 64 chars + NUL). */
void bf_cas_hex(const uint8_t *data, size_t len, char hex[65]);

#ifdef __cplusplus
}
#endif

#endif
