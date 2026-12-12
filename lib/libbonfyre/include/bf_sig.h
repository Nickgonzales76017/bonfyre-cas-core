/*
 * bf_sig.h — .bfsig: the per-item coverage sidecar.
 *
 * One fixed-size record per item, computed at ingest from the item text:
 *
 *   u64 item_id            caller-assigned id (stable across rewrites)
 *   u64 text_len           bytes of source text (informational)
 *   u64 simhash            64-bit SimHash over word tokens
 *   u32 minhash[128]       128 MinHash values, 16 bands x 8 rows
 *   u8  hll[256]           HyperLogLog, p=8 (256 registers)
 *   u64 rare[16]           bottom-16 distinct token hashes ("rare sketch")
 *
 * Record size is 920 bytes. File body is u64 count followed by count
 * records in id order. The family header (bf_binfile.h) carries magic
 * "BSIG", version 1, and a CRC-32 over the body.
 *
 * Chosen constants (fixed by v1, documented here, not tunable):
 * - MinHash: 128 values in 16 bands of 8 rows; band-match threshold sits
 *   near Jaccard 0.7, so a band hit is strong evidence of near-duplicate
 *   text while the rare sketch catches looser sharing.
 * - HLL: p=8. Small enough (256 bytes) to inline per item, accurate to a
 *   few percent on the short texts one item carries.
 * - Rare sketch: the 16 smallest distinct FNV-1a token hashes. Shared rare
 *   content shows up as sketch overlap without a full token comparison,
 *   which is the cross-source duplicate/coverage key the archive lacks:
 *   "which items share rare content" is an index lookup, not a scan.
 *
 * Candidate generation: bf_sig_cand_build sorts one (band_key, row) entry
 * per band and one (rare_hash, row) entry per sketch slot; bf_sig_query
 * then yields candidate ids by sorted lookup only. The caller rescores
 * just the candidates with bf_sig_jaccard / bf_sig_hamming. Nothing here
 * reads the source texts back.
 *
 * cannot infer: sketch overlap -> the items share a subject (tokens are
 * not meaning); a SimHash distance -> a relevance order; HLL equality ->
 * equal texts.
 */
#ifndef BF_SIG_H
#define BF_SIG_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define BF_SIG_MINHASH_N 128
#define BF_SIG_BANDS 16
#define BF_SIG_BAND_ROWS 8
#define BF_SIG_HLL_P 8
#define BF_SIG_HLL_REGS 256
#define BF_SIG_RARE_K 16
#define BF_SIG_REC_SIZE 920

typedef struct {
    uint64_t id;
    uint64_t text_len;
    uint64_t simhash;
    uint32_t mh[BF_SIG_MINHASH_N];
    uint8_t hll[BF_SIG_HLL_REGS];
    uint64_t rare[BF_SIG_RARE_K];
} bf_sig_t;

typedef struct {
    bf_sig_t *recs;
    uint64_t n;
} bf_sig_vec_t;

/* Build one record from raw text. Deterministic: same bytes in, same
 * record out. Returns 0 on success. */
int bf_sig_build(uint64_t id, const uint8_t *text, size_t len, bf_sig_t *out);

/* Write count records (id order) to path with the BSIG header. The write
 * goes to path.tmp and is renamed over path after a CRC pass, so a reader
 * never sees a half file. Returns 0 on success, -1 with err set. */
int bf_sig_write(const char *path, const bf_sig_t *recs, uint64_t n,
                 char *err, size_t err_size);

/* Read and verify a .bfsig file. Refuses bad magic, version, truncation,
 * trailing bytes, and CRC mismatch. Returns 0 on success, -1 with err. */
int bf_sig_read(const char *path, bf_sig_vec_t *out, char *err, size_t err_size);
void bf_sig_vec_free(bf_sig_vec_t *v);

/* Pairwise measures over two records. */
int bf_sig_hamming(uint64_t a, uint64_t b);
double bf_sig_jaccard(const bf_sig_t *a, const bf_sig_t *b);
double bf_sig_hll_estimate(const bf_sig_t *s);
int bf_sig_rare_overlap(const bf_sig_t *a, const bf_sig_t *b);

/* Candidate index over one open sidecar: band table plus rare-sketch
 * inverted index, both as sorted arrays (no hash tables, no text). */
typedef struct bf_sig_candb bf_sig_idx_t;
bf_sig_idx_t *bf_sig_cand_build(const bf_sig_vec_t *v);
void bf_sig_cand_free(bf_sig_idx_t *idx);

typedef struct {
    uint64_t id;      /* candidate item id */
    double jaccard;   /* MinHash estimate over the full 128 values */
    int hamming;      /* SimHash distance */
    int band_hits;    /* bands the pair shares */
    int rare_overlap; /* rare-sketch slots the pair shares */
} bf_sig_cand_t;

/*
 * Yield candidate ids for query without rescoring the file: union of
 * band-table hits and rare-sketch hits, each rescored exactly once and
 * returned best-first by (band_hits, rare_overlap, jaccard, -hamming).
 * skip_id excludes the query's own row (pass UINT64_MAX to keep all).
 * Returns the number of candidates (at most cap); *dropped counts ids
 * left out because cap was too small.
 */
size_t bf_sig_query(const bf_sig_idx_t *idx, const bf_sig_t *query,
                    uint64_t skip_id, bf_sig_cand_t *out, size_t cap,
                    size_t *dropped);

/*
 * The same candidates, but only pairs clearing (band_hits >= band_min
 * or rare_overlap >= rare_min), and only those pairs rescored. A counting
 * pass over the posting runs yields exact band and rare counts per row
 * (one band entry per row per band, distinct sketch slots), so nothing
 * that could clear the thresholds is missed and rows that cannot are
 * never rescored. Ordering, skip_id proof, cap and *dropped match
 * bf_sig_query exactly; with band_min = rare_min = 0 the two agree
 * row for row. Built for batch neighbor extraction, where rescoring a
 * 100,000-row union to keep 8 would take the afternoon.
 */
size_t bf_sig_query_thresh(const bf_sig_idx_t *idx, const bf_sig_t *query,
                           uint64_t skip_id, int band_min, int rare_min,
                           bf_sig_cand_t *out, size_t cap, size_t *dropped);

#ifdef __cplusplus
}
#endif

#endif
