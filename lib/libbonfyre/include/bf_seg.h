/* bf_seg.h — .bfseg: an immutable inverted-index segment over kept items.
 *
 * One .bfseg file holds what the item archive's per-row FTS5 triggers
 * maintain: a term dictionary, one posting list per term, and the per-item
 * field lengths BM25 needs. It is built once from the archive, never
 * updated in place -- a new reading lands in a new segment, and segments
 * merge -- which matches the archive invariant that nothing is ever
 * removed. The document frequencies the page renderer used to count per
 * request (one MATCH per word) are a stored lookup here (bf_seg_df).
 *
 * Layout (all integers little-endian; the first 12 bytes are the shared
 * bf_format.h prefix):
 *   header (96 bytes): magic "BFSG", u32 version=1, u32 header_len=96,
 *     u32 field_count=4, u32 doc_count, u32 term_count, f32 avgdl[4],
 *     u64 dict_offset, u64 postings_offset, u64 docs_offset, u64 build_unix,
 *     u32 flags, u32 reserved[5]
 *   docs table: u32 count, then per document a varint rowid and 4 varint
 *     field lengths (title, body, by, publisher, in tokens)
 *   term dictionary: a minimal finite-state transducer over the sorted
 *     terms mapping each term to its ordinal: u32 state_count, then per
 *     state an i32 final output (-1 when the state accepts nothing), a u32
 *     transition count, then (u8 byte, u32 target) transitions; state 0 is
 *     the root
 *   postings: u32 term_count, u64 offsets[term_count], then per term:
 *     u32 ndocs, u32 nblocks, per-block (u32 start, u32 count,
 *     u32 max_tf[4], u32 min_total) block-max bounds, an Elias-Fano coded
 *     ascending docid sequence, and per document a u8 field mask plus one
 *     varint term frequency per set field
 *
 * Ranking is FTS5's BM25 exactly: one evaluation per term over the whole
 * row (k1=1.2, b=0.75, idf ln((N-df+0.5)/(df+0.5)) floored at 1e-6, field
 * weights scaling the term frequency, row length against the table's mean
 * row length), so a segment answers the archive's word ranking in the same
 * order the triggers-backed index does. Queries run
 * block-max top-k: a block whose bound cannot enter the top k is never
 * scored. Segments query as one (bf_seg_query_multi, global idf) or merge
 * into one (bf_seg_merge); both agree exactly.
 *
 * cannot infer: a segment -> the archive's current rows (it is a reading at
 * a build time; rows read later need a newer segment); a score -> meaning
 * (it is BM25 over four fields, fused with the meaning index by the page,
 * never alone).
 */
#ifndef BF_SEG_H
#define BF_SEG_H

#include <stddef.h>
#include <stdint.h>

#define BF_SEG_VERSION 1u
#define BF_SEG_FIELDS 4
#define BF_SEG_HEADER_LEN 96

/* The archive's word ranking weights, in field order (title, body, by,
 * publisher), matching bm25(item_text, 8.0, 1.0, 3.0, 3.0). */
extern const double bf_seg_archive_weights[BF_SEG_FIELDS];

/* Tokenizes exactly as the builder does: ASCII case-folded [a-z0-9] runs,
 * porter-stemmed; every other byte separates. fn sees each token once, in
 * order. */
typedef void (*bf_seg_token_fn)(const char *start, size_t len, void *ctx);
void bf_seg_tokenize(const char *text, bf_seg_token_fn fn, void *ctx);

/* Rowid namespaces: one tier can index several corpora when each builds
 * with its own base, because hits carry bare rowids and the reader
 * dispatches the lookup by range. Archive rowids stay below 2^40. */
#define BF_SEG_NS_ARCHIVE ((int64_t)0)
#define BF_SEG_NS_API_OPS ((int64_t)1 << 40)
#define BF_SEG_NS_FEED_CHANNELS ((int64_t)2 << 40)
#define BF_SEG_NS_API_CHANNELS ((int64_t)3 << 40)
#define BF_SEG_NS_WORDPRESS ((int64_t)4 << 40)
#define BF_SEG_NS_API_LIVE ((int64_t)5 << 40)
#define BF_SEG_NS_MASK (~(((int64_t)1 << 40) - 1))

/* Builds one segment from the item archive at db_path (the item table the
 * item-archive store declares). Only rows with min_rowid <= rowid <=
 * max_rowid are read (0/INT64_MAX for all), so shards build separately and
 * merge. Stored rowids are archive rowid + base, so corpora build into
 * their BF_SEG_NS_* namespace and merge in base order. Returns 0 on
 * success, -1 with a reason in err. */
int bf_seg_build_archive(const char *db_path, const char *seg_path,
                         int64_t min_rowid, int64_t max_rowid, int64_t base,
                         char *err, size_t err_size);

/* Merges segments into one: documents concatenate in path order, terms
 * union, posting lists concatenate (staying ascending). Returns 0 on
 * success, -1 with a reason in err. */
int bf_seg_merge(const char *const *paths, int npaths, const char *out_path,
                 char *err, size_t err_size);

typedef struct BfSeg BfSeg;

/* Opens a segment read-only (the whole file is read; segments are small
 * beside the stores). NULL with a reason in err when the file is not a
 * readable version 1 .bfseg. */
BfSeg *bf_seg_open(const char *path, char *err, size_t err_size);
void bf_seg_close(BfSeg *seg);
uint32_t bf_seg_doc_count(const BfSeg *seg);
uint32_t bf_seg_term_count(const BfSeg *seg);
double bf_seg_avgdl(const BfSeg *seg, int field);

/* The stored document frequency: how many documents hold the term in any
 * field. This is the lookup the in-memory df table becomes; 0 when the
 * term is absent. Facet counts come from here: they are posting-list
 * cardinalities, not a second query. The word is tokenized and stemmed
 * exactly as a query word is, so this answers what MATCH would count. */
uint32_t bf_seg_df(const BfSeg *seg, const char *word);
/* The same cardinality for an already-stemmed dictionary term, looked up
 * without stemming again (stemming is not idempotent: apprais would
 * restem to apprai). The vocabulary cross-check uses this; everyone else
 * passes words to bf_seg_df. */
uint32_t bf_seg_df_term(const BfSeg *seg, const char *term);

/* Splits the match strings the archive ranking builds -- `"a" "b"` (every
 * word) or `"a" OR "b"` (any word) -- into space-joined words in out and
 * returns 1 for every-word, 0 for any-word, -1 when malformed. */
int bf_seg_parse_match(const char *match, char *out, size_t out_cap);

typedef struct { int64_t rowid; double score; } BfSegHit;

/* Ranks text's terms over the segment, best first, up to cap hits.
 * match_all ranks documents holding every term (FTS5's implicit AND);
 * otherwise any term (OR). weights holds one BM25 field weight per field.
 * Returns how many hits were written. Scores tie-break by ascending rowid. */
int bf_seg_query(const BfSeg *seg, const char *text, int match_all,
                 const double weights[BF_SEG_FIELDS], BfSegHit *hits, int cap);

/* Ranks across segments with global document frequencies and field means,
 * exactly as a merge of the same segments in the same order would rank.
 * segs holds nsegs open segments. Returns how many hits were written. */
int bf_seg_query_multi(BfSeg *const *segs, int nsegs, const char *text,
                       int match_all, const double weights[BF_SEG_FIELDS],
                       BfSegHit *hits, int cap);

#endif
