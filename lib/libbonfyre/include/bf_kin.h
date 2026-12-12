/*
 * bf_kin.h — .bfkin: the persisted story forest.
 *
 * A story is a set of items the feeders linked: candidate pairs arrive from
 * bf_sig_query (bf_sig.h: band hits, rare-sketch overlap, MinHash Jaccard,
 * SimHash distance) and bf_ann_query (bf_ann.h: cosine neighbors), and this
 * file keeps the union-find forest those edges built, with the constraints
 * a story must hold: its members fit in a time window, and no two members
 * share a source. A new item attaches to its story by unioning with the
 * candidates the feeders yield for it — no regrouping, no all-pairs rescore
 * (the rescore this replaces is the kin kernel's tile over every row pair,
 * cmd/BonfyreSurfaceScene/runtime/kin-compute-vgpu.mjs).
 *
 * THE RARE-WORDS-BOTH-WAYS RULE (exact, agreed with bf_sig_query):
 * bf_sig_query yields one bf_sig_cand_t per candidate with band_hits,
 * rare_overlap, jaccard and hamming. A candidate becomes a kin edge iff
 *   rare_overlap >= BF_KIN_RARE_MIN (2), OR
 *   band_hits >= 1 AND jaccard >= BF_KIN_JACCARD_MIN (0.5).
 * "Both ways" is structural, not a second lookup: bf_sig_rare_overlap counts
 * token hashes sitting in BOTH items' bottom-16 sketches, so each counted
 * hash is rare in a and present in b AND rare in b and present in a; two
 * such hashes are the bar. The band arm catches near-duplicates whose rare
 * tails diverged: one fired band plus half the shingles shared. Ann scores
 * ride on the edge as corroboration, never as the gate. bf_kin_sig_gate
 * implements exactly this predicate over the candidate's three fields.
 *
 * An edge that passes the gate is then admitted iff it also passes the
 * story constraints: |ts_a - ts_b| <= window_sec (stored per file), and its
 * union would not put two items of one source in one story. Gate, window
 * and source refusals are counted, never stored.
 *
 * Union is by component size with ties broken by the smaller root item id,
 * over edges in (min_id, max_id) order, so a build is byte-deterministic.
 * Union-only evolution: attach never splits a story, and stories that gain
 * no member keep their exact member set (the witness checks this byte for
 * byte). A story's id is its smallest member item id.
 *
 * File body (after the bf_binfile.h header, magic "BKIN", version 1):
 *   u64 n_items, u64 n_edges, u64 window_sec, u64 flags(0)
 *   items:  n * { u64 id, u64 source, i64 ts_unix, u64 flags(0) } (id order)
 *   edges:  m * { u64 a, u64 b, f32 sig_jaccard, u32 sig_hamming,
 *                 u32 band_hits, u32 rare_overlap, f32 ann_score,
 *                 u8 prov, u8 flags(0), u8 pad[2] } (40 bytes, a<b by id)
 *   parent: n * u64 row index of the DSU parent (roots point at themselves)
 *   size:   n * u64 component size (meaningful at roots)
 *
 * cannot infer: a story -> shared subject or cause (feeder coordinates, as
 * the kin kernel's own header says); an edge -> a ranking (scores are kept
 * as evidence, best-first order is the caller's); a refused edge -> the
 * pair is unrelated (it failed one bar of three, and the file says which).
 */
#ifndef BF_KIN_H
#define BF_KIN_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define BF_KIN_VERSION 1u
#define BF_KIN_RARE_MIN 2
#define BF_KIN_JACCARD_MIN 0.5
#define BF_KIN_ITEM_SIZE 32
#define BF_KIN_EDGE_SIZE 40
#define BF_KIN_PROV_SIG 1u    /* edge evidenced by the .bfsig candidate */
#define BF_KIN_PROV_ANN 2u    /* edge evidenced by the .bfann neighbor */
#define BF_KIN_PROV_BOTH 3u   /* both feeders named the pair */
#define BF_KIN_PROV_MANUAL 4u /* operator assertion, still gated by window+source */
#define BF_KIN_MAX_FILE (256u << 20) /* readers refuse bigger forests */

/* The rare-words-both-ways gate over one bf_sig_cand_t's fields. Returns 1
 * when the candidate may become an edge, 0 when the gate refuses it. */
int bf_kin_sig_gate(int band_hits, int rare_overlap, double jaccard);

typedef struct {
    uint64_t id;
    uint64_t source; /* caller-assigned source key (one per story max) */
    int64_t ts;      /* unix seconds */
} bf_kin_item_t;

typedef struct {
    uint64_t a, b;      /* item ids, either order (canonicalized on write) */
    float sig_jaccard;  /* MinHash estimate from the .bfsig candidate */
    uint32_t sig_hamming;
    uint32_t band_hits;
    uint32_t rare_overlap;
    float ann_score;    /* cosine from the .bfann query, 0 when unevidenced */
    uint8_t prov;       /* one of BF_KIN_PROV_* */
} bf_kin_edge_in_t;

typedef struct {
    uint64_t admitted;       /* edges stored */
    uint64_t refused_gate;   /* failed bf_kin_sig_gate */
    uint64_t refused_window; /* |ts_a-ts_b| past window_sec */
    uint64_t refused_source; /* union would double a source in one story */
    uint64_t refused_dup;    /* same unordered pair twice (first wins) */
    uint64_t refused_missing;/* endpoint id not in the item set, or a==b */
} bf_kin_stats_t;

/* Build a forest at path from n items and m candidate edges. Items need not
 * be sorted; duplicate item ids refuse the whole build. The write goes to
 * path.tmp and is renamed over path, so a reader never sees a half file.
 * stats may be NULL. Returns 0 on success, -1 with err set. */
int bf_kin_build(const char *path, const bf_kin_item_t *items, uint64_t n,
                 const bf_kin_edge_in_t *edges, uint64_t m,
                 uint64_t window_sec, bf_kin_stats_t *stats,
                 char *err, size_t err_size);

typedef struct bf_kin bf_kin_t;

/* Open a forest read-write for attach/query. Refuses bad magic, version,
 * truncation, trailing bytes and CRC mismatch. NULL with err on refusal. */
bf_kin_t *bf_kin_open(const char *path, char *err, size_t err_size);
void bf_kin_close(bf_kin_t *k);

uint64_t bf_kin_count(const bf_kin_t *k);
uint64_t bf_kin_n_edges(const bf_kin_t *k);
uint64_t bf_kin_n_stories(const bf_kin_t *k);
uint64_t bf_kin_window(const bf_kin_t *k);

/*
 * Attach one item with its feeder candidates. The id must be fresh (a
 * duplicate refuses with "duplicate item id" and touches nothing); with no
 * admitted edge the item stands as a singleton story, which is success, not
 * refusal. Stories that gain no member keep their exact member set. The
 * file is rewritten through path.tmp + rename; on failure the old file and
 * the open handle are unchanged. stats may be NULL.
 */
int bf_kin_attach(bf_kin_t *k, const bf_kin_item_t *item,
                  const bf_kin_edge_in_t *edges, uint64_t m,
                  bf_kin_stats_t *stats, char *err, size_t err_size);

/* Members of id's story, ascending, up to cap. Returns members written, or
 * (uint64_t)-1 when id is unknown. *story_id takes the story id (the
 * smallest member) unless NULL. */
uint64_t bf_kin_story_of(const bf_kin_t *k, uint64_t id, uint64_t *members,
                         size_t cap, uint64_t *story_id);

/* Every story id (smallest member), ascending, up to cap. Returns stories
 * written. */
uint64_t bf_kin_stories(const bf_kin_t *k, uint64_t *ids, size_t cap);

/* One story as the front page ranks it: its id (smallest member), member
 * count (each member is a distinct source, so this is how many outlets
 * carry it) and its newest member's ts. */
typedef struct {
    uint64_t id;
    uint64_t size;
    int64_t latest;
} bf_kin_story_t;

/* The cap biggest stories with at least min_size members whose newest
 * member is at or after since, best first by (size desc, latest desc, id
 * asc). One pass over the forest. Returns stories written. */
uint64_t bf_kin_top_stories(const bf_kin_t *k, int64_t since, uint64_t min_size,
                            bf_kin_story_t *out, size_t cap);

#ifdef __cplusplus
}
#endif

#endif
