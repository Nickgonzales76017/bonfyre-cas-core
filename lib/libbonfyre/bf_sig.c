/*
 * bf_sig.c — .bfsig build, read, and candidate generation. See bf_sig.h.
 *
 * Tokenizer (fixed by v1): runs of ASCII letters/digits, lowercased,
 * length >= 2. One pass, no allocation beyond a small token buffer.
 */
#include "bf_str.h"
#include "bf_sig.h"
#include "bf_binfile.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define BF_SIG_FAIL(err, err_size, msg) do { \
        if ((err) && (err_size)) { \
            strncpy((err), (msg), (err_size) - 1); \
            (err)[(err_size) - 1] = 0; \
        } \
        return -1; \
    } while (0)

/* FNV-1a 64 over bytes. */
static uint64_t fnv1a(const uint8_t *b, size_t n) {
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < n; i++) {
        h ^= b[i];
        h *= 1099511628211ULL;
    }
    return h;
}

/* SplitMix64: the MinHash/HLL hash family. h_i(x) = splitmix(x ^ gamma*i)
 * with gamma the golden-ratio odd constant; deterministic, no tables. */
static uint64_t splitmix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

typedef struct {
    int64_t acc[64];
    uint32_t mh[BF_SIG_MINHASH_N];
    uint8_t hll[BF_SIG_HLL_REGS];
    uint64_t rare[BF_SIG_RARE_K];
    int rare_n;
} sig_acc_t;

static void acc_init(sig_acc_t *a) {
    memset(a->acc, 0, sizeof a->acc);
    for (int i = 0; i < BF_SIG_MINHASH_N; i++) a->mh[i] = 0xFFFFFFFFu;
    memset(a->hll, 0, sizeof a->hll);
    for (int i = 0; i < BF_SIG_RARE_K; i++) a->rare[i] = 0xFFFFFFFFFFFFFFFFULL;
    a->rare_n = 0;
}

/* Insert a distinct token hash into the bottom-k rare sketch. */
static void rare_insert(sig_acc_t *a, uint64_t h) {
    for (int i = 0; i < a->rare_n; i++)
        if (a->rare[i] == h) return;
    if (a->rare_n < BF_SIG_RARE_K) {
        a->rare[a->rare_n++] = h;
    } else {
        int worst = 0;
        for (int i = 1; i < BF_SIG_RARE_K; i++)
            if (a->rare[i] > a->rare[worst]) worst = i;
        if (h >= a->rare[worst]) return;
        a->rare[worst] = h;
    }
}

static void acc_token(sig_acc_t *a, uint64_t tok) {
    /* SimHash: weight 1 per occurrence. */
    for (int b = 0; b < 64; b++)
        a->acc[b] += (tok >> b) & 1 ? 1 : -1;
    /* MinHash over the full 128 values. */
    for (int i = 0; i < BF_SIG_MINHASH_N; i++) {
        uint64_t h = splitmix64(tok + 0x9E3779B97F4A7C15ULL * (uint64_t)(i + 1));
        uint32_t v = (uint32_t)h;
        if (v < a->mh[i]) a->mh[i] = v;
    }
    /* HLL p=8: top 8 bits index, rho over the low 56. */
    uint64_t h = splitmix64(tok ^ 0xA24BAED4963EE407ULL);
    uint32_t reg = (uint32_t)(h >> 56);
    uint64_t w = h & 0x00FFFFFFFFFFFFFFULL;
    int rho = 1;
    if (w) {
        rho = 1;
        while (rho < 56 && !(w & (1ULL << 55))) {
            rho++;
            w <<= 1;
        }
    } else {
        rho = 57;
    }
    if (rho > a->hll[reg]) a->hll[reg] = (uint8_t)rho;
    rare_insert(a, tok);
}

static int cmp_u64(const void *pa, const void *pb) {
    uint64_t a = *(const uint64_t *)pa, b = *(const uint64_t *)pb;
    return (a > b) - (a < b);
}

int bf_sig_build(uint64_t id, const uint8_t *text, size_t len, bf_sig_t *out) {
    if (!out) return -1;
    sig_acc_t a;
    acc_init(&a);
    /* Distinct-token guard for the rare sketch lives inside rare_insert;
     * SimHash/MinHash/HLL take every occurrence. */
    uint8_t tok[256];
    size_t tlen = 0;
    for (size_t i = 0; i <= len; i++) {
        uint8_t c = i < len ? text[i] : 0;
        if (c >= 'A' && c <= 'Z') c = (uint8_t)(c - 'A' + 'a');
        int keep = (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9');
        if (keep && tlen < sizeof tok) {
            tok[tlen++] = c;
        } else if (!keep) {
            if (tlen >= 2) acc_token(&a, fnv1a(tok, tlen));
            tlen = 0;
        }
        /* A token longer than the buffer keeps its hashed prefix: the
         * buffer holds the first 256 bytes and the tail is dropped. This
         * is deterministic but lossy; texts with >255-byte runs are
         * outside the v1 contract. */
    }
    out->id = id;
    out->text_len = (uint64_t)len;
    out->simhash = 0;
    for (int b = 0; b < 64; b++)
        if (a.acc[b] > 0) out->simhash |= 1ULL << b;
    memcpy(out->mh, a.mh, sizeof out->mh);
    memcpy(out->hll, a.hll, sizeof out->hll);
    qsort(a.rare, BF_SIG_RARE_K, sizeof(uint64_t), cmp_u64);
    memcpy(out->rare, a.rare, sizeof out->rare);
    return 0;
}

/* Record codec: 920 bytes, little-endian, field order per bf_sig.h. */
static void rec_encode(uint8_t *p, const bf_sig_t *s) {
    bf_bin_wr64(p, s->id); p += 8;
    bf_bin_wr64(p, s->text_len); p += 8;
    bf_bin_wr64(p, s->simhash); p += 8;
    for (int i = 0; i < BF_SIG_MINHASH_N; i++, p += 4)
        bf_bin_wr32(p, s->mh[i]);
    memcpy(p, s->hll, BF_SIG_HLL_REGS); p += BF_SIG_HLL_REGS;
    for (int i = 0; i < BF_SIG_RARE_K; i++, p += 8)
        bf_bin_wr64(p, s->rare[i]);
}

static void rec_decode(bf_sig_t *s, const uint8_t *p) {
    s->id = bf_bin_rd64(p); p += 8;
    s->text_len = bf_bin_rd64(p); p += 8;
    s->simhash = bf_bin_rd64(p); p += 8;
    for (int i = 0; i < BF_SIG_MINHASH_N; i++, p += 4)
        s->mh[i] = bf_bin_rd32(p);
    memcpy(s->hll, p, BF_SIG_HLL_REGS); p += BF_SIG_HLL_REGS;
    for (int i = 0; i < BF_SIG_RARE_K; i++, p += 8)
        s->rare[i] = bf_bin_rd64(p);
}

int bf_sig_write(const char *path, const bf_sig_t *recs, uint64_t n,
                 char *err, size_t err_size) {
    if (!path || (!recs && n)) BF_SIG_FAIL(err, err_size, "bad arguments");
    if (n > (uint64_t)SIZE_MAX / BF_SIG_REC_SIZE)
        BF_SIG_FAIL(err, err_size, "record count overflows the body");
    size_t body_len = 8 + (size_t)n * BF_SIG_REC_SIZE;
    uint8_t *body = malloc(body_len ? body_len : 1);
    if (!body) BF_SIG_FAIL(err, err_size, "out of memory");
    bf_bin_wr64(body, n);
    for (uint64_t i = 0; i < n; i++)
        rec_encode(body + 8 + (size_t)i * BF_SIG_REC_SIZE, &recs[i]);
    uint8_t hdr[BF_BINFILE_HDRLEN];
    bf_bin_emit(hdr, BF_MAGIC_BSIG, 0, body, (uint64_t)body_len);
    char tmp[4096];
    if (BF_CAT(tmp, sizeof tmp, path, ".tmp") >= (int)sizeof tmp) {
        free(body);
        BF_SIG_FAIL(err, err_size, "path too long");
    }
    FILE *f = fopen(tmp, "wb");
    if (!f) {
        free(body);
        BF_SIG_FAIL(err, err_size, "cannot open output file");
    }
    int ok = fwrite(hdr, 1, sizeof hdr, f) == sizeof hdr &&
             fwrite(body, 1, body_len, f) == body_len &&
             fflush(f) == 0;
    free(body);
    if (fclose(f) != 0) ok = 0;
    if (!ok) {
        remove(tmp);
        BF_SIG_FAIL(err, err_size, "write failed");
    }
    if (rename(tmp, path) != 0) {
        remove(tmp);
        BF_SIG_FAIL(err, err_size, "rename over target failed");
    }
    return 0;
}

static uint8_t *read_whole(const char *path, size_t *len_out,
                           char *err, size_t err_size) {
    FILE *f = fopen(path, "rb");
    if (!f) {
        if (err && err_size) {
            strncpy(err, "cannot open input file", err_size - 1);
            err[err_size - 1] = 0;
        }
        return NULL;
    }
    if (fseek(f, 0, SEEK_END) != 0) {
        fclose(f);
        if (err && err_size) {
            strncpy(err, "cannot seek input file", err_size - 1);
            err[err_size - 1] = 0;
        }
        return NULL;
    }
    long sz = ftell(f);
    if (sz < 0) {
        fclose(f);
        if (err && err_size) {
            strncpy(err, "cannot stat input file", err_size - 1);
            err[err_size - 1] = 0;
        }
        return NULL;
    }
    rewind(f);
    /* Fixture-scale cap: sidecars bigger than 1 GiB are refused rather
     * than mapped; the archive, not this reader, pages big indexes. */
    if ((uint64_t)sz > (1ULL << 30)) {
        fclose(f);
        if (err && err_size) {
            strncpy(err, "file over the 1 GiB read cap", err_size - 1);
            err[err_size - 1] = 0;
        }
        return NULL;
    }
    uint8_t *img = malloc((size_t)sz ? (size_t)sz : 1);
    if (!img) {
        fclose(f);
        if (err && err_size) {
            strncpy(err, "out of memory", err_size - 1);
            err[err_size - 1] = 0;
        }
        return NULL;
    }
    if (sz && fread(img, 1, (size_t)sz, f) != (size_t)sz) {
        free(img);
        fclose(f);
        if (err && err_size) {
            strncpy(err, "short read on input file", err_size - 1);
            err[err_size - 1] = 0;
        }
        return NULL;
    }
    fclose(f);
    *len_out = (size_t)sz;
    return img;
}

int bf_sig_read(const char *path, bf_sig_vec_t *out, char *err, size_t err_size) {
    if (!path || !out) BF_SIG_FAIL(err, err_size, "bad arguments");
    out->recs = NULL;
    out->n = 0;
    size_t img_len = 0;
    uint8_t *img = read_whole(path, &img_len, err, err_size);
    if (!img) return -1;
    bf_bin_header_t h;
    if (bf_bin_parse(img, img_len, BF_MAGIC_BSIG, &h, err, err_size) != 0) {
        free(img);
        return -1;
    }
    if (h.body_len < 8 || (h.body_len - 8) % BF_SIG_REC_SIZE) {
        free(img);
        BF_SIG_FAIL(err, err_size, "body length is not count + records");
    }
    uint64_t n = bf_bin_rd64(h.body);
    if (8 + n * BF_SIG_REC_SIZE != h.body_len) {
        free(img);
        BF_SIG_FAIL(err, err_size, "count disagrees with body length");
    }
    bf_sig_t *recs = NULL;
    if (n) {
        if (n > (uint64_t)SIZE_MAX / sizeof *recs) {
            free(img);
            BF_SIG_FAIL(err, err_size, "record count overflows memory");
        }
        recs = malloc((size_t)n * sizeof *recs);
        if (!recs) {
            free(img);
            BF_SIG_FAIL(err, err_size, "out of memory");
        }
        for (uint64_t i = 0; i < n; i++)
            rec_decode(&recs[i], h.body + 8 + (size_t)i * BF_SIG_REC_SIZE);
    }
    free(img);
    out->recs = recs;
    out->n = n;
    return 0;
}

void bf_sig_vec_free(bf_sig_vec_t *v) {
    if (v) {
        free(v->recs);
        v->recs = NULL;
        v->n = 0;
    }
}

int bf_sig_hamming(uint64_t a, uint64_t b) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcountll(a ^ b);
#else
    uint64_t x = a ^ b;
    int n = 0;
    while (x) {
        n++;
        x &= x - 1;
    }
    return n;
#endif
}

double bf_sig_jaccard(const bf_sig_t *a, const bf_sig_t *b) {
    int eq = 0;
    for (int i = 0; i < BF_SIG_MINHASH_N; i++)
        if (a->mh[i] == b->mh[i]) eq++;
    return (double)eq / (double)BF_SIG_MINHASH_N;
}

double bf_sig_hll_estimate(const bf_sig_t *s) {
    double sum = 0;
    int zeros = 0;
    for (int i = 0; i < BF_SIG_HLL_REGS; i++) {
        sum += 1.0 / (double)(1ULL << s->hll[i]);
        if (!s->hll[i]) zeros++;
    }
    double alpha = 0.7213 / (1.0 + 1.079 / (double)BF_SIG_HLL_REGS);
    double est = alpha * BF_SIG_HLL_REGS * BF_SIG_HLL_REGS / sum;
    if (est <= 2.5 * BF_SIG_HLL_REGS && zeros)
        est = BF_SIG_HLL_REGS * log((double)BF_SIG_HLL_REGS / (double)zeros);
    return est;
}

int bf_sig_rare_overlap(const bf_sig_t *a, const bf_sig_t *b) {
    int n = 0;
    for (int i = 0; i < BF_SIG_RARE_K; i++) {
        if (a->rare[i] == 0xFFFFFFFFFFFFFFFFULL) continue;
        for (int j = 0; j < BF_SIG_RARE_K; j++)
            if (a->rare[i] == b->rare[j]) {
                n++;
                break;
            }
    }
    return n;
}

/* Band key: FNV-1a 32 over the band's 8 u32 values. */
static uint32_t band_key(const bf_sig_t *s, int band) {
    uint32_t h = 2166136261u;
    for (int r = 0; r < BF_SIG_BAND_ROWS; r++) {
        uint32_t v = s->mh[band * BF_SIG_BAND_ROWS + r];
        for (int k = 0; k < 4; k++) {
            h ^= (uint8_t)(v >> (8 * k));
            h *= 16777619u;
        }
    }
    return h;
}

typedef struct {
    uint64_t key;
    uint32_t row;
} post_t;

static int cmp_post(const void *pa, const void *pb) {
    const post_t *a = pa, *b = pb;
    if (a->key != b->key) return (a->key > b->key) - (a->key < b->key);
    return (a->row > b->row) - (a->row < b->row);
}

struct bf_sig_candb {
    const bf_sig_vec_t *v;
    post_t *bands; /* n*16 entries, sorted */
    post_t *rare;  /* up to n*16 entries, sorted */
    size_t rare_n;
    /* Counting scratch for bf_sig_query_thresh, allocated lazily and
     * reused across queries: one query at a time per index. */
    uint32_t *seen;
    uint8_t *bc;
    uint8_t *rc;
    uint32_t *touched;
    uint32_t gen;
    size_t scratch_n;
};

bf_sig_idx_t *bf_sig_cand_build(const bf_sig_vec_t *v) {
    if (!v) return NULL;
    bf_sig_idx_t *idx = calloc(1, sizeof *idx);
    if (!idx) return NULL;
    idx->v = v;
    if (!v->n) return idx;
    if (v->n > (uint64_t)SIZE_MAX / (BF_SIG_BANDS * sizeof(post_t))) {
        free(idx);
        return NULL;
    }
    idx->bands = malloc((size_t)v->n * BF_SIG_BANDS * sizeof(post_t));
    idx->rare = malloc((size_t)v->n * BF_SIG_RARE_K * sizeof(post_t));
    if (!idx->bands || !idx->rare) {
        bf_sig_cand_free(idx);
        return NULL;
    }
    for (uint64_t i = 0; i < v->n; i++) {
        for (int b = 0; b < BF_SIG_BANDS; b++) {
            post_t *p = &idx->bands[(size_t)i * BF_SIG_BANDS + b];
            p->key = ((uint64_t)(uint32_t)b << 32) | band_key(&v->recs[i], b);
            p->row = (uint32_t)i;
        }
        for (int r = 0; r < BF_SIG_RARE_K; r++) {
            uint64_t h = v->recs[i].rare[r];
            if (h == 0xFFFFFFFFFFFFFFFFULL) continue;
            idx->rare[idx->rare_n].key = h;
            idx->rare[idx->rare_n].row = (uint32_t)i;
            idx->rare_n++;
        }
    }
    qsort(idx->bands, (size_t)v->n * BF_SIG_BANDS, sizeof(post_t), cmp_post);
    qsort(idx->rare, idx->rare_n, sizeof(post_t), cmp_post);
    return idx;
}

void bf_sig_cand_free(bf_sig_idx_t *idx) {
    if (idx) {
        free(idx->bands);
        free(idx->rare);
        free(idx->seen);
        free(idx->bc);
        free(idx->rc);
        free(idx->touched);
        free(idx);
    }
}

/* Count rows matching key in a sorted posting array; invoke hit(row) once
 * per matching row. Binary search to the run, then walk it. */
static void post_hits(const post_t *arr, size_t n, uint64_t key,
                      void (*hit)(uint32_t row, void *ctx), void *ctx) {
    size_t lo = 0, hi = n;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (arr[mid].key < key) lo = mid + 1;
        else hi = mid;
    }
    for (size_t i = lo; i < n && arr[i].key == key; i++)
        hit(arr[i].row, ctx);
}

typedef struct {
    uint32_t *rows;
    size_t n, cap;
} rowset_t;

static void rowset_add(uint32_t row, void *ctx) {
    rowset_t *s = ctx;
    if (s->n == s->cap) {
        size_t ncap = s->cap ? s->cap * 2 : 64;
        uint32_t *nr = realloc(s->rows, ncap * sizeof *nr);
        if (!nr) return;
        s->rows = nr;
        s->cap = ncap;
    }
    s->rows[s->n++] = row;
}

static int cmp_u32(const void *pa, const void *pb) {
    uint32_t a = *(const uint32_t *)pa, b = *(const uint32_t *)pb;
    return (a > b) - (a < b);
}

static int cmp_cand(const void *pa, const void *pb) {
    const bf_sig_cand_t *a = pa, *b = pb;
    if (a->band_hits != b->band_hits) return b->band_hits - a->band_hits;
    if (a->rare_overlap != b->rare_overlap)
        return b->rare_overlap - a->rare_overlap;
    if (a->jaccard != b->jaccard)
        return a->jaccard < b->jaccard ? 1 : -1;
    if (a->hamming != b->hamming) return a->hamming - b->hamming;
    return (a->id > b->id) - (a->id < b->id);
}

size_t bf_sig_query(const bf_sig_idx_t *idx, const bf_sig_t *query,
                    uint64_t skip_id, bf_sig_cand_t *out, size_t cap,
                    size_t *dropped) {
    if (dropped) *dropped = 0;
    if (!idx || !idx->v || !query || !out || !cap) return 0;
    rowset_t s = {0, 0, 0};
    for (int b = 0; b < BF_SIG_BANDS; b++) {
        uint64_t key = ((uint64_t)(uint32_t)b << 32) | band_key(query, b);
        post_hits(idx->bands, (size_t)idx->v->n * BF_SIG_BANDS, key,
                  rowset_add, &s);
    }
    for (int r = 0; r < BF_SIG_RARE_K; r++) {
        uint64_t h = query->rare[r];
        if (h == 0xFFFFFFFFFFFFFFFFULL) continue;
        post_hits(idx->rare, idx->rare_n, h, rowset_add, &s);
    }
    if (!s.n) {
        free(s.rows);
        return 0;
    }
    /* Dedup rows, then rescore each candidate exactly once. */
    qsort(s.rows, s.n, sizeof(uint32_t), cmp_u32);
    size_t uniq = 0;
    for (size_t i = 0; i < s.n; i++)
        if (!i || s.rows[i] != s.rows[i - 1]) s.rows[uniq++] = s.rows[i];
    bf_sig_cand_t *all = malloc(uniq * sizeof *all);
    if (!all) {
        free(s.rows);
        return 0;
    }
    size_t n = 0;
    uint32_t qband[BF_SIG_BANDS];
    for (int b = 0; b < BF_SIG_BANDS; b++) qband[b] = band_key(query, b);
    for (size_t i = 0; i < uniq; i++) {
        uint32_t row = s.rows[i];
        if (row >= idx->v->n) continue;
        const bf_sig_t *c = &idx->v->recs[row];
        if (c->id == skip_id) {
            /* Excluding self still requires proof it is self: identical
             * SimHash and identical MinHash, which equal texts always
             * produce. The id alone is not proof. */
            if (c->simhash == query->simhash &&
                bf_sig_jaccard(query, c) == 1.0)
                continue;
        }
        int bands = 0;
        for (int b = 0; b < BF_SIG_BANDS; b++)
            if (band_key(c, b) == qband[b]) bands++;
        all[n].id = c->id;
        all[n].jaccard = bf_sig_jaccard(query, c);
        all[n].hamming = bf_sig_hamming(query->simhash, c->simhash);
        all[n].band_hits = bands;
        all[n].rare_overlap = bf_sig_rare_overlap(query, c);
        n++;
    }
    free(s.rows);
    qsort(all, n, sizeof *all, cmp_cand);
    size_t keep = n < cap ? n : cap;
    memcpy(out, all, keep * sizeof *all);
    if (dropped && n > keep) *dropped = n - keep;
    free(all);
    return keep;
}

/* Lowest index in arr holding key, or n when absent. */
static size_t post_lower(const post_t *arr, size_t n, uint64_t key) {
    size_t lo = 0, hi = n;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (arr[mid].key < key) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

size_t bf_sig_query_thresh(const bf_sig_idx_t *idx0, const bf_sig_t *query,
                           uint64_t skip_id, int band_min, int rare_min,
                           bf_sig_cand_t *out, size_t cap, size_t *dropped) {
    /* Scratch is per-index and reused: one query at a time per index. */
    bf_sig_idx_t *idx = (bf_sig_idx_t *)idx0;
    size_t n, ntouched = 0, i, nout = 0;
    uint32_t qband[BF_SIG_BANDS];
    int b, r;
    bf_sig_cand_t *all;
    if (dropped) *dropped = 0;
    if (!idx || !idx->v || !query || !out || !cap) return 0;
    if (band_min < 0) band_min = 0;
    if (rare_min < 0) rare_min = 0;
    n = (size_t)idx->v->n;
    if (!n) return 0;
    if (idx->scratch_n != n || !idx->seen) {
        free(idx->seen); free(idx->bc); free(idx->rc); free(idx->touched);
        idx->seen = NULL; idx->bc = NULL; idx->rc = NULL; idx->touched = NULL;
        idx->scratch_n = 0;
        idx->seen = calloc(n, sizeof *idx->seen);
        idx->bc = malloc(n);
        idx->rc = malloc(n);
        idx->touched = malloc(n * sizeof *idx->touched);
        if (!idx->seen || !idx->bc || !idx->rc || !idx->touched) {
            free(idx->seen); free(idx->bc); free(idx->rc); free(idx->touched);
            idx->seen = NULL; idx->bc = NULL; idx->rc = NULL; idx->touched = NULL;
            idx->scratch_n = 0;
            return 0;
        }
        idx->scratch_n = n;
        idx->gen = 0;
    }
    if (++idx->gen == 0) {
        memset(idx->seen, 0, n * sizeof *idx->seen);
        idx->gen = 1;
    }
    for (b = 0; b < BF_SIG_BANDS; b++) qband[b] = band_key(query, b);
    /* Counting pass: one increment per posting hit. Band counts are exact
     * (one entry per row per band) and rare counts are exact (distinct
     * sketch slots), so the thresholds below miss nothing. */
    for (b = 0; b < BF_SIG_BANDS; b++) {
        uint64_t key = ((uint64_t)(uint32_t)b << 32) | qband[b];
        size_t at = post_lower(idx->bands, n * BF_SIG_BANDS, key);
        for (; at < n * BF_SIG_BANDS && idx->bands[at].key == key; at++) {
            uint32_t row = idx->bands[at].row;
            if (row >= n) continue;
            if (idx->seen[row] != idx->gen) {
                idx->seen[row] = idx->gen;
                idx->bc[row] = 0; idx->rc[row] = 0;
                idx->touched[ntouched++] = row;
            }
            if (idx->bc[row] < BF_SIG_BANDS) idx->bc[row]++;
        }
    }
    for (r = 0; r < BF_SIG_RARE_K; r++) {
        uint64_t h = query->rare[r];
        size_t at;
        if (h == 0xFFFFFFFFFFFFFFFFULL) continue;
        at = post_lower(idx->rare, idx->rare_n, h);
        for (; at < idx->rare_n && idx->rare[at].key == h; at++) {
            uint32_t row = idx->rare[at].row;
            if (row >= n) continue;
            if (idx->seen[row] != idx->gen) {
                idx->seen[row] = idx->gen;
                idx->bc[row] = 0; idx->rc[row] = 0;
                idx->touched[ntouched++] = row;
            }
            if (idx->rc[row] < BF_SIG_RARE_K) idx->rc[row]++;
        }
    }
    if (!ntouched) return 0;
    all = malloc(ntouched * sizeof *all);
    if (!all) return 0;
    for (i = 0; i < ntouched; i++) {
        uint32_t row = idx->touched[i];
        const bf_sig_t *c = &idx->v->recs[row];
        int bands = idx->bc[row], rare = idx->rc[row];
        if (bands < band_min && rare < rare_min) continue;
        if (c->id == skip_id && c->simhash == query->simhash &&
            bf_sig_jaccard(query, c) == 1.0)
            continue;
        all[nout].id = c->id;
        all[nout].jaccard = bf_sig_jaccard(query, c);
        all[nout].hamming = bf_sig_hamming(query->simhash, c->simhash);
        all[nout].band_hits = bands;
        all[nout].rare_overlap = rare;
        nout++;
    }
    qsort(all, nout, sizeof *all, cmp_cand);
    {
        size_t keep = nout < cap ? nout : cap;
        memcpy(out, all, keep * sizeof *all);
        if (dropped && nout > keep) *dropped = nout - keep;
        free(all);
        return keep;
    }
}
