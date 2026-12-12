/*
 * bf_kin.c — the .bfkin story forest: union-find over item ids with a
 * time-window and one-per-source gate on every union.
 */
#include "bf_kin.h"

#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#include "bf_binfile.h"

struct bf_kin {
    char *path;
    bf_kin_item_t *items; /* id order */
    uint64_t n;
    /* admitted edges, canonical (a<b) and sorted by (a,b) */
    bf_kin_edge_in_t *edges;
    uint64_t m, mcap;
    uint64_t *parent; /* DSU over rows */
    uint64_t *size;
    uint64_t window_sec;
};

int bf_kin_sig_gate(int band_hits, int rare_overlap, double jaccard) {
    if (rare_overlap >= BF_KIN_RARE_MIN) return 1;
    if (band_hits >= 1 && jaccard >= BF_KIN_JACCARD_MIN) return 1;
    return 0;
}

/* ---------- small helpers ---------- */

static void kin_fail(char *err, size_t n, const char *msg) {
    if (err && n) {
        strncpy(err, msg, n - 1);
        err[n - 1] = 0;
    }
}

static uint8_t *read_file(const char *path, size_t *len_out,
                          char *err, size_t err_size) {
    FILE *f = fopen(path, "rb");
    if (!f) {
        kin_fail(err, err_size, "cannot open file");
        return NULL;
    }
    if (fseek(f, 0, SEEK_END) != 0) {
        fclose(f);
        kin_fail(err, err_size, "cannot seek file");
        return NULL;
    }
    long sz = ftell(f);
    rewind(f);
    if (sz < 0 || (uint64_t)sz > BF_KIN_MAX_FILE) {
        fclose(f);
        kin_fail(err, err_size, "file missing or over the 256 MiB kin cap");
        return NULL;
    }
    uint8_t *img = malloc((size_t)sz ? (size_t)sz : 1);
    if (!img) {
        fclose(f);
        kin_fail(err, err_size, "out of memory");
        return NULL;
    }
    if (sz && fread(img, 1, (size_t)sz, f) != (size_t)sz) {
        free(img);
        fclose(f);
        kin_fail(err, err_size, "short read");
        return NULL;
    }
    fclose(f);
    *len_out = (size_t)sz;
    return img;
}

static uint32_t f32_bits(float f) {
    uint32_t u;
    memcpy(&u, &f, 4);
    return u;
}

static float bits_f32(uint32_t u) {
    float f;
    memcpy(&f, &u, 4);
    return f;
}

/* |a-b| without signed overflow: exact in two's complement. */
static uint64_t ts_diff(int64_t a, int64_t b) {
    uint64_t ua = (uint64_t)a, ub = (uint64_t)b;
    return a > b ? ua - ub : ub - ua;
}

static int item_cmp(const void *pa, const void *pb) {
    const bf_kin_item_t *a = pa, *b = pb;
    if (a->id < b->id) return -1;
    if (a->id > b->id) return 1;
    return 0;
}

static void edge_canon(bf_kin_edge_in_t *e) {
    if (e->a > e->b) {
        uint64_t t = e->a;
        e->a = e->b;
        e->b = t;
    }
}

static int edge_cmp(const void *pa, const void *pb) {
    const bf_kin_edge_in_t *a = pa, *b = pb;
    if (a->a < b->a) return -1;
    if (a->a > b->a) return 1;
    if (a->b < b->b) return -1;
    if (a->b > b->b) return 1;
    return 0;
}

/* row of id in id-ordered items, or n when absent */
static uint64_t row_of(const bf_kin_item_t *items, uint64_t n, uint64_t id) {
    uint64_t lo = 0, hi = n;
    while (lo < hi) {
        uint64_t mid = lo + (hi - lo) / 2;
        if (items[mid].id == id) return mid;
        if (items[mid].id < id) lo = mid + 1;
        else hi = mid;
    }
    return n;
}

static uint64_t dsu_find(uint64_t *parent, uint64_t r) {
    uint64_t root = r;
    while (parent[root] != root) root = parent[root];
    while (parent[r] != root) {
        uint64_t nxt = parent[r];
        parent[r] = root;
        r = nxt;
    }
    return root;
}

/*
 * 1 when merging ra and rb keeps one-per-source (no source on both sides).
 * Scans member rows, so one union costs O(n) finds; the forest is small
 * beside the archive and attach touches one item's edges only.
 */
static int merge_keeps_sources(const bf_kin_item_t *items, uint64_t n,
                               uint64_t *parent, uint64_t ra, uint64_t rb) {
    for (uint64_t i = 0; i < n; i++) {
        if (dsu_find(parent, i) != ra) continue;
        for (uint64_t j = 0; j < n; j++) {
            if (dsu_find(parent, j) != rb) continue;
            if (items[i].source == items[j].source) return 0;
        }
    }
    return 1;
}

/* union by size, ties to the smaller root item id; returns the new root */
static uint64_t dsu_union(const bf_kin_item_t *items, uint64_t *parent,
                          uint64_t *size, uint64_t ra, uint64_t rb) {
    if (ra == rb) return ra;
    if (size[rb] > size[ra] ||
        (size[rb] == size[ra] && items[rb].id < items[ra].id)) {
        uint64_t t = ra;
        ra = rb;
        rb = t;
    }
    parent[rb] = ra;
    size[ra] += size[rb];
    return ra;
}

/* ---------- serialization ---------- */

static int kin_emit(const char *path, const bf_kin_item_t *items, uint64_t n,
                    const bf_kin_edge_in_t *edges, uint64_t m,
                    const uint64_t *parent, const uint64_t *size,
                    uint64_t window_sec, char *err, size_t err_size) {
    uint64_t body_len = 32 + n * BF_KIN_ITEM_SIZE + m * BF_KIN_EDGE_SIZE +
                        n * 8 + n * 8;
    uint8_t *body = malloc((size_t)body_len ? (size_t)body_len : 1);
    if (!body) {
        kin_fail(err, err_size, "out of memory");
        return -1;
    }
    uint8_t *p = body;
    bf_bin_wr64(p, n);
    bf_bin_wr64(p + 8, m);
    bf_bin_wr64(p + 16, window_sec);
    bf_bin_wr64(p + 24, 0);
    p += 32;
    for (uint64_t i = 0; i < n; i++) {
        bf_bin_wr64(p, items[i].id);
        bf_bin_wr64(p + 8, items[i].source);
        bf_bin_wr64(p + 16, (uint64_t)items[i].ts);
        bf_bin_wr64(p + 24, 0);
        p += BF_KIN_ITEM_SIZE;
    }
    for (uint64_t i = 0; i < m; i++) {
        bf_bin_wr64(p, edges[i].a);
        bf_bin_wr64(p + 8, edges[i].b);
        bf_bin_wr32(p + 16, f32_bits(edges[i].sig_jaccard));
        bf_bin_wr32(p + 20, edges[i].sig_hamming);
        bf_bin_wr32(p + 24, edges[i].band_hits);
        bf_bin_wr32(p + 28, edges[i].rare_overlap);
        bf_bin_wr32(p + 32, f32_bits(edges[i].ann_score));
        p[36] = edges[i].prov;
        p[37] = 0;
        p[38] = 0;
        p[39] = 0;
        p += BF_KIN_EDGE_SIZE;
    }
    for (uint64_t i = 0; i < n; i++) {
        bf_bin_wr64(p, parent[i]);
        p += 8;
    }
    for (uint64_t i = 0; i < n; i++) {
        bf_bin_wr64(p, size[i]);
        p += 8;
    }

    uint8_t hdr[BF_BINFILE_HDRLEN];
    bf_bin_emit(hdr, BF_MAGIC_BKIN, 0, body, body_len);

    size_t plen = strlen(path);
    char *tmp = malloc(plen + 5);
    if (!tmp) {
        free(body);
        kin_fail(err, err_size, "out of memory");
        return -1;
    }
    memcpy(tmp, path, plen);
    memcpy(tmp + plen, ".tmp", 5);
    FILE *f = fopen(tmp, "wb");
    if (!f) {
        free(tmp);
        free(body);
        kin_fail(err, err_size, "cannot write temp file");
        return -1;
    }
    int ok = fwrite(hdr, 1, sizeof hdr, f) == sizeof hdr &&
             (!body_len || fwrite(body, 1, (size_t)body_len, f) == (size_t)body_len);
    free(body);
    if (fclose(f) != 0) ok = 0;
    if (!ok) {
        remove(tmp);
        free(tmp);
        kin_fail(err, err_size, "short write");
        return -1;
    }
    /* A CRC pass over what was written: the rename below only publishes a
     * file this reader would accept. */
    size_t vlen = 0;
    char verr[128];
    uint8_t *vimg = read_file(tmp, &vlen, verr, sizeof verr);
    if (!vimg) {
        remove(tmp);
        free(tmp);
        kin_fail(err, err_size, verr);
        return -1;
    }
    bf_bin_header_t vh;
    int vok = bf_bin_parse(vimg, vlen, BF_MAGIC_BKIN, &vh, verr, sizeof verr);
    free(vimg);
    if (vok != 0) {
        remove(tmp);
        free(tmp);
        kin_fail(err, err_size, verr);
        return -1;
    }
    if (rename(tmp, path) != 0) {
        remove(tmp);
        free(tmp);
        kin_fail(err, err_size, "cannot publish temp file");
        return -1;
    }
    free(tmp);
    return 0;
}

/* ---------- core: sort, gate, union ---------- */

typedef struct {
    bf_kin_item_t *items;
    uint64_t n;
    bf_kin_edge_in_t *edges; /* admitted, canonical, sorted */
    uint64_t m;
    uint64_t *parent;
    uint64_t *size;
} kin_work_t;

static void kin_work_free(kin_work_t *w) {
    free(w->items);
    free(w->edges);
    free(w->parent);
    free(w->size);
    memset(w, 0, sizeof *w);
}

/*
 * Admit sorted canonical candidates into the forest. dup_of scans the
 * already-admitted edges (they stay sorted: candidates arrive sorted and
 * only appends happen... except attach appends after the fact, so the
 * caller re-sorts; the scan below is order-free anyway).
 */
static void kin_admit(kin_work_t *w, const bf_kin_edge_in_t *cands, uint64_t m,
                      uint64_t window_sec, bf_kin_stats_t *st) {
    for (uint64_t i = 0; i < m; i++) {
        bf_kin_edge_in_t e = cands[i];
        edge_canon(&e);
        if (e.a == e.b) {
            st->refused_missing++;
            continue;
        }
        uint64_t ra = row_of(w->items, w->n, e.a);
        uint64_t rb = row_of(w->items, w->n, e.b);
        if (ra == w->n || rb == w->n) {
            st->refused_missing++;
            continue;
        }
        if (!bf_kin_sig_gate((int)e.band_hits, (int)e.rare_overlap,
                             (double)e.sig_jaccard)) {
            st->refused_gate++;
            continue;
        }
        if (ts_diff(w->items[ra].ts, w->items[rb].ts) > window_sec) {
            st->refused_window++;
            continue;
        }
        int dup = 0;
        for (uint64_t j = 0; j < w->m; j++) {
            if (w->edges[j].a == e.a && w->edges[j].b == e.b) {
                dup = 1;
                break;
            }
        }
        if (dup) {
            st->refused_dup++;
            continue;
        }
        uint64_t fa = dsu_find(w->parent, ra);
        uint64_t fb = dsu_find(w->parent, rb);
        if (fa != fb &&
            !merge_keeps_sources(w->items, w->n, w->parent, fa, fb)) {
            st->refused_source++;
            continue;
        }
        dsu_union(w->items, w->parent, w->size, fa, fb);
        w->edges[w->m++] = e;
        st->admitted++;
    }
}

int bf_kin_build(const char *path, const bf_kin_item_t *items, uint64_t n,
                 const bf_kin_edge_in_t *edges, uint64_t m,
                 uint64_t window_sec, bf_kin_stats_t *stats,
                 char *err, size_t err_size) {
    bf_kin_stats_t st;
    memset(&st, 0, sizeof st);
    if (!path || (!items && n) || (!edges && m)) {
        kin_fail(err, err_size, "bad arguments");
        return -1;
    }
    kin_work_t w;
    memset(&w, 0, sizeof w);
    w.items = malloc((n ? n : 1) * sizeof *w.items);
    w.edges = malloc((m ? m : 1) * sizeof *w.edges);
    w.parent = malloc((n ? n : 1) * sizeof *w.parent);
    w.size = malloc((n ? n : 1) * sizeof *w.size);
    if (!w.items || !w.edges || !w.parent || !w.size) {
        kin_work_free(&w);
        kin_fail(err, err_size, "out of memory");
        return -1;
    }
    memcpy(w.items, items, n * sizeof *w.items);
    qsort(w.items, (size_t)n, sizeof *w.items, item_cmp);
    for (uint64_t i = 1; i < n; i++) {
        if (w.items[i].id == w.items[i - 1].id) {
            kin_work_free(&w);
            kin_fail(err, err_size, "duplicate item id");
            return -1;
        }
    }
    for (uint64_t i = 0; i < n; i++) {
        w.parent[i] = i;
        w.size[i] = 1;
    }
    w.n = n;
    w.m = 0;

    bf_kin_edge_in_t *sorted = NULL;
    if (m) {
        sorted = malloc(m * sizeof *sorted);
        if (!sorted) {
            kin_work_free(&w);
            kin_fail(err, err_size, "out of memory");
            return -1;
        }
        for (uint64_t i = 0; i < m; i++) {
            sorted[i] = edges[i];
            edge_canon(&sorted[i]);
        }
        qsort(sorted, (size_t)m, sizeof *sorted, edge_cmp);
    }
    kin_admit(&w, sorted, m, window_sec, &st);
    free(sorted);
    /* admitted edges stay in (a,b) order: candidates arrived sorted and
     * only appends happened. */
    int rc = kin_emit(path, w.items, w.n, w.edges, w.m, w.parent, w.size,
                      window_sec, err, err_size);
    kin_work_free(&w);
    if (stats) *stats = st;
    return rc;
}

/* ---------- open / attach / query ---------- */

bf_kin_t *bf_kin_open(const char *path, char *err, size_t err_size) {
    if (!path) {
        kin_fail(err, err_size, "bad arguments");
        return NULL;
    }
    size_t img_len = 0;
    uint8_t *img = read_file(path, &img_len, err, err_size);
    if (!img) return NULL;
    bf_bin_header_t h;
    if (bf_bin_parse(img, img_len, BF_MAGIC_BKIN, &h, err, err_size) != 0) {
        free(img);
        return NULL;
    }
    const uint8_t *p = h.body;
    size_t left = (size_t)h.body_len;
    bf_kin_t *k = calloc(1, sizeof *k);
    if (!k) {
        free(img);
        kin_fail(err, err_size, "out of memory");
        return NULL;
    }
    k->path = malloc(strlen(path) + 1);
    if (!k->path) {
        free(k);
        free(img);
        kin_fail(err, err_size, "out of memory");
        return NULL;
    }
    strcpy(k->path, path);

    int bad = 0;
    if (left < 32) bad = 1;
    uint64_t n = 0, m = 0;
    if (!bad) {
        n = bf_bin_rd64(p);
        m = bf_bin_rd64(p + 8);
        k->window_sec = bf_bin_rd64(p + 16);
        uint64_t want = 32 + n * BF_KIN_ITEM_SIZE + m * BF_KIN_EDGE_SIZE +
                        n * 8 + n * 8;
        if (want != h.body_len) bad = 1;
        /* overflow guard: recompute in parts */
        if (n > (1u << 24) || m > (1u << 24)) bad = 1;
        p += 32;
        left -= 32;
    }
    if (!bad) {
        k->items = malloc((n ? n : 1) * sizeof *k->items);
        k->edges = malloc((m ? m : 1) * sizeof *k->edges);
        k->parent = malloc((n ? n : 1) * sizeof *k->parent);
        k->size = malloc((n ? n : 1) * sizeof *k->size);
        if (!k->items || !k->edges || !k->parent || !k->size) bad = 1;
    }
    if (!bad) {
        for (uint64_t i = 0; i < n; i++) {
            k->items[i].id = bf_bin_rd64(p);
            k->items[i].source = bf_bin_rd64(p + 8);
            k->items[i].ts = (int64_t)bf_bin_rd64(p + 16);
            p += BF_KIN_ITEM_SIZE;
        }
        for (uint64_t i = 1; i < n; i++) {
            if (k->items[i].id <= k->items[i - 1].id) {
                bad = 1;
                break;
            }
        }
    }
    if (!bad) {
        for (uint64_t i = 0; i < m; i++) {
            k->edges[i].a = bf_bin_rd64(p);
            k->edges[i].b = bf_bin_rd64(p + 8);
            k->edges[i].sig_jaccard = bits_f32(bf_bin_rd32(p + 16));
            k->edges[i].sig_hamming = bf_bin_rd32(p + 20);
            k->edges[i].band_hits = bf_bin_rd32(p + 24);
            k->edges[i].rare_overlap = bf_bin_rd32(p + 28);
            k->edges[i].ann_score = bits_f32(bf_bin_rd32(p + 32));
            k->edges[i].prov = p[36];
            p += BF_KIN_EDGE_SIZE;
        }
        for (uint64_t i = 0; i < n; i++) {
            k->parent[i] = bf_bin_rd64(p);
            if (k->parent[i] >= n) {
                bad = 1;
                break;
            }
            p += 8;
        }
    }
    if (!bad) {
        for (uint64_t i = 0; i < n; i++) {
            k->size[i] = bf_bin_rd64(p);
            p += 8;
        }
        /* DSU well-formedness: following parents terminates at a root. */
        for (uint64_t i = 0; i < n && !bad; i++) {
            uint64_t r = i;
            for (uint64_t hop = 0; hop <= n; hop++) {
                if (k->parent[r] == r) break;
                r = k->parent[r];
                if (hop == n) bad = 1; /* cycle: no root reachable */
            }
        }
    }
    free(img);
    if (bad) {
        bf_kin_close(k);
        kin_fail(err, err_size, "bad body: counts, order or DSU do not hold");
        return NULL;
    }
    k->n = n;
    k->m = m;
    k->mcap = m;
    (void)left;
    return k;
}

void bf_kin_close(bf_kin_t *k) {
    if (!k) return;
    free(k->path);
    free(k->items);
    free(k->edges);
    free(k->parent);
    free(k->size);
    free(k);
}

uint64_t bf_kin_count(const bf_kin_t *k) {
    return k ? k->n : 0;
}

uint64_t bf_kin_n_edges(const bf_kin_t *k) {
    return k ? k->m : 0;
}

uint64_t bf_kin_n_stories(const bf_kin_t *k) {
    if (!k) return 0;
    uint64_t s = 0;
    for (uint64_t i = 0; i < k->n; i++) {
        if (dsu_find(k->parent, i) == i) s++;
    }
    return s;
}

uint64_t bf_kin_window(const bf_kin_t *k) {
    return k ? k->window_sec : 0;
}

int bf_kin_attach(bf_kin_t *k, const bf_kin_item_t *item,
                  const bf_kin_edge_in_t *edges, uint64_t m,
                  bf_kin_stats_t *stats, char *err, size_t err_size) {
    bf_kin_stats_t st;
    memset(&st, 0, sizeof st);
    if (!k || !item || (!edges && m)) {
        kin_fail(err, err_size, "bad arguments");
        return -1;
    }
    if (row_of(k->items, k->n, item->id) != k->n) {
        kin_fail(err, err_size, "duplicate item id");
        return -1;
    }
    /* New arrays first: on any failure the handle is untouched. */
    bf_kin_item_t *nitems = malloc((k->n + 1) * sizeof *nitems);
    uint64_t *nparent = malloc((k->n + 1) * sizeof *nparent);
    uint64_t *nsize = malloc((k->n + 1) * sizeof *nsize);
    if (!nitems || !nparent || !nsize) {
        free(nitems);
        free(nparent);
        free(nsize);
        kin_fail(err, err_size, "out of memory");
        return -1;
    }
    /* Insert the row in id order, remapping the old DSU through it. */
    uint64_t at = k->n;
    for (uint64_t i = 0; i < k->n; i++) {
        if (k->items[i].id > item->id) {
            at = i;
            break;
        }
    }
    for (uint64_t i = 0, j = 0; i < k->n + 1; i++) {
        if (i == at) {
            nitems[i] = *item;
            nparent[i] = i;
            nsize[i] = 1;
        } else {
            nitems[i] = k->items[j];
            uint64_t par = k->parent[j];
            nparent[i] = par >= at ? par + 1 : par;
            nsize[i] = k->size[j];
            j++;
        }
    }
    /* Roots keep their size; the remap above carried sizes to the wrong
     * rows only for non-roots, which queries never read — but recompute
     * exactly so the persisted array is always truthful. */
    for (uint64_t i = 0; i < k->n + 1; i++) nsize[i] = 0;
    for (uint64_t i = 0; i < k->n + 1; i++) {
        uint64_t r = i;
        while (nparent[r] != r) r = nparent[r];
        nsize[r]++;
    }

    kin_work_t w;
    w.items = nitems;
    w.n = k->n + 1;
    w.edges = malloc((k->m + (m ? m : 1)) * sizeof *w.edges);
    w.parent = nparent;
    w.size = nsize;
    if (!w.edges) {
        free(nitems);
        free(nparent);
        free(nsize);
        kin_fail(err, err_size, "out of memory");
        return -1;
    }
    memcpy(w.edges, k->edges, k->m * sizeof *w.edges);
    w.m = k->m;

    bf_kin_edge_in_t *sorted = NULL;
    if (m) {
        sorted = malloc(m * sizeof *sorted);
        if (!sorted) {
            kin_work_free(&w);
            kin_fail(err, err_size, "out of memory");
            return -1;
        }
        for (uint64_t i = 0; i < m; i++) {
            sorted[i] = edges[i];
            edge_canon(&sorted[i]);
        }
        qsort(sorted, (size_t)m, sizeof *sorted, edge_cmp);
    }
    kin_admit(&w, sorted, m, k->window_sec, &st);
    free(sorted);
    qsort(w.edges, (size_t)w.m, sizeof *w.edges, edge_cmp);

    int rc = kin_emit(k->path, w.items, w.n, w.edges, w.m, w.parent, w.size,
                      k->window_sec, err, err_size);
    if (rc == 0) {
        free(k->items);
        free(k->edges);
        free(k->parent);
        free(k->size);
        k->items = w.items;
        k->edges = w.edges;
        k->parent = w.parent;
        k->size = w.size;
        k->n = w.n;
        k->m = w.m;
        k->mcap = w.m;
    } else {
        kin_work_free(&w);
    }
    if (stats) *stats = st;
    return rc;
}

uint64_t bf_kin_story_of(const bf_kin_t *k, uint64_t id, uint64_t *members,
                         size_t cap, uint64_t *story_id) {
    if (!k) return (uint64_t)-1;
    uint64_t row = row_of(k->items, k->n, id);
    if (row == k->n) return (uint64_t)-1;
    uint64_t root = dsu_find(k->parent, row);
    uint64_t total = 0, min_id = UINT64_MAX;
    for (uint64_t i = 0; i < k->n; i++) {
        if (dsu_find(k->parent, i) == root) {
            if (k->items[i].id < min_id) min_id = k->items[i].id;
            if (members && total < cap) members[total] = k->items[i].id;
            total++;
        }
    }
    /* rows are in id order, so members arrive ascending already */
    if (story_id) *story_id = min_id;
    return total;
}

/* Per-root scratch in one pass: rows are in id order, so the first row met
 * for a root is its story's smallest member. first[r] holds id+1 (0 = not
 * yet met) and latest[r] the newest member's ts. */
static int kin_roots(const bf_kin_t *k, uint64_t **first, int64_t **latest) {
    *first = calloc(k->n ? k->n : 1, sizeof **first);
    *latest = latest ? calloc(k->n ? k->n : 1, sizeof **latest) : NULL;
    if (!*first || (latest && !*latest)) {
        free(*first);
        if (latest) free(*latest);
        return -1;
    }
    for (uint64_t i = 0; i < k->n; i++) {
        uint64_t r = dsu_find(k->parent, i);
        if (!(*first)[r]) {
            (*first)[r] = k->items[i].id + 1;
            if (latest) (*latest)[r] = k->items[i].ts;
        } else if (latest && k->items[i].ts > (*latest)[r]) {
            (*latest)[r] = k->items[i].ts;
        }
    }
    return 0;
}

static int kin_u64_cmp(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return x < y ? -1 : x > y;
}

uint64_t bf_kin_stories(const bf_kin_t *k, uint64_t *ids, size_t cap) {
    if (!k) return 0;
    uint64_t total = 0, *first = NULL;
    if (kin_roots(k, &first, NULL)) return 0;
    for (uint64_t i = 0; i < k->n; i++) {
        if (k->parent[i] != i) continue;
        if (ids && total < cap) ids[total] = first[i] - 1;
        total++;
    }
    free(first);
    if (ids) qsort(ids, total < cap ? (size_t)total : cap, sizeof *ids, kin_u64_cmp);
    return total;
}

uint64_t bf_kin_top_stories(const bf_kin_t *k, int64_t since, uint64_t min_size,
                            bf_kin_story_t *out, size_t cap) {
    if (!k || !out || !cap) return 0;
    uint64_t *first = NULL, got = 0;
    int64_t *latest = NULL;
    if (kin_roots(k, &first, &latest)) return 0;
    for (uint64_t i = 0; i < k->n; i++) {
        if (k->parent[i] != i || k->size[i] < min_size || latest[i] < since) continue;
        bf_kin_story_t s = { first[i] - 1, k->size[i], latest[i] };
        /* keep the best cap by (size desc, latest desc, id asc) */
        size_t at = got < cap ? (size_t)got : cap;
        while (at > 0) {
            const bf_kin_story_t *p = &out[at - 1];
            int better = s.size != p->size ? s.size > p->size
                       : s.latest != p->latest ? s.latest > p->latest : s.id < p->id;
            if (!better) break;
            if (at < cap) out[at] = out[at - 1];
            at--;
        }
        if (at < cap) out[at] = s;
        if (got < cap) got++;
    }
    free(first);
    free(latest);
    return got;
}
