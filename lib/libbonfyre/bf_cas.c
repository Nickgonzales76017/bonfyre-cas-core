/*
 * bf_cas.c — the .bfcas content-addressed chunk store: normalized
 * FastCDC-style chunking, SHA-256 addressing, immutable snapshots.
 */
#include "bf_cas.h"

#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#include "bf_binfile.h"
#include "bonfyre.h"

/* ---------- chunker: normalized Gear/FastCDC equivalent ---------- */

static uint64_t cas_gear[256];
static int cas_gear_ready = 0;

/* splitmix64 from a fixed seed: the v1 Gear table is code, not data, so
 * every host cuts identically without shipping a table. */
static void cas_gear_init(void) {
    uint64_t s = 0x9E3779B97F4A7C15ULL;
    for (int i = 0; i < 256; i++) {
        s += 0x9E3779B97F4A7C15ULL;
        uint64_t z = s;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        cas_gear[i] = z ^ (z >> 31);
    }
    cas_gear_ready = 1;
}

uint64_t bf_cas_split(const uint8_t *data, size_t len, uint64_t *offs,
                      uint64_t *lens, size_t cap) {
    if (!cas_gear_ready) cas_gear_init();
    if (!data || !len) return 0;
    /* avg 2 KiB = 2^11: below average cut on 10 bits (easier), past it on
     * 12 (harder) — the two-level normalization. */
    const uint64_t mask_lo = (1u << 10) - 1;
    const uint64_t mask_hi = (1u << 12) - 1;
    uint64_t n = 0, start = 0, h = 0;
    for (size_t i = 0; i < len; i++) {
        h = (h << 1) + cas_gear[data[i]];
        size_t cur = i - (size_t)start + 1;
        int cut = 0;
        if (cur >= BF_CAS_MAX_CHUNK) {
            cut = 1;
        } else if (cur >= BF_CAS_MIN_CHUNK) {
            uint64_t mask = cur < BF_CAS_AVG_CHUNK ? mask_lo : mask_hi;
            if ((h & mask) == 0) cut = 1;
        }
        if (cut) {
            if (n < cap) {
                offs[n] = (uint64_t)start;
                lens[n] = (uint64_t)cur;
            }
            n++;
            start = i + 1;
            h = 0;
        }
    }
    if ((size_t)start < len) {
        if (n < cap) {
            offs[n] = (uint64_t)start;
            lens[n] = (uint64_t)(len - (size_t)start);
        }
        n++;
    }
    return n;
}

/* ---------- store image ---------- */

typedef struct {
    uint8_t hash[BF_CAS_HASH_SIZE];
    uint64_t len;
    const uint8_t *bytes; /* into img while open; owned after merge */
} cas_chunk_t;

typedef struct {
    uint64_t id;
    uint64_t total_len;
    uint64_t nchunks;
    char *name;
    uint8_t *hashes; /* nchunks * 32 */
} cas_snap_rec_t;

typedef struct {
    uint8_t *img; /* whole file; NULL for a fresh store */
    cas_chunk_t *chunks;
    uint64_t n_chunks;
    cas_snap_rec_t *snaps;
    uint64_t n_snaps;
} cas_store_t;

static void cas_fail(char *err, size_t n, const char *msg) {
    if (err && n) {
        strncpy(err, msg, n - 1);
        err[n - 1] = 0;
    }
}

static void cas_store_free(cas_store_t *s, int free_chunk_bytes) {
    if (!s) return;
    if (free_chunk_bytes) {
        for (uint64_t i = 0; i < s->n_chunks; i++) free((void *)s->chunks[i].bytes);
    }
    free(s->chunks);
    for (uint64_t i = 0; i < s->n_snaps; i++) {
        free(s->snaps[i].name);
        free(s->snaps[i].hashes);
    }
    free(s->snaps);
    free(s->img);
    memset(s, 0, sizeof *s);
}

static int cas_chunk_cmp(const void *pa, const void *pb) {
    return memcmp(((const cas_chunk_t *)pa)->hash,
                  ((const cas_chunk_t *)pb)->hash, BF_CAS_HASH_SIZE);
}

static const cas_chunk_t *cas_find(const cas_store_t *s, const uint8_t h[32]) {
    uint64_t lo = 0, hi = s->n_chunks;
    while (lo < hi) {
        uint64_t mid = lo + (hi - lo) / 2;
        int c = memcmp(h, s->chunks[mid].hash, BF_CAS_HASH_SIZE);
        if (c == 0) return &s->chunks[mid];
        if (c < 0) hi = mid;
        else lo = mid + 1;
    }
    return NULL;
}

static void cas_hash(const uint8_t *data, size_t len, uint8_t out[32]) {
    BfSha256 c;
    bf_sha256_init(&c);
    bf_sha256_update(&c, data, len);
    bf_sha256_final(&c, out);
}

/* Load and fully validate a store file. Chunks borrow s->img. */
static int cas_load(const char *path, cas_store_t *s,
                    char *err, size_t err_size) {
    memset(s, 0, sizeof *s);
    FILE *f = fopen(path, "rb");
    if (!f) {
        cas_fail(err, err_size, "cannot open store");
        return -1;
    }
    if (fseek(f, 0, SEEK_END) != 0) {
        fclose(f);
        cas_fail(err, err_size, "cannot seek store");
        return -1;
    }
    long sz = ftell(f);
    rewind(f);
    if (sz < 0 || (uint64_t)sz > BF_CAS_MAX_FILE) {
        fclose(f);
        cas_fail(err, err_size, "store missing or over the 512 MiB cas cap");
        return -1;
    }
    uint8_t *img = malloc((size_t)sz ? (size_t)sz : 1);
    if (!img) {
        fclose(f);
        cas_fail(err, err_size, "out of memory");
        return -1;
    }
    if (sz && fread(img, 1, (size_t)sz, f) != (size_t)sz) {
        free(img);
        fclose(f);
        cas_fail(err, err_size, "short read");
        return -1;
    }
    fclose(f);
    s->img = img;

    bf_bin_header_t h;
    if (bf_bin_parse(img, (size_t)sz, BF_MAGIC_BCAS, &h, err, err_size) != 0) {
        cas_store_free(s, 0);
        return -1;
    }
    const uint8_t *p = h.body, *end = h.body + h.body_len;
    int bad = 0;
    uint64_t nc = 0, ns = 0, data_bytes = 0;
    if ((size_t)(end - p) < 32) bad = 1;
    if (!bad) {
        nc = bf_bin_rd64(p);
        ns = bf_bin_rd64(p + 8);
        data_bytes = bf_bin_rd64(p + 16);
        p += 32;
        if (nc > (1u << 24) || ns > (1u << 24)) bad = 1;
        if (!bad && (size_t)(end - p) < nc * 48) bad = 1;
    }
    if (!bad) {
        s->chunks = malloc((nc ? nc : 1) * sizeof *s->chunks);
        if (!s->chunks) bad = 1;
    }
    uint64_t sum = 0;
    if (!bad) {
        for (uint64_t i = 0; i < nc; i++) {
            memcpy(s->chunks[i].hash, p, 32);
            uint64_t off = bf_bin_rd64(p + 32);
            uint64_t ln = bf_bin_rd64(p + 40);
            p += 48;
            if (off > h.body_len || ln > h.body_len - off) {
                bad = 1;
                break;
            }
            if (ln == 0 || ln > BF_CAS_MAX_CHUNK + 1) {
                bad = 1;
                break;
            }
            s->chunks[i].len = ln;
            s->chunks[i].bytes = h.body + off;
            sum += ln;
            if (i && memcmp(s->chunks[i - 1].hash, s->chunks[i].hash, 32) >= 0) {
                bad = 1; /* table must be strictly hash-ordered */
                break;
            }
        }
        if (!bad && sum != data_bytes) bad = 1;
    }
    if (!bad) {
        /*
         * Every chunk range must sit inside the data region — the span
         * after the table, exactly data_bytes long — and ranges must not
         * overlap each other.
         */
        uint64_t data_lo = 32 + nc * 48, data_hi = data_lo + data_bytes;
        if (data_hi > h.body_len) bad = 1;
        for (uint64_t i = 0; i < nc && !bad; i++) {
            uint64_t a0 = (uint64_t)(s->chunks[i].bytes - h.body);
            uint64_t a1 = a0 + s->chunks[i].len;
            if (a0 < data_lo || a1 > data_hi) bad = 1;
            for (uint64_t j = i + 1; j < nc; j++) {
                uint64_t b0 = (uint64_t)(s->chunks[j].bytes - h.body);
                uint64_t b1 = b0 + s->chunks[j].len;
                if (a0 < b1 && b0 < a1) bad = 1;
            }
        }
        /* skip the data region: snapshots start where it ends */
        if (!bad) p = h.body + data_hi;
    }
    if (!bad) {
        if ((size_t)(end - p) < 8) bad = 1;
        else if (bf_bin_rd64(p) != ns) bad = 1;
        else p += 8;
    }
    if (!bad) {
        s->snaps = malloc((ns ? ns : 1) * sizeof *s->snaps);
        if (!s->snaps) bad = 1;
        else memset(s->snaps, 0, (ns ? ns : 1) * sizeof *s->snaps);
    }
    uint64_t prev_id = 0;
    if (!bad) {
        for (uint64_t i = 0; i < ns; i++) {
            if ((size_t)(end - p) < 32) {
                bad = 1;
                break;
            }
            uint64_t id = bf_bin_rd64(p);
            uint64_t tlen = bf_bin_rd64(p + 8);
            uint64_t nch = bf_bin_rd64(p + 16);
            uint64_t nlen = bf_bin_rd64(p + 24);
            p += 32;
            if (id <= prev_id || nch > (1u << 24) || nlen > 4096) {
                bad = 1;
                break;
            }
            prev_id = id;
            if ((size_t)(end - p) < nlen) {
                bad = 1;
                break;
            }
            s->snaps[i].name = malloc((size_t)nlen + 1);
            s->snaps[i].hashes = malloc((nch ? nch : 1) * 32);
            if (!s->snaps[i].name || !s->snaps[i].hashes) {
                bad = 1;
                break;
            }
            memcpy(s->snaps[i].name, p, (size_t)nlen);
            s->snaps[i].name[nlen] = 0;
            p += (nlen + 7) & ~(uint64_t)7;
            if ((size_t)(end - p) < nch * 32) {
                bad = 1;
                break;
            }
            memcpy(s->snaps[i].hashes, p, (size_t)nch * 32);
            p += nch * 32;
            s->snaps[i].id = id;
            s->snaps[i].total_len = tlen;
            s->snaps[i].nchunks = nch;
            s->n_snaps++;
            /* every hash resolves, and the lengths add up */
            uint64_t acc = 0;
            for (uint64_t c = 0; c < nch; c++) {
                const uint8_t *hh = s->snaps[i].hashes + c * 32;
                uint64_t lo = 0, hi = nc;
                const cas_chunk_t *hit = NULL;
                while (lo < hi) {
                    uint64_t mid = lo + (hi - lo) / 2;
                    int co = memcmp(hh, s->chunks[mid].hash, 32);
                    if (co == 0) {
                        hit = &s->chunks[mid];
                        break;
                    }
                    if (co < 0) hi = mid;
                    else lo = mid + 1;
                }
                if (!hit) {
                    bad = 1;
                    break;
                }
                acc += hit->len;
            }
            if (!bad && acc != tlen) bad = 1;
            if (bad) break;
        }
        if (!bad && p != end) bad = 1;
    }
    if (bad) {
        cas_store_free(s, 0);
        cas_fail(err, err_size, "bad body: cas tables do not hold");
        return -1;
    }
    s->n_chunks = nc;
    return 0;
}

/* Serialize chunks (hash order) + snapshots to path via tmp+rename. */
static int cas_emit(const char *path, cas_chunk_t *chunks, uint64_t nc,
                    cas_snap_rec_t *snaps, uint64_t ns,
                    char *err, size_t err_size) {
    qsort(chunks, (size_t)nc, sizeof *chunks, cas_chunk_cmp);
    uint64_t data_bytes = 0;
    for (uint64_t i = 0; i < nc; i++) data_bytes += chunks[i].len;
    uint64_t snap_bytes = 8;
    for (uint64_t i = 0; i < ns; i++) {
        size_t nlen = strlen(snaps[i].name);
        snap_bytes += 32 + ((nlen + 7) & ~(uint64_t)7) + snaps[i].nchunks * 32;
    }
    uint64_t body_len = 32 + nc * 48 + data_bytes + snap_bytes;
    uint8_t *body = malloc((size_t)body_len ? (size_t)body_len : 1);
    if (!body) {
        cas_fail(err, err_size, "out of memory");
        return -1;
    }
    uint8_t *p = body;
    bf_bin_wr64(p, nc);
    bf_bin_wr64(p + 8, ns);
    bf_bin_wr64(p + 16, data_bytes);
    bf_bin_wr64(p + 24, 0);
    p += 32;
    uint64_t data_off = 32 + nc * 48;
    for (uint64_t i = 0; i < nc; i++) {
        memcpy(p, chunks[i].hash, 32);
        bf_bin_wr64(p + 32, data_off);
        bf_bin_wr64(p + 40, chunks[i].len);
        memcpy(body + data_off, chunks[i].bytes, (size_t)chunks[i].len);
        data_off += chunks[i].len;
        p += 48;
    }
    /* snapshots start past the data region, not past the table */
    p = body + data_off;
    bf_bin_wr64(p, ns);
    p += 8;
    for (uint64_t i = 0; i < ns; i++) {
        size_t nlen = strlen(snaps[i].name);
        size_t pad = ((nlen + 7) & ~(size_t)7);
        bf_bin_wr64(p, snaps[i].id);
        bf_bin_wr64(p + 8, snaps[i].total_len);
        bf_bin_wr64(p + 16, snaps[i].nchunks);
        bf_bin_wr64(p + 24, (uint64_t)nlen);
        p += 32;
        memcpy(p, snaps[i].name, nlen);
        memset(p + nlen, 0, pad - nlen);
        p += pad;
        memcpy(p, snaps[i].hashes, (size_t)snaps[i].nchunks * 32);
        p += snaps[i].nchunks * 32;
    }

    uint8_t hdr[BF_BINFILE_HDRLEN];
    bf_bin_emit(hdr, BF_MAGIC_BCAS, 0, body, body_len);
    size_t plen = strlen(path);
    char *tmp = malloc(plen + 5);
    if (!tmp) {
        free(body);
        cas_fail(err, err_size, "out of memory");
        return -1;
    }
    memcpy(tmp, path, plen);
    memcpy(tmp + plen, ".tmp", 5);
    FILE *f = fopen(tmp, "wb");
    if (!f) {
        free(tmp);
        free(body);
        cas_fail(err, err_size, "cannot write temp file");
        return -1;
    }
    int ok = fwrite(hdr, 1, sizeof hdr, f) == sizeof hdr &&
             (!body_len || fwrite(body, 1, (size_t)body_len, f) == (size_t)body_len);
    free(body);
    if (fclose(f) != 0) ok = 0;
    if (!ok) {
        remove(tmp);
        free(tmp);
        cas_fail(err, err_size, "short write");
        return -1;
    }
    /* verify-before-publish, as in every family writer */
    cas_store_t v;
    char verr[128];
    if (cas_load(tmp, &v, verr, sizeof verr) != 0) {
        remove(tmp);
        free(tmp);
        cas_fail(err, err_size, verr);
        return -1;
    }
    cas_store_free(&v, 0);
    if (rename(tmp, path) != 0) {
        remove(tmp);
        free(tmp);
        cas_fail(err, err_size, "cannot publish temp file");
        return -1;
    }
    free(tmp);
    return 0;
}

/* ---------- public API ---------- */

int bf_cas_put(const char *store_path, const char *name, const uint8_t *data,
               size_t len, uint64_t *snap_out, bf_cas_put_stats_t *stats,
               char *err, size_t err_size) {
    bf_cas_put_stats_t st;
    memset(&st, 0, sizeof st);
    st.bytes = (uint64_t)len;
    if (!store_path || !name || (!data && len) || strlen(name) > 4096) {
        cas_fail(err, err_size, "bad arguments");
        return -1;
    }
    if (len > BF_CAS_MAX_BLOB) {
        cas_fail(err, err_size, "blob over the 128 MiB put cap");
        return -1;
    }
    cas_store_t s;
    memset(&s, 0, sizeof s);
    FILE *probe = fopen(store_path, "rb");
    if (probe) {
        fclose(probe);
        if (cas_load(store_path, &s, err, err_size) != 0) return -1;
    }

    uint64_t ncut = bf_cas_split(data, len, NULL, NULL, 0);
    uint64_t *offs = malloc((ncut ? ncut : 1) * sizeof *offs);
    uint64_t *lens = malloc((ncut ? ncut : 1) * sizeof *lens);
    uint8_t *hashes = malloc((ncut ? ncut : 1) * 32);
    if (!offs || !lens || !hashes) {
        free(offs);
        free(lens);
        free(hashes);
        cas_store_free(&s, 0);
        cas_fail(err, err_size, "out of memory");
        return -1;
    }
    bf_cas_split(data, len, offs, lens, (size_t)ncut);
    for (uint64_t i = 0; i < ncut; i++)
        cas_hash(data + offs[i], (size_t)lens[i], hashes + i * 32);

    /*
     * Merge: fresh chunks join the table with owned byte copies, tracked
     * in `owned` so the post-emit sort cannot strand them; old rows keep
     * borrowing s.img. cas_emit copies every byte out before s is freed.
     */
    uint8_t **owned = malloc((ncut ? ncut : 1) * sizeof *owned);
    cas_chunk_t *nch = realloc(s.chunks, (s.n_chunks + ncut + 1) * sizeof *nch);
    if (!owned || (!nch && s.n_chunks + ncut)) {
        free(owned);
        free(offs);
        free(lens);
        free(hashes);
        cas_store_free(&s, 0);
        cas_fail(err, err_size, "out of memory");
        return -1;
    }
    s.chunks = nch;
    uint64_t old_n = s.n_chunks;
    int oom = 0;
    for (uint64_t i = 0; i < ncut && !oom; i++) {
        /* the old table is sorted and fresh rows sit past old_n, outside
         * the binary search range, so the lookup stays exact; the
         * within-put scan below covers the tail. */
        cas_store_t old_view = s;
        old_view.n_chunks = old_n;
        int seen = cas_find(&old_view, hashes + i * 32) != NULL;
        if (!seen) {
            for (uint64_t k = 0; k < i; k++) {
                if (!memcmp(hashes + k * 32, hashes + i * 32, 32)) {
                    seen = 1;
                    break;
                }
            }
        }
        if (seen) {
            st.reused++;
            continue;
        }
        uint8_t *cp = malloc((size_t)lens[i]);
        if (!cp) {
            oom = 1;
            break;
        }
        memcpy(cp, data + offs[i], (size_t)lens[i]);
        owned[st.fresh] = cp;
        memcpy(s.chunks[old_n + st.fresh].hash, hashes + i * 32, 32);
        s.chunks[old_n + st.fresh].len = lens[i];
        s.chunks[old_n + st.fresh].bytes = cp;
        st.fresh++;
    }
    st.chunks = ncut;
    s.n_chunks = old_n + st.fresh;

    uint64_t id = s.n_snaps ? s.snaps[s.n_snaps - 1].id + 1 : 1;
    cas_snap_rec_t *nsn = NULL;
    char *nname = NULL;
    uint8_t *nh = NULL;
    if (!oom) {
        nsn = realloc(s.snaps, (s.n_snaps + 1) * sizeof *nsn);
        if (nsn) s.snaps = nsn;
        else oom = 1;
        nname = malloc(strlen(name) + 1);
        nh = malloc((ncut ? ncut : 1) * 32);
        if (!nname || !nh) oom = 1;
    }
    int rc = -1;
    if (!oom) {
        strcpy(nname, name);
        memcpy(nh, hashes, (size_t)ncut * 32);
        s.snaps[s.n_snaps].id = id;
        s.snaps[s.n_snaps].total_len = (uint64_t)len;
        s.snaps[s.n_snaps].nchunks = ncut;
        s.snaps[s.n_snaps].name = nname;
        s.snaps[s.n_snaps].hashes = nh;
        s.n_snaps++;
        rc = cas_emit(store_path, s.chunks, s.n_chunks, s.snaps, s.n_snaps,
                      err, err_size);
    } else {
        /* s.snaps already holds the grown array when realloc won; the
         * store free below releases it exactly once. */
        free(nname);
        free(nh);
        cas_fail(err, err_size, "out of memory");
    }
    for (uint64_t f = 0; f < st.fresh; f++) free(owned[f]);
    free(owned);
    free(offs);
    free(lens);
    free(hashes);
    cas_store_free(&s, 0);
    if (stats) *stats = st;
    if (rc == 0 && snap_out) *snap_out = id;
    return rc;
}

void bf_cas_snaps_free(bf_cas_snap_t *snaps, uint64_t n) {
    if (!snaps) return;
    for (uint64_t i = 0; i < n; i++) free(snaps[i].name);
    free(snaps);
}

int bf_cas_get(const char *store_path, const char *snap_ref, uint8_t **data_out,
               size_t *len_out, uint64_t *snap_out, char *err, size_t err_size) {
    if (!store_path || !snap_ref || !data_out || !len_out) {
        cas_fail(err, err_size, "bad arguments");
        return -1;
    }
    *data_out = NULL;
    *len_out = 0;
    cas_store_t s;
    if (cas_load(store_path, &s, err, err_size) != 0) return -1;
    const cas_snap_rec_t *hit = NULL;
    /* decimal ids resolve first; otherwise the newest snapshot of that name */
    char *end = NULL;
    uint64_t want = (uint64_t)strtoull(snap_ref, &end, 10);
    if (end && !*end && snap_ref[0]) {
        for (uint64_t i = 0; i < s.n_snaps; i++) {
            if (s.snaps[i].id == want) {
                hit = &s.snaps[i];
                break;
            }
        }
    }
    if (!hit) {
        for (uint64_t i = s.n_snaps; i > 0; i--) {
            if (!strcmp(s.snaps[i - 1].name, snap_ref)) {
                hit = &s.snaps[i - 1];
                break;
            }
        }
    }
    if (!hit) {
        cas_store_free(&s, 0);
        cas_fail(err, err_size, "no such snapshot");
        return -1;
    }
    size_t total = (size_t)hit->total_len;
    uint8_t *out = malloc(total ? total : 1);
    if (!out) {
        cas_store_free(&s, 0);
        cas_fail(err, err_size, "out of memory");
        return -1;
    }
    size_t at = 0;
    for (uint64_t c = 0; c < hit->nchunks; c++) {
        const cas_chunk_t *ch = cas_find(&s, hit->hashes + c * 32);
        if (!ch || at + ch->len > total) {
            free(out);
            cas_store_free(&s, 0);
            cas_fail(err, err_size, "snapshot names an unknown chunk");
            return -1;
        }
        /* addresses are verified on the way out, not trusted */
        uint8_t hh[32];
        cas_hash(ch->bytes, (size_t)ch->len, hh);
        if (memcmp(hh, ch->hash, 32)) {
            free(out);
            cas_store_free(&s, 0);
            cas_fail(err, err_size, "chunk address mismatch");
            return -1;
        }
        memcpy(out + at, ch->bytes, (size_t)ch->len);
        at += (size_t)ch->len;
    }
    if (at != total) {
        free(out);
        cas_store_free(&s, 0);
        cas_fail(err, err_size, "snapshot length mismatch");
        return -1;
    }
    if (snap_out) *snap_out = hit->id;
    *data_out = out;
    *len_out = total;
    cas_store_free(&s, 0);
    return 0;
}

int bf_cas_list(const char *store_path, bf_cas_snap_t **out, uint64_t *n_out,
                uint64_t *n_chunks, char *err, size_t err_size) {
    if (!store_path || !out || !n_out) {
        cas_fail(err, err_size, "bad arguments");
        return -1;
    }
    *out = NULL;
    *n_out = 0;
    cas_store_t s;
    if (cas_load(store_path, &s, err, err_size) != 0) return -1;
    bf_cas_snap_t *v = malloc((s.n_snaps ? s.n_snaps : 1) * sizeof *v);
    if (!v) {
        cas_store_free(&s, 0);
        cas_fail(err, err_size, "out of memory");
        return -1;
    }
    for (uint64_t i = 0; i < s.n_snaps; i++) {
        v[i].id = s.snaps[i].id;
        v[i].total_len = s.snaps[i].total_len;
        v[i].nchunks = s.snaps[i].nchunks;
        v[i].name = malloc(strlen(s.snaps[i].name) + 1);
        if (!v[i].name) {
            for (uint64_t k = 0; k < i; k++) free(v[k].name);
            free(v);
            cas_store_free(&s, 0);
            cas_fail(err, err_size, "out of memory");
            return -1;
        }
        strcpy(v[i].name, s.snaps[i].name);
    }
    *out = v;
    *n_out = s.n_snaps;
    if (n_chunks) *n_chunks = s.n_chunks;
    cas_store_free(&s, 0);
    return 0;
}

void bf_cas_hex(const uint8_t *data, size_t len, char hex[65]) {
    static const char *d = "0123456789abcdef";
    uint8_t h[32];
    cas_hash(data ? data : (const uint8_t *)"", len, h);
    for (int i = 0; i < 32; i++) {
        hex[2 * i] = d[h[i] >> 4];
        hex[2 * i + 1] = d[h[i] & 15];
    }
    hex[64] = 0;
}
