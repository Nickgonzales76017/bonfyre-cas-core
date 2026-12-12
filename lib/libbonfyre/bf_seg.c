/* bf_seg.c — .bfseg: an immutable inverted-index segment over kept items.
 *
 * The builder reads the item archive's rows (title, body, by, publisher),
 * tokenizes each field, and writes the term dictionary (a minimal FST over
 * the sorted terms), Elias-Fano coded posting lists with block-max bounds,
 * and the per-document field lengths BM25 scores from. The reader ranks
 * with FTS5's BM25 exactly, so the segment answers the archive's word
 * ranking in the same order the triggers-backed index does.
 *
 * One honest narrowing, witnessed rather than assumed: the tokenizer is
 * an ASCII subset of unicode61 (no diacritic folding). Terms are
 * porter-stemmed exactly as FTS5's porter tokenizer stems them; the parity
 * test proves it by comparing the segment's terms against FTS5's own
 * tokenization (fts5vocab) before it compares any ranking.
 */
#include "bf_str.h"
#include "bf_seg.h"
#include "bf_format.h"

#include <math.h>
#include <sqlite3.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

const double bf_seg_archive_weights[BF_SEG_FIELDS] = {8.0, 1.0, 3.0, 3.0};

/* FTS5's BM25 constants (fts5.c): k1=1.2, b=0.75. */
#define BF_SEG_K1 1.2
#define BF_SEG_B 0.75
/* One block-max bound covers this many postings of one term. */
#define BF_SEG_BLOCK 128

int bf_format_is_seg(const char magic[4]) {
    return magic && !memcmp(magic, BF_FORMAT_MAGIC_SEG, 4);
}

int bf_format_sniff(const char *path, char magic[4], uint32_t *version) {
    FILE *f;
    unsigned char prefix[BF_FORMAT_PREFIX_LEN];
    if (!path || !magic || !version) return -1;
    f = fopen(path, "rb");
    if (!f) return -1;
    if (fread(prefix, 1, sizeof prefix, f) != sizeof prefix) { fclose(f); return -1; }
    fclose(f);
    memcpy(magic, prefix, 4);
    memcpy(version, prefix + 4, 4);
    return 0;
}

/* ------------------------------------------------------- little-endian I/O */

static uint32_t seg_read_u32(const unsigned char *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

static uint64_t seg_read_u64(const unsigned char *p) {
    uint64_t v = 0;
    int i;
    for (i = 7; i >= 0; i--) v = (v << 8) | p[i];
    return v;
}

static void seg_write_u32(unsigned char *p, uint32_t v) {
    p[0] = (unsigned char)v; p[1] = (unsigned char)(v >> 8);
    p[2] = (unsigned char)(v >> 16); p[3] = (unsigned char)(v >> 24);
}

static void seg_write_u64(unsigned char *p, uint64_t v) {
    int i;
    for (i = 0; i < 8; i++) { p[i] = (unsigned char)v; v >>= 8; }
}

static void seg_write_f32(unsigned char *p, float v) { memcpy(p, &v, 4); }
static float seg_read_f32(const unsigned char *p) { float v; memcpy(&v, p, 4); return v; }

/* Unsigned varint (MSB continuation). Returns bytes written, or bytes
 * consumed (0 when the buffer ends first). */
static size_t seg_write_varint(unsigned char *p, uint64_t v) {
    size_t n = 0;
    do { p[n++] = (unsigned char)((v & 0x7f) | (v > 0x7f ? 0x80 : 0)); v >>= 7; } while (v);
    return n;
}

static size_t seg_read_varint(const unsigned char *p, const unsigned char *end, uint64_t *v) {
    uint64_t value = 0;
    unsigned shift = 0;
    size_t n = 0;
    for (;;) {
        unsigned char b;
        if (p + n >= end || shift > 63) return 0;
        b = p[n++];
        value |= (uint64_t)(b & 0x7f) << shift;
        if (!(b & 0x80)) { *v = value; return n; }
        shift += 7;
    }
}

/* ------------------------------------------------------------- tokenizer */

/* Classic Porter stemming, matching FTS5's porter tokenizer exactly: words
 * of two letters or fewer pass through; longer words lose inflections by
 * the 1a-5b rules. Verified word by word against fts5vocab output (see the
 * parity test). */
static int seg_stem_vowel(const char *w, int i) {
    char c = w[i];
    if (c == 'a' || c == 'e' || c == 'i' || c == 'o' || c == 'u') return 1;
    if (c == 'y') return i > 0 && !seg_stem_vowel(w, i - 1);
    return 0;
}
/* The measure m: runs of vowels followed by runs of consonants. */
static int seg_stem_m(const char *w, int n) {
    int i = 0, m = 0;
    while (i < n && !seg_stem_vowel(w, i)) i++;
    while (i < n) {
        while (i < n && seg_stem_vowel(w, i)) i++;
        if (i >= n) break;
        m++;
        while (i < n && !seg_stem_vowel(w, i)) i++;
    }
    return m;
}
static int seg_stem_any_vowel(const char *w, int n) {
    int i;
    for (i = 0; i < n; i++) if (seg_stem_vowel(w, i)) return 1;
    return 0;
}
static int seg_stem_double(const char *w, int n) {
    return n >= 2 && w[n - 1] == w[n - 2] && !seg_stem_vowel(w, n - 1);
}
/* Ends consonant-vowel-consonant with a plain final consonant. */
static int seg_stem_cvc(const char *w, int n) {
    char c;
    if (n < 3 || seg_stem_vowel(w, n - 1) || !seg_stem_vowel(w, n - 2) || seg_stem_vowel(w, n - 3)) return 0;
    c = w[n - 1];
    return c != 'w' && c != 'x' && c != 'y';
}
static int seg_stem_ends(const char *w, int n, const char *s) {
    int L = (int)strlen(s);
    return n >= L && !memcmp(w + n - L, s, (size_t)L);
}
/* When w ends with `from` and the stem's measure clears `min`, rewrite the
 * ending to `to` and return the new length; otherwise return n. */
static int seg_stem_swap(char *w, int n, const char *from, const char *to, int min) {
    int fl = (int)strlen(from), tl = (int)strlen(to);
    if (!seg_stem_ends(w, n, from)) return n;
    if (seg_stem_m(w, n - fl) <= min) return n;
    memcpy(w + n - fl, to, (size_t)tl);
    return n - fl + tl;
}
static int seg_stem_word(char *w, int n) {
    if (n <= 2) return n;
    /* Step 1a. */
    if (seg_stem_ends(w, n, "sses")) n -= 2;
    else if (seg_stem_ends(w, n, "ies")) n -= 2;
    else if (!seg_stem_ends(w, n, "ss") && seg_stem_ends(w, n, "s")) n--;
    /* Step 1b. */
    {
        int again = 0;
        if (seg_stem_ends(w, n, "eed")) {
            if (seg_stem_m(w, n - 3) > 0) n--;
        } else if (seg_stem_ends(w, n, "ed")) {
            if (seg_stem_any_vowel(w, n - 2)) { n -= 2; again = 1; }
        } else if (seg_stem_ends(w, n, "ing")) {
            if (seg_stem_any_vowel(w, n - 3)) { n -= 3; again = 1; }
        }
        if (again) {
            if (seg_stem_ends(w, n, "at") || seg_stem_ends(w, n, "bl") || seg_stem_ends(w, n, "iz")) {
                w[n++] = 'e';
            } else if (seg_stem_double(w, n) && w[n - 1] != 'l' && w[n - 1] != 's' && w[n - 1] != 'z') {
                n--;
            } else if (seg_stem_m(w, n) == 1 && seg_stem_cvc(w, n)) {
                w[n++] = 'e';
            }
        }
    }
    /* Step 1c. */
    if (seg_stem_ends(w, n, "y") && seg_stem_any_vowel(w, n - 1)) w[n - 1] = 'i';
    /* Step 2. The first matching suffix is the only candidate: a failed
     * guard stops the step (argument keeps its ment; no ent fallback).
     * The overlapping ational/tional pair is the exception FTS5's porter
     * shows: ational takes a longer stem, a short one falls through to
     * tional (operational->oper, relational->relat). */
    if (seg_stem_ends(w, n, "ational")) {
        if (seg_stem_m(w, n - 7) > 1) { memcpy(w + n - 7, "ate", 3); n -= 4; }
        else if (seg_stem_m(w, n - 6) > 0) { memcpy(w + n - 6, "tion", 4); n -= 2; }
    } else {
        static const char *const from[] = {"tional", "enci", "anci", "izer", "bli",
            "alli", "entli", "eli", "ousli", "ization", "ation", "ator", "alism",
            "iveness", "fulness", "ousness", "aliti", "iviti", "biliti", "logi", NULL};
        static const char *const to[] = {"tion", "ence", "ance", "ize", "ble",
            "al", "ent", "e", "ous", "ize", "ate", "ate", "al",
            "ive", "ful", "ous", "al", "ive", "ble", "log"};
        int i;
        for (i = 0; from[i]; i++) {
            if (!seg_stem_ends(w, n, from[i])) continue;
            n = seg_stem_swap(w, n, from[i], to[i], 0);
            break;
        }
    }
    /* Step 3. */
    {
        static const char *const from[] = {"icate", "ative", "alize", "iciti", "ical", "ful", "ness", NULL};
        static const char *const to[] = {"ic", "", "al", "ic", "ic", "", ""};
        int i;
        for (i = 0; from[i]; i++) {
            if (!seg_stem_ends(w, n, from[i])) continue;
            n = seg_stem_swap(w, n, from[i], to[i], 0);
            break;
        }
    }
    /* Step 4. Longest match wins within ement/ment/ent, then the guard
     * decides; nothing falls through to a shorter suffix. */
    {
        static const char *const drop[] = {"ement", "ment", "ent", "al", "ance", "ence", "er",
            "ic", "able", "ible", "ant", "ou", "ism", "ate", "iti", "ous", "ive", "ize", NULL};
        int i, matched = 0;
        for (i = 0; drop[i]; i++) {
            if (!seg_stem_ends(w, n, drop[i])) continue;
            n = seg_stem_swap(w, n, drop[i], "", 1);
            matched = 1;
            break;
        }
        /* The ion rule is the same chain's last link: it runs only when no
         * drop matched (commissioner keeps its mission, condition its own). */
        if (!matched && n >= 4 && seg_stem_ends(w, n, "ion") && (w[n - 4] == 's' || w[n - 4] == 't') &&
            seg_stem_m(w, n - 3) > 1) n -= 3;
    }
    /* Steps 5a, 5b. */
    if (seg_stem_ends(w, n, "e")) {
        int m = seg_stem_m(w, n - 1);
        if (m > 1 || (m == 1 && !seg_stem_cvc(w, n - 1))) n--;
    }
    if (seg_stem_m(w, n) > 1 && seg_stem_double(w, n) && w[n - 1] == 'l') n--;
    return n;
}

void bf_seg_tokenize(const char *text, bf_seg_token_fn fn, void *ctx) {
    /* ASCII subset of unicode61: fold A-Z, keep [a-z0-9] runs, porter-stem
     * each run. Bytes at or above 0x80 separate (unicode61 would fold them;
     * a known gap). */
    static char folded[256];
    static int ready = 0;
    const unsigned char *p;
    size_t i;
    char word[512];
    size_t len = 0;
    if (!ready) {
        for (i = 0; i < 256; i++) folded[i] = (char)i;
        for (i = 'A'; i <= 'Z'; i++) folded[i] = (char)(i - 'A' + 'a');
        ready = 1;
    }
    if (!text || !fn) return;
    for (p = (const unsigned char *)text; ; p++) {
        unsigned char c = *p;
        int keep = (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9');
        if (keep && len < sizeof(word) - 1) {
            word[len++] = folded[c];
        } else if (keep) {
            /* Longer than any word the dictionary keeps: consume it so it
             * stays one token, capped at the buffer. */
            len = sizeof(word) - 1;
        }
        if (!keep || !c) {
            if (len) {
                word[len] = '\0';
                len = (size_t)seg_stem_word(word, (int)len);
                word[len] = '\0';
                if (len) fn(word, len, ctx);
                len = 0;
            }
            if (!c) return;
        }
    }
}

int bf_seg_parse_match(const char *match, char *out, size_t out_cap) {
    /* `"a" "b"` -> ("a b", every-word); `"a" OR "b"` -> ("a b", any-word).
     * Anything else is malformed: the ranking only builds these two. */
    const char *p = match;
    size_t used = 0;
    int any = 0, words = 0;
    if (!match || !out || !out_cap) return -1;
    out[0] = '\0';
    while (*p) {
        const char *end;
        size_t len;
        while (*p == ' ') p++;
        if (!*p) break;
        if (*p == '"') {
            p++;
            end = strchr(p, '"');
            if (!end || end == p) return -1;
            len = (size_t)(end - p);
            if (used + (words ? 1 : 0) + len + 1 > out_cap) return -1;
            if (words) out[used++] = ' ';
            memcpy(out + used, p, len);
            used += len;
            out[used] = '\0';
            words++;
            p = end + 1;
        } else if ((p[0] == 'O' || p[0] == 'o') && (p[1] == 'R' || p[1] == 'r') &&
                   (p[2] == ' ' || !p[2])) {
            any = 1;
            p += 2;
        } else {
            return -1;
        }
    }
    if (!words) return -1;
    return any ? 0 : 1;
}

/* --------------------------------------------------- Elias-Fano sequences */

/* Elias-Fano layout: u32 count, u32 low_width, u32 lows_len, u32 highs_len,
 * then the packed low bits (count*width bits) and the high parts in unary
 * (bit h[i]+i set for each value). Strictly ascending values only. */
static void seg_bit_set(unsigned char *bits, size_t i) { bits[i / 8] |= (unsigned char)(1u << (i % 8)); }
static int seg_bit_get(const unsigned char *bits, size_t i) { return (bits[i / 8] >> (i % 8)) & 1; }

/* Encodes strictly ascending values into out. out must hold 16 + 4*count +
 * count + 64 bytes (generous; the encoding is far smaller). Returns the
 * bytes used, 0 when count is 0 or a value breaks the ascending order. */
static size_t seg_ef_encode(const uint32_t *v, uint32_t count, unsigned char *out) {
    uint32_t ratio, width = 0, i, high_max = 0;
    size_t lows_len, highs_len, at;
    if (!count) return 0;
    ratio = (v[count - 1] + 1) / count;
    while ((ratio >> (width + 1)) > 0 && width < 31) width++;
    for (i = 0; i < count; i++) {
        uint32_t high = width >= 32 ? 0 : (v[i] >> width);
        if (i && v[i] <= v[i - 1]) return 0;
        if (high > high_max) high_max = high;
    }
    lows_len = ((size_t)count * width + 7) / 8;
    highs_len = ((size_t)count + high_max + 1 + 7) / 8;
    seg_write_u32(out, count);
    seg_write_u32(out + 4, width);
    seg_write_u32(out + 8, (uint32_t)lows_len);
    seg_write_u32(out + 12, (uint32_t)highs_len);
    memset(out + 16, 0, lows_len + highs_len);
    for (i = 0; i < count; i++) {
        uint32_t b;
        for (b = 0; b < width; b++)
            if ((v[i] >> b) & 1) seg_bit_set(out + 16, (size_t)i * width + b);
        seg_bit_set(out + 16 + lows_len, (size_t)(width >= 32 ? 0 : (v[i] >> width)) + i);
    }
    at = 16 + lows_len + highs_len;
    return at;
}

/* Decodes into a malloc'd array (*values, *count) and reports the bytes
 * consumed in *used. Returns 0 on success, -1 on truncation or corruption. */
static int seg_ef_decode(const unsigned char *p, const unsigned char *end,
                         uint32_t **values, uint32_t *count, size_t *used) {
    uint32_t n, width, lows_len, highs_len, i, ones = 0;
    size_t pos = 0, total;
    const unsigned char *lows, *highs;
    uint32_t *v;
    *values = NULL;
    *count = 0;
    *used = 0;
    if ((size_t)(end - p) < 16) return -1;
    n = seg_read_u32(p);
    width = seg_read_u32(p + 4);
    lows_len = seg_read_u32(p + 8);
    highs_len = seg_read_u32(p + 12);
    if (!n || width > 31) return -1;
    total = 16 + lows_len + highs_len;
    if ((size_t)(end - p) < total) return -1;
    if (lows_len < ((size_t)n * width + 7) / 8) return -1;
    lows = p + 16;
    highs = p + 16 + lows_len;
    v = malloc(sizeof(*v) * n);
    if (!v) return -1;
    for (i = 0; i < n; i++) {
        uint32_t b, low = 0;
        /* The i-th one bit sits at high+i; scan for it. */
        for (;;) {
            if (pos >= (size_t)highs_len * 8) { free(v); return -1; }
            if (seg_bit_get(highs, pos++)) break;
        }
        ones++;
        {
            uint32_t high = (uint32_t)(pos - ones);
            for (b = 0; b < width; b++)
                if (seg_bit_get(lows, (size_t)i * width + b)) low |= (1u << b);
            v[i] = (high << width) | low;
        }
        if (i && v[i] <= v[i - 1]) { free(v); return -1; }
    }
    *values = v;
    *count = n;
    *used = total;
    return 0;
}

/* ------------------------------------- the term dictionary (a minimal FST) */

/* Terms enter in ascending byte order and leave as a minimal deterministic
 * transducer from term bytes to term ordinal (Daciuk's incremental
 * construction: only the previous word's path stays unminimized, and
 * equivalent states collapse through the register). */
typedef struct { unsigned char byte; uint32_t target; } SegTrans;

typedef struct {
    SegTrans *trans;
    uint32_t ntrans, cap;
    int32_t final; /* term ordinal, or -1 when the state accepts nothing */
} SegState;

typedef struct {
    SegState *states;
    uint32_t nstates, cap;
    uint32_t *stack; /* state ids along the previous word's path */
    size_t stack_cap;
    unsigned char *prev;
    size_t prev_len, prev_cap;
    /* The register: minimized states by signature hash (open addressing,
     * 0 = empty slot holding state id + 1). */
    uint32_t *slots;
    size_t nslots, nused;
} SegFstBuilder;

static void seg_state_free(SegState *s) { free(s->trans); s->trans = NULL; s->ntrans = s->cap = 0; }

static uint32_t seg_state_hash(const SegState *s) {
    /* FNV-1a over the final output and the transition list. */
    uint32_t h = 2166136261u, i;
    h ^= (uint32_t)(s->final + 1); h *= 16777619u;
    for (i = 0; i < s->ntrans; i++) {
        h ^= s->trans[i].byte; h *= 16777619u;
        h ^= s->trans[i].target; h *= 16777619u;
    }
    return h ? h : 1;
}

static int seg_state_same(const SegState *a, const SegState *b) {
    uint32_t i;
    if (a->final != b->final || a->ntrans != b->ntrans) return 0;
    for (i = 0; i < a->ntrans; i++)
        if (a->trans[i].byte != b->trans[i].byte || a->trans[i].target != b->trans[i].target) return 0;
    return 1;
}

static int seg_fst_builder_init(SegFstBuilder *b) {
    memset(b, 0, sizeof *b);
    b->states = malloc(sizeof(SegState) * 16);
    b->slots = calloc(64, sizeof(uint32_t));
    b->stack = malloc(sizeof(uint32_t) * 64);
    b->prev = malloc(64);
    if (!b->states || !b->slots || !b->stack || !b->prev) return -1;
    b->cap = 16;
    b->nslots = 64;
    b->stack_cap = 64;
    b->prev_cap = 64;
    b->states[0].trans = NULL;
    b->states[0].ntrans = b->states[0].cap = 0;
    b->states[0].final = -1;
    b->nstates = 1;
    b->stack[0] = 0;
    return 0;
}

static void seg_fst_builder_free(SegFstBuilder *b) {
    uint32_t i;
    for (i = 0; i < b->nstates; i++) seg_state_free(&b->states[i]);
    free(b->states);
    free(b->slots);
    free(b->stack);
    free(b->prev);
    memset(b, 0, sizeof *b);
}

static int seg_fst_new_state(SegFstBuilder *b, uint32_t *id) {
    if (b->nstates == b->cap) {
        SegState *next = realloc(b->states, sizeof(SegState) * (size_t)b->cap * 2);
        if (!next) return -1;
        b->states = next;
        b->cap *= 2;
    }
    b->states[b->nstates].trans = NULL;
    b->states[b->nstates].ntrans = b->states[b->nstates].cap = 0;
    b->states[b->nstates].final = -1;
    *id = b->nstates++;
    return 0;
}

/* Finds the registered state equivalent to states[id], registering id when
 * absent, and returns the canonical id. */
static int seg_fst_register(SegFstBuilder *b, uint32_t id, uint32_t *canon) {
    uint32_t h = seg_state_hash(&b->states[id]);
    size_t slot = h % b->nslots, first;
    /* Grow the register past half full. */
    {
        if (b->nused * 2 >= b->nslots) {
            size_t grown = b->nslots * 2, j;
            uint32_t *next = calloc(grown, sizeof(uint32_t));
            if (!next) return -1;
            for (j = 0; j < b->nslots; j++) {
                if (!b->slots[j]) continue;
                {
                    size_t s = seg_state_hash(&b->states[b->slots[j] - 1]) % grown;
                    while (next[s]) s = (s + 1) % grown;
                    next[s] = b->slots[j];
                }
            }
            free(b->slots);
            b->slots = next;
            b->nslots = grown;
            slot = h % b->nslots;
        }
    }
    first = slot;
    for (;;) {
        if (!b->slots[slot]) { b->slots[slot] = id + 1; b->nused++; *canon = id; return 0; }
        if (seg_state_same(&b->states[b->slots[slot] - 1], &b->states[id])) {
            *canon = b->slots[slot] - 1;
            return 0;
        }
        slot = (slot + 1) % b->nslots;
        if (slot == first) return -1;
    }
}

static int seg_fst_add_trans(SegFstBuilder *b, uint32_t from, unsigned char byte, uint32_t to) {
    SegState *s = &b->states[from];
    if (s->ntrans == s->cap) {
        uint32_t grown = s->cap ? s->cap * 2 : 4;
        SegTrans *next = realloc(s->trans, sizeof(SegTrans) * grown);
        if (!next) return -1;
        s->trans = next;
        s->cap = grown;
    }
    s->trans[s->ntrans].byte = byte;
    s->trans[s->ntrans].target = to;
    s->ntrans++;
    return 0;
}

/* Adds one term; terms must arrive in ascending byte order. */
static int seg_fst_add(SegFstBuilder *b, const unsigned char *term, size_t len, int32_t ordinal) {
    size_t prefix = 0, i;
    uint32_t child;
    /* The common prefix with the previous term stays shared. */
    while (prefix < len && prefix < b->prev_len && term[prefix] == b->prev[prefix]) prefix++;
    /* Minimize the previous word's diverging tail, deepest first. */
    for (i = b->prev_len; i > prefix; i--) {
        uint32_t canon, parent = b->stack[i - 1];
        SegState *ps;
        if (seg_fst_register(b, b->stack[i], &canon)) return -1;
        ps = &b->states[parent];
        ps->trans[ps->ntrans - 1].target = canon;
    }
    /* Grow the new word's tail. */
    if (len + 1 > b->stack_cap) {
        size_t grown = (len + 1) * 2;
        uint32_t *next = realloc(b->stack, sizeof(uint32_t) * grown);
        if (!next) return -1;
        b->stack = next;
        b->stack_cap = grown;
    }
    if (len > b->prev_cap) {
        size_t grown = len * 2;
        unsigned char *next = realloc(b->prev, grown);
        if (!next) return -1;
        b->prev = next;
        b->prev_cap = grown;
    }
    for (i = prefix; i < len; i++) {
        if (seg_fst_new_state(b, &child)) return -1;
        if (seg_fst_add_trans(b, b->stack[i], term[i], child)) return -1;
        b->stack[i + 1] = child;
    }
    b->states[b->stack[len]].final = ordinal;
    memcpy(b->prev, term, len);
    b->prev_len = len;
    return 0;
}

/* A minimized, renumbered transducer: states[0] is the root. */
typedef struct {
    SegState *states;
    uint32_t nstates;
} SegFst;

static void seg_fst_free(SegFst *f) {
    uint32_t i;
    if (!f) return;
    for (i = 0; i < f->nstates; i++) seg_state_free(&f->states[i]);
    free(f->states);
    free(f);
}

/* Finishes the builder: minimizes the last word's path and renumbers with
 * the root first, dropping unreachable states. */
static SegFst *seg_fst_finish(SegFstBuilder *b) {
    size_t i;
    SegFst *f;
    int32_t *renumber;
    uint32_t *order, norder = 0, cursor = 0;
    for (i = b->prev_len; i > 0; i--) {
        uint32_t canon, parent = b->stack[i - 1];
        SegState *ps;
        if (seg_fst_register(b, b->stack[i], &canon)) return NULL;
        ps = &b->states[parent];
        ps->trans[ps->ntrans - 1].target = canon;
    }
    renumber = malloc(sizeof(int32_t) * b->nstates);
    order = malloc(sizeof(uint32_t) * b->nstates);
    f = malloc(sizeof *f);
    if (!renumber || !order || !f) { free(renumber); free(order); free(f); return NULL; }
    for (i = 0; i < b->nstates; i++) renumber[i] = -1;
    renumber[0] = 0;
    order[norder++] = 0;
    while (cursor < norder) {
        SegState *s = &b->states[order[cursor++]];
        uint32_t t;
        for (t = 0; t < s->ntrans; t++) {
            if (renumber[s->trans[t].target] < 0) {
                renumber[s->trans[t].target] = (int32_t)norder;
                order[norder++] = s->trans[t].target;
            }
        }
    }
    f->states = calloc(norder, sizeof(SegState));
    if (!f->states) { free(renumber); free(order); free(f); return NULL; }
    f->nstates = norder;
    for (i = 0; i < norder; i++) {
        SegState *src = &b->states[order[i]], *dst = &f->states[i];
        uint32_t t;
        dst->final = src->final;
        dst->ntrans = src->ntrans;
        dst->cap = src->ntrans;
        if (src->ntrans) {
            dst->trans = malloc(sizeof(SegTrans) * src->ntrans);
            if (!dst->trans) { seg_fst_free(f); free(renumber); free(order); return NULL; }
            for (t = 0; t < src->ntrans; t++) {
                dst->trans[t].byte = src->trans[t].byte;
                dst->trans[t].target = (uint32_t)renumber[src->trans[t].target];
            }
        }
    }
    free(renumber);
    free(order);
    return f;
}

/* Walks the transducer; the ordinal when term is accepted, -1 otherwise. */
static int32_t seg_fst_lookup(const SegState *states, uint32_t nstates,
                              const unsigned char *term, size_t len) {
    uint32_t id = 0;
    size_t i;
    if (!nstates) return -1;
    for (i = 0; i < len; i++) {
        const SegState *s = &states[id];
        uint32_t lo = 0, hi = s->ntrans, found = UINT32_MAX;
        /* Transitions leave sorted by byte (sorted input appends them in
         * order), so lookup bisects. */
        while (lo < hi) {
            uint32_t mid = lo + (hi - lo) / 2;
            if (s->trans[mid].byte == term[i]) { found = mid; break; }
            if (s->trans[mid].byte < term[i]) lo = mid + 1; else hi = mid;
        }
        if (found == UINT32_MAX) return -1;
        id = s->trans[found].target;
        if (id >= nstates) return -1;
    }
    return states[id].final;
}

/* ------------------------------------------------------------- builder */

typedef struct {
    uint32_t docid;
    uint32_t tf[BF_SEG_FIELDS];
} SegPosting;

typedef struct {
    char *term;
    size_t len;
    SegPosting *postings;
    size_t npost, cap;
} SegTerm;

typedef struct {
    int64_t rowid;
    uint32_t len[BF_SEG_FIELDS];
} SegDoc;

typedef struct {
    SegTerm *terms;
    size_t nterms, cap;
    /* term text -> index + 1, open addressing over FNV-1a. */
    uint32_t *slots;
    char **keys;
    size_t nslots, nused;
    SegDoc *docs;
    size_t ndocs, docs_cap;
    uint64_t total_len[BF_SEG_FIELDS];
} SegBuild;

static uint32_t seg_hash_bytes(const char *s, size_t len) {
    uint32_t h = 2166136261u, i;
    for (i = 0; i < len; i++) { h ^= (unsigned char)s[i]; h *= 16777619u; }
    return h ? h : 1;
}

static void seg_build_free(SegBuild *b) {
    size_t i;
    for (i = 0; i < b->nterms; i++) { free(b->terms[i].term); free(b->terms[i].postings); }
    free(b->terms);
    free(b->slots);
    free(b->keys);
    free(b->docs);
    memset(b, 0, sizeof *b);
}

static int seg_build_init(SegBuild *b) {
    memset(b, 0, sizeof *b);
    b->slots = calloc(1024, sizeof(uint32_t));
    b->keys = calloc(1024, sizeof(char *));
    if (!b->slots || !b->keys) { seg_build_free(b); return -1; }
    b->nslots = 1024;
    return 0;
}

/* Interns a term, returning its index (stable for the build). */
static int seg_build_intern(SegBuild *b, const char *term, size_t len, size_t *index) {
    uint32_t h = seg_hash_bytes(term, len);
    size_t slot;
    if ((b->nused + 1) * 2 >= b->nslots) {
        size_t grown = b->nslots * 2, i;
        uint32_t *nslots = calloc(grown, sizeof(uint32_t));
        char **nkeys = calloc(grown, sizeof(char *));
        if (!nslots || !nkeys) { free(nslots); free(nkeys); return -1; }
        for (i = 0; i < b->nslots; i++) {
            if (!b->slots[i]) continue;
            {
                size_t s = seg_hash_bytes(b->keys[i], strlen(b->keys[i])) % grown;
                while (nslots[s]) s = (s + 1) % grown;
                nslots[s] = b->slots[i];
                nkeys[s] = b->keys[i];
            }
        }
        free(b->slots);
        free(b->keys);
        b->slots = nslots;
        b->keys = nkeys;
        b->nslots = grown;
    }
    slot = h % b->nslots;
    for (;;) {
        if (!b->slots[slot]) {
            SegTerm *t;
            char *copy;
            if (b->nterms == b->cap) {
                size_t grown = b->cap ? b->cap * 2 : 1024;
                SegTerm *next = realloc(b->terms, sizeof(SegTerm) * grown);
                if (!next) return -1;
                b->terms = next;
                b->cap = grown;
            }
            copy = malloc(len + 1);
            if (!copy) return -1;
            memcpy(copy, term, len);
            copy[len] = '\0';
            t = &b->terms[b->nterms];
            t->term = copy;
            t->len = len;
            t->postings = NULL;
            t->npost = t->cap = 0;
            b->slots[slot] = (uint32_t)(b->nterms + 1);
            b->keys[slot] = copy;
            b->nused++;
            *index = b->nterms++;
            return 0;
        }
        {
            SegTerm *t = &b->terms[b->slots[slot] - 1];
            if (t->len == len && !memcmp(t->term, term, len)) { *index = b->slots[slot] - 1; return 0; }
        }
        slot = (slot + 1) % b->nslots;
    }
}

typedef struct { SegBuild *b; uint32_t docid; int field; uint32_t seen; } SegFieldCtx;

static void seg_field_token(const char *start, size_t len, void *ctx) {
    SegFieldCtx *c = ctx;
    SegBuild *b = c->b;
    size_t index;
    SegTerm *t;
    if (seg_build_intern(b, start, len, &index)) return; /* OOM: the row is still counted below */
    t = &b->terms[index];
    if (t->npost && t->postings[t->npost - 1].docid == c->docid) {
        t->postings[t->npost - 1].tf[c->field]++;
    } else {
        if (t->npost == t->cap) {
            size_t grown = t->cap ? t->cap * 2 : 4;
            SegPosting *next = realloc(t->postings, sizeof(SegPosting) * grown);
            if (!next) return;
            t->postings = next;
            t->cap = grown;
        }
        t->postings[t->npost].docid = c->docid;
        memset(t->postings[t->npost].tf, 0, sizeof(t->postings[t->npost].tf));
        t->postings[t->npost].tf[c->field] = 1;
        t->npost++;
    }
    c->seen++;
}

/* A growable byte buffer for one posting list. */
typedef struct { unsigned char *data; size_t len, cap; } SegBuf;

static int seg_buf_reserve(SegBuf *b, size_t extra) {
    if (b->len + extra > b->cap) {
        size_t grown = b->cap ? b->cap : 256;
        unsigned char *next;
        while (grown < b->len + extra) grown *= 2;
        next = realloc(b->data, grown);
        if (!next) return -1;
        b->data = next;
        b->cap = grown;
    }
    return 0;
}

static int seg_buf_append(SegBuf *b, const void *data, size_t len) {
    if (seg_buf_reserve(b, len)) return -1;
    memcpy(b->data + b->len, data, len);
    b->len += len;
    return 0;
}

static int seg_buf_varint(SegBuf *b, uint64_t v) {
    unsigned char tmp[10];
    return seg_buf_append(b, tmp, seg_write_varint(tmp, v));
}

/* Serializes one term's postings: ndocs, block bounds, EF docids, tf runs. */
static int seg_write_postings(SegBuf *out, const SegTerm *t, const SegDoc *docs) {
    uint32_t nblocks, blk;
    unsigned char *ef;
    size_t ef_used;
    uint32_t *docids;
    size_t i;
    unsigned char head[8];
    if (!t->npost) return -1;
    nblocks = (uint32_t)((t->npost + BF_SEG_BLOCK - 1) / BF_SEG_BLOCK);
    seg_write_u32(head, (uint32_t)t->npost);
    seg_write_u32(head + 4, nblocks);
    if (seg_buf_append(out, head, 8)) return -1;
    for (blk = 0; blk < nblocks; blk++) {
        size_t start = (size_t)blk * BF_SEG_BLOCK, end = start + BF_SEG_BLOCK, d;
        uint32_t max_tf[BF_SEG_FIELDS] = {0, 0, 0, 0};
        uint32_t min_total = UINT32_MAX;
        unsigned char brow[8 + 4 * BF_SEG_FIELDS + 4];
        int f;
        if (end > t->npost) end = t->npost;
        for (d = start; d < end; d++) {
            const SegDoc *doc = &docs[t->postings[d].docid];
            uint32_t total = 0;
            for (f = 0; f < BF_SEG_FIELDS; f++) {
                if (t->postings[d].tf[f] > max_tf[f]) max_tf[f] = t->postings[d].tf[f];
                total += doc->len[f];
            }
            if (total < min_total) min_total = total;
        }
        seg_write_u32(brow, (uint32_t)start);
        seg_write_u32(brow + 4, (uint32_t)(end - start));
        for (f = 0; f < BF_SEG_FIELDS; f++) seg_write_u32(brow + 8 + 4 * f, max_tf[f]);
        seg_write_u32(brow + 24, min_total);
        if (seg_buf_append(out, brow, sizeof brow)) return -1;
    }
    docids = malloc(sizeof(uint32_t) * t->npost);
    ef = malloc(16 + 4 * t->npost + t->npost + 64);
    if (!docids || !ef) { free(docids); free(ef); return -1; }
    for (i = 0; i < t->npost; i++) docids[i] = t->postings[i].docid;
    ef_used = seg_ef_encode(docids, (uint32_t)t->npost, ef);
    free(docids);
    if (!ef_used) { free(ef); return -1; }
    if (seg_buf_append(out, ef, ef_used)) { free(ef); return -1; }
    free(ef);
    for (i = 0; i < t->npost; i++) {
        unsigned char mask = 0;
        int f;
        for (f = 0; f < BF_SEG_FIELDS; f++)
            if (t->postings[i].tf[f]) mask |= (unsigned char)(1u << f);
        if (seg_buf_append(out, &mask, 1)) return -1;
        for (f = 0; f < BF_SEG_FIELDS; f++)
            if (mask & (1u << f) && seg_buf_varint(out, t->postings[i].tf[f])) return -1;
    }
    return 0;
}

static int seg_term_order(const void *a, const void *b) {
    const SegTerm *ta = a, *tb = b;
    size_t n = ta->len < tb->len ? ta->len : tb->len;
    int c = memcmp(ta->term, tb->term, n);
    if (c) return c;
    if (ta->len < tb->len) return -1;
    return ta->len > tb->len;
}

/* Writes the accumulated build to seg_path. Terms sort first: ordinals are
 * ranks in ascending byte order, which is also the FST's input order. */
static int seg_build_write(SegBuild *b, const char *seg_path, char *err, size_t err_size) {
    FILE *f = NULL;
    SegFstBuilder fb;
    SegFst *fst = NULL;
    uint64_t *offsets = NULL;
    size_t i;
    int ok = -1;
    double avgdl[BF_SEG_FIELDS];
    unsigned char header[BF_SEG_HEADER_LEN];
    uint64_t dict_offset, postings_offset, docs_offset;
    int fb_live = 0;
    if (!b->ndocs || !b->nterms) {
        snprintf(err, err_size, "nothing to write: %u documents, %u terms",
                 (unsigned)b->ndocs, (unsigned)b->nterms);
        return -1;
    }
    qsort(b->terms, b->nterms, sizeof(SegTerm), seg_term_order);
    if (seg_fst_builder_init(&fb)) { BF_CAT(err, err_size, "out of memory"); return -1; }
    fb_live = 1;
    for (i = 0; i < b->nterms; i++)
        if (seg_fst_add(&fb, (const unsigned char *)b->terms[i].term, b->terms[i].len, (int32_t)i)) {
            BF_CAT(err, err_size, "out of memory building the term dictionary");
            goto done;
        }
    fst = seg_fst_finish(&fb);
    if (!fst) { BF_CAT(err, err_size, "out of memory finishing the term dictionary"); goto done; }
    offsets = malloc(sizeof(uint64_t) * b->nterms);
    f = fopen(seg_path, "wb");
    if (!offsets || !f) { BF_CAT(err, err_size, "cannot write ", seg_path); goto done; }
    for (i = 0; i < BF_SEG_FIELDS; i++) avgdl[i] = (double)b->total_len[i] / (double)b->ndocs;
    /* Header first (offsets backpatched at the end). */
    memset(header, 0, sizeof header);
    memcpy(header, BF_FORMAT_MAGIC_SEG, 4);
    seg_write_u32(header + 4, BF_SEG_VERSION);
    seg_write_u32(header + 8, BF_SEG_HEADER_LEN);
    seg_write_u32(header + 12, BF_SEG_FIELDS);
    seg_write_u32(header + 16, (uint32_t)b->ndocs);
    seg_write_u32(header + 20, (uint32_t)b->nterms);
    for (i = 0; i < BF_SEG_FIELDS; i++) seg_write_f32(header + 24 + 4 * i, (float)avgdl[i]);
    if (fwrite(header, 1, sizeof header, f) != sizeof header) {
        BF_CAT(err, err_size, "cannot write ", seg_path);
        goto done;
    }
    /* Documents. */
    docs_offset = (uint64_t)ftell(f);
    {
        unsigned char count[4];
        seg_write_u32(count, (uint32_t)b->ndocs);
        if (fwrite(count, 1, 4, f) != 4) { BF_CAT(err, err_size, "cannot write ", seg_path); goto done; }
        for (i = 0; i < b->ndocs; i++) {
            unsigned char tmp[10];
            int fl;
            if (fwrite(tmp, seg_write_varint(tmp, (uint64_t)b->docs[i].rowid), 1, f) != 1) {
                BF_CAT(err, err_size, "cannot write ", seg_path);
                goto done;
            }
            for (fl = 0; fl < BF_SEG_FIELDS; fl++)
                if (fwrite(tmp, seg_write_varint(tmp, b->docs[i].len[fl]), 1, f) != 1) {
                    BF_CAT(err, err_size, "cannot write ", seg_path);
                    goto done;
                }
        }
    }
    /* The term dictionary. */
    dict_offset = (uint64_t)ftell(f);
    {
        unsigned char count[4];
        seg_write_u32(count, fst->nstates);
        if (fwrite(count, 1, 4, f) != 4) { BF_CAT(err, err_size, "cannot write ", seg_path); goto done; }
        for (i = 0; i < fst->nstates; i++) {
            unsigned char shead[8];
            uint32_t t;
            seg_write_u32(shead, (uint32_t)fst->states[i].final);
            seg_write_u32(shead + 4, fst->states[i].ntrans);
            if (fwrite(shead, 1, 8, f) != 8) { BF_CAT(err, err_size, "cannot write ", seg_path); goto done; }
            for (t = 0; t < fst->states[i].ntrans; t++) {
                unsigned char tr[5];
                tr[0] = fst->states[i].trans[t].byte;
                seg_write_u32(tr + 1, fst->states[i].trans[t].target);
                if (fwrite(tr, 1, 5, f) != 5) { BF_CAT(err, err_size, "cannot write ", seg_path); goto done; }
            }
        }
    }
    /* Postings: offset table first (backpatched), then one list per term. */
    postings_offset = (uint64_t)ftell(f);
    {
        unsigned char count[4];
        unsigned char zero[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        seg_write_u32(count, (uint32_t)b->nterms);
        if (fwrite(count, 1, 4, f) != 4) { BF_CAT(err, err_size, "cannot write ", seg_path); goto done; }
        for (i = 0; i < b->nterms; i++)
            if (fwrite(zero, 1, 8, f) != 8) { BF_CAT(err, err_size, "cannot write ", seg_path); goto done; }
        for (i = 0; i < b->nterms; i++) {
            SegBuf list = {0, 0, 0};
            int wrc;
            offsets[i] = (uint64_t)ftell(f);
            if (seg_write_postings(&list, &b->terms[i], b->docs)) {
                free(list.data);
                BF_CAT(err, err_size, "out of memory writing postings");
                goto done;
            }
            wrc = fwrite(list.data, 1, list.len, f) == list.len ? 0 : -1;
            free(list.data);
            if (wrc) { BF_CAT(err, err_size, "cannot write ", seg_path); goto done; }
        }
        if (fseek(f, (long)(postings_offset + 4), SEEK_SET)) {
            BF_CAT(err, err_size, "cannot seek ", seg_path);
            goto done;
        }
        for (i = 0; i < b->nterms; i++) {
            unsigned char off[8];
            seg_write_u64(off, offsets[i]);
            if (fwrite(off, 1, 8, f) != 8) { BF_CAT(err, err_size, "cannot write ", seg_path); goto done; }
        }
    }
    /* Backpatch the section offsets. */
    seg_write_u64(header + 40, dict_offset);
    seg_write_u64(header + 48, postings_offset);
    seg_write_u64(header + 56, docs_offset);
    if (fseek(f, 0, SEEK_SET) || fwrite(header, 1, sizeof header, f) != sizeof header) {
        BF_CAT(err, err_size, "cannot write ", seg_path);
        goto done;
    }
    ok = 0;
done:
    if (f) fclose(f);
    if (ok && seg_path) remove(seg_path);
    free(offsets);
    seg_fst_free(fst);
    if (fb_live) seg_fst_builder_free(&fb);
    return ok;
}

int bf_seg_build_archive(const char *db_path, const char *seg_path,
                         int64_t min_rowid, int64_t max_rowid, int64_t base,
                         char *err, size_t err_size) {
    sqlite3 *db = NULL;
    sqlite3_stmt *st = NULL;
    SegBuild b;
    int rc, ok = -1;
    if (!db_path || !seg_path) { BF_CAT(err, err_size, "no database or segment path"); return -1; }
    if (base < 0 || base > INT64_MAX - ((int64_t)1 << 40)) { BF_CAT(err, err_size, "rowid base out of range"); return -1; }
    if (seg_build_init(&b)) { BF_CAT(err, err_size, "out of memory"); return -1; }
    rc = sqlite3_open_v2(db_path, &db, SQLITE_OPEN_READONLY, NULL);
    if (rc != SQLITE_OK || !db) {
        BF_CAT(err, err_size, "cannot open ", db_path, ": ", db ? sqlite3_errmsg(db) : "out of memory");
        if (db) sqlite3_close(db);
        seg_build_free(&b);
        return -1;
    }
    rc = sqlite3_prepare_v2(db,
            "SELECT rowid, title, body, by, publisher FROM item"
            " WHERE rowid >= ?1 AND rowid <= ?2 ORDER BY rowid",
            -1, &st, NULL);
    if (rc != SQLITE_OK) {
        BF_CAT(err, err_size, db_path, " has no item table");
        goto done;
    }
    sqlite3_bind_int64(st, 1, min_rowid);
    sqlite3_bind_int64(st, 2, max_rowid);
    while ((rc = sqlite3_step(st)) == SQLITE_ROW) {
        int64_t rowid = sqlite3_column_int64(st, 0);
        SegDoc *doc;
        int fl;
        if (b.ndocs == b.docs_cap) {
            size_t grown = b.docs_cap ? b.docs_cap * 2 : 1024;
            SegDoc *next = realloc(b.docs, sizeof(SegDoc) * grown);
            if (!next) { BF_CAT(err, err_size, "out of memory reading rows"); goto done; }
            b.docs = next;
            b.docs_cap = grown;
        }
        doc = &b.docs[b.ndocs];
        if (rowid < 0 || rowid >= ((int64_t)1 << 40) || rowid > INT64_MAX - base) { BF_CAT(err, err_size, "rowid overflows its namespace"); goto done; }
        doc->rowid = rowid + base;
        for (fl = 0; fl < BF_SEG_FIELDS; fl++) {
            const char *text = (const char *)sqlite3_column_text(st, 1 + fl);
            SegFieldCtx ctx = {&b, (uint32_t)b.ndocs, fl, 0};
            bf_seg_tokenize(text ? text : "", seg_field_token, &ctx);
            doc->len[fl] = ctx.seen;
            b.total_len[fl] += ctx.seen;
        }
        b.ndocs++;
        if (b.ndocs > UINT32_MAX - 1) { BF_CAT(err, err_size, "too many rows for one segment"); goto done; }
    }
    if (rc != SQLITE_DONE) {
        BF_CAT(err, err_size, "cannot read ", db_path, ": ", sqlite3_errmsg(db));
        goto done;
    }
    ok = seg_build_write(&b, seg_path, err, err_size);
done:
    sqlite3_finalize(st);
    sqlite3_close(db);
    seg_build_free(&b);
    return ok;
}

/* -------------------------------------------------------------- reader */

struct BfSeg {
    unsigned char *data;
    size_t len;
    uint32_t doc_count, term_count;
    double avgdl[BF_SEG_FIELDS];
    uint64_t total_len[BF_SEG_FIELDS];
    int64_t *rowids;
    uint32_t *lens;   /* doc_count x BF_SEG_FIELDS */
    uint32_t *totals; /* the row's tokens across every field (BM25's dl) */
    SegState *dict;
    uint32_t ndict;
    uint64_t *post_offsets;
};

static void seg_bfseg_free(BfSeg *s) {
    uint32_t i;
    if (!s) return;
    free(s->data);
    free(s->rowids);
    free(s->lens);
    free(s->totals);
    if (s->dict) for (i = 0; i < s->ndict; i++) seg_state_free(&s->dict[i]);
    free(s->dict);
    free(s->post_offsets);
    free(s);
}

BfSeg *bf_seg_open(const char *path, char *err, size_t err_size) {
    FILE *f = NULL;
    BfSeg *s = NULL;
    long size;
    size_t got;
    const unsigned char *p, *end;
    uint64_t dict_offset, postings_offset, docs_offset, build_unix, flags;
    uint32_t i, fcount;
    int fl;
    if (!path) { BF_CAT(err, err_size, "no segment path"); return NULL; }
    f = fopen(path, "rb");
    if (!f) { BF_CAT(err, err_size, "cannot open ", path); return NULL; }
    if (fseek(f, 0, SEEK_END) || (size = ftell(f)) < BF_SEG_HEADER_LEN || fseek(f, 0, SEEK_SET)) {
        BF_CAT(err, err_size, path, " is not a segment (too short)");
        fclose(f);
        return NULL;
    }
    s = calloc(1, sizeof *s);
    s->data = malloc((size_t)size);
    if (!s || !s->data) {
        BF_CAT(err, err_size, "out of memory");
        if (s) free(s);
        fclose(f);
        return NULL;
    }
    got = fread(s->data, 1, (size_t)size, f);
    fclose(f);
    f = NULL;
    if (got != (size_t)size) { BF_CAT(err, err_size, "cannot read ", path); seg_bfseg_free(s); return NULL; }
    s->len = (size_t)size;
    p = s->data;
    end = p + s->len;
    if (memcmp(p, BF_FORMAT_MAGIC_SEG, 4)) {
        BF_CAT(err, err_size, path, " is not a .bfseg file");
        seg_bfseg_free(s);
        return NULL;
    }
    if (seg_read_u32(p + 4) != BF_SEG_VERSION || seg_read_u32(p + 8) != BF_SEG_HEADER_LEN) {
        BF_CAT(err, err_size, path, " is a .bfseg version this reader does not speak");
        seg_bfseg_free(s);
        return NULL;
    }
    fcount = seg_read_u32(p + 12);
    s->doc_count = seg_read_u32(p + 16);
    s->term_count = seg_read_u32(p + 20);
    if (fcount != BF_SEG_FIELDS || !s->doc_count || !s->term_count) {
        BF_CAT(err, err_size, path, " has an unreadable header");
        seg_bfseg_free(s);
        return NULL;
    }
    for (fl = 0; fl < BF_SEG_FIELDS; fl++) s->avgdl[fl] = seg_read_f32(p + 24 + 4 * fl);
    dict_offset = seg_read_u64(p + 40);
    postings_offset = seg_read_u64(p + 48);
    docs_offset = seg_read_u64(p + 56);
    build_unix = seg_read_u64(p + 64);
    flags = seg_read_u32(p + 72);
    (void)build_unix;
    (void)flags;
    if (dict_offset >= s->len || postings_offset >= s->len || docs_offset >= s->len ||
        dict_offset < BF_SEG_HEADER_LEN || postings_offset < BF_SEG_HEADER_LEN || docs_offset < BF_SEG_HEADER_LEN) {
        BF_CAT(err, err_size, path, " has section offsets outside the file");
        seg_bfseg_free(s);
        return NULL;
    }
    /* Documents. */
    {
        const unsigned char *d = s->data + docs_offset;
        uint32_t count;
        if ((size_t)(end - d) < 4 || (count = seg_read_u32(d)) != s->doc_count) {
            BF_CAT(err, err_size, path, " has a broken documents table");
            seg_bfseg_free(s);
            return NULL;
        }
        d += 4;
        s->rowids = malloc(sizeof(int64_t) * s->doc_count);
        s->lens = malloc(sizeof(uint32_t) * (size_t)s->doc_count * BF_SEG_FIELDS);
        s->totals = malloc(sizeof(uint32_t) * s->doc_count);
        if (!s->rowids || !s->lens || !s->totals) {
            BF_CAT(err, err_size, "out of memory");
            seg_bfseg_free(s);
            return NULL;
        }
        for (i = 0; i < s->doc_count; i++) {
            uint64_t v;
            size_t used;
            int dup;
            used = seg_read_varint(d, end, &v);
            if (!used) {
                BF_CAT(err, err_size, path, " has a broken documents table");
                seg_bfseg_free(s);
                return NULL;
            }
            d += used;
            s->rowids[i] = (int64_t)v;
            s->totals[i] = 0;
            for (fl = 0; fl < BF_SEG_FIELDS; fl++) {
                used = seg_read_varint(d, end, &v);
                if (!used || v > UINT32_MAX) {
                    BF_CAT(err, err_size, path, " has a broken documents table");
                    seg_bfseg_free(s);
                    return NULL;
                }
                d += used;
                s->lens[(size_t)i * BF_SEG_FIELDS + fl] = (uint32_t)v;
                s->totals[i] += (uint32_t)v;
                s->total_len[fl] += v;
            }
            /* Rowids arrive in ascending order; going back is corruption. */
            dup = i > 0 && s->rowids[i] <= s->rowids[i - 1];
            if (dup) { BF_CAT(err, err_size, path, " rows are out of order"); seg_bfseg_free(s); return NULL; }
        }
    }
    /* The term dictionary. */
    {
        const unsigned char *d = s->data + dict_offset;
        uint32_t nstates, t;
        if ((size_t)(end - d) < 4) {
            BF_CAT(err, err_size, path, " has a broken term dictionary");
            seg_bfseg_free(s);
            return NULL;
        }
        nstates = seg_read_u32(d);
        d += 4;
        if (!nstates || nstates > s->len) {
            BF_CAT(err, err_size, path, " has a broken term dictionary");
            seg_bfseg_free(s);
            return NULL;
        }
        s->dict = calloc(nstates, sizeof(SegState));
        if (!s->dict) { BF_CAT(err, err_size, "out of memory"); seg_bfseg_free(s); return NULL; }
        s->ndict = nstates;
        for (i = 0; i < nstates; i++) {
            int32_t final;
            uint32_t ntrans;
            if ((size_t)(end - d) < 8) {
                BF_CAT(err, err_size, path, " has a broken term dictionary");
                seg_bfseg_free(s);
                return NULL;
            }
            final = (int32_t)seg_read_u32(d);
            ntrans = seg_read_u32(d + 4);
            d += 8;
            if (final < -1 || final >= (int32_t)s->term_count || ntrans > 256 ||
                (size_t)(end - d) < (size_t)ntrans * 5) {
                BF_CAT(err, err_size, path, " has a broken term dictionary");
                seg_bfseg_free(s);
                return NULL;
            }
            s->dict[i].final = final;
            s->dict[i].ntrans = ntrans;
            if (ntrans) {
                s->dict[i].trans = malloc(sizeof(SegTrans) * ntrans);
                if (!s->dict[i].trans) {
                    BF_CAT(err, err_size, "out of memory");
                    seg_bfseg_free(s);
                    return NULL;
                }
                for (t = 0; t < ntrans; t++) {
                    uint32_t target = seg_read_u32(d + 1);
                    if (target >= nstates) {
                        BF_CAT(err, err_size, path, " has a broken term dictionary");
                        seg_bfseg_free(s);
                        return NULL;
                    }
                    s->dict[i].trans[t].byte = d[0];
                    s->dict[i].trans[t].target = target;
                    d += 5;
                }
            }
        }
    }
    /* The postings offset table (lists decode lazily, per query). */
    {
        const unsigned char *d = s->data + postings_offset;
        uint32_t count;
        if ((size_t)(end - d) < 4 || (count = seg_read_u32(d)) != s->term_count ||
            (size_t)(end - d) < 4 + (size_t)count * 8) {
            BF_CAT(err, err_size, path, " has a broken postings table");
            seg_bfseg_free(s);
            return NULL;
        }
        d += 4;
        s->post_offsets = malloc(sizeof(uint64_t) * count);
        if (!s->post_offsets) { BF_CAT(err, err_size, "out of memory"); seg_bfseg_free(s); return NULL; }
        for (i = 0; i < count; i++) {
            uint64_t off = seg_read_u64(d + 8 * i);
            if (off >= s->len || off < postings_offset) {
                BF_CAT(err, err_size, path, " has a posting list outside the file");
                seg_bfseg_free(s);
                return NULL;
            }
            s->post_offsets[i] = off;
        }
    }
    return s;
}

void bf_seg_close(BfSeg *seg) { seg_bfseg_free(seg); }

uint32_t bf_seg_doc_count(const BfSeg *seg) { return seg ? seg->doc_count : 0; }
uint32_t bf_seg_term_count(const BfSeg *seg) { return seg ? seg->term_count : 0; }
double bf_seg_avgdl(const BfSeg *seg, int field) {
    if (!seg || field < 0 || field >= BF_SEG_FIELDS) return 0;
    return seg->avgdl[field];
}

/* One decoded posting list: ascending docids, per-document field term
 * frequencies, and the block-max bounds over chunks of BF_SEG_BLOCK (the
 * block's highest per-field frequencies and its shortest total row). */
typedef struct {
    uint32_t *docids;
    uint32_t *tf; /* count x BF_SEG_FIELDS */
    uint32_t count;
    uint32_t nblocks;
    uint32_t *bstart, *bcount;
    uint32_t (*bmax)[BF_SEG_FIELDS];
    uint32_t *btotmin;
} SegList;

static void seg_list_free(SegList *l) {
    if (!l) return;
    free(l->docids);
    free(l->tf);
    free(l->bstart);
    free(l->bcount);
    free(l->bmax);
    free(l->btotmin);
    memset(l, 0, sizeof *l);
}

/* Decodes the posting list at an absolute file offset. */
static int seg_list_decode(const BfSeg *seg, uint64_t offset, SegList *l) {
    const unsigned char *p = seg->data + offset, *end = seg->data + seg->len;
    uint32_t ndocs, nblocks, i;
    size_t ef_used;
    int fl;
    memset(l, 0, sizeof *l);
    if ((size_t)(end - p) < 8) return -1;
    ndocs = seg_read_u32(p);
    nblocks = seg_read_u32(p + 4);
    p += 8;
    if (!ndocs || !nblocks || nblocks > (ndocs + BF_SEG_BLOCK - 1) / BF_SEG_BLOCK) return -1;
    l->bstart = malloc(sizeof(uint32_t) * nblocks);
    l->bcount = malloc(sizeof(uint32_t) * nblocks);
    l->bmax = malloc(sizeof(uint32_t[BF_SEG_FIELDS]) * nblocks);
    l->btotmin = malloc(sizeof(uint32_t) * nblocks);
    if (!l->bstart || !l->bcount || !l->bmax || !l->btotmin) { seg_list_free(l); return -1; }
    l->nblocks = nblocks;
    for (i = 0; i < nblocks; i++) {
        if ((size_t)(end - p) < 8 + 16 + 4) { seg_list_free(l); return -1; }
        l->bstart[i] = seg_read_u32(p);
        l->bcount[i] = seg_read_u32(p + 4);
        for (fl = 0; fl < BF_SEG_FIELDS; fl++) l->bmax[i][fl] = seg_read_u32(p + 8 + 4 * fl);
        l->btotmin[i] = seg_read_u32(p + 24);
        if (l->bstart[i] + l->bcount[i] > ndocs || !l->bcount[i]) { seg_list_free(l); return -1; }
        p += 8 + 16 + 4;
    }
    if (seg_ef_decode(p, end, &l->docids, &l->count, &ef_used)) { seg_list_free(l); return -1; }
    if (l->count != ndocs) { seg_list_free(l); return -1; }
    for (i = 0; i < ndocs; i++)
        if (l->docids[i] >= seg->doc_count) { seg_list_free(l); return -1; }
    p += ef_used;
    l->tf = calloc((size_t)ndocs * BF_SEG_FIELDS, sizeof(uint32_t));
    if (!l->tf) { seg_list_free(l); return -1; }
    for (i = 0; i < ndocs; i++) {
        unsigned char mask;
        if (p >= end) { seg_list_free(l); return -1; }
        mask = *p++;
        for (fl = 0; fl < BF_SEG_FIELDS; fl++) {
            uint64_t v;
            size_t used;
            if (!(mask & (1u << fl))) continue;
            used = seg_read_varint(p, end, &v);
            if (!used || !v || v > UINT32_MAX) { seg_list_free(l); return -1; }
            p += used;
            l->tf[(size_t)i * BF_SEG_FIELDS + fl] = (uint32_t)v;
        }
        if (!mask) { seg_list_free(l); return -1; }
    }
    return 0;
}

typedef struct { char word[512]; int have; } SegFirstToken;

static void seg_first_token(const char *start, size_t len, void *ctx) {
    SegFirstToken *t = ctx;
    if (t->have) return;
    if (len >= sizeof(t->word)) len = sizeof(t->word) - 1;
    memcpy(t->word, start, len);
    t->word[len] = '\0';
    t->have = 1;
}

uint32_t bf_seg_df_term(const BfSeg *seg, const char *term) {
    int32_t ordinal;
    const unsigned char *p;
    if (!seg || !term || !*term) return 0;
    ordinal = seg_fst_lookup(seg->dict, seg->ndict,
                             (const unsigned char *)term, strlen(term));
    if (ordinal < 0 || (uint32_t)ordinal >= seg->term_count) return 0;
    /* The document frequency is the posting list's own cardinality: the
     * first u32 of the list, without decoding the list. */
    p = seg->data + seg->post_offsets[ordinal];
    if ((size_t)(seg->data + seg->len - p) < 4) return 0;
    return seg_read_u32(p);
}

uint32_t bf_seg_df(const BfSeg *seg, const char *word) {
    SegFirstToken tok = {{0}, 0};
    if (!seg || !word) return 0;
    bf_seg_tokenize(word, seg_first_token, &tok);
    if (!tok.have) return 0;
    return bf_seg_df_term(seg, tok.word);
}

/* ------------------------------------- block-max BM25 top-k over segments */

static double seg_idf(uint64_t ndocs, uint64_t df) {
    /* FTS5's inverse document frequency: ln((N - df + 0.5) / (df + 0.5)),
     * floored at 1e-6 (a term in half the rows or more still counts a
     * whisper, exactly as fts5.c floors it). */
    double d = log(((double)ndocs - (double)df + 0.5) / ((double)df + 0.5));
    return d < 1e-6 ? 1e-6 : d;
}

/* One term's BM25 contribution. FTS5 evaluates each term once over the
 * whole row: the weight-scaled term frequency wtf = SUM(w_c * tf_c) against
 * the row's total length dl and the table's mean row length avg --
 * (wtf*(k1+1)) / (wtf + k1*(1-b+b*dl/avg)). It is not per-column BM25, and
 * the weights are not outside multipliers; every shape here was measured
 * against bm25() itself (isolated columns score identically, and the
 * unweighted multi-column score is the single evaluation at total tf). */
static double seg_termpart(double wtf, uint32_t dl, double avg) {
    double norm, denom;
    if (!(wtf > 0)) return 0;
    norm = avg > 0 ? 1.0 - BF_SEG_B + BF_SEG_B * (double)dl / avg : 1.0;
    denom = wtf + BF_SEG_K1 * norm;
    return wtf * (BF_SEG_K1 + 1.0) / denom;
}

#define BF_SEG_MAX_TERMS 256

typedef struct { char words[BF_SEG_MAX_TERMS][512]; size_t count; } SegQueryTerms;

static void seg_collect_term(const char *start, size_t len, void *ctx) {
    SegQueryTerms *q = ctx;
    if (q->count >= BF_SEG_MAX_TERMS) return;
    if (len >= sizeof(q->words[0])) len = sizeof(q->words[0]) - 1;
    memcpy(q->words[q->count], start, len);
    q->words[q->count][len] = '\0';
    q->count++;
}

/* One query term's merged view across segments: ascending global docids
 * with, per entry, the owning segment and the position in its list. */
typedef struct {
    uint32_t *gdoc;
    uint32_t *owner;
    uint32_t *lpos;
    uint32_t count;
    double idf;
} SegView;

static void seg_view_free(SegView *v) {
    free(v->gdoc);
    free(v->owner);
    free(v->lpos);
    memset(v, 0, sizeof *v);
}

static int seg_u32_order(const void *a, const void *b) {
    uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b;
    return x < y ? -1 : x > y;
}

/* worse-than-root order: the heap root is the weakest hit (lowest score,
 * highest rowid on ties). */
static int seg_hit_weaker(const BfSegHit *a, const BfSegHit *b) {
    if (a->score != b->score) return a->score < b->score;
    return a->rowid > b->rowid;
}

static int seg_hit_order(const void *a, const void *b) {
    const BfSegHit *x = a, *y = b;
    if (x->score != y->score) return x->score > y->score ? -1 : 1;
    if (x->rowid != y->rowid) return x->rowid < y->rowid ? -1 : 1;
    return 0;
}

static void seg_heap_sift_down(BfSegHit *heap, int n, int i) {
    for (;;) {
        int left = 2 * i + 1, right = left + 1, weakest = i;
        if (left < n && seg_hit_weaker(&heap[left], &heap[weakest])) weakest = left;
        if (right < n && seg_hit_weaker(&heap[right], &heap[weakest])) weakest = right;
        if (weakest == i) return;
        {
            BfSegHit tmp = heap[i];
            heap[i] = heap[weakest];
            heap[weakest] = tmp;
            i = weakest;
        }
    }
}

int bf_seg_query_multi(BfSeg *const *segs, int nsegs, const char *text,
                       int match_all, const double weights[BF_SEG_FIELDS],
                       BfSegHit *hits, int cap) {
    SegQueryTerms terms = {{{0}}, 0};
    SegList *lists = NULL; /* nsegs x nterms; count==0 where the term is absent */
    SegView *views = NULL;
    uint32_t *bases = NULL;
    uint32_t *cand = NULL, ncand = 0;
    uint32_t *cursor = NULL, *chunk = NULL, *vowner = NULL;
    BfSegHit *heap = NULL;
    uint64_t ndocs = 0, ntok = 0;
    double avgdl = 0;
    size_t t, s;
    int nheap = 0, nhits = 0, fl;
    if (!segs || nsegs <= 0 || !text || !weights || !hits || cap <= 0) return 0;
    bf_seg_tokenize(text, seg_collect_term, &terms);
    if (!terms.count) return 0;
    lists = calloc((size_t)nsegs * terms.count, sizeof(SegList));
    views = calloc(terms.count, sizeof(SegView));
    bases = malloc(sizeof(uint32_t) * (size_t)(nsegs + 1));
    if (!lists || !views || !bases) goto done;
    bases[0] = 0;
    for (s = 0; s < (size_t)nsegs; s++) {
        int f;
        if (!segs[s]) goto done;
        ndocs += segs[s]->doc_count;
        bases[s + 1] = bases[s] + segs[s]->doc_count;
        for (f = 0; f < BF_SEG_FIELDS; f++) ntok += segs[s]->total_len[f];
    }
    if (!ndocs) goto done;
    /* The mean row length across the tier: BM25's length norm is global,
     * like its document frequency. */
    avgdl = (double)ntok / (double)ndocs;
    /* Decode every term's list in every segment, then merge ascending. */
    for (t = 0; t < terms.count; t++) {
        uint64_t df = 0;
        uint32_t total = 0, at = 0;
        for (s = 0; s < (size_t)nsegs; s++) {
            int32_t ordinal = seg_fst_lookup(segs[s]->dict, segs[s]->ndict,
                                             (const unsigned char *)terms.words[t],
                                             strlen(terms.words[t]));
            SegList *l;
            if (ordinal < 0 || (uint32_t)ordinal >= segs[s]->term_count) continue;
            l = &lists[s * terms.count + t];
            if (seg_list_decode(segs[s], segs[s]->post_offsets[ordinal], l)) goto done;
            df += l->count;
            total += l->count;
        }
        if (!total) continue; /* the term is nowhere; match_all fails below */
        views[t].gdoc = malloc(sizeof(uint32_t) * total);
        views[t].owner = malloc(sizeof(uint32_t) * total);
        views[t].lpos = malloc(sizeof(uint32_t) * total);
        if (!views[t].gdoc || !views[t].owner || !views[t].lpos) goto done;
        for (s = 0; s < (size_t)nsegs; s++) {
            SegList *l = &lists[s * terms.count + t];
            uint32_t i;
            if (!l->count) continue;
            for (i = 0; i < l->count; i++) {
                views[t].gdoc[at] = bases[s] + l->docids[i];
                views[t].owner[at] = (uint32_t)s;
                views[t].lpos[at] = i;
                at++;
            }
        }
        views[t].count = total;
        views[t].idf = seg_idf(ndocs, df);
    }
    /* Candidates: documents holding every term, or any term. */
    if (match_all) {
        size_t order[BF_SEG_MAX_TERMS] = {0}, i, j;
        for (t = 0; t < terms.count; t++) {
            if (!views[t].count) goto done; /* a missing term matches nothing */
            order[t] = t;
        }
        /* Intersect smallest first; the set is order-free. */
        for (i = 1; i < terms.count; i++)
            for (j = i; j > 0 && views[order[j]].count < views[order[j - 1]].count; j--) {
                size_t tmp = order[j];
                order[j] = order[j - 1];
                order[j - 1] = tmp;
            }
        cand = malloc(sizeof(uint32_t) * views[order[0]].count);
        if (!cand) goto done;
        memcpy(cand, views[order[0]].gdoc, sizeof(uint32_t) * views[order[0]].count);
        ncand = views[order[0]].count;
        for (i = 1; i < terms.count; i++) {
            SegView *v = &views[order[i]];
            uint32_t a = 0, b = 0, kept = 0;
            while (a < ncand && b < v->count) {
                if (cand[a] == v->gdoc[b]) { cand[kept++] = cand[a]; a++; b++; } else if (cand[a] < v->gdoc[b]) a++;
                else b++;
            }
            ncand = kept;
            if (!ncand) goto done;
        }
    } else {
        size_t total = 0;
        uint32_t at = 0, kept = 0, i;
        for (t = 0; t < terms.count; t++) total += views[t].count;
        if (!total) goto done;
        cand = malloc(sizeof(uint32_t) * total);
        if (!cand) goto done;
        for (t = 0; t < terms.count; t++)
            for (i = 0; i < views[t].count; i++) cand[at++] = views[t].gdoc[i];
        qsort(cand, total, sizeof(uint32_t), seg_u32_order);
        for (i = 0; i < total; i++)
            if (!i || cand[i] != cand[i - 1]) cand[kept++] = cand[i];
        ncand = kept;
    }
    cursor = calloc(terms.count, sizeof(uint32_t));
    chunk = calloc(terms.count, sizeof(uint32_t));
    vowner = malloc(sizeof(uint32_t) * terms.count);
    heap = malloc(sizeof(BfSegHit) * (size_t)cap);
    if (!cursor || !chunk || !vowner || !heap) goto done;
    for (t = 0; t < terms.count; t++) vowner[t] = UINT32_MAX;
    /* Block-max top-k: candidates ascend, so each term's cursor and chunk
     * cursor only walk forward. A candidate whose bound cannot enter the
     * heap is never scored. */
    for (s = 0; s < ncand; s++) {
        double bound = 0;
        uint32_t c = cand[s];
        for (t = 0; t < terms.count; t++) {
            SegView *v = &views[t];
            uint32_t o, lp;
            SegList *l;
            double tb = 0;
            while (cursor[t] < v->count && v->gdoc[cursor[t]] < c) cursor[t]++;
            if (cursor[t] >= v->count || v->gdoc[cursor[t]] != c) continue;
            o = v->owner[cursor[t]];
            lp = v->lpos[cursor[t]];
            l = &lists[(size_t)o * terms.count + t];
            /* The chunk cursor restarts wherever the merged view crosses
             * into another segment's list. */
            if (vowner[t] != o) { vowner[t] = o; chunk[t] = 0; }
            while (chunk[t] + 1 < l->nblocks &&
                   lp >= l->bstart[chunk[t]] + l->bcount[chunk[t]]) chunk[t]++;
            /* The block's bound: its heaviest weight-scaled frequency
             * against its shortest row. The term part rises with the
             * first and falls with the second, so no row in the block
             * scores above it. */
            tb = 0;
            for (fl = 0; fl < BF_SEG_FIELDS; fl++)
                tb += weights[fl] * (double)l->bmax[chunk[t]][fl];
            bound += v->idf * seg_termpart(tb, l->btotmin[chunk[t]], avgdl);
        }
        /* The bound is exact-or-high, so only a strictly lower bound is
         * pruned; ties always score (a tie can still win on rowid). */
        if (nheap >= cap && bound < heap[0].score) continue;
        {
            double score = 0;
            uint32_t owner = 0;
            int have_owner = 0;
            for (t = 0; t < terms.count; t++) {
                SegView *v = &views[t];
                uint32_t o, lp, local;
                double wtf = 0;
                SegList *l;
                if (cursor[t] >= v->count || v->gdoc[cursor[t]] != c) continue;
                o = v->owner[cursor[t]];
                lp = v->lpos[cursor[t]];
                l = &lists[(size_t)o * terms.count + t];
                local = l->docids[lp];
                for (fl = 0; fl < BF_SEG_FIELDS; fl++)
                    wtf += weights[fl] * (double)l->tf[lp * BF_SEG_FIELDS + fl];
                score += v->idf * seg_termpart(wtf, segs[o]->totals[local], avgdl);
                if (!have_owner) { owner = o; have_owner = 1; }
            }
            if (!have_owner) continue;
            {
                /* The rowid travels with the global docid's own segment. */
                uint32_t local = c - bases[owner];
                BfSegHit hit = {segs[owner]->rowids[local], score};
                if (nheap < cap) {
                    int i = nheap++;
                    heap[i] = hit;
                    while (i > 0) {
                        int parent = (i - 1) / 2;
                        if (!seg_hit_weaker(&heap[i], &heap[parent])) break;
                        {
                            BfSegHit tmp = heap[i];
                            heap[i] = heap[parent];
                            heap[parent] = tmp;
                            i = parent;
                        }
                    }
                } else if (hit.score > heap[0].score ||
                           (hit.score == heap[0].score && hit.rowid < heap[0].rowid)) {
                    /* Strictly better than the weakest: equal scores keep
                     * the smaller rowid, which the final sort also prefers. */
                    heap[0] = hit;
                    seg_heap_sift_down(heap, nheap, 0);
                }
            }
        }
    }
    /* Strongest first, rowid ascending on ties. */
    qsort(heap, (size_t)nheap, sizeof(BfSegHit), seg_hit_order);
    nhits = nheap < cap ? nheap : cap;
    memcpy(hits, heap, sizeof(BfSegHit) * (size_t)nhits);
done:
    if (lists) {
        for (s = 0; s < (size_t)nsegs; s++)
            for (t = 0; t < terms.count; t++) seg_list_free(&lists[s * terms.count + t]);
        free(lists);
    }
    if (views) {
        for (t = 0; t < terms.count; t++) seg_view_free(&views[t]);
        free(views);
    }
    free(bases);
    free(cand);
    free(cursor);
    free(chunk);
    free(vowner);
    free(heap);
    return nhits;
}

int bf_seg_query(const BfSeg *seg, const char *text, int match_all,
                 const double weights[BF_SEG_FIELDS], BfSegHit *hits, int cap) {
    BfSeg *one = (BfSeg *)seg;
    if (!seg) return 0;
    return bf_seg_query_multi(&one, 1, text, match_all, weights, hits, cap);
}

/* ------------------------------------------------------------ tiered merge */

typedef struct { char *term; size_t len; uint32_t ordinal; } SegEnumEntry;

/* Depth-first enumeration of the dictionary: transitions leave in byte
 * order, so entries arrive in ascending term order. Depth is capped: the
 * builder never writes a term past the tokenizer's 511 bytes, so a deeper
 * walk is a corrupt dictionary, not a word. */
#define BF_SEG_ENUM_DEPTH 4096

static int seg_enum_walk(const SegState *states, uint32_t id, unsigned char *path,
                         size_t depth, SegEnumEntry **out, size_t *n, size_t *cap) {
    const SegState *s = &states[id];
    uint32_t t;
    if (depth > BF_SEG_ENUM_DEPTH) return -1;
    if (s->final >= 0) {
        char *copy;
        if (*n == *cap) {
            size_t grown = *cap ? *cap * 2 : 256;
            SegEnumEntry *next = realloc(*out, sizeof(SegEnumEntry) * grown);
            if (!next) return -1;
            *out = next;
            *cap = grown;
        }
        copy = malloc(depth + 1);
        if (!copy) return -1;
        memcpy(copy, path, depth);
        copy[depth] = '\0';
        (*out)[*n].term = copy;
        (*out)[*n].len = depth;
        (*out)[*n].ordinal = (uint32_t)s->final;
        (*n)++;
    }
    for (t = 0; t < s->ntrans; t++) {
        path[depth] = s->trans[t].byte;
        if (seg_enum_walk(states, s->trans[t].target, path, depth + 1, out, n, cap)) return -1;
    }
    return 0;
}

static void seg_enum_free(SegEnumEntry *entries, size_t n) {
    size_t i;
    for (i = 0; i < n; i++) free(entries[i].term);
    free(entries);
}

static int seg_build_push(SegBuild *b, size_t index, uint32_t docid, const uint32_t tf[BF_SEG_FIELDS]) {
    SegTerm *t = &b->terms[index];
    if (t->npost && t->postings[t->npost - 1].docid >= docid) return -1;
    if (t->npost == t->cap) {
        size_t grown = t->cap ? t->cap * 2 : 4;
        SegPosting *next = realloc(t->postings, sizeof(SegPosting) * grown);
        if (!next) return -1;
        t->postings = next;
        t->cap = grown;
    }
    t->postings[t->npost].docid = docid;
    memcpy(t->postings[t->npost].tf, tf, sizeof(t->postings[t->npost].tf));
    t->npost++;
    return 0;
}

static int seg_enum_order_entry(const SegEnumEntry *a, const SegEnumEntry *b) {
    size_t n = a->len < b->len ? a->len : b->len;
    int c = memcmp(a->term, b->term, n);
    if (c) return c;
    if (a->len < b->len) return -1;
    return a->len > b->len;
}

int bf_seg_merge(const char *const *paths, int npaths, const char *out_path,
                 char *err, size_t err_size) {
    BfSeg **segs = NULL;
    SegBuild b;
    int ok = -1, built = 0;
    size_t s;
    int fl;
    if (!paths || npaths <= 0 || !out_path) {
        BF_CAT(err, err_size, "nothing to merge");
        return -1;
    }
    segs = calloc((size_t)npaths, sizeof(BfSeg *));
    if (!segs) { BF_CAT(err, err_size, "out of memory"); goto done; }
    if (seg_build_init(&b)) { BF_CAT(err, err_size, "out of memory"); goto done; }
    built = 1;
    for (s = 0; s < (size_t)npaths; s++) {
        segs[s] = bf_seg_open(paths[s], err, err_size);
        if (!segs[s]) goto done;
    }
    /* Documents concatenate in path order; rowids must ascend across the
     * boundary (shards build from ascending rowid ranges), or the merge
     * refuses rather than scramble the archive's order. */
    for (s = 0; s < (size_t)npaths; s++) {
        uint32_t i;
        for (i = 0; i < segs[s]->doc_count; i++) {
            SegDoc *doc;
            if (b.ndocs == b.docs_cap) {
                size_t grown = b.docs_cap ? b.docs_cap * 2 : 1024;
                SegDoc *next = realloc(b.docs, sizeof(SegDoc) * grown);
                if (!next) { BF_CAT(err, err_size, "out of memory"); goto done; }
                b.docs = next;
                b.docs_cap = grown;
            }
            if (b.ndocs && segs[s]->rowids[i] <= b.docs[b.ndocs - 1].rowid) {
                BF_CAT(err, err_size, "merge inputs out of rowid order");
                goto done;
            }
            doc = &b.docs[b.ndocs++];
            doc->rowid = segs[s]->rowids[i];
            for (fl = 0; fl < BF_SEG_FIELDS; fl++) {
                doc->len[fl] = segs[s]->lens[(size_t)i * BF_SEG_FIELDS + fl];
                b.total_len[fl] += doc->len[fl];
            }
        }
    }
    /* Terms union by k-way merge over the per-segment enumerations. */
    {
        SegEnumEntry **enums = calloc((size_t)npaths, sizeof(SegEnumEntry *));
        size_t *counts = calloc((size_t)npaths, sizeof(size_t));
        size_t *ats = calloc((size_t)npaths, sizeof(size_t));
        unsigned char *path = malloc(BF_SEG_ENUM_DEPTH + 1);
        uint32_t base = 0;
        int merge_ok = 0;
        if (!enums || !counts || !ats || !path) {
            BF_CAT(err, err_size, "out of memory");
            free(enums);
            free(counts);
            free(ats);
            free(path);
            goto done;
        }
        for (s = 0; s < (size_t)npaths; s++) {
            size_t cap = 0;
            if (seg_enum_walk(segs[s]->dict, 0, path, 0, &enums[s], &counts[s], &cap)) {
                BF_CAT(err, err_size, "cannot enumerate ", paths[s]);
                goto merge_done;
            }
            if (counts[s] != segs[s]->term_count) {
                BF_CAT(err, err_size, paths[s], " dictionary disagrees with its term count");
                goto merge_done;
            }
        }
        for (;;) {
            /* The smallest current term across segments. */
            size_t best = (size_t)npaths;
            size_t index;
            for (s = 0; s < (size_t)npaths; s++) {
                if (ats[s] >= counts[s]) continue;
                if (best == (size_t)npaths ||
                    seg_enum_order_entry(&enums[s][ats[s]], &enums[best][ats[best]]) < 0)
                    best = s;
            }
            if (best == (size_t)npaths) break;
            /* The round's term, snapshotted: ats[best] advances as soon as
             * the best segment pushes, so comparing against it live would
             * match later segments against the next term. */
            {
                SegEnumEntry round = enums[best][ats[best]];
                if (seg_build_intern(&b, round.term, round.len, &index)) {
                    BF_CAT(err, err_size, "out of memory");
                    goto merge_done;
                }
                base = 0;
                for (s = 0; s < (size_t)npaths; s++) {
                    if (s) base += segs[s - 1]->doc_count;
                    if (ats[s] >= counts[s] ||
                        seg_enum_order_entry(&enums[s][ats[s]], &round) != 0)
                        continue;
                {
                    SegList l = {0, 0, 0, 0, 0, 0, 0, 0};
                    uint32_t i;
                    if (seg_list_decode(segs[s], segs[s]->post_offsets[enums[s][ats[s]].ordinal], &l)) {
                        BF_CAT(err, err_size, "cannot decode postings in ", paths[s]);
                        goto merge_done;
                    }
                    for (i = 0; i < l.count; i++) {
                        uint32_t tf[BF_SEG_FIELDS];
                        for (fl = 0; fl < BF_SEG_FIELDS; fl++) tf[fl] = l.tf[(size_t)i * BF_SEG_FIELDS + fl];
                        if (seg_build_push(&b, index, base + l.docids[i], tf)) {
                            seg_list_free(&l);
                            BF_CAT(err, err_size, "out of memory");
                            goto merge_done;
                        }
                    }
                    seg_list_free(&l);
                }
                ats[s]++;
                }
            }
        }
        merge_ok = 1;
    merge_done:
        for (s = 0; s < (size_t)npaths; s++) seg_enum_free(enums[s], counts[s]);
        free(enums);
        free(counts);
        free(ats);
        free(path);
        if (!merge_ok) goto done;
    }
    ok = seg_build_write(&b, out_path, err, err_size);
done:
    if (built) seg_build_free(&b);
    if (segs) {
        for (s = 0; s < (size_t)npaths; s++) bf_seg_close(segs[s]);
        free(segs);
    }
    return ok;
}
