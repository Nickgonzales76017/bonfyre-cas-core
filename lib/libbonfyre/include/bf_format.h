/* bf_format.h — the 12-byte prefix convention and the magic registry the
 * whole binary-format program shares.
 *
 * Each .bfseg file opens with a 12-byte prefix: a 4-byte magic, a u32le
 * version and a u32le header length, so any reader can name a file it has
 * never seen and refuse a version it does not speak before touching the
 * rest. The .bfsig and .bfann slices frame their files with the richer
 * 32-byte header in bf_binfile.h (lengths plus a body CRC) instead; the
 * two framings share this magic registry so no two formats collide, but a
 * reader of one framing must refuse files of the others. The .bfsig .bfann
 * .bfkin and .bfcas slices frame their files with the 32-byte header in
 * bf_binfile.h; .bfsp frames with its own aux-section dialect in
 * bf_sp_frame.h. No magics stay reserved — later formats take new magics
 * from below. Converging the framings is open work, not done here.
 *
 * cannot infer: a magic -> the file being well-formed past its header; a
 * newer version -> readable by an older reader (versions refuse forward);
 * a magic in this registry -> which of the two framings carries it (sniff
 * the framing from the reader that claims the magic, never by magic alone).
 */
#ifndef BF_FORMAT_H
#define BF_FORMAT_H

#include <stddef.h>
#include <stdint.h>

#include "bf_format_registry.h"

/* The shared 12-byte prefix. All integers are little-endian. */
#define BF_FORMAT_PREFIX_LEN 12

/* Short aliases over the registry: one magic per format, assigned in
 * schemas/control/native-formats.cue. */
#define BF_FORMAT_MAGIC_SEG BF_FORMAT_MAGIC_BFSEG
#define BF_FORMAT_MAGIC_SIG BF_FORMAT_MAGIC_BFSIG
#define BF_FORMAT_MAGIC_ANN BF_FORMAT_MAGIC_BFANN
#define BF_FORMAT_MAGIC_KIN BF_FORMAT_MAGIC_BFKIN
#define BF_FORMAT_MAGIC_CAS BF_FORMAT_MAGIC_BFCAS
#define BF_FORMAT_MAGIC_SP  BF_FORMAT_MAGIC_BFSP

/* Reads a file's prefix: magic (4 bytes, no terminator) and version. Returns
 * 0 on success, -1 when the file cannot be read or is shorter than the
 * prefix. Never fails on an unknown magic: naming precedes refusing. */
int bf_format_sniff(const char *path, char magic[4], uint32_t *version);

/* 1 when the sniffed magic names the .bfseg inverted-index segment. */
int bf_format_is_seg(const char magic[4]);

#endif
