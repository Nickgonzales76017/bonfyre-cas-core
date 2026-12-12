# Bonfyre CAS Core

Content-addressed storage core covering blob addressing (cas), typed record framing (kin), chunked segmentation (seg), and detached signatures (sig).

## Build and test

```bash
cc -O2 -Wall -Wextra -Werror -std=c11 -Ilib/libbonfyre/include \
  -c lib/libbonfyre/bf_cas.c lib/libbonfyre/bf_kin.c lib/libbonfyre/bf_seg.c lib/libbonfyre/bf_sig.c
```

Verified standalone on macOS (arm64) as of December 2026. CI wiring in progress.

## Third-party code

- None in this extracted core slice beyond standard libc toolchain usage.
- Project-authored code in this repository is MIT-licensed (see LICENSE).

## Provenance

Maintained as a standalone project and extracted from a larger personal codebase so it can be built, tested, and reused independently.
