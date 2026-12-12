# Bonfyre CAS Core

[![ci](https://github.com/Nickgonzales76017/bonfyre-cas-core/actions/workflows/ci.yml/badge.svg)](https://github.com/Nickgonzales76017/bonfyre-cas-core/actions/workflows/ci.yml)

A content-addressed chunk store in C. `.bfcas` splits input with content-defined chunking (min 512 B, average 2 KiB, max 8 KiB), addresses every chunk by the SHA-256 of its bytes, and keeps immutable copy-on-write snapshots over a shared chunk table. Reads re-hash each chunk and refuse corrupted files.

Three companion formats from the same family are included:

- `.bfseg`: immutable inverted-index segments with BM25 ranking.
- `.bfsig`: per-item similarity sidecars (SimHash, MinHash, HyperLogLog).
- `.bfkin`: a persisted union-find forest that groups related items into stories.

All formats share a 32-byte header with a magic code, version, and body CRC-32.

## Build and test

```bash
make test
```

`make test` builds `libbfcas.a` from the four core sources plus the SHA-256 implementation, then runs `tests/cas_test.c`: SHA-256 known-answer vectors, deterministic content-defined chunking, byte-exact put/get, deduplication, copy-on-write snapshots, and rejection of a corrupted store file.

CI runs on every push (see badge above).

CI builds and tests on Linux (gcc) and macOS, and runs the tests under AddressSanitizer and UBSan on Linux.

## Third-party code

- None. The slice builds with a C11 compiler and libc only (`lib/libbonfyre/src/bf_sha256.c` is the project's own SHA-256).
- Project-authored code in this repository is MIT-licensed (see LICENSE).

## Provenance

Maintained as a standalone project and extracted from a larger personal codebase so it can be built, tested, and reused independently.
