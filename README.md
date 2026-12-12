# Bonfyre CAS Core

Minimal content-addressing/signature core slice (cas/kin/seg/sig) extracted for independent review.

## License

This repository is licensed under the MIT License. See [LICENSE](LICENSE).

## Provenance

Extracted from the Bonfyre codebase as a standalone public slice for grant review.

## Contents

Source tree root: `lib/libbonfyre`

## Quick Validation

```bash
cc -Ilib/libbonfyre/include -c lib/libbonfyre/bf_cas.c lib/libbonfyre/bf_kin.c lib/libbonfyre/bf_seg.c lib/libbonfyre/bf_sig.c
```
