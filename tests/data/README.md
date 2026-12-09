# Known-answer tests

These are the official HAETAE-1.2.1 `PQCgenKAT_sign` request and response files,
copied unchanged from the upstream repository (`kat/PQCsignKAT_haetae_mode{2,3,5}.*`,
MIT licensed, HAETAE team):

- `.req` — 100 cases: a 48-byte AES-256-CTR-DRBG seed, a message, and empty
  `pk`/`sk`/`siglen`/`sig` fields. Identical for all three modes.
- `.rsp` — the same cases answered with the public key, secret key, and
  signature, plus a one-byte context length and context drawn from the DRBG.

SHA-256 checksums (identical to the upstream `kat/SHA256SUMS`, and pinned in
`SHA256SUMS` next to this file):

```
d0880518f50098443b49bebc8e0d0530ff1bb1f8a2b1f36c3d83bef5169e064d  PQCsignKAT_haetae_mode2.req
d0880518f50098443b49bebc8e0d0530ff1bb1f8a2b1f36c3d83bef5169e064d  PQCsignKAT_haetae_mode3.req
d0880518f50098443b49bebc8e0d0530ff1bb1f8a2b1f36c3d83bef5169e064d  PQCsignKAT_haetae_mode5.req
62911d379a541e24c6f08b3af773a4f7aa43eb9c027d82ffb91c8475a9b8a0f8  PQCsignKAT_haetae_mode2.rsp
90a554781896f3b9fdb054c117e522870aa7a0b6d2349b86c6621e013ac341da  PQCsignKAT_haetae_mode3.rsp
a2f468aec35bd97425c0a90b3b51b2fc61bea1a66253c021d9931598b9b4b6e1  PQCsignKAT_haetae_mode5.rsp
```

`tests/kat.rs` mirrors the upstream `PQCgenKAT_sign.c` driver: it regenerates
the `.req` file from the fixed entropy input, then rebuilds the `.rsp` file from
those requests (per-case DRBG, keygen seed, signing randomizer, context length,
context), and requires both files to equal the committed ones byte-for-byte.

`./kat.sh check` runs that suite for each backend variant (`scalar` with
`--features force-scalar`, and the native SIMD build) and then verifies every
file here against `SHA256SUMS`, as the upstream `kat.sh` does.
