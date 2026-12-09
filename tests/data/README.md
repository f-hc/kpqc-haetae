# Known-answer tests

These are the official HAETAE-1.2.1 `PQCsignKAT_sign` response files, copied
unchanged from the upstream repository (`kat/PQCsignKAT_haetae_mode{2,3,5}.rsp`,
MIT licensed, HAETAE team). Each file contains 100 cases with a 48-byte
AES-256-CTR-DRBG seed, message, public key, secret key, and signature.

SHA-256 checksums (identical to the upstream `kat/SHA256SUMS`):

```
62911d379a541e24c6f08b3af773a4f7aa43eb9c027d82ffb91c8475a9b8a0f8  PQCsignKAT_haetae_mode2.rsp
90a554781896f3b9fdb054c117e522870aa7a0b6d2349b86c6621e013ac341da  PQCsignKAT_haetae_mode3.rsp
a2f468aec35bd97425c0a90b3b51b2fc61bea1a66253c021d9931598b9b4b6e1  PQCsignKAT_haetae_mode5.rsp
```

`tests/kat.rs` replays the NIST driver: it initializes the DRBG from the
per-case seed, draws the key-generation seed, the 32-byte signing randomizer,
the one-byte context length, and the context, then compares public key, secret
key, and signature byte-for-byte.
