# kpqc-haetae

[![License: Apache-2.0-NC](https://img.shields.io/badge/License-Apache--2.0--NC-red.svg)](https://github.com/ThomsenDrake/Apache-2.0-NC/blob/main/LICENSE)
[![License: MITNC-1.0](https://img.shields.io/badge/License-MITNC--1.0-red.svg)](https://github.com/the-shop/mitnc/blob/main/LICENSE)

Pure-Rust implementation of [HAETAE](https://www.kpqc.or.kr/) 1.2.1, the KpqC
lattice-based signature scheme, supporting all three parameter sets (modes 2, 3,
and 5).

This crate is an independent clean-room implementation of the MIT-licensed
HAETAE-1.2.1 reference algorithms. It contains no C code, no FFI, and no
build-time C compilation. The Rust scalar code is the correctness reference;
AVX2 (x86_64) and NEON (aarch64) backends accelerate the NTT and four-way SHAKE
sampling, and are selected at runtime with a scalar fallback.

## Status

- **KAT verified:** all 300 official HAETAE-1.2.1 known-answer tests (100 per
  mode) reproduce the public key, secret key, and signature byte-for-byte on
  both aarch64 (NEON) and x86_64 (AVX2).
- **Tests:** round trips, context handling, tampered-signature rejection, and
  malformed-input handling are covered in `tests/`.
- **Not audited.** See [SECURITY.md](SECURITY.md) before using this crate to
  protect real assets.

## Usage

```rust
fn main() -> Result<(), kpqc_haetae::api::Error> {
    let seed = [7u8; 32]; // 32 bytes from a CSPRNG in real code
    let (sk, vk) = kpqc_haetae::mode2::SigningKey::from_seed(&seed);

    let sig = sk.sign(b"message", b"context")?;
    vk.verify(b"message", b"context", &sig)?;
    Ok(())
}
```

To reproduce a known signature, pass the 32-byte randomizer explicitly:

```rust
let sig = sk.sign_with_rnd(b"message", b"context", &rnd)?;
```

Keys and signatures can be serialized with `as_bytes()` and parsed with
`from_bytes()`. Contexts are limited to 255 bytes.

### RustCrypto `signature` traits

Every mode implements `Signer`, `Verifier`, `MultipartSigner`,
`MultipartVerifier`, `DigestSigner<shake::Shake256>`, `DigestVerifier<shake::Shake256>`,
`RandomizedSigner`, `Keypair`, and `SignatureEncoding`. The trait impls use the
empty context string; the inherent methods keep the context-taking API. The
digest traits absorb the message into `mu` themselves, as `ml-dsa` does, so a
message can be streamed instead of buffered.

## Modes

| Mode | NIST level | Public key | Secret key | Signature |
|------|------------|-----------:|-----------:|----------:|
| 2    | 2          | 992 B      | 1408 B     | 1474 B    |
| 3    | 3          | 1472 B     | 2112 B     | 2349 B    |
| 5    | 5          | 2080 B     | 2752 B     | 2948 B    |

## Implementation notes

- **Correctness first.** `src/` follows the reference structure closely
  (`poly`, `polyvec`, `polyfix`, `fft`, `sampler`, `packing`, `rans`, `sign`).
  Index-based loops intentionally mirror the C source so the two can be audited
  side by side.
- **No C oracle.** Constants and tables in `src/tables.rs` are extracted from
  the reference sources as text by `tools/extract_tables.py`; the generated
  file is committed. Compatibility is proven only against the official KAT
  files, which are vendored in `tests/data/`.
- **SIMD.** The AVX2 backend computes eight Montgomery products per vector and
  batches four SHAKE streams with `libcrux-sha3` x4; the NEON backend uses
  four-lane arithmetic and two x2 batches. Both are differential-tested against
  the scalar code.
- **Constant time.** Secret-dependent control flow follows the reference
  (rejection sampling and the fixed-point Newton iteration are data-dependent
  by design). Comparisons and table lookups in the challenge/decoding paths use
  the same constant-time techniques as the reference, with
  `core::hint::black_box` as the compiler value barrier; timing behavior is not
  independently verified for every target and optimization profile.
- **`no_std`** is not yet supported; the scalar code uses `Vec` for scratch
  space. This is planned for a future release.

## Testing

```sh
cargo test --release          # includes the full KAT suite
./kat.sh check                # KAT per backend variant + SHA256SUMS integrity
./kat.sh list                 # variants this CPU can run
cargo clippy --all-targets
cargo bench                   # criterion benchmarks
```

The KAT harness ports the reference `PQCgenKAT_sign` driver: it regenerates
the `.req` request file, rebuilds the `.rsp` response file from it, and
requires both to match the official files byte-for-byte. See
`tests/data/README.md` for provenance and checksums. `tests/robustness.rs` additionally mutates valid
signatures and feeds random encodings to the parser for every mode.

## License

Licensed under either of

- Apache License, Version 2.0 + NO CLAUDE License ([LICENSE-APACHENC](LICENSE-APACHENC))
- MIT license + NO CLAUDE License ([LICENSE-MITNC](LICENSE-MITNC))

at your option.

This crate is derived from the algorithm specification and reference code of
HAETAE-1.2.1, Copyright (c) 2023-2024 HAETAE team, distributed under the MIT
license. See [NOTICE](NOTICE) for the upstream attribution.
