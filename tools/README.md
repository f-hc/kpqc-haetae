# Table generator

`extract_tables.py` parses the HAETAE-1.2.1 C sources as text and writes
`../src/tables.rs`. It never compiles, links, or executes C code.

The generated file contains:

- the NTT twiddle factors and bit-reversal table;
- the Q16 FFT roots;
- the 83-bit discrete-Gaussian CDT (high and low halves);
- the per-mode rANS decode tables (`start`, `freq`);
- the per-mode rANS model constants.

## Regenerating

From the repository root, with the upstream reference tree at
`../HAETAE-1.2.1/reference_implementation`:

```sh
python3 tools/extract_tables.py
cargo fmt
cargo test --release
```

`src/tables.rs` is committed. Regenerating it must not change any value; the
full KAT suite is the ultimate check.
