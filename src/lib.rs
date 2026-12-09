//! Pure-Rust HAETAE-1.2.1 (`KpqC`) signatures, modes 2/3/5.
//!
//! This crate is an independent Rust implementation of the HAETAE-1.2.1
//! reference algorithms. It contains no C code, no `extern "C"` declarations,
//! and no build-time C compilation.
//!
//! The scalar implementation is the correctness reference. SIMD backends
//! (AVX2 on `x86_64`, NEON on aarch64) are selected at runtime and fall back to
//! the scalar code.
//!
//! # Example
//!
//! ```
//! # fn main() -> Result<(), kpqc_haetae::api::Error> {
//! let seed = [7u8; 32];
//! let (sk, vk) = kpqc_haetae::mode2::SigningKey::from_seed(&seed);
//! let sig = sk.sign_with_rnd(b"message", b"context", &[9u8; 32])?;
//! vk.verify(b"message", b"context", &sig)?;
//! # Ok(())
//! # }
//! ```

#![deny(missing_docs)]
#![deny(unsafe_code)]
#![deny(unsafe_op_in_unsafe_fn)]
// The scalar core is a direct port of the C reference, which relies on
// fixed-width integer wrap-around and explicit narrowing casts (`int32_t`,
// `uint64_t`) at defined points. Checked conversions would either panic on
// valid inputs or change the arithmetic, so the casts stay as written.
// Similarly, the range loops and short names mirror the C indexing, and
// `mul_add` is not used because it changes the rounding of the fixed-point
// norm computations that the test vectors depend on.
#![allow(
    clippy::cast_lossless,
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    clippy::many_single_char_names,
    clippy::needless_range_loop,
    clippy::suboptimal_flops
)]

/// SHAKE, re-exported because it is the digest type of the
/// [`signature::DigestSigner`] and [`signature::DigestVerifier`] impls.
pub use shake;

pub mod api;
pub mod mode2;
pub mod mode3;
pub mod mode5;
pub mod params;
pub mod types;

pub(crate) mod ct;
pub(crate) mod tables;

pub(crate) mod decomp;
pub(crate) mod encoding;
pub(crate) mod fft;
pub(crate) mod fixpoint;
pub(crate) mod ntt;
pub(crate) mod packing;
pub(crate) mod poly;
pub(crate) mod polyfix;
pub(crate) mod polyvec;
pub(crate) mod rans;
pub(crate) mod reduce;
pub(crate) mod sampler;
pub(crate) mod sign;
pub(crate) mod simd;
pub(crate) mod symmetric;

/// Whether an NTT SIMD backend is compiled in and usable on this CPU.
#[must_use]
pub const fn simd_available() -> bool {
    simd::available()
}
