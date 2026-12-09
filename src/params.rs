//! HAETAE-1.2.1 parameters for modes 2, 3, and 5.
//!
//! Values are transcribed from `include/params.h` of the 1.2.1 reference
//! implementation. The floating-point-derived integer bounds are the exact
//! `(uint64_t)(double)` results from C.

use crate::types::Fp96_76;

/// Ring degree.
pub const N: usize = 256;
/// Modulus.
pub const Q: i32 = 64_513;
/// `2 * Q`, the modulus used by the hint and low-bit decomposition.
pub const DQ: i32 = Q << 1;

/// Seed length in bytes.
pub const SEEDBYTES: usize = 32;
/// Challenge-hash output length in bytes.
pub const CRHBYTES: usize = 64;

/// Fixed-point scaling factor (`Large N`).
pub const LN: i32 = 8192;
/// `LN / 2`, used for rounding.
pub const LNHALF: i32 = 4096;
/// `log2(LN)`.
pub const LNBITS: u32 = 13;

/// Bound for the secret-key coefficients.
pub const ETA: i32 = 1;
/// Packed size of a polynomial with coefficients in `[-ETA, ETA]`.
pub const POLYETA_PACKEDBYTES: usize = 64;
/// Packed size of the challenge polynomial.
pub const POLYC_PACKEDBYTES: usize = 32;
/// Packed size of the high bits of a polynomial.
pub const POLY_HIGHBITS_PACKEDBYTES: usize = N * 9 / 8;

/// SHAKE128 block size.
pub const STREAM128_BLOCKBYTES: usize = 168;
/// SHAKE256 block size.
pub const STREAM256_BLOCKBYTES: usize = 136;
/// SHAKE256 block size used by the challenge XOF.
pub const XOF256_BLOCKBYTES: usize = STREAM256_BLOCKBYTES;

/// Per-mode scalar parameters and derived bounds.
#[derive(Clone, Copy, Debug)]
pub struct Params {
    /// Security mode number (2, 3, or 5).
    pub mode: u8,
    /// Rows of the matrix `A`.
    pub k: usize,
    /// Columns of the matrix `A`.
    pub l: usize,
    /// Number of secret polynomials `s1` (`l - 1`).
    pub m: usize,
    /// Challenge Hamming weight.
    pub tau: usize,

    /// Rejection bound `B0`.
    pub b0: f64,
    /// Rejection bound `B1`.
    pub b1: f64,
    /// Verification bound `B2`.
    pub b2: f64,
    /// Singular-value bound factor.
    pub gamma: f64,
    /// `sqrt(N * M)`.
    pub sqnm: f64,

    /// `(uint64_t)(B0 * B0)`.
    pub b0sq: u64,
    /// `(uint64_t)(B1 * B1)`.
    pub b1sq: u64,
    /// `(uint64_t)(B2 * B2)`.
    pub b2sq: u64,

    /// `(int64_t)(gamma^2 * N)` from `sign.c`.
    pub gamma2n: i64,
    /// `HAETAE_SV_MARGIN`.
    pub sv_margin: i64,

    /// Hint modulus `alpha`.
    pub alpha_hint: i32,
    /// `log2(alpha_hint)`.
    pub log_alpha_hint: u32,
    /// Base rANS-encoded size of the high bits of `z1`.
    pub base_enc_hb_z1: u32,
    /// Base rANS-encoded size of the hint.
    pub base_enc_h: u32,

    /// Packed size of a public-key polynomial.
    pub polyq_packedbytes: usize,
    /// Packed size of a secret `s2` polynomial.
    pub poly2eta_packedbytes: usize,

    /// Public-key length in bytes.
    pub pk_bytes: usize,
    /// Secret-key length in bytes.
    pub sk_bytes: usize,
    /// Signature length in bytes.
    pub sig_bytes: usize,

    /// `INVSQRT_SHIFT`.
    pub invsqrt_shift: u32,
    /// Starting value of the rescaled Newton iteration.
    pub invsqrt_start: Fp96_76,
}

impl Params {
    /// `HAETAE_SV_BOUND` from `sign.c`.
    #[inline]
    #[must_use]
    pub const fn sv_bound(&self) -> i64 {
        self.gamma2n - self.sv_margin
    }

    /// Radius used by `polyfixveclk_sample_hyperball`:
    /// `(uint64_t)(B0 * LN + SQNM / 2) << (28 - 13 - INVSQRT_SHIFT / 2)`.
    #[inline]
    #[must_use]
    pub fn b0_ln_sqnm_half_scaled(&self) -> u64 {
        let radius = (self.b0 * (LN as f64) + self.sqnm / 2.0) as u64;
        radius << (28 - 13 - self.invsqrt_shift / 2)
    }

    /// `HAETAE_B0SQ * HAETAE_LN * HAETAE_LN`.
    #[inline]
    #[must_use]
    pub const fn b0sq_ln2(&self) -> u64 {
        self.b0sq * (LN as u64) * (LN as u64)
    }
}

/// HAETAE mode 2 parameters.
pub static MODE2: Params = Params {
    mode: 2,
    k: 2,
    l: 4,
    m: 3,
    tau: 58,
    b0: 9846.02,
    b1: 9838.98,
    b2: 12777.52,
    gamma: 48.858,
    sqnm: 39.191_835_884_530_846,
    b0sq: 96_944_109,
    b1sq: 96_805_527,
    b2sq: 163_265_017,
    gamma2n: 611_098,
    sv_margin: 0,
    alpha_hint: 512,
    log_alpha_hint: 9,
    base_enc_hb_z1: 132,
    base_enc_h: 7,
    polyq_packedbytes: 480,
    poly2eta_packedbytes: 96,
    pk_bytes: 992,
    sk_bytes: 1408,
    sig_bytes: 1474,
    invsqrt_shift: 10,
    invsqrt_start: Fp96_76::new(0x1a08_23cc_4a40, 0x0d0e_31de),
};

/// HAETAE mode 3 parameters.
pub static MODE3: Params = Params {
    mode: 3,
    k: 3,
    l: 6,
    m: 5,
    tau: 80,
    b0: 18314.98,
    b1: 18307.70,
    b2: 21906.65,
    gamma: 57.707,
    sqnm: 48.0,
    b0sq: 335_438_492,
    b1sq: 335_171_879,
    b2sq: 479_901_314,
    gamma2n: 852_505,
    sv_margin: 0,
    alpha_hint: 512,
    log_alpha_hint: 9,
    base_enc_hb_z1: 376,
    base_enc_h: 127,
    polyq_packedbytes: 480,
    poly2eta_packedbytes: 96,
    pk_bytes: 1472,
    sk_bytes: 2112,
    sig_bytes: 2349,
    invsqrt_shift: 12,
    invsqrt_start: Fp96_76::new(0xcdae_3040_dde9, 0x1552_f6e9),
};

/// HAETAE mode 5 parameters.
pub static MODE5: Params = Params {
    mode: 5,
    k: 4,
    l: 7,
    m: 6,
    tau: 128,
    b0: 22343.66,
    b1: 22334.95,
    b2: 24441.49,
    gamma: 55.13,
    sqnm: 53.065_996_645_686_4,
    b0sq: 499_239_142,
    b1sq: 498_849_991,
    b2sq: 597_386_433,
    gamma2n: 778_065,
    sv_margin: 160,
    alpha_hint: 256,
    log_alpha_hint: 8,
    base_enc_hb_z1: 501,
    base_enc_h: 358,
    polyq_packedbytes: 512,
    poly2eta_packedbytes: 64,
    pk_bytes: 2080,
    sk_bytes: 2752,
    sig_bytes: 2948,
    invsqrt_shift: 12,
    invsqrt_start: Fp96_76::new(0xe6b9_6d27_883d, 0x134a_3563),
};
