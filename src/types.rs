//! Core coefficient and polynomial types.
//!
//! These mirror the C types in `poly.h`, `polyfix.h`, and `fixpoint.h`.
//! All arrays have the fixed HAETAE ring dimension `N = 256`.

use crate::params::N;
use zeroize::Zeroize;

/// An integer polynomial, coefficients in `i32` (C: `poly`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Poly {
    /// Coefficients in the ring `Z[X]/(X^N + 1)`.
    pub coeffs: [i32; N],
}

impl Default for Poly {
    fn default() -> Self {
        Self::zero()
    }
}

impl Poly {
    /// The all-zero polynomial.
    pub const ZERO: Self = Self { coeffs: [0; N] };

    /// The all-zero polynomial.
    #[inline]
    #[must_use]
    pub const fn zero() -> Self {
        Self::ZERO
    }

    /// The coefficients as a fixed-size slice.
    #[inline]
    #[must_use]
    pub const fn as_slice(&self) -> &[i32; N] {
        &self.coeffs
    }

    /// The coefficients as a mutable fixed-size slice.
    #[inline]
    pub const fn as_mut_slice(&mut self) -> &mut [i32; N] {
        &mut self.coeffs
    }
}

impl Zeroize for Poly {
    fn zeroize(&mut self) {
        self.coeffs.zeroize();
    }
}

/// A vector of `LEN` integer polynomials (C: `polyveck`, `polyvecl`, `polyvecm`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Polyvec<const LEN: usize> {
    /// The component polynomials.
    pub vec: [Poly; LEN],
}

impl<const LEN: usize> Default for Polyvec<LEN> {
    fn default() -> Self {
        Self::zero()
    }
}

impl<const LEN: usize> Polyvec<LEN> {
    /// The all-zero vector.
    pub const ZERO: Self = Self {
        vec: [Poly::ZERO; LEN],
    };

    /// The all-zero vector.
    #[inline]
    #[must_use]
    pub const fn zero() -> Self {
        Self::ZERO
    }
}

impl<const LEN: usize> Zeroize for Polyvec<LEN> {
    fn zeroize(&mut self) {
        for p in &mut self.vec {
            p.zeroize();
        }
    }
}

/// Double-fixed-point value with 76 fractional bits, stored as two 48-bit limbs.
/// C: `fp96_76 { uint64_t limb48[2]; }`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Fp96_76 {
    /// The low and high 48-bit limbs.
    pub limb48: [u64; 2],
}

impl Zeroize for Fp96_76 {
    fn zeroize(&mut self) {
        self.limb48.zeroize();
    }
}

impl Fp96_76 {
    /// The value zero.
    pub const ZERO: Self = Self { limb48: [0, 0] };

    /// Construct a value from its low and high 48-bit limbs.
    #[inline]
    #[must_use]
    pub const fn new(limb0: u64, limb1: u64) -> Self {
        Self {
            limb48: [limb0, limb1],
        }
    }
}

/// A fixed-point polynomial with 13 fractional bits stored in `i32`
/// coefficients (C: `polyfix`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Polyfix {
    /// Coefficients scaled by `LN = 8192`.
    pub coeffs: [i32; N],
}

impl Default for Polyfix {
    fn default() -> Self {
        Self::zero()
    }
}

impl Polyfix {
    /// The all-zero polynomial.
    pub const ZERO: Self = Self { coeffs: [0; N] };

    /// The all-zero polynomial.
    #[inline]
    #[must_use]
    pub const fn zero() -> Self {
        Self::ZERO
    }
}

/// A vector of `LEN` fixed-point polynomials (C: `polyfixveck`, `polyfixvecl`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Polyfixvec<const LEN: usize> {
    /// The component polynomials.
    pub vec: [Polyfix; LEN],
}

impl<const LEN: usize> Default for Polyfixvec<LEN> {
    fn default() -> Self {
        Self::zero()
    }
}

impl<const LEN: usize> Polyfixvec<LEN> {
    /// The all-zero vector.
    pub const ZERO: Self = Self {
        vec: [Polyfix::ZERO; LEN],
    };

    /// The all-zero vector.
    #[inline]
    #[must_use]
    pub const fn zero() -> Self {
        Self::ZERO
    }
}

impl Zeroize for Polyfix {
    fn zeroize(&mut self) {
        self.coeffs.zeroize();
    }
}

impl<const LEN: usize> Zeroize for Polyfixvec<LEN> {
    fn zeroize(&mut self) {
        for p in &mut self.vec {
            p.zeroize();
        }
    }
}

/// A Q16 complex number (C: `complex_fp32_16`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Complex {
    /// Real part.
    pub real: i32,
    /// Imaginary part.
    pub imag: i32,
}
