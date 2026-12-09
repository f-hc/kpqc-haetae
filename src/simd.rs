//! SIMD backends.
//!
//! The scalar core is always available and remains the correctness reference.
//! AVX2 (`x86_64`) and NEON (aarch64) implementations are selected at runtime
//! and are differential-tested against the scalar code. All `unsafe` code in
//! the crate lives in this module tree.

#![allow(unsafe_code)]

#[cfg(target_arch = "x86_64")]
mod avx2;
#[cfg(target_arch = "aarch64")]
mod neon;

pub mod xof4;

/// Whether an NTT SIMD backend is compiled in and usable on this CPU.
pub const fn available() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::arch::is_x86_feature_detected!("avx2")
    }
    #[cfg(target_arch = "aarch64")]
    {
        true
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    {
        false
    }
}

/// Forward NTT through the best available backend.
#[inline]
pub fn ntt(a: &mut [i32; crate::params::N]) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: the AVX2 feature was detected at runtime.
            unsafe { avx2::ntt(a) };
            return;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is part of the aarch64 baseline.
        unsafe { neon::ntt(a) };
        return;
    }
    #[allow(unreachable_code)]
    crate::ntt::ntt_scalar(a);
}

/// Inverse NTT through the best available backend.
#[inline]
pub fn invntt_tomont(a: &mut [i32; crate::params::N]) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: the AVX2 feature was detected at runtime.
            unsafe { avx2::invntt_tomont(a) };
            return;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: NEON is part of the aarch64 baseline.
        unsafe { neon::invntt_tomont(a) };
        return;
    }
    #[allow(unreachable_code)]
    crate::ntt::invntt_tomont_scalar(a);
}
