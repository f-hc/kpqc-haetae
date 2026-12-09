//! Decomposition routines, 1:1 with `src/decompose.c`.

use crate::params::{DQ, Q};

/// Split `r = hb * 256 + lb` with `-128 <= lb < 128` (C: `decompose_z1`).
#[inline]
pub const fn decompose_z1(highbits: &mut i32, lowbits: &mut i32, r: i32) {
    const ALPHA: i32 = 256;
    const LOG_ALPHA: u32 = 8;
    let lb = r & (ALPHA - 1);
    // -1 iff lb >= 128
    let center = ((ALPHA / 2) - (lb + 1)) >> 31;
    *lowbits = lb - (ALPHA & center);
    *highbits = (r.wrapping_add(ALPHA / 2)) >> LOG_ALPHA;
}

/// High part for the hint, with `-alpha/4 < lb <= alpha/4`
/// (C: `decompose_hint`).
#[inline]
pub const fn decompose_hint(highbits: &mut i32, r: i32, alpha_hint: i32, log_alpha_hint: u32) {
    let edge = (DQ - 2) / alpha_hint;
    let mut hb = (r.wrapping_add(alpha_hint / 2)) >> log_alpha_hint;
    // C uses `ct_value_barrier_i32`; the mask is value-independent.
    let mask = crate::ct::barrier_i32(((DQ - 2) / alpha_hint - (hb + 1)) >> 31);
    hb -= edge & mask;
    *highbits = hb;
}

/// Split `a = a1 * 2 + a0` with `a0` in `{-1, 0, 1}` (C: `decompose_vk`).
#[inline]
pub const fn decompose_vk(a0: &mut i32, a: i32) -> i32 {
    let mut t = a & 1;
    t -= ((a >> 1) & t) << 1;
    *a0 = t;
    (a.wrapping_sub(t)) >> 1
}

/// Marker so the unused import warning does not hide a typo in `Q`.
const _: i32 = Q;
