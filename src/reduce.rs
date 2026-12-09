//! Modular reduction, 1:1 with `src/reduce.c`.

use crate::params::{DQ, Q};

pub const MONT: i32 = 14_321; // 2^32 mod Q
pub const MONTSQ: i32 = 4_214; // 2^64 mod Q
pub const QINV: i32 = 940_508_161; // q^{-1} mod 2^32
pub const QREC: i64 = 66_575; // 2^32 / Q for Barrett
pub const DQREC: i64 = 33_287; // 2^32 / DQ for Barrett

/// For `a` with `-2^31 Q <= a <= Q 2^31`, compute
/// `r = a * 2^{-32} (mod Q)` with `-Q < r < Q`.
#[inline]
pub const fn montgomery_reduce(a: i64) -> i32 {
    // C: int32_t t = (int64_t)(int32_t)a * QINV;
    let t = (a as i32).wrapping_mul(QINV);
    ((a - (t as i64) * (Q as i64)) >> 32) as i32
}

/// Add Q if the input coefficient is negative.
#[inline]
pub const fn caddq(a: i32) -> i32 {
    a.wrapping_add((a >> 31) & Q)
}

/// Standard representative `r = a mod^+ Q`.
#[inline]
pub const fn freeze(a: i32) -> i32 {
    let mut t = (a as i64) * QREC;
    t >>= 32;
    t = (a as i64) - t * (Q as i64);
    t += (t >> 31) & (DQ as i64);
    t -= !((t - (Q as i64)) >> 31) & (Q as i64);
    t as i32
}

/// Reduction with 2Q (centered representation).
#[inline]
pub const fn reduce32_2q(a: i32) -> i32 {
    let mut t = (a as i64) * DQREC;
    t >>= 32;
    t = (a as i64) - t * (DQ as i64);
    t += (t >> 31) & ((DQ as i64) * 2);
    t -= !((t - (DQ as i64)) >> 31) & (DQ as i64);
    t -= !((t - (Q as i64)) >> 31) & (DQ as i64);
    t as i32
}

/// Standard representative `r = a mod^+ 2Q`.
#[inline]
pub const fn freeze2q(a: i32) -> i32 {
    let mut t = (a as i64) * DQREC;
    t >>= 32;
    t = (a as i64) - t * (DQ as i64);
    t += (t >> 31) & ((DQ as i64) * 2);
    t -= !((t - (DQ as i64)) >> 31) & (DQ as i64);
    t as i32
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn montgomery_identity() {
        for &a in &[0i64, 1, -1, 123_456, -987_654, 1 << 30, -(1 << 30)] {
            let r = montgomery_reduce(a);
            // r == a * 2^-32 mod Q
            let lhs = (r as i64) * (1i64 << 32) % (Q as i64);
            let rhs = a % (Q as i64);
            assert_eq!((lhs + Q as i64) % Q as i64, (rhs + Q as i64) % Q as i64);
        }
    }

    #[test]
    fn freeze_range() {
        for &a in &[0i32, 1, -1, Q - 1, Q, -Q, 1_000_000, -1_000_000] {
            let r = freeze(a);
            assert!((0..Q).contains(&r), "freeze({a}) = {r}");
        }
    }

    #[test]
    fn freeze2q_range() {
        for &a in &[
            0i32,
            1,
            -1,
            Q - 1,
            Q,
            DQ - 1,
            DQ,
            -DQ,
            1_000_000,
            -1_000_000,
        ] {
            let r = freeze2q(a);
            assert!((0..DQ).contains(&r), "freeze2q({a}) = {r}");
        }
    }
}
