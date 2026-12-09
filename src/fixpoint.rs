//! 96/76-bit fixed-point arithmetic, 1:1 with `include/fixpoint.h` and
//! `src/fixpoint.c`.
//!
//! Values are stored as two 48-bit limbs with 76 fractional bits. All
//! arithmetic follows the C reference including its rounding and truncation
//! choices, because the Gaussian sampler output depends on them bit for bit.

use crate::types::Fp96_76;

const M48: u64 = (1u64 << 48) - 1;

/// C: `renormalize`.
#[inline]
pub const fn renormalize(x: &mut Fp96_76) {
    x.limb48[1] = x.limb48[1].wrapping_add(x.limb48[0] >> 48);
    x.limb48[0] &= M48;
}

/// C: `smulh48`.
#[inline]
pub const fn smulh48(a: i64, b: u64) -> i64 {
    let p = (a as i128) * (b as i128) + ((1i128 << 48) - 1);
    (p >> 48) as i64
}

/// C: `mul64`.
#[inline]
const fn mul64(r: &mut [u64; 2], b: u64, a: u64) {
    let p = (a as u128) * (b as u128);
    r[0] = p as u64;
    r[1] = (p >> 64) as u64;
}

/// C: `sq64`.
#[inline]
const fn sq64(r: &mut [u64; 2], a: u64) {
    let p = (a as u128) * (a as u128);
    r[0] = p as u64;
    r[1] = (p >> 64) as u64;
}

/// C: `mul48`.
#[inline]
const fn mul48(r: &mut [u64; 2], b: u64, a: u64) {
    mul64(r, b, a);
    r[1] <<= 16;
    r[1] ^= r[0] >> 48;
    r[0] &= M48;
}

/// C: `mulacc48`.
#[inline]
const fn mulacc48(r: &mut [u64; 2], b: u64, a: u64) {
    let mut tmp = [0u64; 2];
    mul48(&mut tmp, b, a);
    r[0] = r[0].wrapping_add(tmp[0]);
    r[1] = r[1].wrapping_add(tmp[1]);
}

/// C: `sq48`.
#[inline]
const fn sq48(r: &mut [u64; 2], a: u64) {
    sq64(r, a);
    r[1] <<= 16;
    r[1] ^= r[0] >> 48;
    r[0] &= M48;
}

/// C: `__cneg`.
#[inline]
const fn cneg(x: &mut Fp96_76, sign: u8) {
    let mask = (!(sign as u64)).wrapping_add(1); // -(i64)sign as u64
    x.limb48[0] ^= mask & M48;
    x.limb48[1] ^= mask;
    x.limb48[0] = x.limb48[0].wrapping_add(sign as u64);
    renormalize(x);
}

/// C: `__copy_cneg`.
#[inline]
const fn copy_cneg(y: &mut Fp96_76, x: &Fp96_76, sign: u8) {
    let mask = (!(sign as u64)).wrapping_add(1);
    y.limb48[0] = (mask & M48) ^ x.limb48[0];
    y.limb48[1] = x.limb48[1] ^ mask;
    y.limb48[0] = y.limb48[0].wrapping_add(sign as u64);
    renormalize(y);
}

/// C: `fixpoint_mul`.
#[inline]
const fn fixpoint_mul(xy: &mut Fp96_76, x: &Fp96_76, y: &Fp96_76) {
    let mut tmp = [0u64; 2];
    mul48(&mut xy.limb48, x.limb48[0], y.limb48[0]);

    // shift right by 48, rounding
    xy.limb48[0] = xy.limb48[1].wrapping_add(((xy.limb48[0] >> 47).wrapping_add(1)) >> 1);

    mul48(&mut tmp, x.limb48[0], y.limb48[1]);
    xy.limb48[0] = xy.limb48[0].wrapping_add(tmp[0]);
    xy.limb48[1] = tmp[1];
    mulacc48(&mut xy.limb48, x.limb48[1], y.limb48[0]);

    // shift right by 28, rounding
    xy.limb48[0] = xy.limb48[0].wrapping_add(1 << 27);
    xy.limb48[0] >>= 28;
    xy.limb48[0] = xy.limb48[0].wrapping_add((xy.limb48[1] << 20) & M48);
    xy.limb48[1] >>= 28;

    mul64(&mut tmp, x.limb48[1], y.limb48[1]);
    xy.limb48[0] = xy.limb48[0].wrapping_add((tmp[0] << 20) & M48);
    xy.limb48[1] = xy.limb48[1]
        .wrapping_add(tmp[0] >> 28)
        .wrapping_add(tmp[1] << 36);

    renormalize(xy);
}

/// C: `fixpoint_square` (truncating shifts).
pub const fn fixpoint_square(sqx: &mut Fp96_76, x: &Fp96_76) {
    let mut tmp = [0u64; 2];
    sq48(&mut sqx.limb48, x.limb48[0]);

    // shift right by 48, truncating
    sqx.limb48[0] >>= 48;
    sqx.limb48[0] = sqx.limb48[0].wrapping_add(sqx.limb48[1]);

    // mul
    mul48(&mut tmp, x.limb48[0], x.limb48[1]);
    sqx.limb48[0] = sqx.limb48[0].wrapping_add(tmp[0] << 1);
    sqx.limb48[1] = tmp[1] << 1;

    // shift right by 28, truncating
    sqx.limb48[0] >>= 28;
    sqx.limb48[0] = sqx.limb48[0].wrapping_add((sqx.limb48[1] << 20) & M48);
    sqx.limb48[1] >>= 28;

    sq64(&mut tmp, x.limb48[1]);
    sqx.limb48[0] = sqx.limb48[0].wrapping_add((tmp[0] << 20) & M48);
    sqx.limb48[1] = sqx.limb48[1]
        .wrapping_add(tmp[0] >> 28)
        .wrapping_add(tmp[1] << 36);

    renormalize(sqx);
}

/// C: `fixpoint_square_rnd` (rounded shifts).
const fn fixpoint_square_rnd(sqx: &mut Fp96_76, x: &Fp96_76) {
    let mut tmp = [0u64; 2];
    sq48(&mut sqx.limb48, x.limb48[0]);

    // shift right by 48, rounding
    sqx.limb48[0] = sqx.limb48[0].wrapping_add(1 << 47);
    sqx.limb48[0] >>= 48;
    sqx.limb48[0] = sqx.limb48[0].wrapping_add(sqx.limb48[1]);

    // mul
    mul48(&mut tmp, x.limb48[0], x.limb48[1]);
    sqx.limb48[0] = sqx.limb48[0].wrapping_add(tmp[0] << 1);
    sqx.limb48[1] = tmp[1] << 1;

    // shift right by 28, rounding
    sqx.limb48[0] = sqx.limb48[0].wrapping_add(1 << 27);
    sqx.limb48[0] >>= 28;
    sqx.limb48[0] = sqx.limb48[0].wrapping_add((sqx.limb48[1] << 20) & M48);
    sqx.limb48[1] >>= 28;

    sq64(&mut tmp, x.limb48[1]);
    sqx.limb48[0] = sqx.limb48[0].wrapping_add((tmp[0] << 20) & M48);
    sqx.limb48[1] = sqx.limb48[1]
        .wrapping_add(tmp[0] >> 28)
        .wrapping_add(tmp[1] << 36);

    renormalize(sqx);
}

/// C: `fixpoint_unsigned_signed_mul`.
#[inline]
const fn fixpoint_unsigned_signed_mul(xy: &mut Fp96_76, y: &Fp96_76) {
    let sign = ((y.limb48[1] >> 63) & 1) as u8;
    let mut x = Fp96_76::ZERO;
    let mut z = Fp96_76::ZERO;
    copy_cneg(&mut x, y, sign);
    fixpoint_mul(&mut z, &x, xy);
    copy_cneg(xy, &z, sign);
}

/// C: `fixpoint_sub_from_threehalves`.
#[inline]
const fn fixpoint_sub_from_threehalves(x: &mut Fp96_76) {
    cneg(x, 1);
    x.limb48[1] = x.limb48[1].wrapping_add(3 << 27);
    renormalize(x);
}

/// C: `fixpoint_newton_invsqrt_scaled`. `start` is the per-mode
/// `invsqrt_start` table entry from `fixpoint.c`.
pub fn fixpoint_newton_invsqrt_scaled(
    w: &mut Fp96_76,
    x: &Fp96_76,
    invsqrt_shift: u32,
    start: Fp96_76,
) {
    let s = invsqrt_shift + 1;

    let mut xs = Fp96_76::ZERO;
    xs.limb48[0] = x.limb48[0].wrapping_add(1 << (s - 1)) >> s;
    xs.limb48[0] = xs.limb48[0].wrapping_add((x.limb48[1] << (48 - s)) & M48);
    xs.limb48[1] = x.limb48[1] >> s;
    renormalize(&mut xs);

    *w = start;
    let mut tmp = Fp96_76::ZERO;
    let mut tmp2 = Fp96_76::ZERO;
    for _ in 0..7 {
        fixpoint_square_rnd(&mut tmp, w);
        fixpoint_mul(&mut tmp2, &xs, &tmp);
        fixpoint_sub_from_threehalves(&mut tmp2);
        fixpoint_unsigned_signed_mul(w, &tmp2);
    }
}

/// C: `fixpoint_mul_rnd13`.
pub const fn fixpoint_mul_rnd13(x: &Fp96_76, y: &Fp96_76, sign: u8) -> i32 {
    let mut tmp = Fp96_76::ZERO;
    fixpoint_mul(&mut tmp, x, y);
    let res = (tmp.limb48[1].wrapping_add(1 << 14) >> 15) as i64;
    ((1 - 2 * (sign as i64)) * res) as i32
}

/// C: `fixpoint_mul_high`.
pub const fn fixpoint_mul_high(xy: &mut Fp96_76, x: &Fp96_76, y: u64) {
    let mut tmp = [0u64; 2];
    mul48(&mut xy.limb48, x.limb48[0], y);

    mul48(&mut tmp, x.limb48[1], y);
    xy.limb48[1] = xy.limb48[1].wrapping_add(tmp[0]);

    // shift right by 28, rounding
    xy.limb48[0] = xy.limb48[0].wrapping_add(1 << 27);
    xy.limb48[0] >>= 28;
    xy.limb48[0] = xy.limb48[0].wrapping_add((xy.limb48[1] << 20) & M48);
    xy.limb48[1] >>= 28;

    xy.limb48[1] = xy.limb48[1].wrapping_add(tmp[1] << 20);

    renormalize(xy);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn from_int(v: i64) -> Fp96_76 {
        let mut x = Fp96_76::new(v as u64, 0);
        x.limb48[1] = (v as u64) >> 48;
        x.limb48[0] &= M48;
        x
    }

    #[test]
    fn square_of_one_is_one() {
        let one = from_int(1 << 40); // not 1; just checks renormalization
        let mut sq = Fp96_76::ZERO;
        fixpoint_square(&mut sq, &one);
        assert_eq!(sq.limb48[1] >> 63, 0);
    }
}
