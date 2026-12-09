//! Samplers, 1:1 with `src/sampler.c`.

use crate::ct::barrier_u64;
use crate::fixpoint::{fixpoint_square, smulh48};
use crate::params::{N, Q, STREAM256_BLOCKBYTES};
use crate::symmetric::Stream256;
use crate::tables::{CDT83_HI, CDT83_LO};
use crate::types::Fp96_76;
use zeroize::Zeroize;

const CDTLEN: usize = 166;
const CDTHILEN: usize = 76;

/// C: `rej_uniform`.
pub const fn rej_uniform(a: &mut [i32], buf: &[u8]) -> usize {
    let mut ctr = 0usize;
    let mut pos = 0usize;
    while ctr < a.len() && pos + 2 <= buf.len() {
        let t = buf[pos] as u32 | ((buf[pos + 1] as u32) << 8);
        pos += 2;
        if t < Q as u32 {
            a[ctr] = t as i32;
            ctr += 1;
        }
    }
    ctr
}

#[inline]
const fn mod3(t: u8) -> i32 {
    let mut r = (t >> 4) as i32 + (t & 0xf) as i32;
    r = (r >> 2) + (r & 3);
    r = (r >> 2) + (r & 3);
    r = (r >> 2) + (r & 3);
    r - 3 * (r >> 1)
}

#[inline]
const fn mod3_leq26(t: u8) -> i32 {
    let mut r = (t >> 4) as i32 + (t & 0xf) as i32;
    r = (r >> 2) + (r & 3);
    r = (r >> 2) + (r & 3);
    r - 3 * (r >> 1)
}

#[inline]
const fn mod3_leq8(t: u8) -> i32 {
    let mut r = (t >> 2) as i32 + (t & 3) as i32;
    r = (r >> 2) + (r & 3);
    r - 3 * (r >> 1)
}

/// C: `rej_eta`.
pub const fn rej_eta(a: &mut [i32], buf: &[u8]) -> usize {
    let mut ctr = 0usize;
    let mut pos = 0usize;
    while ctr < a.len() && pos < buf.len() {
        let mut t = buf[pos] as u32;
        pos += 1;
        if t < 243 {
            a[ctr] = mod3(t as u8);
            ctr += 1;
            if ctr >= a.len() {
                break;
            }

            t = t.wrapping_mul(171);
            t >>= 9;
            a[ctr] = mod3(t as u8);
            ctr += 1;
            if ctr >= a.len() {
                break;
            }

            t = t.wrapping_mul(171);
            t >>= 9;
            a[ctr] = mod3_leq26(t as u8);
            ctr += 1;
            if ctr >= a.len() {
                break;
            }

            t = t.wrapping_mul(171);
            t >>= 9;
            a[ctr] = mod3_leq8(t as u8);
            ctr += 1;
            if ctr >= a.len() {
                break;
            }

            t = t.wrapping_mul(171);
            t >>= 9;
            a[ctr] = t as i32 - 3 * (t >> 1) as i32;
            ctr += 1;
        }
    }
    ctr
}

/// C: `approx_exp`. Degree-10 fixed-point polynomial for `exp(-z)`,
/// `z = xi / 2^48`.
const fn approx_exp(xi: u64) -> u64 {
    let mut r: i64 = 55_868_746;
    r = smulh48(r, xi) - 743_564_434;
    r = smulh48(r, xi) + 6_953_427_278;
    r = smulh48(r, xi) - 55_833_338_892;
    r = smulh48(r, xi) + 390_932_311_155;
    r = smulh48(r, xi) - 2_345_623_661_771;
    r = smulh48(r, xi) + 11_728_123_872_951;
    r = smulh48(r, xi) - 46_912_496_106_200;
    r = smulh48(r, xi) + 140_737_488_354_861;
    r = smulh48(r, xi) - 281_474_976_710_650;
    r = smulh48(r, xi) + 281_474_976_710_657;
    r as u64
}

/// C: `sample_gauss83`, 64-bit form.
fn sample_gauss83(rand_lo: u64, rand_hi: u32) -> u64 {
    let mut c = 0u64;
    let rhi = rand_hi as u64;

    for i in 0..CDTHILEN {
        let borrow = (CDT83_LO[i] > rand_lo) as u64;
        let hi_diff = rhi.wrapping_sub(CDT83_HI[i] as u64).wrapping_sub(borrow);
        c = c.wrapping_add(hi_diff >> 63);
    }

    let mut d = 0u64;
    for i in CDTHILEN..CDTLEN {
        d = d.wrapping_add((CDT83_LO[i] > rand_lo) as u64);
    }
    let lt = rhi.wrapping_sub(0x7ffff) >> 63;
    let eq = (rhi ^ 0x7ffff).wrapping_sub(1) >> 63;
    c = c.wrapping_add(
        (0u64.wrapping_sub(lt) & (CDTLEN - CDTHILEN) as u64) | (0u64.wrapping_sub(eq) & d),
    );

    CDTLEN as u64 - c
}

/// C: `sample_gauss_sigma76`. Returns 1 if accepted.
fn sample_gauss_sigma76(r: &mut Fp96_76, sqr: &mut Fp96_76, rand: &[u8]) -> bool {
    debug_assert!(rand.len() >= 26);

    let rand_gauss83_lo = u64::from_le_bytes([
        rand[0], rand[1], rand[2], rand[3], rand[4], rand[5], rand[6], rand[7],
    ]);
    let rand_gauss83_hi =
        (rand[8] as u32 | ((rand[9] as u32) << 8) | ((rand[10] as u32) << 16)) & 0x7ffff;
    let rand_rej = rand[11] as u64
        | ((rand[12] as u64) << 8)
        | ((rand[13] as u64) << 16)
        | ((rand[14] as u64) << 24)
        | ((rand[15] as u64) << 32)
        | ((rand[16] as u64) << 40);

    let x = sample_gauss83(rand_gauss83_lo, rand_gauss83_hi);

    let mut y = Fp96_76::ZERO;
    y.limb48[0] = rand[17] as u64
        | ((rand[18] as u64) << 8)
        | ((rand[19] as u64) << 16)
        | ((rand[20] as u64) << 24)
        | ((rand[21] as u64) << 32)
        | ((rand[22] as u64) << 40);
    y.limb48[1] =
        rand[23] as u64 | ((rand[24] as u64) << 8) | ((rand[25] as u64) << 16) | (x << 24);

    *r = y;
    let ynz = y.limb48[0] | y.limb48[1];

    fixpoint_square(sqr, &y);

    let mut exp_in = sqr.limb48[1].wrapping_sub((x * x) << 20);
    exp_in <<= 20;
    exp_in |= sqr.limb48[0] >> 28;
    exp_in = exp_in.wrapping_add(1) >> 1;

    let keep = barrier_u64(
        ((rand_rej ^ (rand_rej & 1)) as i64).wrapping_sub(approx_exp(exp_in) as i64) as u64 >> 63,
    );
    let accepted = (keep & ((((ynz | ynz.wrapping_neg()) >> 63) | rand_rej) & 1)) != 0;

    core::hint::black_box(&mut y);
    accepted
}

/// C: `sample_gauss`. Returns the number of coefficients written.
pub fn sample_gauss(
    r: &mut [Fp96_76],
    sqsum: &mut Fp96_76,
    buf: &[u8],
    len: usize,
    dont_write_last: bool,
) -> usize {
    const GAUSS_RAND_BYTES: usize = 26;

    let mut pos = 0usize;
    let mut bytecnt = buf.len();
    let mut coefcnt = 0usize;
    let mut sqr = Fp96_76::ZERO;
    let mut dummy = Fp96_76::ZERO;

    while coefcnt < len {
        if bytecnt < GAUSS_RAND_BYTES {
            crate::fixpoint::renormalize(sqsum);
            sqr.zeroize();
            dummy.zeroize();
            return coefcnt;
        }

        let accepted = if dont_write_last && coefcnt == len - 1 {
            sample_gauss_sigma76(&mut dummy, &mut sqr, &buf[pos..])
        } else {
            sample_gauss_sigma76(&mut r[coefcnt], &mut sqr, &buf[pos..])
        };
        if accepted {
            coefcnt += 1;
        }
        pos += GAUSS_RAND_BYTES;
        bytecnt -= GAUSS_RAND_BYTES;

        if accepted {
            sqsum.limb48[0] = sqsum.limb48[0].wrapping_add(sqr.limb48[0]);
            sqsum.limb48[1] = sqsum.limb48[1].wrapping_add(sqr.limb48[1]);
        }
    }

    crate::fixpoint::renormalize(sqsum);
    sqr.zeroize();
    dummy.zeroize();
    len
}

/// Number of SHAKE256 blocks covering `N * 26` bytes.
const POLY_HYPERBALL_NBLOCKS: usize = (26 * N).div_ceil(STREAM256_BLOCKBYTES);
const POLY_HYPERBALL_BUFLEN: usize = POLY_HYPERBALL_NBLOCKS * STREAM256_BLOCKBYTES;

/// C: `sample_gauss_N`.
pub fn sample_gauss_n(
    r: &mut [Fp96_76],
    signs: &mut [u8],
    sqsum: &mut Fp96_76,
    seed: &[u8],
    nonce: u16,
    len: usize,
) {
    let mut buf = [0u8; POLY_HYPERBALL_BUFLEN];
    let mut state = Stream256::init(seed, nonce);
    state.squeezeblocks(&mut buf, POLY_HYPERBALL_NBLOCKS);

    let sign_len = len / 8;
    signs[..sign_len].copy_from_slice(&buf[..sign_len]);

    let mut bytecnt = POLY_HYPERBALL_BUFLEN - sign_len;
    let mut coefcnt = sample_gauss(
        &mut r[..len],
        sqsum,
        &buf[sign_len..sign_len + bytecnt],
        len,
        !len.is_multiple_of(N),
    );
    let mut firstflag = 1usize;

    while coefcnt < len {
        let off = bytecnt % 26;
        for i in 0..off {
            buf[i] = buf[bytecnt + sign_len * firstflag - off + i];
        }
        state.squeezeblocks(&mut buf[off..], 1);
        bytecnt = STREAM256_BLOCKBYTES + off;

        coefcnt += sample_gauss(
            &mut r[coefcnt..],
            sqsum,
            &buf[..bytecnt],
            len - coefcnt,
            !len.is_multiple_of(N),
        );
        firstflag = 0;
    }

    buf.zeroize();
    core::hint::black_box(&mut state);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rej_uniform_accepts_below_q() {
        let mut buf = Vec::new();
        for i in 0..(Q as u32 + 10) * 2 {
            buf.extend_from_slice(&(i as u16).to_le_bytes());
        }
        let mut a = [0i32; 64];
        let n = rej_uniform(&mut a, &buf);
        assert!(n > 0);
        assert!(a[..n].iter().all(|&x| (0..Q).contains(&x)));
    }

    #[test]
    fn mod3_matches_balanced_residue() {
        for t in 0..243u8 {
            let e = (t as i32) % 3;
            let expected = if e == 2 { -1 } else { e };
            assert_eq!(mod3(t), expected, "t = {t}");
        }
    }
}
