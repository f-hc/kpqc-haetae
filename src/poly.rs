//! Polynomial arithmetic and sampling, 1:1 with `src/poly.c`.

use crate::ct::{barrier_i32, barrier_u64};
use crate::decomp::decompose_z1;
use crate::ntt;
use crate::params::Q;
use crate::params::{CRHBYTES, N, Params, SEEDBYTES, STREAM128_BLOCKBYTES};
use crate::reduce::{freeze, freeze2q, montgomery_reduce, reduce32_2q};
use crate::sampler::{rej_eta, rej_uniform};
use crate::symmetric::{Stream128, Stream256, Xof256};
use crate::types::Poly;

/// C: `poly_add`.
#[inline]
pub fn poly_add(c: &mut Poly, a: &Poly, b: &Poly) {
    for i in 0..N {
        c.coeffs[i] = a.coeffs[i].wrapping_add(b.coeffs[i]);
    }
}

/// C: `poly_sub`.
#[inline]
pub fn poly_sub(c: &mut Poly, a: &Poly, b: &Poly) {
    for i in 0..N {
        c.coeffs[i] = a.coeffs[i].wrapping_sub(b.coeffs[i]);
    }
}

/// C: `poly_pointwise_montgomery`.
#[inline]
pub fn poly_pointwise_montgomery(c: &mut Poly, a: &Poly, b: &Poly) {
    for i in 0..N {
        c.coeffs[i] = montgomery_reduce((a.coeffs[i] as i64) * (b.coeffs[i] as i64));
    }
}

/// C: `poly_reduce2q`.
pub fn poly_reduce2q(a: &mut Poly) {
    for x in &mut a.coeffs {
        *x = reduce32_2q(*x);
    }
}

/// C: `poly_freeze2q`.
pub fn poly_freeze2q(a: &mut Poly) {
    for x in &mut a.coeffs {
        *x = freeze2q(*x);
    }
}

/// C: `poly_freeze`.
pub fn poly_freeze(a: &mut Poly) {
    for x in &mut a.coeffs {
        *x = freeze(*x);
    }
}

/// C: `poly_highbits`.
pub fn poly_highbits(a2: &mut Poly, a: &Poly) {
    for i in 0..N {
        let mut tmp = 0i32;
        decompose_z1(&mut a2.coeffs[i], &mut tmp, a.coeffs[i]);
    }
}

/// C: `poly_lowbits`.
pub fn poly_lowbits(a1: &mut Poly, a: &Poly) {
    for i in 0..N {
        let mut tmp = 0i32;
        decompose_z1(&mut tmp, &mut a1.coeffs[i], a.coeffs[i]);
    }
}

/// C: `poly_compose`.
#[inline]
pub fn poly_compose(a: &mut Poly, ha: &Poly, la: &Poly) {
    for i in 0..N {
        a.coeffs[i] = ha.coeffs[i].wrapping_mul(256).wrapping_add(la.coeffs[i]);
    }
}

/// C: `poly_lsb`.
#[inline]
pub fn poly_lsb(a0: &mut Poly, a: &Poly) {
    for i in 0..N {
        a0.coeffs[i] = a.coeffs[i] & 1;
    }
}

/// C: `poly_uniform`.
pub fn poly_uniform(a: &mut Poly, seed: &[u8; SEEDBYTES], nonce: u16) {
    const NBLOCKS: usize = 512_usize.div_ceil(STREAM128_BLOCKBYTES);
    let mut buf = [0u8; NBLOCKS * STREAM128_BLOCKBYTES + 1];
    let mut state = Stream128::init(seed, nonce);
    state.squeezeblocks(&mut buf, NBLOCKS);

    let mut buflen = NBLOCKS * STREAM128_BLOCKBYTES;
    let mut ctr = rej_uniform(&mut a.coeffs, &buf[..buflen]);

    while ctr < N {
        let off = buflen % 2;
        for i in 0..off {
            buf[i] = buf[buflen - off + i];
        }
        state.squeezeblocks(&mut buf[off..], 1);
        buflen = STREAM128_BLOCKBYTES + off;
        ctr += rej_uniform(&mut a.coeffs[ctr..], &buf[..buflen]);
    }
}

/// C: `poly_uniform_eta`.
pub fn poly_uniform_eta(a: &mut Poly, seed: &[u8; CRHBYTES], nonce: u16) {
    const NBLOCKS: usize = 1; // ceil(136 / STREAM256_BLOCKBYTES)
    let mut buf = [0u8; NBLOCKS * crate::params::STREAM256_BLOCKBYTES];
    let mut state = Stream256::init(seed, nonce);
    state.squeezeblocks(&mut buf, NBLOCKS);

    let mut ctr = rej_eta(&mut a.coeffs, &buf);
    while ctr < N {
        state.squeezeblocks(&mut buf, 1);
        ctr += rej_eta(&mut a.coeffs[ctr..], &buf);
    }
    core::hint::black_box(&mut buf);
}

#[inline]
const fn ct_mask_eq(a: u32, b: u32) -> u64 {
    let d = a ^ b;
    let m = (d.wrapping_sub(1) >> 31) as u64;
    barrier_u64(0u64.wrapping_sub(m))
}

#[inline]
const fn ct_bit64(k: u32) -> u64 {
    let lo = 1u64 << (k & 31);
    let hi = barrier_u64((!(((k >> 5) & 1) as u64)).wrapping_add(1));
    (lo & !hi) | ((lo << 32) & hi)
}

/// C: `poly_challenge`.
pub fn poly_challenge(c: &mut Poly, highbits_lsb: &[u8], mu: &[u8; CRHBYTES], p: &Params) {
    if p.mode == 5 {
        poly_challenge_5(c, highbits_lsb, mu);
    } else {
        poly_challenge_ct(c, highbits_lsb, mu, p.tau);
    }
}

fn poly_challenge_ct(c: &mut Poly, highbits_lsb: &[u8], mu: &[u8; CRHBYTES], tau: usize) {
    let mut i = N - tau;
    let mut cbits = [0u64; N / 64];
    let mut buf = [0u8; crate::params::XOF256_BLOCKBYTES];
    let mut state = Xof256::absorb_twice(highbits_lsb, mu);

    loop {
        state.squeezeblocks(&mut buf, 1);
        for &byte in &buf {
            let b = byte as u32;
            let inner = ((i as u32).wrapping_sub(N as u32) >> 31)
                & ((((i as u32).wrapping_sub(b)) >> 31) ^ 1);
            let accept = barrier_u64(0u64.wrapping_sub(inner as u64));
            let bit_i = ct_bit64(i as u32);
            let bit_b = ct_bit64(b);

            let mut word = 0u64;
            for w in 0..N / 64 {
                word |= cbits[w] & ct_mask_eq(w as u32, b >> 6);
            }
            word &= bit_b;
            let half = word as u32 | ((word >> 32) as u32);
            let bit = (half | half.wrapping_neg()) >> 31;
            let t = barrier_u64(0u64.wrapping_sub(bit as u64));

            for w in 0..N / 64 {
                let mask_i = ct_mask_eq(w as u32, (i as u32) >> 6) & accept;
                let mask_b = ct_mask_eq(w as u32, b >> 6) & accept;
                cbits[w] = (cbits[w] & !(bit_i & mask_i)) | (t & bit_i & mask_i);
                cbits[w] |= bit_b & mask_b;
            }
            i += (accept & 1) as usize;
        }
        if i >= N {
            break;
        }
    }

    for pos in 0..N {
        c.coeffs[pos] = ((cbits[pos / 64] >> (pos % 64)) & 1) as i32;
    }
}

fn poly_challenge_5(c: &mut Poly, highbits_lsb: &[u8], mu: &[u8; CRHBYTES]) {
    let mut buf = [0u8; 32];
    let mut state = Xof256::absorb_twice(highbits_lsb, mu);
    state.squeeze(&mut buf);

    let mut hwt = 0u32;
    for &x in &buf {
        hwt += x.count_ones();
    }

    let cond = 128u32.wrapping_sub(hwt);
    let mut mask = (cond >> 8) as u8;
    let w0 = 0u8.wrapping_sub(buf[0] & 1);
    let nz = barrier_i32(((cond | cond.wrapping_neg()) >> 31) as i32).wrapping_neg() as u8;
    mask = w0 ^ (nz & (mask ^ w0));

    for i in 0..32 {
        buf[i] ^= mask;
        for j in 0..8 {
            c.coeffs[8 * i + j] = ((buf[i] >> j) & 1) as i32;
        }
    }
}

/// C: `poly_decomposed_pack`.
pub fn poly_decomposed_pack(buf: &mut [u8], a: &Poly) {
    for i in 0..N {
        buf[i] = a.coeffs[i] as u8;
    }
}

/// C: `poly_decomposed_unpack`.
pub fn poly_decomposed_unpack(a: &mut Poly, buf: &[u8]) {
    for i in 0..N {
        a.coeffs[i] = buf[i] as i8 as i32;
    }
}

/// C: `poly_fromcrt`.
#[inline]
pub fn poly_fromcrt(w: &mut Poly, u: &Poly, v: &Poly) {
    for i in 0..N {
        let xq = u.coeffs[i];
        let x2 = v.coeffs[i];
        w.coeffs[i] = xq.wrapping_add(Q & (-((xq ^ x2) & 1)));
    }
}

/// C: `poly_fromcrt0`.
#[inline]
pub fn poly_fromcrt0(w: &mut Poly, u: &Poly) {
    for i in 0..N {
        let xq = u.coeffs[i];
        w.coeffs[i] = xq.wrapping_add(Q & (-(xq & 1)));
    }
}

/// C: `poly_ntt`.
#[inline]
pub fn poly_ntt(a: &mut Poly) {
    ntt::ntt(&mut a.coeffs);
}

/// C: `poly_invntt_tomont`.
#[inline]
pub fn poly_invntt_tomont(a: &mut Poly) {
    ntt::invntt_tomont(&mut a.coeffs);
}
