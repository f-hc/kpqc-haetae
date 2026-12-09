//! Fixed-point polynomials and the hyperball sampler,
//! 1:1 with `src/polyfix.c`.

use crate::fixpoint::{fixpoint_mul_high, fixpoint_mul_rnd13, fixpoint_newton_invsqrt_scaled};
use crate::params::{LN, LNBITS, LNHALF, N, Params};
use crate::sampler::sample_gauss_n;
use crate::symmetric::shake256;
use crate::types::{Fp96_76, Poly, Polyfix, Polyfixvec, Polyvec};
use zeroize::Zeroize;

/// C: `polyfix_add`.
pub fn polyfix_add(c: &mut Polyfix, a: &Polyfix, b: &Poly) {
    for i in 0..N {
        c.coeffs[i] = a.coeffs[i].wrapping_add(LN.wrapping_mul(b.coeffs[i]));
    }
}

/// C: `polyfixfix_sub`.
pub fn polyfixfix_sub(c: &mut Polyfix, a: &Polyfix, b: &Polyfix) {
    for i in 0..N {
        c.coeffs[i] = a.coeffs[i].wrapping_sub(b.coeffs[i]);
    }
}

/// C: `fix_round`.
#[inline]
const fn fix_round(num: i32) -> i32 {
    num.wrapping_add(LNHALF) >> LNBITS
}

/// C: `polyfix_round`.
pub fn polyfix_round(a: &mut Poly, b: &Polyfix) {
    for i in 0..N {
        a.coeffs[i] = fix_round(b.coeffs[i]);
    }
}

/// C: `polyfixveck_add`.
pub fn polyfixveck_add<const K: usize>(
    w: &mut Polyfixvec<K>,
    u: &Polyfixvec<K>,
    v: &Polyvec<K>,
) {
    for i in 0..K {
        polyfix_add(&mut w.vec[i], &u.vec[i], &v.vec[i]);
    }
}

/// C: `polyfixfixveck_sub`.
pub fn polyfixfixveck_sub<const K: usize>(
    w: &mut Polyfixvec<K>,
    u: &Polyfixvec<K>,
    v: &Polyfixvec<K>,
) {
    for i in 0..K {
        polyfixfix_sub(&mut w.vec[i], &u.vec[i], &v.vec[i]);
    }
}

/// C: `polyfixveck_double`.
pub fn polyfixveck_double<const K: usize>(b: &mut Polyfixvec<K>, a: &Polyfixvec<K>) {
    for i in 0..K {
        for j in 0..N {
            b.vec[i].coeffs[j] = a.vec[i].coeffs[j].wrapping_mul(2);
        }
    }
}

/// C: `polyfixveck_round`.
pub fn polyfixveck_round<const K: usize>(a: &mut Polyvec<K>, b: &Polyfixvec<K>) {
    for i in 0..K {
        polyfix_round(&mut a.vec[i], &b.vec[i]);
    }
}

/// C: `polyfixvecl_add`.
pub fn polyfixvecl_add<const L: usize>(
    w: &mut Polyfixvec<L>,
    u: &Polyfixvec<L>,
    v: &Polyvec<L>,
) {
    for i in 0..L {
        polyfix_add(&mut w.vec[i], &u.vec[i], &v.vec[i]);
    }
}

/// C: `polyfixfixvecl_sub`.
pub fn polyfixfixvecl_sub<const L: usize>(
    w: &mut Polyfixvec<L>,
    u: &Polyfixvec<L>,
    v: &Polyfixvec<L>,
) {
    for i in 0..L {
        polyfixfix_sub(&mut w.vec[i], &u.vec[i], &v.vec[i]);
    }
}

/// C: `polyfixvecl_double`.
pub fn polyfixvecl_double<const L: usize>(b: &mut Polyfixvec<L>, a: &Polyfixvec<L>) {
    for i in 0..L {
        for j in 0..N {
            b.vec[i].coeffs[j] = a.vec[i].coeffs[j].wrapping_mul(2);
        }
    }
}

/// C: `polyfixvecl_round`.
pub fn polyfixvecl_round<const L: usize>(a: &mut Polyvec<L>, b: &Polyfixvec<L>) {
    for i in 0..L {
        polyfix_round(&mut a.vec[i], &b.vec[i]);
    }
}

/// C: `polyfixveclk_sqnorm2`.
pub fn polyfixveclk_sqnorm2<const L: usize, const K: usize>(
    a: &Polyfixvec<L>,
    b: &Polyfixvec<K>,
) -> u64 {
    let mut ret = 0u64;
    for i in 0..L {
        for j in 0..N {
            let x = a.vec[i].coeffs[j] as i64;
            ret = ret.wrapping_add((x * x) as u64);
        }
    }
    for i in 0..K {
        for j in 0..N {
            let x = b.vec[i].coeffs[j] as i64;
            ret = ret.wrapping_add((x * x) as u64);
        }
    }
    ret
}

/// C: `polyfixveclk_sample_hyperball`.
pub fn polyfixveclk_sample_hyperball<const L: usize, const K: usize>(
    y1: &mut Polyfixvec<L>,
    y2: &mut Polyfixvec<K>,
    b: &mut u8,
    seed: &[u8; crate::params::CRHBYTES],
    nonce: u16,
    p: &Params,
) -> u16 {
    let total = L + K;
    let mut ni = nonce;
    let mut samples = vec![Fp96_76::ZERO; N * total];
    let mut signs = vec![0u8; N * total / 8];
    let mut sqsum;
    let mut invsqrt;

    loop {
        sqsum = Fp96_76::ZERO;

        sample_gauss_n(
            &mut samples[0..],
            &mut signs[0..],
            &mut sqsum,
            seed,
            ni,
            N + 1,
        );
        ni += 1;
        sample_gauss_n(
            &mut samples[N..],
            &mut signs[N / 8..],
            &mut sqsum,
            seed,
            ni,
            N + 1,
        );
        ni += 1;
        for i in 2..total {
            sample_gauss_n(
                &mut samples[N * i..],
                &mut signs[N / 8 * i..],
                &mut sqsum,
                seed,
                ni,
                N,
            );
            ni += 1;
        }

        invsqrt = Fp96_76::ZERO;
        fixpoint_newton_invsqrt_scaled(&mut invsqrt, &sqsum, p.invsqrt_shift, p.invsqrt_start);

        let radius = p.b0_ln_sqnm_half_scaled();
        let mut scaled = sqsum;
        fixpoint_mul_high(&mut scaled, &invsqrt, radius);

        for i in 0..L {
            for j in 0..N {
                let idx = i * N + j;
                let sign = (signs[idx / 8] >> (idx % 8)) & 1;
                y1.vec[i].coeffs[j] = fixpoint_mul_rnd13(&samples[idx], &scaled, sign);
            }
        }
        for i in L..(L + K) {
            for j in 0..N {
                let idx = i * N + j;
                let sign = (signs[idx / 8] >> (idx % 8)) & 1;
                y2.vec[i - L].coeffs[j] = fixpoint_mul_rnd13(&samples[idx], &scaled, sign);
            }
        }

        if polyfixveclk_sqnorm2(y1, y2) <= p.b0sq_ln2() {
            break;
        }
    }

    let mut tmp = [0u8; crate::params::CRHBYTES + 2];
    tmp[..crate::params::CRHBYTES].copy_from_slice(seed);
    tmp[crate::params::CRHBYTES] = (ni & 0xff) as u8;
    tmp[crate::params::CRHBYTES + 1] = (ni >> 8) as u8;
    shake256(core::slice::from_mut(b), &tmp);
    ni += 1;

    samples.zeroize();
    signs.zeroize();
    sqsum.zeroize();
    invsqrt.zeroize();
    ni
}
