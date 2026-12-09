//! Polynomial vectors and the signing-key singular-value estimate,
//! 1:1 with `src/polyvec.c` and `src/polymat.c`.

use crate::ct::barrier_i32;
use crate::decomp::{decompose_hint, decompose_vk};
use crate::fft::{fft, fft_init_and_bitrev, sqabs64};
use crate::params::{N, Params};
use crate::poly::{
    poly_add, poly_fromcrt, poly_fromcrt0, poly_highbits, poly_lowbits, poly_ntt,
    poly_pointwise_montgomery, poly_sub, poly_uniform, poly_uniform_eta,
};
use crate::reduce::{MONT, MONTSQ};
use crate::reduce::{caddq, montgomery_reduce};
use crate::types::{Complex, Poly, Polyvec};

/// C: `polyveck_add`.
pub fn polyveck_add<const K: usize>(w: &mut Polyvec<K>, u: &Polyvec<K>, v: &Polyvec<K>) {
    for i in 0..K {
        poly_add(&mut w.vec[i], &u.vec[i], &v.vec[i]);
    }
}

/// C: `polyveck_sub`.
pub fn polyveck_sub<const K: usize>(w: &mut Polyvec<K>, u: &Polyvec<K>, v: &Polyvec<K>) {
    for i in 0..K {
        poly_sub(&mut w.vec[i], &u.vec[i], &v.vec[i]);
    }
}

/// C: `polyveck_double`.
pub fn polyveck_double<const K: usize>(b: &mut Polyvec<K>) {
    for p in &mut b.vec {
        for x in &mut p.coeffs {
            *x = x.wrapping_mul(2);
        }
    }
}

/// C: `polyveck_reduce2q`.
pub fn polyveck_reduce2q<const K: usize>(v: &mut Polyvec<K>) {
    for p in &mut v.vec {
        crate::poly::poly_reduce2q(p);
    }
}

/// C: `polyveck_freeze2q`.
pub fn polyveck_freeze2q<const K: usize>(v: &mut Polyvec<K>) {
    for p in &mut v.vec {
        crate::poly::poly_freeze2q(p);
    }
}

/// C: `polyveck_freeze`.
pub fn polyveck_freeze<const K: usize>(v: &mut Polyvec<K>) {
    for p in &mut v.vec {
        crate::poly::poly_freeze(p);
    }
}

/// Fill `mat` with `poly_uniform(rho, (row << 8) + col)` for the first `M`
/// columns, batching four independent SHAKE streams where available.
fn expand_mat<const K: usize, const L: usize, const M: usize>(
    mat: &mut [Polyvec<L>; K],
    rho: &[u8; crate::params::SEEDBYTES],
    col_offset: usize,
) {
    let total = K * M;
    let nonce_at = |flat: usize| (((flat / M) << 8) + (flat % M)) as u16;

    let mut idx = 0;
    while idx + 4 <= total {
        let nonces = [
            nonce_at(idx),
            nonce_at(idx + 1),
            nonce_at(idx + 2),
            nonce_at(idx + 3),
        ];
        let mut batch = [Poly::zero(); 4];
        if crate::simd::xof4::poly_uniform4(&mut batch, rho, nonces) {
            for b in 0..4 {
                let flat = idx + b;
                mat[flat / M].vec[flat % M + col_offset] = batch[b];
            }
        } else {
            for b in 0..4 {
                let flat = idx + b;
                poly_uniform(
                    &mut mat[flat / M].vec[flat % M + col_offset],
                    rho,
                    nonces[b],
                );
            }
        }
        idx += 4;
    }
    while idx < total {
        let flat = idx;
        poly_uniform(
            &mut mat[flat / M].vec[flat % M + col_offset],
            rho,
            nonce_at(flat),
        );
        idx += 1;
    }
}

/// C: `polymatkm_expand_matA`: `K x M` matrix.
pub fn expand_mat_km<const K: usize, const M: usize>(
    rho: &[u8; crate::params::SEEDBYTES],
) -> [Polyvec<M>; K] {
    let mut mat = [Polyvec::<M>::zero(); K];
    expand_mat::<K, M, M>(&mut mat, rho, 0);
    mat
}

/// C: `polymatkl_expand_matA`: `K x L` matrix, columns `1..=M`.
pub fn expand_mat_kl<const K: usize, const L: usize, const M: usize>(
    rho: &[u8; crate::params::SEEDBYTES],
) -> [Polyvec<L>; K] {
    let mut mat = [Polyvec::<L>::zero(); K];
    expand_mat::<K, L, M>(&mut mat, rho, 1);
    mat
}

/// C: `polymatkl_double`: double columns `1..L`.
pub fn polymatkl_double<const K: usize, const L: usize>(mat: &mut [Polyvec<L>; K]) {
    for i in 0..K {
        for j in 1..L {
            for x in &mut mat[i].vec[j].coeffs {
                *x = x.wrapping_mul(2);
            }
        }
    }
}

/// C: `polyveck_expand_vecA`.
pub fn polyveck_expand_vec_a<const K: usize, const M: usize>(
    seed: &[u8; crate::params::SEEDBYTES],
) -> Polyvec<K> {
    let mut v = Polyvec::<K>::zero();
    let base = ((K << 8) + M) as u16;
    let mut idx = 0usize;
    while idx + 4 <= K {
        let nonces = [
            base.wrapping_add(idx as u16),
            base.wrapping_add(idx as u16 + 1),
            base.wrapping_add(idx as u16 + 2),
            base.wrapping_add(idx as u16 + 3),
        ];
        let mut batch = [Poly::zero(); 4];
        if crate::simd::xof4::poly_uniform4(&mut batch, seed, nonces) {
            v.vec[idx..idx + 4].copy_from_slice(&batch);
        } else {
            for b in 0..4 {
                poly_uniform(&mut v.vec[idx + b], seed, nonces[b]);
            }
        }
        idx += 4;
    }
    while idx < K {
        poly_uniform(&mut v.vec[idx], seed, base.wrapping_add(idx as u16));
        idx += 1;
    }
    v
}

/// C: `polyvecmk_expand_S`.
pub fn polyvecmk_expand_s<const M: usize, const K: usize>(
    seed: &[u8; crate::params::CRHBYTES],
    nonce: u16,
) -> (Polyvec<M>, Polyvec<K>) {
    let mut u = Polyvec::<M>::zero();
    let mut v = Polyvec::<K>::zero();
    let total = M + K;
    let mut idx = 0usize;
    while idx + 4 <= total {
        let nonces = [
            nonce.wrapping_add(idx as u16),
            nonce.wrapping_add(idx as u16 + 1),
            nonce.wrapping_add(idx as u16 + 2),
            nonce.wrapping_add(idx as u16 + 3),
        ];
        let mut batch = [Poly::zero(); 4];
        if crate::simd::xof4::poly_uniform_eta4(&mut batch, seed, nonces) {
            for b in 0..4 {
                let flat = idx + b;
                if flat < M {
                    u.vec[flat] = batch[b];
                } else {
                    v.vec[flat - M] = batch[b];
                }
            }
        } else {
            for b in 0..4 {
                let flat = idx + b;
                if flat < M {
                    poly_uniform_eta(&mut u.vec[flat], seed, nonces[b]);
                } else {
                    poly_uniform_eta(&mut v.vec[flat - M], seed, nonces[b]);
                }
            }
        }
        idx += 4;
    }
    while idx < total {
        let flat = idx;
        let n = nonce.wrapping_add(flat as u16);
        if flat < M {
            poly_uniform_eta(&mut u.vec[flat], seed, n);
        } else {
            poly_uniform_eta(&mut v.vec[flat - M], seed, n);
        }
        idx += 1;
    }
    (u, v)
}

/// C: `polyveck_double_negate`.
pub fn polyveck_double_negate<const K: usize>(v: &mut Polyvec<K>) {
    for p in &mut v.vec {
        for x in &mut p.coeffs {
            *x = montgomery_reduce((*x as i64) * (MONT as i64) * -2);
        }
    }
}

/// C: `polyveck_frommont`.
pub fn polyveck_frommont<const K: usize>(v: &mut Polyvec<K>) {
    for p in &mut v.vec {
        for x in &mut p.coeffs {
            *x = montgomery_reduce((*x as i64) * (MONTSQ as i64));
        }
    }
}

/// C: `polyveck_poly_pointwise_montgomery`.
pub fn polyveck_poly_pointwise_montgomery<const K: usize>(
    w: &mut Polyvec<K>,
    u: &Polyvec<K>,
    v: &Poly,
) {
    for i in 0..K {
        poly_pointwise_montgomery(&mut w.vec[i], &u.vec[i], v);
    }
}

/// C: `polyveck_poly_fromcrt`.
pub fn polyveck_poly_fromcrt<const K: usize>(w: &mut Polyvec<K>, u: &Polyvec<K>, v: &Poly) {
    poly_fromcrt(&mut w.vec[0], &u.vec[0], v);
    for i in 1..K {
        poly_fromcrt0(&mut w.vec[i], &u.vec[i]);
    }
}

/// C: `polyveck_highbits_hint`.
pub fn polyveck_highbits_hint<const K: usize>(
    w: &mut Polyvec<K>,
    v: &Polyvec<K>,
    p: &Params,
) {
    for i in 0..K {
        for j in 0..N {
            decompose_hint(
                &mut w.vec[i].coeffs[j],
                v.vec[i].coeffs[j],
                p.alpha_hint,
                p.log_alpha_hint,
            );
        }
    }
}

/// C: `polyveck_cneg`.
pub fn polyveck_cneg<const K: usize>(v: &mut Polyvec<K>, b: u8) {
    let f = 1 - 2 * (b as i32);
    for p in &mut v.vec {
        for x in &mut p.coeffs {
            *x = x.wrapping_mul(f);
        }
    }
}

/// C: `polyveck_caddDQ2ALPHA`.
pub fn polyveck_cadd_dq2alpha<const K: usize>(h: &mut Polyvec<K>, p: &Params) {
    let e = (crate::params::DQ - 2) / p.alpha_hint;
    for vec in &mut h.vec {
        for x in &mut vec.coeffs {
            *x = x.wrapping_add((*x >> 31) & e);
        }
    }
}

/// C: `polyveck_csubDQ2ALPHA`.
pub fn polyveck_csub_dq2alpha<const K: usize>(v: &mut Polyvec<K>, p: &Params) {
    let e = (crate::params::DQ - 2) / p.alpha_hint;
    for vec in &mut v.vec {
        for x in &mut vec.coeffs {
            *x = x.wrapping_sub(!((*x).wrapping_sub(e) >> 31) & e);
        }
    }
}

/// C: `polyveck_mul_alpha`.
pub fn polyveck_mul_alpha<const K: usize>(v: &mut Polyvec<K>, u: &Polyvec<K>, p: &Params) {
    for i in 0..K {
        for j in 0..N {
            v.vec[i].coeffs[j] = u.vec[i].coeffs[j].wrapping_mul(p.alpha_hint);
        }
    }
}

/// C: `polyveck_div2`.
pub fn polyveck_div2<const K: usize>(v: &mut Polyvec<K>) {
    for p in &mut v.vec {
        for x in &mut p.coeffs {
            *x >>= 1;
        }
    }
}

/// C: `polyveck_caddq`.
pub fn polyveck_caddq<const K: usize>(v: &mut Polyvec<K>) {
    for p in &mut v.vec {
        for x in &mut p.coeffs {
            *x = caddq(*x);
        }
    }
}

/// C: `polyveck_decompose_vk`.
pub fn polyveck_decompose_vk<const K: usize>(v0: &mut Polyvec<K>, v: &mut Polyvec<K>) {
    for i in 0..K {
        for j in 0..N {
            v.vec[i].coeffs[j] = decompose_vk(&mut v0.vec[i].coeffs[j], v.vec[i].coeffs[j]);
        }
    }
}

/// C: `polyveck_ntt`.
pub fn polyveck_ntt<const K: usize>(x: &mut Polyvec<K>) {
    for p in &mut x.vec {
        poly_ntt(p);
    }
}

/// C: `polyveck_invntt_tomont`.
pub fn polyveck_invntt_tomont<const K: usize>(x: &mut Polyvec<K>) {
    for p in &mut x.vec {
        crate::poly::poly_invntt_tomont(p);
    }
}

/// C: `polyveck_sqnorm2`.
pub fn polyveck_sqnorm2<const K: usize>(b: &Polyvec<K>) -> u64 {
    let mut ret = 0u64;
    for p in &b.vec {
        for &x in &p.coeffs {
            let sq = (x as i64) * (x as i64);
            ret = ret.wrapping_add(sq as u64);
        }
    }
    ret
}

/// C: `polyvecl_highbits`.
pub fn polyvecl_highbits<const L: usize>(v2: &mut Polyvec<L>, v: &Polyvec<L>) {
    for i in 0..L {
        poly_highbits(&mut v2.vec[i], &v.vec[i]);
    }
}

/// C: `polyvecl_lowbits`.
pub fn polyvecl_lowbits<const L: usize>(v1: &mut Polyvec<L>, v: &Polyvec<L>) {
    for i in 0..L {
        poly_lowbits(&mut v1.vec[i], &v.vec[i]);
    }
}

/// C: `polyvecl_cneg`.
pub fn polyvecl_cneg<const L: usize>(v: &mut Polyvec<L>, b: u8) {
    let f = 1 - 2 * (b as i32);
    for p in &mut v.vec {
        for x in &mut p.coeffs {
            *x = x.wrapping_mul(f);
        }
    }
}

/// C: `polyvecl_sqnorm2`.
pub fn polyvecl_sqnorm2<const L: usize>(a: &Polyvec<L>) -> u64 {
    let mut ret = 0u64;
    for p in &a.vec {
        for &x in &p.coeffs {
            let sq = (x as i64) * (x as i64);
            ret = ret.wrapping_add(sq as u64);
        }
    }
    ret
}

/// C: `polyvecl_pointwise_acc_montgomery`.
pub fn polyvecl_pointwise_acc_montgomery<const L: usize>(
    w: &mut Poly,
    u: &Polyvec<L>,
    v: &Polyvec<L>,
) {
    poly_pointwise_montgomery(w, &u.vec[0], &v.vec[0]);
    let mut t = Poly::ZERO;
    for i in 1..L {
        poly_pointwise_montgomery(&mut t, &u.vec[i], &v.vec[i]);
        let old = *w;
        poly_add(w, &old, &t);
    }
    core::hint::black_box(&mut t);
}

/// C: `polyvecl_ntt`.
pub fn polyvecl_ntt<const L: usize>(x: &mut Polyvec<L>) {
    for p in &mut x.vec {
        poly_ntt(p);
    }
}

/// C: `polyvecm_pointwise_acc_montgomery`.
pub fn polyvecm_pointwise_acc_montgomery<const M: usize>(
    w: &mut Poly,
    u: &Polyvec<M>,
    v: &Polyvec<M>,
) {
    poly_pointwise_montgomery(w, &u.vec[0], &v.vec[0]);
    let mut t = Poly::ZERO;
    for i in 1..M {
        poly_pointwise_montgomery(&mut t, &u.vec[i], &v.vec[i]);
        let old = *w;
        poly_add(w, &old, &t);
    }
    core::hint::black_box(&mut t);
}

/// C: `polyvecm_ntt`.
pub fn polyvecm_ntt<const M: usize>(x: &mut Polyvec<M>) {
    for p in &mut x.vec {
        poly_ntt(p);
    }
}

/// C: `polymatkl_pointwise_montgomery`.
pub fn polymatkl_pointwise_montgomery<const K: usize, const L: usize>(
    t: &mut Polyvec<K>,
    mat: &[Polyvec<L>; K],
    v: &Polyvec<L>,
) {
    for i in 0..K {
        polyvecl_pointwise_acc_montgomery(&mut t.vec[i], &mat[i], v);
    }
}

/// C: `polymatkm_pointwise_montgomery`.
pub fn polymatkm_pointwise_montgomery<const K: usize, const M: usize>(
    t: &mut Polyvec<K>,
    mat: &[Polyvec<M>; K],
    v: &Polyvec<M>,
) {
    for i in 0..K {
        polyvecm_pointwise_acc_montgomery(&mut t.vec[i], &mat[i], v);
    }
}

/// C: `minmax` (djbsort compare-and-swap).
#[inline]
const fn minmax(x: &mut i32, y: &mut i32) {
    let a = *x;
    let b = *y;
    let ab = b ^ a;
    let mut c = b.wrapping_sub(a);
    c ^= ab & (c ^ b);
    c >>= 31;
    c = barrier_i32(c);
    c &= ab;
    *x = a ^ c;
    *y = b ^ c;
}

const SV_SAT: i64 = 1 << 30;

/// C: `polyvecmk_sk_singular_value`.
pub fn polyvecmk_sk_singular_value<const M: usize, const K: usize>(
    s1: &Polyvec<M>,
    s2: &Polyvec<K>,
    p: &Params,
) -> i64 {
    let mut res: i32 = 0;
    let mut input = [Complex::default(); 256];
    let mut sum64 = [0i64; N];

    for i in 0..M {
        fft_init_and_bitrev(&mut input, &s1.vec[i]);
        fft(&mut input);
        for j in 0..N {
            sum64[j] = sum64[j].wrapping_add(sqabs64(input[j]));
        }
    }
    for i in 0..K {
        fft_init_and_bitrev(&mut input, &s2.vec[i]);
        fft(&mut input);
        for j in 0..N {
            sum64[j] = sum64[j].wrapping_add(sqabs64(input[j]));
        }
    }

    let mut sum = [0i32; N];
    for j in 0..N {
        let over = crate::ct::barrier_u64((SV_SAT.wrapping_sub(sum64[j]) >> 63) as u64);
        sum[j] = (((sum64[j] as u64) & !over) | ((SV_SAT as u64) & over)) as i32;
    }

    let m = N / p.tau + 1;
    let mut bestm = [0i32; N + 1];
    bestm[..m].copy_from_slice(&sum[..m]);
    for i in m..N {
        for j in 0..m {
            minmax(&mut sum[i], &mut bestm[j]);
        }
    }

    let mut min = bestm[0];
    for i in 1..m {
        let mut tmp = bestm[i];
        minmax(&mut min, &mut tmp);
    }

    let mut used: u32 = 0;
    for i in 0..m {
        let d = (bestm[i] as u32) ^ (min as u32);
        let mut is_min = 1 ^ ((d | d.wrapping_neg()) >> 31);
        is_min = barrier_i32(is_min as i32) as u32;
        let pick = is_min & (used ^ 1);
        let mask = 0u32.wrapping_sub(pick);
        let fac = ((mask & ((N % p.tau) as u32)) | (!mask & (p.tau as u32))) as i32;
        used |= is_min;
        bestm[i] = bestm[i].wrapping_add(0x10200);
        bestm[i] >>= 10;
        bestm[i] = bestm[i].wrapping_mul(fac);
        res = res.wrapping_add(bestm[i]);
    }

    core::hint::black_box(&mut input);
    core::hint::black_box(&mut sum64);
    core::hint::black_box(&mut sum);
    core::hint::black_box(&mut bestm);
    ((res.wrapping_add(1 << 5)) >> 6) as i64
}
