//! Key and signature packing, 1:1 with `src/packing.c`.

use crate::encoding::{decode_h, decode_hb_z1, encode_h, encode_hb_z1};
use crate::params::{
    CRHBYTES, N, POLY_HIGHBITS_PACKEDBYTES, POLYETA_PACKEDBYTES, Params, Q, SEEDBYTES,
};
use crate::poly::{poly_decomposed_pack, poly_decomposed_unpack};
use crate::polyvec::{
    expand_mat_kl, polymatkl_double, polyveck_double, polyveck_expand_vec_a, polyveck_ntt,
    polyveck_sub,
};
use crate::types::{Poly, Polyvec};

const _: usize = CRHBYTES;

/// C: `pack_poly_q`.
pub fn pack_poly_q(p: &Params, r: &mut [u8], a: &Poly) {
    if p.mode == 5 {
        for i in 0..N {
            r[2 * i] = a.coeffs[i] as u8;
            r[2 * i + 1] = (a.coeffs[i] >> 8) as u8;
        }
    } else {
        for i in 0..(N >> 3) {
            let b_idx = 15 * i;
            let d_idx = 8 * i;
            r[b_idx] = (a.coeffs[d_idx] & 0xff) as u8;
            r[b_idx + 1] =
                (((a.coeffs[d_idx] >> 8) & 0x7f) | ((a.coeffs[d_idx + 1] & 0x1) << 7)) as u8;
            r[b_idx + 2] = ((a.coeffs[d_idx + 1] >> 1) & 0xff) as u8;
            r[b_idx + 3] =
                (((a.coeffs[d_idx + 1] >> 9) & 0x3f) | ((a.coeffs[d_idx + 2] & 0x3) << 6)) as u8;
            r[b_idx + 4] = ((a.coeffs[d_idx + 2] >> 2) & 0xff) as u8;
            r[b_idx + 5] =
                (((a.coeffs[d_idx + 2] >> 10) & 0x1f) | ((a.coeffs[d_idx + 3] & 0x7) << 5)) as u8;
            r[b_idx + 6] = ((a.coeffs[d_idx + 3] >> 3) & 0xff) as u8;
            r[b_idx + 7] =
                (((a.coeffs[d_idx + 3] >> 11) & 0xf) | ((a.coeffs[d_idx + 4] & 0xf) << 4)) as u8;
            r[b_idx + 8] = ((a.coeffs[d_idx + 4] >> 4) & 0xff) as u8;
            r[b_idx + 9] =
                (((a.coeffs[d_idx + 4] >> 12) & 0x7) | ((a.coeffs[d_idx + 5] & 0x1f) << 3)) as u8;
            r[b_idx + 10] = ((a.coeffs[d_idx + 5] >> 5) & 0xff) as u8;
            r[b_idx + 11] =
                (((a.coeffs[d_idx + 5] >> 13) & 0x3) | ((a.coeffs[d_idx + 6] & 0x3f) << 2)) as u8;
            r[b_idx + 12] = ((a.coeffs[d_idx + 6] >> 6) & 0xff) as u8;
            r[b_idx + 13] =
                (((a.coeffs[d_idx + 6] >> 14) & 0x1) | ((a.coeffs[d_idx + 7] & 0x7f) << 1)) as u8;
            r[b_idx + 14] = ((a.coeffs[d_idx + 7] >> 7) & 0xff) as u8;
        }
    }
}

/// C: `unpack_poly_q`.
pub fn unpack_poly_q(p: &Params, r: &mut Poly, a: &[u8]) {
    if p.mode == 5 {
        for i in 0..N {
            r.coeffs[i] = a[2 * i] as i32 | ((a[2 * i + 1] as i32) << 8);
            r.coeffs[i] &= 0xffff;
        }
    } else {
        for i in 0..(N >> 3) {
            let b_idx = 15 * i;
            let d_idx = 8 * i;
            r.coeffs[d_idx] = (a[b_idx] as i32 & 0xff) | ((a[b_idx + 1] as i32 & 0x7f) << 8);
            r.coeffs[d_idx + 1] = ((a[b_idx + 1] as i32 >> 7) & 0x1)
                | ((a[b_idx + 2] as i32 & 0xff) << 1)
                | ((a[b_idx + 3] as i32 & 0x3f) << 9);
            r.coeffs[d_idx + 2] = ((a[b_idx + 3] as i32 >> 6) & 0x3)
                | ((a[b_idx + 4] as i32 & 0xff) << 2)
                | ((a[b_idx + 5] as i32 & 0x1f) << 10);
            r.coeffs[d_idx + 3] = ((a[b_idx + 5] as i32 >> 5) & 0x7)
                | ((a[b_idx + 6] as i32 & 0xff) << 3)
                | ((a[b_idx + 7] as i32 & 0xf) << 11);
            r.coeffs[d_idx + 4] = ((a[b_idx + 7] as i32 >> 4) & 0xf)
                | ((a[b_idx + 8] as i32 & 0xff) << 4)
                | ((a[b_idx + 9] as i32 & 0x7) << 12);
            r.coeffs[d_idx + 5] = ((a[b_idx + 9] as i32 >> 3) & 0x1f)
                | ((a[b_idx + 10] as i32 & 0xff) << 5)
                | ((a[b_idx + 11] as i32 & 0x3) << 13);
            r.coeffs[d_idx + 6] = ((a[b_idx + 11] as i32 >> 2) & 0x3f)
                | ((a[b_idx + 12] as i32 & 0xff) << 6)
                | ((a[b_idx + 13] as i32 & 0x1) << 14);
            r.coeffs[d_idx + 7] =
                ((a[b_idx + 13] as i32 >> 1) & 0x7f) | ((a[b_idx + 14] as i32 & 0xff) << 7);
        }
    }
}

/// C: `pack_poly_eta`.
pub fn pack_poly_eta(r: &mut [u8], a: &Poly) {
    for i in 0..N / 4 {
        let t0 = (1 - a.coeffs[4 * i]) as u8;
        let t1 = (1 - a.coeffs[4 * i + 1]) as u8;
        let t2 = (1 - a.coeffs[4 * i + 2]) as u8;
        let t3 = (1 - a.coeffs[4 * i + 3]) as u8;
        r[i] = t0 | (t1 << 2) | (t2 << 4) | (t3 << 6);
    }
}

/// C: `unpack_poly_eta`.
pub fn unpack_poly_eta(r: &mut Poly, a: &[u8]) {
    for i in 0..N / 4 {
        r.coeffs[4 * i] = 1 - (a[i] & 0x3) as i32;
        r.coeffs[4 * i + 1] = 1 - ((a[i] >> 2) & 0x3) as i32;
        r.coeffs[4 * i + 2] = 1 - ((a[i] >> 4) & 0x3) as i32;
        r.coeffs[4 * i + 3] = 1 - ((a[i] >> 6) & 0x3) as i32;
    }
}

/// C: `pack_poly2_eta`.
pub fn pack_poly2_eta(r: &mut [u8], a: &Poly) {
    for i in 0..N / 8 {
        let mut t = [0u8; 8];
        for j in 0..8 {
            t[j] = (2 - a.coeffs[8 * i + j]) as u8;
        }
        r[3 * i] = t[0] | (t[1] << 3) | (t[2] << 6);
        r[3 * i + 1] = (t[2] >> 2) | (t[3] << 1) | (t[4] << 4) | (t[5] << 7);
        r[3 * i + 2] = (t[5] >> 1) | (t[6] << 2) | (t[7] << 5);
    }
}

/// C: `unpack_poly2_eta`.
pub fn unpack_poly2_eta(r: &mut Poly, a: &[u8]) {
    for i in 0..N / 8 {
        r.coeffs[8 * i] = 2 - (a[3 * i] & 7) as i32;
        r.coeffs[8 * i + 1] = 2 - ((a[3 * i] >> 3) & 7) as i32;
        r.coeffs[8 * i + 2] =
            2 - (((a[3 * i] as u16 >> 6) | ((a[3 * i + 1] as u16) << 2)) & 7) as i32;
        r.coeffs[8 * i + 3] = 2 - ((a[3 * i + 1] >> 1) & 7) as i32;
        r.coeffs[8 * i + 4] = 2 - ((a[3 * i + 1] >> 4) & 7) as i32;
        r.coeffs[8 * i + 5] =
            2 - (((a[3 * i + 1] as u16 >> 7) | ((a[3 * i + 2] as u16) << 1)) & 7) as i32;
        r.coeffs[8 * i + 6] = 2 - ((a[3 * i + 2] >> 2) & 7) as i32;
        r.coeffs[8 * i + 7] = 2 - ((a[3 * i + 2] >> 5) & 7) as i32;
    }
}

/// C: `pack_vk`.
pub fn pack_vk<const K: usize>(p: &Params, vk: &mut [u8], b: &Polyvec<K>, seed: &[u8; SEEDBYTES]) {
    vk[..SEEDBYTES].copy_from_slice(seed);
    for i in 0..K {
        let off = SEEDBYTES + i * p.polyq_packedbytes;
        pack_poly_q(p, &mut vk[off..off + p.polyq_packedbytes], &b.vec[i]);
    }
}

/// C: `unpack_vk`. Returns the matrix and whether a public-key coefficient is
/// out of range; the matrix is still built in that case.
pub fn unpack_vk<const K: usize, const L: usize, const M: usize>(
    p: &Params,
    vk: &[u8],
) -> ([Polyvec<L>; K], bool) {
    let mut seed = [0u8; SEEDBYTES];
    seed.copy_from_slice(&vk[..SEEDBYTES]);

    let mut b = Polyvec::<K>::zero();
    let mut out_of_range = false;
    for i in 0..K {
        let off = SEEDBYTES + i * p.polyq_packedbytes;
        unpack_poly_q(p, &mut b.vec[i], &vk[off..off + p.polyq_packedbytes]);
        let max = if p.mode == 5 { Q - 1 } else { (Q - 1) / 2 };
        for &x in &b.vec[i].coeffs {
            out_of_range |= x > max;
        }
    }

    let mut mat = expand_mat_kl::<K, L, M>(&seed);
    polymatkl_double(&mut mat);

    if p.mode == 5 {
        for i in 0..K {
            mat[i].vec[0] = b.vec[i];
        }
    } else {
        let a = polyveck_expand_vec_a::<K, M>(&seed);
        let mut first = b;
        polyveck_double(&mut first);
        let mut tmp = Polyvec::<K>::zero();
        polyveck_sub(&mut tmp, &a, &first);
        polyveck_double(&mut tmp);
        polyveck_ntt(&mut tmp);
        for i in 0..K {
            mat[i].vec[0] = tmp.vec[i];
        }
    }

    (mat, out_of_range)
}

/// C: `pack_sk`.
pub fn pack_sk<const K: usize, const L: usize, const M: usize>(
    p: &Params,
    sk: &mut [u8],
    vk: &[u8],
    s0: &Polyvec<M>,
    s1: &Polyvec<K>,
    key: &[u8; SEEDBYTES],
) {
    sk[..p.pk_bytes].copy_from_slice(vk);
    let mut off = p.pk_bytes;
    for i in 0..M {
        pack_poly_eta(&mut sk[off + i * POLYETA_PACKEDBYTES..], &s0.vec[i]);
    }
    off += (L - 1) * POLYETA_PACKEDBYTES;

    if p.mode == 5 {
        for i in 0..K {
            pack_poly_eta(&mut sk[off + i * POLYETA_PACKEDBYTES..], &s1.vec[i]);
        }
        off += K * POLYETA_PACKEDBYTES;
    } else {
        for i in 0..K {
            pack_poly2_eta(&mut sk[off + i * p.poly2eta_packedbytes..], &s1.vec[i]);
        }
        off += K * p.poly2eta_packedbytes;
    }
    sk[off..off + SEEDBYTES].copy_from_slice(key);
}

/// C: `unpack_sk`.
pub fn unpack_sk<const K: usize, const L: usize, const M: usize>(
    p: &Params,
    sk: &[u8],
) -> ([Polyvec<L>; K], Polyvec<M>, Polyvec<K>, [u8; SEEDBYTES]) {
    let mat = {
        let (m, _) = unpack_vk::<K, L, M>(p, sk);
        m
    };

    let mut s0 = Polyvec::<M>::zero();
    let mut s1 = Polyvec::<K>::zero();
    let mut off = p.pk_bytes;
    for i in 0..M {
        unpack_poly_eta(&mut s0.vec[i], &sk[off + i * POLYETA_PACKEDBYTES..]);
    }
    off += M * POLYETA_PACKEDBYTES;

    if p.mode == 5 {
        for i in 0..K {
            unpack_poly_eta(&mut s1.vec[i], &sk[off + i * POLYETA_PACKEDBYTES..]);
        }
        off += K * POLYETA_PACKEDBYTES;
    } else {
        for i in 0..K {
            unpack_poly2_eta(&mut s1.vec[i], &sk[off + i * p.poly2eta_packedbytes..]);
        }
        off += K * p.poly2eta_packedbytes;
    }

    let mut key = [0u8; SEEDBYTES];
    key.copy_from_slice(&sk[off..off + SEEDBYTES]);
    (mat, s0, s1, key)
}

/// C: `pack_sig`. Returns `Err(())` when the encoding does not fit.
pub fn pack_sig<const K: usize, const L: usize>(
    p: &Params,
    sig: &mut [u8],
    c: &Poly,
    lowbits_z1: &Polyvec<L>,
    highbits_z1: &Polyvec<L>,
    h: &Polyvec<K>,
) -> Result<(), ()> {
    sig.fill(0);

    for i in 0..N {
        sig[i / 8] |= ((c.coeffs[i] & 1) as u8) << (i % 8);
    }
    let mut off = N / 8;
    for i in 0..L {
        poly_decomposed_pack(&mut sig[off + i * N..], &lowbits_z1.vec[i]);
    }
    off += L * N;

    let mut encoded_hb = vec![0u8; N * L];
    let mut encoded_h = vec![0u8; N * K];

    let hb_flat: Vec<i32> = highbits_z1
        .vec
        .iter()
        .flat_map(|p| p.coeffs.iter().copied())
        .collect();
    let h_coeffs: Vec<i32> = h
        .vec
        .iter()
        .flat_map(|p| p.coeffs.iter().copied())
        .collect();

    let size_enc_hb = encode_hb_z1(p, &mut encoded_hb, &hb_flat);
    let size_enc_h = encode_h(p, &mut encoded_h, &h_coeffs);

    if size_enc_h == 0 || size_enc_hb == 0 {
        return Err(());
    }
    if (size_enc_h as u32) < p.base_enc_h
        || (size_enc_hb as u32) < p.base_enc_hb_z1
        || (size_enc_h as u32) > p.base_enc_h + 255
        || (size_enc_hb as u32) > p.base_enc_hb_z1 + 255
    {
        return Err(());
    }

    let offset_hb = (size_enc_hb as u32 - p.base_enc_hb_z1) as u8;
    let offset_h = (size_enc_h as u32 - p.base_enc_h) as u8;

    if SEEDBYTES + L * N + 2 + size_enc_hb + size_enc_h > p.sig_bytes {
        return Err(());
    }

    sig[off] = offset_hb;
    sig[off + 1] = offset_h;
    off += 2;
    sig[off..off + size_enc_hb].copy_from_slice(&encoded_hb[..size_enc_hb]);
    off += size_enc_hb;
    sig[off..off + size_enc_h].copy_from_slice(&encoded_h[..size_enc_h]);
    Ok(())
}

/// C: `unpack_sig`. Returns `Err(())` on a malformed signature.
pub fn unpack_sig<const K: usize, const L: usize>(
    p: &Params,
    c: &mut Poly,
    lowbits_z1: &mut Polyvec<L>,
    highbits_z1: &mut Polyvec<L>,
    h: &mut Polyvec<K>,
    sig: &[u8],
) -> Result<(), ()> {
    for i in 0..N {
        c.coeffs[i] = ((sig[i / 8] >> (i % 8)) & 1) as i32;
    }
    let mut off = N / 8;
    for i in 0..L {
        poly_decomposed_unpack(&mut lowbits_z1.vec[i], &sig[off + i * N..]);
    }
    off += L * N;

    let size_enc_hb = sig[off] as usize + p.base_enc_hb_z1 as usize;
    let size_enc_h = sig[off + 1] as usize + p.base_enc_h as usize;
    off += 2;

    if p.sig_bytes < 2 + L * N + SEEDBYTES + size_enc_h + size_enc_hb {
        return Err(());
    }

    let mut hb_flat = vec![0i32; N * L];
    if decode_hb_z1(p, &mut hb_flat, &sig[off..off + size_enc_hb]) != 0 {
        return Err(());
    }
    for i in 0..L {
        highbits_z1.vec[i]
            .coeffs
            .copy_from_slice(&hb_flat[i * N..(i + 1) * N]);
    }
    off += size_enc_hb;

    let mut h_coeffs = vec![0i32; N * K];
    if decode_h(p, &mut h_coeffs, &sig[off..off + size_enc_h]) != 0 {
        return Err(());
    }
    for i in 0..K {
        h.vec[i]
            .coeffs
            .copy_from_slice(&h_coeffs[i * N..(i + 1) * N]);
    }
    off += size_enc_h;

    let padding = p.sig_bytes - (SEEDBYTES + L * N + 2 + size_enc_hb + size_enc_h);
    for &byte in &sig[off..off + padding] {
        if byte != 0 {
            return Err(());
        }
    }
    Ok(())
}

/// C: `pack_vec_highbits`.
pub fn pack_vec_highbits<const K: usize>(p: &Params, buf: &mut [u8], v: &Polyvec<K>) {
    for i in 0..K {
        pack_poly_highbits(p, &mut buf[i * POLY_HIGHBITS_PACKEDBYTES..], &v.vec[i]);
    }
}

/// C: `pack_poly_highbits`.
pub fn pack_poly_highbits(p: &Params, buf: &mut [u8], a: &Poly) {
    if p.mode == 5 {
        for i in 0..N / 8 {
            buf[9 * i] = (a.coeffs[8 * i] & 0xff) as u8;
            buf[9 * i + 1] =
                ((a.coeffs[8 * i] >> 8) & 0x01) as u8 | ((a.coeffs[8 * i + 1] << 1) & 0xff) as u8;
            buf[9 * i + 2] = ((a.coeffs[8 * i + 1] >> 7) & 0x03) as u8
                | ((a.coeffs[8 * i + 2] << 2) & 0xff) as u8;
            buf[9 * i + 3] = ((a.coeffs[8 * i + 2] >> 6) & 0x07) as u8
                | ((a.coeffs[8 * i + 3] << 3) & 0xff) as u8;
            buf[9 * i + 4] = ((a.coeffs[8 * i + 3] >> 5) & 0x0f) as u8
                | ((a.coeffs[8 * i + 4] << 4) & 0xff) as u8;
            buf[9 * i + 5] = ((a.coeffs[8 * i + 4] >> 4) & 0x1f) as u8
                | ((a.coeffs[8 * i + 5] << 5) & 0xff) as u8;
            buf[9 * i + 6] = ((a.coeffs[8 * i + 5] >> 3) & 0x3f) as u8
                | ((a.coeffs[8 * i + 6] << 6) & 0xff) as u8;
            buf[9 * i + 7] = ((a.coeffs[8 * i + 6] >> 2) & 0x7f) as u8
                | ((a.coeffs[8 * i + 7] << 7) & 0xff) as u8;
            buf[9 * i + 8] = ((a.coeffs[8 * i + 7] >> 1) & 0xff) as u8;
        }
    } else {
        for i in 0..N {
            buf[i] = a.coeffs[i] as u8;
        }
    }
}

/// C: `pack_poly_lsb`.
pub fn pack_poly_lsb(buf: &mut [u8], a: &Poly) {
    for i in 0..N {
        if i % 8 == 0 {
            buf[i / 8] = 0;
        }
        buf[i / 8] |= ((a.coeffs[i] & 1) as u8) << (i % 8);
    }
}

/// Size of the packed high bits and LSB buffer.
const _: usize = Q as usize;
