//! Forward and inverse NTT, 1:1 with `src/ntt.c`.

use crate::params::N;
use crate::reduce::montgomery_reduce;
use crate::tables::ZETAS;

/// Forward NTT, in place. Output is in bit-reversed order.
#[inline]
pub fn ntt(a: &mut [i32; N]) {
    crate::simd::ntt(a);
}

/// Forward NTT, scalar reference.
pub fn ntt_scalar(a: &mut [i32; N]) {
    let mut k = 0usize;
    let mut len = 128usize;
    while len > 0 {
        let mut start = 0usize;
        while start < N {
            k += 1;
            let zeta = ZETAS[k];
            let end = start + len;
            let mut j = start;
            while j < end {
                let t = montgomery_reduce((zeta as i64) * (a[j + len] as i64));
                a[j + len] = a[j].wrapping_sub(t);
                a[j] = a[j].wrapping_add(t);
                j += 1;
            }
            start = end + len;
        }
        len >>= 1;
    }
}

/// Inverse NTT and multiplication by the Montgomery factor 2^32.
#[inline]
pub fn invntt_tomont(a: &mut [i32; N]) {
    crate::simd::invntt_tomont(a);
}

/// Inverse NTT, scalar reference.
pub fn invntt_tomont_scalar(a: &mut [i32; N]) {
    const F: i32 = -29_720; // mont^2/256
    let mut k = 256usize;
    let mut len = 1usize;
    while len < N {
        let mut start = 0usize;
        while start < N {
            k -= 1;
            let zeta = -ZETAS[k];
            let end = start + len;
            let mut j = start;
            while j < end {
                let t = a[j];
                a[j] = t.wrapping_add(a[j + len]);
                a[j + len] = t.wrapping_sub(a[j + len]);
                a[j + len] = montgomery_reduce((zeta as i64) * (a[j + len] as i64));
                j += 1;
            }
            start = end + len;
        }
        len <<= 1;
    }
    for x in a.iter_mut() {
        *x = montgomery_reduce((F as i64) * (*x as i64));
    }
}

/// Pointwise Montgomery product.
#[inline]
/// Pointwise Montgomery product, used by the NTT self-test.
#[cfg(test)]
pub fn pointwise_montgomery(c: &mut [i32; N], a: &[i32; N], b: &[i32; N]) {
    for i in 0..N {
        c[i] = montgomery_reduce((a[i] as i64) * (b[i] as i64));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::Q;
    use crate::reduce::freeze;

    #[test]
    fn ntt_roundtrip_montgomery() {
        let mut a = [0i32; N];
        let mut b = [0i32; N];
        for i in 0..N {
            a[i] = ((i * 37 + 11) % (Q as usize)) as i32;
            b[i] = ((i * 53 + 7) % (Q as usize)) as i32;
        }
        let orig_a = a;
        let orig_b = b;

        ntt(&mut a);
        ntt(&mut b);
        let mut c = [0i32; N];
        pointwise_montgomery(&mut c, &a, &b);
        invntt_tomont(&mut c);

        // c = a*b*2^{-32} mod Q; compare against schoolbook convolution,
        // negacyclic (x^256 = -1).
        let mut expected = [0i64; N];
        for i in 0..N {
            for j in 0..N {
                let idx = (i + j) % N;
                let sign = if i + j >= N { -1 } else { 1 };
                expected[idx] += sign * (orig_a[i] as i64) * (orig_b[j] as i64);
            }
        }
        for i in 0..N {
            let want = freeze((expected[i] % (Q as i64)) as i32);
            let got = freeze(c[i]);
            assert_eq!(got, want, "coefficient {i}");
        }
    }
}
