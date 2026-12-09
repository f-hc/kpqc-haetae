//! AVX2 NTT backend.
//!
//! The arithmetic is exact: `mont_mul8` reproduces the scalar
//! `montgomery_reduce(zeta * a)` for eight lanes, including the signed high
//! half of every 32x32 product.

use crate::params::{N, Q};
use crate::reduce::QINV;
use crate::tables::ZETAS;
use core::arch::x86_64::*;

/// High 32 bits of the signed 32x32 products, eight lanes.
#[inline]
#[target_feature(enable = "avx2")]
unsafe fn mul_high8(x: __m256i, y: __m256i) -> __m256i {
    let even = _mm256_mul_epi32(x, y);
    let odd = _mm256_mul_epi32(_mm256_srli_si256(x, 4), _mm256_srli_si256(y, 4));
    let even_hi = _mm256_srli_epi64(even, 32);
    let odd_hi = _mm256_srli_epi64(odd, 32);
    _mm256_blend_epi32(even_hi, _mm256_slli_epi64(odd_hi, 32), 0xaa)
}

/// Eight Montgomery products `a * zeta * 2^-32 mod Q`, matching the scalar
/// `montgomery_reduce((zeta as i64) * (a as i64))`.
#[inline]
#[target_feature(enable = "avx2")]
unsafe fn mont_mul8(zeta: i32, a: __m256i) -> __m256i {
    unsafe {
        let vz = _mm256_set1_epi32(zeta);
        let vq = _mm256_set1_epi32(Q);
        let vqinv = _mm256_set1_epi32(QINV);

        let prod = _mm256_mullo_epi32(vz, a);
        let t = _mm256_mullo_epi32(prod, vqinv);

        let prod_hi = mul_high8(vz, a);
        let t_hi = mul_high8(t, vq);
        _mm256_sub_epi32(prod_hi, t_hi)
    }
}

/// Forward NTT, AVX2.
///
/// # Safety
/// The CPU must support AVX2.
#[target_feature(enable = "avx2")]
pub(crate) unsafe fn ntt(a: &mut [i32; N]) {
    let ptr = a.as_mut_ptr();
    let mut k = 0usize;
    let mut len = 128usize;
    while len > 0 {
        let mut start = 0usize;
        while start < N {
            k += 1;
            let zeta = ZETAS[k];
            let end = start + len;
            let mut j = start;
            if len >= 8 {
                while j + 8 <= end {
                    unsafe {
                        let va = _mm256_loadu_si256(ptr.add(j) as *const __m256i);
                        let vb = _mm256_loadu_si256(ptr.add(j + len) as *const __m256i);
                        let t = mont_mul8(zeta, vb);
                        _mm256_storeu_si256(ptr.add(j) as *mut __m256i, _mm256_add_epi32(va, t));
                        _mm256_storeu_si256(
                            ptr.add(j + len) as *mut __m256i,
                            _mm256_sub_epi32(va, t),
                        );
                    }
                    j += 8;
                }
            }
            while j < end {
                let t = crate::reduce::montgomery_reduce((zeta as i64) * (a[j + len] as i64));
                let lo = a[j].wrapping_sub(t);
                let hi = a[j].wrapping_add(t);
                a[j] = hi;
                a[j + len] = lo;
                j += 1;
            }
            start = end + len;
        }
        len >>= 1;
    }
}

/// Inverse NTT and multiplication by the Montgomery factor 2^32, AVX2.
///
/// # Safety
/// The CPU must support AVX2.
#[target_feature(enable = "avx2")]
pub(crate) unsafe fn invntt_tomont(a: &mut [i32; N]) {
    const F: i32 = -29_720;
    let ptr = a.as_mut_ptr();
    let mut k = 256usize;
    let mut len = 1usize;
    while len < N {
        let mut start = 0usize;
        while start < N {
            k -= 1;
            let zeta = -ZETAS[k];
            let end = start + len;
            let mut j = start;
            if len >= 8 {
                while j + 8 <= end {
                    unsafe {
                        let va = _mm256_loadu_si256(ptr.add(j) as *const __m256i);
                        let vb = _mm256_loadu_si256(ptr.add(j + len) as *const __m256i);
                        _mm256_storeu_si256(ptr.add(j) as *mut __m256i, _mm256_add_epi32(va, vb));
                        let diff = _mm256_sub_epi32(va, vb);
                        _mm256_storeu_si256(
                            ptr.add(j + len) as *mut __m256i,
                            mont_mul8(zeta, diff),
                        );
                    }
                    j += 8;
                }
            }
            while j < end {
                let t = a[j];
                a[j] = t.wrapping_add(a[j + len]);
                let diff = t.wrapping_sub(a[j + len]);
                a[j + len] = crate::reduce::montgomery_reduce((zeta as i64) * (diff as i64));
                j += 1;
            }
            start = end + len;
        }
        len <<= 1;
    }
    let mut i = 0usize;
    while i + 8 <= N {
        unsafe {
            let va = _mm256_loadu_si256(ptr.add(i) as *const __m256i);
            _mm256_storeu_si256(ptr.add(i) as *mut __m256i, mont_mul8(F, va));
        }
        i += 8;
    }
    while i < N {
        a[i] = crate::reduce::montgomery_reduce((F as i64) * (a[i] as i64));
        i += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(seed: &mut u64) -> i32 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((*seed >> 33) as i32) % Q
    }

    #[test]
    fn mont_mul8_matches_scalar() {
        if !std::arch::is_x86_feature_detected!("avx2") {
            return;
        }
        let mut seed = 7u64;
        for _ in 0..1000 {
            let zeta = sample(&mut seed) - Q / 2;
            let mut vals = [0i32; 8];
            for v in vals.iter_mut() {
                *v = sample(&mut seed) - Q / 2;
            }
            let mut got = [0i32; 8];
            unsafe {
                let va = _mm256_loadu_si256(vals.as_ptr() as *const __m256i);
                _mm256_storeu_si256(got.as_mut_ptr() as *mut __m256i, mont_mul8(zeta, va));
            }
            for i in 0..8 {
                let want = crate::reduce::montgomery_reduce((zeta as i64) * (vals[i] as i64));
                assert_eq!(got[i], want);
            }
        }
    }

    #[test]
    fn ntt_matches_scalar() {
        if !std::arch::is_x86_feature_detected!("avx2") {
            return;
        }
        let mut seed = 123u64;
        for _ in 0..50 {
            let mut a = [0i32; N];
            for x in a.iter_mut() {
                *x = sample(&mut seed);
            }
            let mut scalar = a;
            crate::ntt::ntt_scalar(&mut scalar);
            unsafe { ntt(&mut a) };
            assert_eq!(a, scalar);
        }
    }

    #[test]
    fn invntt_matches_scalar() {
        if !std::arch::is_x86_feature_detected!("avx2") {
            return;
        }
        let mut seed = 99u64;
        for _ in 0..50 {
            let mut a = [0i32; N];
            for x in a.iter_mut() {
                *x = sample(&mut seed) - Q / 2;
            }
            let mut scalar = a;
            crate::ntt::invntt_tomont_scalar(&mut scalar);
            unsafe { invntt_tomont(&mut a) };
            assert_eq!(a, scalar);
        }
    }
}
