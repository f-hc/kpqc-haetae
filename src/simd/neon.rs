//! NEON NTT backend (aarch64 baseline).

use crate::params::{N, Q};
use crate::reduce::QINV;
use crate::tables::ZETAS;
use core::arch::aarch64::{
    int32x4_t, vaddq_s32, vcombine_s32, vdupq_n_s32, vget_high_s32, vget_low_s32, vld1q_s32,
    vmull_s32, vmulq_s32, vshrn_n_s64, vst1q_s32, vsubq_s32,
};

/// High 32 bits of four signed 32x32 products.
#[inline]
unsafe fn mul_high4(x: int32x4_t, y: int32x4_t) -> int32x4_t {
    unsafe {
        let lo = vmull_s32(vget_low_s32(x), vget_low_s32(y));
        let hi = vmull_s32(vget_high_s32(x), vget_high_s32(y));
        let lo_hi = vshrn_n_s64::<32>(lo);
        let hi_hi = vshrn_n_s64::<32>(hi);
        vcombine_s32(lo_hi, hi_hi)
    }
}

/// Four Montgomery products `zeta * a * 2^-32 mod Q`.
#[inline]
unsafe fn mont_mul4(zeta: i32, a: int32x4_t) -> int32x4_t {
    unsafe {
        let vz = vdupq_n_s32(zeta);
        let vq = vdupq_n_s32(Q);
        let vqinv = vdupq_n_s32(QINV);
        let prod = vmulq_s32(vz, a);
        let t = vmulq_s32(prod, vqinv);
        vsubq_s32(mul_high4(vz, a), mul_high4(t, vq))
    }
}

/// Forward NTT, NEON.
pub unsafe fn ntt(a: &mut [i32; N]) {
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
            if len >= 4 {
                while j + 4 <= end {
                    unsafe {
                        let va = vld1q_s32(ptr.add(j));
                        let vb = vld1q_s32(ptr.add(j + len));
                        let t = mont_mul4(zeta, vb);
                        vst1q_s32(ptr.add(j), vaddq_s32(va, t));
                        vst1q_s32(ptr.add(j + len), vsubq_s32(va, t));
                    }
                    j += 4;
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

/// Inverse NTT and multiplication by the Montgomery factor 2^32, NEON.
pub unsafe fn invntt_tomont(a: &mut [i32; N]) {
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
            if len >= 4 {
                while j + 4 <= end {
                    unsafe {
                        let va = vld1q_s32(ptr.add(j));
                        let vb = vld1q_s32(ptr.add(j + len));
                        vst1q_s32(ptr.add(j), vaddq_s32(va, vb));
                        vst1q_s32(ptr.add(j + len), mont_mul4(zeta, vsubq_s32(va, vb)));
                    }
                    j += 4;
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
    while i + 4 <= N {
        unsafe {
            let va = vld1q_s32(ptr.add(i));
            vst1q_s32(ptr.add(i), mont_mul4(F, va));
        }
        i += 4;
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
        *seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        ((*seed >> 33) as i32) % Q
    }

    #[test]
    fn mont_mul4_matches_scalar() {
        let mut seed = 7u64;
        for _ in 0..1000 {
            let zeta = sample(&mut seed) - Q / 2;
            let mut vals = [0i32; 4];
            for v in &mut vals {
                *v = sample(&mut seed) - Q / 2;
            }
            let mut got = [0i32; 4];
            unsafe {
                let va = vld1q_s32(vals.as_ptr());
                vst1q_s32(got.as_mut_ptr(), mont_mul4(zeta, va));
            }
            for i in 0..4 {
                let want = crate::reduce::montgomery_reduce((zeta as i64) * (vals[i] as i64));
                assert_eq!(got[i], want);
            }
        }
    }

    #[test]
    fn ntt_matches_scalar() {
        let mut seed = 123u64;
        for _ in 0..50 {
            let mut a = [0i32; N];
            for x in &mut a {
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
        let mut seed = 99u64;
        for _ in 0..50 {
            let mut a = [0i32; N];
            for x in &mut a {
                *x = sample(&mut seed) - Q / 2;
            }
            let mut scalar = a;
            crate::ntt::invntt_tomont_scalar(&mut scalar);
            unsafe { invntt_tomont(&mut a) };
            assert_eq!(a, scalar);
        }
    }
}
