//! Fixed-point FFT used by the singular-value estimate, 1:1 with `src/fft.c`.

use crate::params::N;
use crate::tables::{BRV8, FFT_ROOTS_IM, FFT_ROOTS_RE};
use crate::types::{Complex, Poly};

const FFT_N: usize = 256;
const FFT_LOGN: u32 = 8;

#[inline]
const fn mul_rnd16(x: i32, y: i32) -> i32 {
    let r = (x as i64) * (y as i64) + (1 << 15);
    (r >> 16) as i32
}

#[inline]
fn roots_at(i: usize) -> Complex {
    Complex {
        real: FFT_ROOTS_RE[i],
        imag: FFT_ROOTS_IM[i],
    }
}

#[inline]
const fn complex_mul(r: &mut Complex, x: Complex, y: Complex) {
    *r = Complex {
        real: mul_rnd16(x.real, y.real).wrapping_sub(mul_rnd16(x.imag, y.imag)),
        imag: mul_rnd16(x.real, y.imag).wrapping_add(mul_rnd16(x.imag, y.real)),
    };
}

/// C: `fft_init_and_bitrev`.
pub fn fft_init_and_bitrev(r: &mut [Complex; FFT_N], x: &Poly) {
    for i in 0..FFT_N {
        let inv_i = BRV8[i] as usize;
        let c = x.coeffs[i];
        let root = roots_at(i);
        r[inv_i].real = c.wrapping_mul(root.real);
        r[inv_i].imag = c.wrapping_mul(root.imag);
    }
}

/// C: `fft`.
pub fn fft(data: &mut [Complex; FFT_N]) {
    for r in 1..=FFT_LOGN {
        let m = 1usize << r;
        let md2 = m >> 1;
        let mut n = 0usize;
        while n < FFT_N {
            for k in 0..md2 {
                let even = n + k;
                let odd = even + md2;
                let twid = k << (FFT_LOGN - r + 1);

                let u = data[even];
                let mut t = Complex::default();
                complex_mul(&mut t, roots_at(twid), data[odd]);
                data[even].real = u.real.wrapping_add(t.real);
                data[even].imag = u.imag.wrapping_add(t.imag);
                data[odd].real = u.real.wrapping_sub(t.real);
                data[odd].imag = u.imag.wrapping_sub(t.imag);
            }
            n += m;
        }
    }
}

/// C: `sqabs64`.
#[inline]
pub const fn sqabs64(x: Complex) -> i64 {
    (((x.real as i64) * (x.real as i64) + (1i64 << 15)) >> 16)
        + (((x.imag as i64) * (x.imag as i64) + (1i64 << 15)) >> 16)
}

const _: usize = N;
