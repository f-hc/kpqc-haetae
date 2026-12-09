//! Four-way SHAKE128/SHAKE256 batching.
//!
//! The reference samples each polynomial from its own SHAKE stream. Four
//! streams are independent, so they can be absorbed and squeezed in parallel.
//! On `x86_64` the AVX2 x4 backend is used; aarch64 has NEON x2, so four lanes
//! run as two x2 batches. The byte stream is identical to the scalar code.

use crate::params::{CRHBYTES, N, SEEDBYTES, STREAM128_BLOCKBYTES, STREAM256_BLOCKBYTES};
use crate::types::Poly;

/// Sample four polynomials with `SHAKE128(seed || nonce)` in parallel.
/// Returns `false` if no SIMD XOF backend is available.
pub fn poly_uniform4(out: &mut [Poly; 4], seed: &[u8; SEEDBYTES], nonces: [u16; 4]) -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        if !super::FORCE_SCALAR && std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 was detected at runtime.
            unsafe { avx2::poly_uniform4(out, seed, nonces) };
            return true;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if !super::FORCE_SCALAR {
            neon::poly_uniform4(out, seed, nonces);
            return true;
        }
    }
    #[allow(unreachable_code)]
    {
        let _ = (out, seed, nonces);
        false
    }
}

/// Sample four `ETA` polynomials with `SHAKE256(seed || nonce)` in parallel.
/// Returns `false` if no SIMD XOF backend is available.
pub fn poly_uniform_eta4(
    out: &mut [Poly; 4],
    seed: &[u8; CRHBYTES],
    nonces: [u16; 4],
) -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        if !super::FORCE_SCALAR && std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 was detected at runtime.
            unsafe { avx2::poly_uniform_eta4(out, seed, nonces) };
            return true;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if !super::FORCE_SCALAR {
            neon::poly_uniform_eta4(out, seed, nonces);
            return true;
        }
    }
    #[allow(unreachable_code)]
    {
        let _ = (out, seed, nonces);
        false
    }
}

#[cfg(target_arch = "x86_64")]
mod avx2 {
    use super::*;
    use crate::sampler::{rej_eta, rej_uniform};
    use libcrux_sha3::avx2::x4::incremental as x4;

    fn absorb128(seed: &[u8; SEEDBYTES], nonces: [u16; 4]) -> [[u8; SEEDBYTES + 2]; 4] {
        let mut inputs = [[0u8; SEEDBYTES + 2]; 4];
        for lane in 0..4 {
            inputs[lane][..SEEDBYTES].copy_from_slice(seed);
            inputs[lane][SEEDBYTES..].copy_from_slice(&nonces[lane].to_le_bytes());
        }
        inputs
    }

    fn absorb256(seed: &[u8; CRHBYTES], nonces: [u16; 4]) -> [[u8; CRHBYTES + 2]; 4] {
        let mut inputs = [[0u8; CRHBYTES + 2]; 4];
        for lane in 0..4 {
            inputs[lane][..CRHBYTES].copy_from_slice(seed);
            inputs[lane][CRHBYTES..].copy_from_slice(&nonces[lane].to_le_bytes());
        }
        inputs
    }

    /// # Safety
    /// The CPU must support AVX2.
    #[target_feature(enable = "avx2")]
    pub(super) unsafe fn poly_uniform4(
        out: &mut [Poly; 4],
        seed: &[u8; SEEDBYTES],
        nonces: [u16; 4],
    ) {
        const BLOCKS: usize = 4;
        const BUFLEN: usize = BLOCKS * STREAM128_BLOCKBYTES;
        let inputs = absorb128(seed, nonces);
        let mut b0 = [0u8; BUFLEN];
        let mut b1 = [0u8; BUFLEN];
        let mut b2 = [0u8; BUFLEN];
        let mut b3 = [0u8; BUFLEN];
        let mut state = x4::init();
        x4::shake128_absorb_final(&mut state, &inputs[0], &inputs[1], &inputs[2], &inputs[3]);
        x4::shake128_squeeze_first_three_blocks(
            &mut state,
            &mut b0[..3 * STREAM128_BLOCKBYTES],
            &mut b1[..3 * STREAM128_BLOCKBYTES],
            &mut b2[..3 * STREAM128_BLOCKBYTES],
            &mut b3[..3 * STREAM128_BLOCKBYTES],
        );
        x4::shake128_squeeze_next_block(
            &mut state,
            &mut b0[3 * STREAM128_BLOCKBYTES..],
            &mut b1[3 * STREAM128_BLOCKBYTES..],
            &mut b2[3 * STREAM128_BLOCKBYTES..],
            &mut b3[3 * STREAM128_BLOCKBYTES..],
        );

        let mut ctr = [
            rej_uniform(&mut out[0].coeffs, &b0),
            rej_uniform(&mut out[1].coeffs, &b1),
            rej_uniform(&mut out[2].coeffs, &b2),
            rej_uniform(&mut out[3].coeffs, &b3),
        ];

        let mut n0 = [0u8; STREAM128_BLOCKBYTES];
        let mut n1 = [0u8; STREAM128_BLOCKBYTES];
        let mut n2 = [0u8; STREAM128_BLOCKBYTES];
        let mut n3 = [0u8; STREAM128_BLOCKBYTES];
        while ctr.iter().any(|&c| c < N) {
            x4::shake128_squeeze_next_block(&mut state, &mut n0, &mut n1, &mut n2, &mut n3);
            let bufs = [&n0, &n1, &n2, &n3];
            for lane in 0..4 {
                if ctr[lane] < N {
                    ctr[lane] += rej_uniform(&mut out[lane].coeffs[ctr[lane]..], bufs[lane]);
                }
            }
        }
    }

    /// # Safety
    /// The CPU must support AVX2.
    #[target_feature(enable = "avx2")]
    pub(super) unsafe fn poly_uniform_eta4(
        out: &mut [Poly; 4],
        seed: &[u8; CRHBYTES],
        nonces: [u16; 4],
    ) {
        let inputs = absorb256(seed, nonces);
        let mut b0 = [0u8; STREAM256_BLOCKBYTES];
        let mut b1 = [0u8; STREAM256_BLOCKBYTES];
        let mut b2 = [0u8; STREAM256_BLOCKBYTES];
        let mut b3 = [0u8; STREAM256_BLOCKBYTES];
        let mut state = x4::init();
        x4::shake256_absorb_final(&mut state, &inputs[0], &inputs[1], &inputs[2], &inputs[3]);
        x4::shake256_squeeze_first_block(&mut state, &mut b0, &mut b1, &mut b2, &mut b3);

        let mut ctr = [
            rej_eta(&mut out[0].coeffs, &b0),
            rej_eta(&mut out[1].coeffs, &b1),
            rej_eta(&mut out[2].coeffs, &b2),
            rej_eta(&mut out[3].coeffs, &b3),
        ];
        while ctr.iter().any(|&c| c < N) {
            x4::shake256_squeeze_next_block(&mut state, &mut b0, &mut b1, &mut b2, &mut b3);
            let bufs = [&b0, &b1, &b2, &b3];
            for lane in 0..4 {
                if ctr[lane] < N {
                    ctr[lane] += rej_eta(&mut out[lane].coeffs[ctr[lane]..], bufs[lane]);
                }
            }
        }
    }
}

#[cfg(target_arch = "aarch64")]
mod neon {
    use super::{CRHBYTES, N, Poly, SEEDBYTES, STREAM128_BLOCKBYTES, STREAM256_BLOCKBYTES};
    use crate::sampler::{rej_eta, rej_uniform};
    use libcrux_sha3::neon::x2::incremental as x2;

    fn absorb128(seed: &[u8; SEEDBYTES], nonces: [u16; 4]) -> [[u8; SEEDBYTES + 2]; 4] {
        let mut inputs = [[0u8; SEEDBYTES + 2]; 4];
        for lane in 0..4 {
            inputs[lane][..SEEDBYTES].copy_from_slice(seed);
            inputs[lane][SEEDBYTES..].copy_from_slice(&nonces[lane].to_le_bytes());
        }
        inputs
    }

    fn absorb256(seed: &[u8; CRHBYTES], nonces: [u16; 4]) -> [[u8; CRHBYTES + 2]; 4] {
        let mut inputs = [[0u8; CRHBYTES + 2]; 4];
        for lane in 0..4 {
            inputs[lane][..CRHBYTES].copy_from_slice(seed);
            inputs[lane][CRHBYTES..].copy_from_slice(&nonces[lane].to_le_bytes());
        }
        inputs
    }

    pub(super) fn poly_uniform4(out: &mut [Poly; 4], seed: &[u8; SEEDBYTES], nonces: [u16; 4]) {
        const BLOCKS: usize = 4;
        const BUFLEN: usize = BLOCKS * STREAM128_BLOCKBYTES;
        let inputs = absorb128(seed, nonces);
        let mut b0 = [0u8; BUFLEN];
        let mut b1 = [0u8; BUFLEN];
        let mut b2 = [0u8; BUFLEN];
        let mut b3 = [0u8; BUFLEN];

        let mut s0 = x2::init();
        let mut s1 = x2::init();
        x2::shake128_absorb_final(&mut s0, &inputs[0], &inputs[1]);
        x2::shake128_absorb_final(&mut s1, &inputs[2], &inputs[3]);
        x2::shake128_squeeze_first_three_blocks(
            &mut s0,
            &mut b0[..3 * STREAM128_BLOCKBYTES],
            &mut b1[..3 * STREAM128_BLOCKBYTES],
        );
        x2::shake128_squeeze_first_three_blocks(
            &mut s1,
            &mut b2[..3 * STREAM128_BLOCKBYTES],
            &mut b3[..3 * STREAM128_BLOCKBYTES],
        );
        x2::shake128_squeeze_next_block(
            &mut s0,
            &mut b0[3 * STREAM128_BLOCKBYTES..],
            &mut b1[3 * STREAM128_BLOCKBYTES..],
        );
        x2::shake128_squeeze_next_block(
            &mut s1,
            &mut b2[3 * STREAM128_BLOCKBYTES..],
            &mut b3[3 * STREAM128_BLOCKBYTES..],
        );

        let mut ctr = [
            rej_uniform(&mut out[0].coeffs, &b0),
            rej_uniform(&mut out[1].coeffs, &b1),
            rej_uniform(&mut out[2].coeffs, &b2),
            rej_uniform(&mut out[3].coeffs, &b3),
        ];

        let mut n0 = [0u8; STREAM128_BLOCKBYTES];
        let mut n1 = [0u8; STREAM128_BLOCKBYTES];
        let mut n2 = [0u8; STREAM128_BLOCKBYTES];
        let mut n3 = [0u8; STREAM128_BLOCKBYTES];
        while ctr.iter().any(|&c| c < N) {
            x2::shake128_squeeze_next_block(&mut s0, &mut n0, &mut n1);
            x2::shake128_squeeze_next_block(&mut s1, &mut n2, &mut n3);
            let bufs = [&n0, &n1, &n2, &n3];
            for lane in 0..4 {
                if ctr[lane] < N {
                    ctr[lane] += rej_uniform(&mut out[lane].coeffs[ctr[lane]..], bufs[lane]);
                }
            }
        }
    }

    pub(super) fn poly_uniform_eta4(out: &mut [Poly; 4], seed: &[u8; CRHBYTES], nonces: [u16; 4]) {
        let inputs = absorb256(seed, nonces);
        let mut b0 = [0u8; STREAM256_BLOCKBYTES];
        let mut b1 = [0u8; STREAM256_BLOCKBYTES];
        let mut b2 = [0u8; STREAM256_BLOCKBYTES];
        let mut b3 = [0u8; STREAM256_BLOCKBYTES];

        let mut s0 = x2::init();
        let mut s1 = x2::init();
        x2::shake256_absorb_final(&mut s0, &inputs[0], &inputs[1]);
        x2::shake256_absorb_final(&mut s1, &inputs[2], &inputs[3]);
        x2::shake256_squeeze_first_block(&mut s0, &mut b0, &mut b1);
        x2::shake256_squeeze_first_block(&mut s1, &mut b2, &mut b3);

        let mut ctr = [
            rej_eta(&mut out[0].coeffs, &b0),
            rej_eta(&mut out[1].coeffs, &b1),
            rej_eta(&mut out[2].coeffs, &b2),
            rej_eta(&mut out[3].coeffs, &b3),
        ];
        while ctr.iter().any(|&c| c < N) {
            x2::shake256_squeeze_next_block(&mut s0, &mut b0, &mut b1);
            x2::shake256_squeeze_next_block(&mut s1, &mut b2, &mut b3);
            let bufs = [&b0, &b1, &b2, &b3];
            for lane in 0..4 {
                if ctr[lane] < N {
                    ctr[lane] += rej_eta(&mut out[lane].coeffs[ctr[lane]..], bufs[lane]);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::poly::{poly_uniform, poly_uniform_eta};

    fn check_uniform(seed: &[u8; SEEDBYTES], nonces: [u16; 4]) {
        let mut batch = [Poly::zero(); 4];
        if !poly_uniform4(&mut batch, seed, nonces) {
            return;
        }
        for lane in 0..4 {
            let mut want = Poly::zero();
            poly_uniform(&mut want, seed, nonces[lane]);
            assert_eq!(batch[lane], want, "uniform nonce {}", nonces[lane]);
        }
    }

    fn check_eta(seed: &[u8; CRHBYTES], nonces: [u16; 4]) {
        let mut batch = [Poly::zero(); 4];
        if !poly_uniform_eta4(&mut batch, seed, nonces) {
            return;
        }
        for lane in 0..4 {
            let mut want = Poly::zero();
            poly_uniform_eta(&mut want, seed, nonces[lane]);
            assert_eq!(batch[lane], want, "eta nonce {}", nonces[lane]);
        }
    }

    #[test]
    fn uniform_batches_match_scalar() {
        let seed = [0x42u8; SEEDBYTES];
        check_uniform(&seed, [0, 1, 2, 3]);
        check_uniform(&seed, [255, 256, 257, 258]);
        check_uniform(&seed, [0x1200, 0x1201, 0x1202, 0x1203]);
        check_uniform(&[0u8; SEEDBYTES], [7, 8, 9, 10]);
    }

    #[test]
    fn eta_batches_match_scalar() {
        let seed = [0x5au8; CRHBYTES];
        check_eta(&seed, [0, 1, 2, 3]);
        check_eta(&seed, [17, 18, 19, 20]);
        check_eta(&seed, [0x1234, 0x1235, 0x1236, 0x1237]);
        check_eta(&[0xffu8; CRHBYTES], [100, 101, 102, 103]);
    }
}
