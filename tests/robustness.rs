//! Robustness tests: malformed encodings must be rejected without panics.

use kpqc_haetae::{mode2, mode3, mode5};

struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed | 1)
    }

    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn fill(&mut self, out: &mut [u8]) {
        for chunk in out.chunks_mut(8) {
            let v = self.next().to_le_bytes();
            chunk.copy_from_slice(&v[..chunk.len()]);
        }
    }
}

macro_rules! robustness_tests {
    ($mod_name:ident, $mode:ident, $seed:expr) => {
        mod $mod_name {
            use super::*;

            #[test]
            fn random_signatures_and_keys_do_not_panic() {
                let (_, vk) = $mode::SigningKey::from_seed(&[0x31u8; 32]);
                let mut rng = Rng::new($seed);

                for _ in 0..64 {
                    let mut sig = [0u8; $mode::SIGNATURE_BYTES];
                    rng.fill(&mut sig);
                    let _ = vk.verify(b"message", b"context", &$mode::Signature::from_bytes(sig));
                }

                let zeros = [0u8; $mode::SIGNATURE_BYTES];
                assert!(
                    $mode::Signature::from_bytes(zeros)
                        .as_bytes()
                        .iter()
                        .all(|&b| b == 0)
                );
                let _ = vk.verify(b"message", b"context", &$mode::Signature::from_bytes(zeros));
                let _ = vk.verify(
                    b"message",
                    b"context",
                    &$mode::Signature::from_bytes([0xffu8; $mode::SIGNATURE_BYTES]),
                );

                let mut sk_bytes = [0u8; $mode::SECRET_KEY_BYTES];
                rng.fill(&mut sk_bytes);
                let sk = $mode::SigningKey::from_bytes(sk_bytes);
                let derived = sk.verifying_key();
                let _ =
                    derived.verify(b"message", b"context", &$mode::Signature::from_bytes(zeros));
            }

            #[test]
            fn mutated_signatures_and_keys_are_rejected() {
                let (sk, vk) = $mode::SigningKey::from_seed(&[0x42u8; 32]);
                let sig = sk
                    .sign_with_rnd(b"message", b"context", &[0x24u8; 32])
                    .unwrap();
                vk.verify(b"message", b"context", &sig).unwrap();

                let mut rng = Rng::new($seed ^ 0x9e37_79b9);
                let mut rejected = 0usize;
                for _ in 0..64 {
                    let mut bytes = *sig.as_bytes();
                    let idx = usize::try_from(rng.next() % bytes.len() as u64)
                        .expect("index is below the length");
                    bytes[idx] ^= 1u8 << (rng.next() % 8);
                    let tampered = $mode::Signature::from_bytes(bytes);
                    if vk.verify(b"message", b"context", &tampered).is_err() {
                        rejected += 1;
                    }
                }
                assert_eq!(rejected, 64);

                let mut key = *vk.as_bytes();
                key[0] ^= 0x80;
                let corrupted = $mode::VerifyingKey::from_bytes(key);
                assert!(corrupted.verify(b"message", b"context", &sig).is_err());

                assert!(vk.verify(b"other", b"context", &sig).is_err());
                assert!(vk.verify(b"message", b"other", &sig).is_err());
            }
        }
    };
}

robustness_tests!(mode2_robustness, mode2, 0x1234_5678);
robustness_tests!(mode3_robustness, mode3, 0x0bad_c0de);
robustness_tests!(mode5_robustness, mode5, 0xfeed_face);
