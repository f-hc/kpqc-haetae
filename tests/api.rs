//! Public typed-API behavior: round trips, domain separation, and rejection of
//! malformed or modified inputs.

use kpqc_haetae::{mode2, mode3, mode5};

#[test]
fn round_trip_all_modes() {
    let seed = [3u8; 32];
    let rnd = [5u8; 32];

    let (sk2, vk2) = mode2::SigningKey::from_seed(&seed);
    let sig2 = sk2.sign_with_rnd(b"hello", b"ctx", &rnd).unwrap();
    vk2.verify(b"hello", b"ctx", &sig2).unwrap();
    assert!(vk2.verify(b"hello!", b"ctx", &sig2).is_err());
    assert!(vk2.verify(b"hello", b"ctx!", &sig2).is_err());

    let (sk3, vk3) = mode3::SigningKey::from_seed(&seed);
    let sig3 = sk3.sign_with_rnd(b"hello", b"ctx", &rnd).unwrap();
    vk3.verify(b"hello", b"ctx", &sig3).unwrap();

    let (sk5, vk5) = mode5::SigningKey::from_seed(&seed);
    let sig5 = sk5.sign_with_rnd(b"hello", b"ctx", &rnd).unwrap();
    vk5.verify(b"hello", b"ctx", &sig5).unwrap();
}

#[test]
fn context_length_limit() {
    let (sk, vk) = mode2::SigningKey::from_seed(&[1u8; 32]);
    let ctx = [0u8; 256];
    assert_eq!(
        sk.sign_with_rnd(b"m", &ctx, &[2u8; 32]).unwrap_err(),
        kpqc_haetae::api::Error::ContextTooLong
    );
    let sig = sk.sign_with_rnd(b"m", &[0u8; 255], &[2u8; 32]).unwrap();
    assert_eq!(
        vk.verify(b"m", &ctx, &sig).unwrap_err(),
        kpqc_haetae::api::Error::ContextTooLong
    );
}

#[test]
fn tampered_signatures_are_rejected() {
    let (sk, vk) = mode2::SigningKey::from_seed(&[9u8; 32]);
    let sig = sk.sign_with_rnd(b"m", b"", &[8u8; 32]).unwrap();
    let bytes = *sig.as_bytes();

    for i in [0usize, 31, 32, 500, 1055, 1056, 1200, 1473] {
        let mut bad = bytes;
        bad[i] ^= 1;
        assert!(
            vk.verify(b"m", b"", &mode2::Signature::from_bytes(bad))
                .is_err(),
            "byte {i}"
        );
    }
}

#[test]
fn random_signatures_do_not_panic() {
    let (_, vk) = mode3::SigningKey::from_seed(&[4u8; 32]);
    let mut state = 0x1234_5678u32;
    for _ in 0..64 {
        let mut bytes = [0u8; mode3::SIGNATURE_BYTES];
        for b in &mut bytes {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            *b = (state >> 24) as u8;
        }
        let _ = vk.verify(b"message", b"ctx", &mode3::Signature::from_bytes(bytes));
    }
}

#[test]
fn key_and_signature_encodings_are_stable() {
    let (sk, vk) = mode5::SigningKey::from_seed(&[6u8; 32]);
    let sk2 = mode5::SigningKey::from_bytes(*sk.as_bytes());
    assert_eq!(sk2.as_bytes(), sk.as_bytes());
    assert_eq!(sk2.verifying_key().as_bytes(), vk.as_bytes());

    let sig = sk.sign_with_rnd(b"m", b"c", &[7u8; 32]).unwrap();
    let sig2 = mode5::Signature::from_bytes(*sig.as_bytes());
    assert_eq!(sig.as_bytes(), sig2.as_bytes());
    vk.verify(b"m", b"c", &sig2).unwrap();
}
