//! Key generation, signing, and verification, 1:1 with `src/sign.c`.
//!
//! These are the mode-generic internals. The public typed API lives in
//! [`crate::api`] and the per-mode modules.

use crate::api::Error;
use crate::ct::Secret;
use crate::packing::{
    pack_poly_lsb, pack_sig, pack_sk, pack_vec_highbits, pack_vk, unpack_sig, unpack_sk, unpack_vk,
};
use crate::params::{
    CRHBYTES, LN, N, POLY_HIGHBITS_PACKEDBYTES, POLYC_PACKEDBYTES, Params, SEEDBYTES,
};
use crate::poly::{
    poly_add, poly_challenge, poly_compose, poly_invntt_tomont, poly_lsb, poly_ntt,
    poly_pointwise_montgomery, poly_sub,
};
use crate::polyfix::{
    polyfixfixveck_sub, polyfixfixvecl_sub, polyfixveck_add, polyfixveck_double, polyfixveck_round,
    polyfixvecl_add, polyfixvecl_double, polyfixvecl_round, polyfixveclk_sample_hyperball,
    polyfixveclk_sqnorm2,
};
use crate::polyvec::{
    expand_mat_km, polymatkl_pointwise_montgomery, polymatkm_pointwise_montgomery, polyveck_add,
    polyveck_cadd_dq2alpha, polyveck_caddq, polyveck_cneg, polyveck_csub_dq2alpha,
    polyveck_decompose_vk, polyveck_div2, polyveck_double, polyveck_double_negate,
    polyveck_expand_vec_a, polyveck_freeze, polyveck_freeze2q, polyveck_frommont,
    polyveck_highbits_hint, polyveck_invntt_tomont, polyveck_mul_alpha, polyveck_ntt,
    polyveck_poly_fromcrt, polyveck_poly_pointwise_montgomery, polyveck_reduce2q, polyveck_sqnorm2,
    polyveck_sub, polyvecl_cneg, polyvecl_highbits, polyvecl_lowbits, polyvecl_ntt,
    polyvecl_sqnorm2, polyvecm_ntt, polyvecmk_expand_s, polyvecmk_sk_singular_value,
};
use crate::symmetric::Xof256;
use crate::types::{Poly, Polyfixvec, Polyvec};
use zeroize::Zeroizing;

/// C: `crypto_sign_keypair_internal`.
pub fn keypair_internal<const K: usize, const L: usize, const M: usize>(
    p: &Params,
    seed: &[u8; SEEDBYTES],
    vk: &mut [u8],
    sk: &mut [u8],
) {
    let mut seedbuf = [0u8; 2 * SEEDBYTES + CRHBYTES];
    let mut state = Xof256::absorb_once(seed);
    state.squeeze(&mut seedbuf[..]);

    let mut rhoprime = [0u8; SEEDBYTES];
    rhoprime.copy_from_slice(&seedbuf[..SEEDBYTES]);
    let mut sigma = [0u8; CRHBYTES];
    sigma.copy_from_slice(&seedbuf[SEEDBYTES..SEEDBYTES + CRHBYTES]);
    let mut key = [0u8; SEEDBYTES];
    key.copy_from_slice(&seedbuf[SEEDBYTES + CRHBYTES..]);

    let mat = expand_mat_km::<K, M>(&rhoprime);

    let mut s1;
    let mut s2;
    let b;
    let mut counter = 0u16;

    if p.mode == 5 {
        loop {
            let (u, v) = polyvecmk_expand_s::<M, K>(&sigma, counter);
            s1 = u;
            s2 = v;
            counter = counter.wrapping_add((M + K) as u16);

            if polyvecmk_sk_singular_value::<M, K>(&s1, &s2, p) <= p.sv_bound() {
                break;
            }
        }

        let mut s1hat = s1;
        let mut s2hat = s2;
        polyvecm_ntt(&mut s1hat);
        polyveck_ntt(&mut s2hat);

        let mut t = Polyvec::<K>::zero();
        polymatkm_pointwise_montgomery(&mut t, &mat, &s1hat);
        polyveck_frommont(&mut t);
        let tc = t;
        polyveck_add(&mut t, &tc, &s2hat);
        polyveck_double_negate(&mut t);
        polyveck_caddq(&mut t);
        b = t;
    } else {
        let a = polyveck_expand_vec_a::<K, M>(&rhoprime);

        loop {
            let (u, v) = polyvecmk_expand_s::<M, K>(&sigma, counter);
            s1 = u;
            s2 = v;
            counter = counter.wrapping_add((M + K) as u16);

            let mut s1hat = s1;
            polyvecm_ntt(&mut s1hat);

            let mut t = Polyvec::<K>::zero();
            polymatkm_pointwise_montgomery(&mut t, &mat, &s1hat);
            polyveck_invntt_tomont(&mut t);

            let tc = t;
            polyveck_add(&mut t, &tc, &s2);
            let tc = t;
            polyveck_add(&mut t, &tc, &a);
            polyveck_freeze(&mut t);

            let mut b0 = Polyvec::<K>::zero();
            polyveck_decompose_vk(&mut b0, &mut t);

            let tc = s2;
            polyveck_sub(&mut s2, &tc, &b0);

            if polyvecmk_sk_singular_value::<M, K>(&s1, &s2, p) <= p.sv_bound() {
                b = t;
                break;
            }
        }
    }

    pack_vk(p, vk, &b, &rhoprime);
    pack_sk::<K, L, M>(p, sk, vk, &s1, &s2, &key);
}

/// The two rejection tests of `crypto_sign_signature_internal`: reject if
/// `norm(z) > B'`, or if `norm(2z - y) <= B` and the second bit of `b` is set.
fn reject_candidate<const L: usize, const K: usize>(
    p: &Params,
    z1: &Polyfixvec<L>,
    z2: &Polyfixvec<K>,
    y1: &Polyfixvec<L>,
    y2: &Polyfixvec<K>,
    b: u8,
) -> bool {
    let b1sq_ln2 = p.b1sq.wrapping_mul(LN as u64).wrapping_mul(LN as u64);
    let reject1 = b1sq_ln2.wrapping_sub(polyfixveclk_sqnorm2(z1, z2)) >> 63;

    let mut z1tmp = Polyfixvec::<L>::zero();
    let mut z2tmp = Polyfixvec::<K>::zero();
    polyfixvecl_double(&mut z1tmp, z1);
    polyfixveck_double(&mut z2tmp, z2);
    let tc = z1tmp;
    polyfixfixvecl_sub(&mut z1tmp, &tc, y1);
    let tc = z2tmp;
    polyfixfixveck_sub(&mut z2tmp, &tc, y2);

    let b0sq_ln2 = p.b0sq.wrapping_mul(LN as u64).wrapping_mul(LN as u64);
    let reject2 =
        polyfixveclk_sqnorm2(&z1tmp, &z2tmp).wrapping_sub(b0sq_ln2.wrapping_sub(1)) >> 63;
    let reject2 = reject2 & (((b & 0x2) >> 1) as u64);

    reject1 | reject2 != 0
}

/// Hint construction from the reference `crypto_sign_signature_internal`.
/// Returns `(h, LowBits(z1), HighBits(z1))`.
fn make_hint<const K: usize, const L: usize>(
    p: &Params,
    highbits: &Polyvec<K>,
    ay2q: &Polyvec<K>,
    z1: &Polyfixvec<L>,
    z2: &Polyfixvec<K>,
) -> (Polyvec<K>, Polyvec<L>, Polyvec<L>) {
    let mut z1rnd = Polyvec::<L>::zero();
    let mut z2rnd = Polyvec::<K>::zero();
    polyfixvecl_round(&mut z1rnd, z1);
    polyfixveck_round(&mut z2rnd, z2);

    polyveck_double(&mut z2rnd);
    let mut htmp = *ay2q;
    polyveck_sub(&mut htmp, ay2q, &z2rnd);
    polyveck_freeze2q(&mut htmp);

    let tc = htmp;
    polyveck_highbits_hint(&mut htmp, &tc, p);
    let mut h = Polyvec::<K>::zero();
    polyveck_sub(&mut h, highbits, &htmp);
    polyveck_cadd_dq2alpha(&mut h, p);

    let mut lb_z1 = Polyvec::<L>::zero();
    let mut hb_z1 = Polyvec::<L>::zero();
    polyvecl_lowbits(&mut lb_z1, &z1rnd);
    polyvecl_highbits(&mut hb_z1, &z1rnd);
    (h, lb_z1, hb_z1)
}


// Test-only counter of rejected candidates on the current thread.
#[cfg(test)]
std::thread_local! {
    static REJECTIONS: core::cell::Cell<u64> = const { core::cell::Cell::new(0) };
}

/// The reference stops signing once the accumulated nonce count exceeds
/// `2^16` (`HAETAE_SIGNATURE_NONCE_LIMIT`).
const NONCE_LIMIT: u32 = 1 << 16;

// Test-only switch that rejects every candidate, so the real nonce limit can be
// reached in a test instead of waiting for a run of improbable rejections.
#[cfg(test)]
std::thread_local! {
    static FORCE_REJECT: core::cell::Cell<bool> = const { core::cell::Cell::new(false) };
}

#[cfg(test)]
fn set_force_reject(force: bool) {
    FORCE_REJECT.with(|c| c.set(force));
}

#[cfg(test)]
fn reset_rejection_count() {
    REJECTIONS.with(|c| c.set(0));
}

#[cfg(test)]
fn rejection_count() -> u64 {
    REJECTIONS.with(core::cell::Cell::get)
}

/// C: `crypto_sign_signature_internal`. On nonce exhaustion the signature is
/// cleared and [`Error::NonceExhausted`] is returned.
pub fn sign_internal<const K: usize, const L: usize, const M: usize>(
    p: &Params,
    sig: &mut [u8],
    m: &[u8],
    pre: &[u8],
    rnd: &[u8; SEEDBYTES],
    sk: &[u8],
) -> Result<(), Error> {
    let mut mu = [0u8; CRHBYTES];
    let mut state = Xof256::absorb_thrice(&sk[..p.pk_bytes], pre, m);
    state.squeeze(&mut mu);

    sign_mu_internal::<K, L, M>(p, sig, &mu, rnd, sk)
}

/// Like [`sign_internal`] with `mu = SHAKE256(vk || pre || m)` already computed.
///
/// This is the entry point for `signature::DigestSigner`, where the caller
/// absorbs the message into the `mu` hash instead of passing it as a slice.
///
pub fn sign_mu_internal<const K: usize, const L: usize, const M: usize>(
    p: &Params,
    sig: &mut [u8],
    mu: &[u8; CRHBYTES],
    rnd: &[u8; SEEDBYTES],
    sk: &[u8],
) -> Result<(), Error> {
    let (a1, s1, s2, key) = unpack_sk::<K, L, M>(p, sk);
    let key = Zeroizing::new(key);
    let mut s1 = Secret::new(s1);
    let mut s2 = Secret::new(s2);

    let mut seedbuf = Zeroizing::new([0u8; CRHBYTES]);
    let mut state = Xof256::absorb_thrice(&key[..], rnd, mu);
    state.squeeze(&mut seedbuf[..]);

    polyvecm_ntt(&mut s1);
    polyveck_ntt(&mut s2);

    let mut counter = 0u16;
    let mut nonces = 0u32;

    loop {
        let counter_prev = counter;
        let mut b = 0u8;
        let mut y1 = Secret::new(Polyfixvec::<L>::zero());
        let mut y2 = Secret::new(Polyfixvec::<K>::zero());
        counter =
            polyfixveclk_sample_hyperball::<L, K>(&mut y1, &mut y2, &mut b, &seedbuf, counter, p);
        nonces = nonces.wrapping_add(counter.wrapping_sub(counter_prev) as u32);
        if nonces > NONCE_LIMIT {
            sig.fill(0);
            return Err(Error::NonceExhausted);
        }

        // Round y1 and y2.
        let mut z1rnd = Polyvec::<L>::zero();
        let mut z2rnd = Polyvec::<K>::zero();
        polyfixvecl_round(&mut z1rnd, &y1);
        polyfixveck_round(&mut z2rnd, &y2);

        let z1rnd0 = z1rnd.vec[0];

        // A * round(y) mod q = A1 * round(y1) + 2 * round(y2) mod q
        polyvecl_ntt(&mut z1rnd);
        let mut ay = Polyvec::<K>::zero();
        polymatkl_pointwise_montgomery(&mut ay, &a1, &z1rnd);
        polyveck_invntt_tomont(&mut ay);
        polyveck_double(&mut z2rnd);
        let tc = ay;
        polyveck_add(&mut ay, &tc, &z2rnd);

        // Recover A * round(y) mod 2q.
        let tc = ay;
        polyveck_poly_fromcrt(&mut ay, &tc, &z1rnd0);
        polyveck_freeze2q(&mut ay);
        let ay2q = ay;

        let mut highbits = Polyvec::<K>::zero();
        polyveck_highbits_hint(&mut highbits, &ay2q, p);

        let mut lsb = Poly::ZERO;
        poly_lsb(&mut lsb, &z1rnd0);

        let mut buf = vec![0u8; K * POLY_HIGHBITS_PACKEDBYTES + POLYC_PACKEDBYTES];
        pack_vec_highbits(p, &mut buf, &highbits);
        pack_poly_lsb(&mut buf[K * POLY_HIGHBITS_PACKEDBYTES..], &lsb);

        let mut c = Poly::ZERO;
        poly_challenge(&mut c, &buf, mu, p);

        // cs = c * s = c * (s1 || s2)
        let mut cs1 = Secret::new(Polyvec::<L>::zero());
        cs1.vec[0] = c;
        let mut chat = c;
        poly_ntt(&mut chat);
        for i in 1..L {
            let t = s1.vec[i - 1];
            poly_pointwise_montgomery(&mut cs1.vec[i], &chat, &t);
            poly_invntt_tomont(&mut cs1.vec[i]);
        }
        let mut cs2 = Secret::new(Polyvec::<K>::zero());
        polyveck_poly_pointwise_montgomery(&mut cs2, &s2, &chat);
        polyveck_invntt_tomont(&mut cs2);

        // z = y + (-1)^b cs
        polyvecl_cneg(&mut cs1, b & 1);
        polyveck_cneg(&mut cs2, b & 1);

        let mut z1 = Secret::new(Polyfixvec::<L>::zero());
        polyfixvecl_add(&mut z1, &y1, &cs1);
        let mut z2 = Secret::new(Polyfixvec::<K>::zero());
        polyfixveck_add(&mut z2, &y2, &cs2);

        #[allow(unused_mut)]
        let mut rejected = reject_candidate(p, &z1, &z2, &y1, &y2, b);
        #[cfg(test)]
        {
            rejected |= FORCE_REJECT.with(core::cell::Cell::get);
        }
        if rejected {
            #[cfg(test)]
            REJECTIONS.with(|c| c.set(c.get() + 1));
            continue;
        }

        let (h, lb_z1, hb_z1) = make_hint::<K, L>(p, &highbits, &ay2q, &z1, &z2);

        if pack_sig::<K, L>(p, sig, &c, &lb_z1, &hb_z1, &h).is_ok() {
            return Ok(());
        }
    }
}

/// C: `crypto_sign_verify_internal`.
pub fn verify_internal<const K: usize, const L: usize, const M: usize>(
    p: &Params,
    sig: &[u8],
    m: &[u8],
    pre: &[u8],
    vk: &[u8],
) -> bool {
    if sig.len() != p.sig_bytes || vk.len() != p.pk_bytes {
        return false;
    }

    let mut mu = [0u8; CRHBYTES];
    let mut state = Xof256::absorb_thrice(vk, pre, m);
    state.squeeze(&mut mu);

    verify_mu_internal::<K, L, M>(p, sig, &mu, vk)
}

/// Like [`verify_internal`] with `mu = SHAKE256(vk || pre || m)` already
/// computed, for `signature::DigestVerifier`.
///
pub fn verify_mu_internal<const K: usize, const L: usize, const M: usize>(
    p: &Params,
    sig: &[u8],
    mu: &[u8; CRHBYTES],
    vk: &[u8],
) -> bool {
    if sig.len() != p.sig_bytes || vk.len() != p.pk_bytes {
        return false;
    }

    let (a1, out_of_range) = unpack_vk::<K, L, M>(p, vk);
    if out_of_range {
        return false;
    }

    let mut c = Poly::ZERO;
    let mut lowz = Polyvec::<L>::zero();
    let mut highz = Polyvec::<L>::zero();
    let mut h = Polyvec::<K>::zero();
    if unpack_sig::<K, L>(p, &mut c, &mut lowz, &mut highz, &mut h, sig).is_err() {
        return false;
    }

    let mut z1 = Polyvec::<L>::zero();
    for i in 0..L {
        poly_compose(&mut z1.vec[i], &highz.vec[i], &lowz.vec[i]);
    }

    let sqnorm2 = polyvecl_sqnorm2(&z1);
    let mut wprime = Poly::ZERO;
    poly_sub(&mut wprime, &z1.vec[0], &c);
    let tc = wprime;
    poly_lsb(&mut wprime, &tc);

    polyvecl_ntt(&mut z1);
    let mut highbits = Polyvec::<K>::zero();
    polymatkl_pointwise_montgomery(&mut highbits, &a1, &z1);
    polyveck_invntt_tomont(&mut highbits);

    let tc = highbits;
    polyveck_poly_fromcrt(&mut highbits, &tc, &wprime);
    polyveck_freeze2q(&mut highbits);

    let mut w = Polyvec::<K>::zero();
    polyveck_highbits_hint(&mut w, &highbits, p);
    let tc = w;
    polyveck_add(&mut w, &tc, &h);
    polyveck_csub_dq2alpha(&mut w, p);

    let mut z2 = Polyvec::<K>::zero();
    polyveck_mul_alpha(&mut z2, &w, p);
    let tc = z2;
    polyveck_sub(&mut z2, &tc, &highbits);
    let tc = z2.vec[0];
    poly_add(&mut z2.vec[0], &tc, &wprime);
    polyveck_reduce2q(&mut z2);
    polyveck_div2(&mut z2);

    if sqnorm2.wrapping_add(polyveck_sqnorm2(&z2)) > p.b2sq {
        return false;
    }

    let mut buf = vec![0u8; K * POLY_HIGHBITS_PACKEDBYTES + POLYC_PACKEDBYTES];
    pack_vec_highbits(p, &mut buf, &w);
    pack_poly_lsb(&mut buf[K * POLY_HIGHBITS_PACKEDBYTES..], &wprime);

    let mut cprime = Poly::ZERO;
    poly_challenge(&mut cprime, &buf, mu, p);

    let mut diff = 0i32;
    for i in 0..N {
        diff |= c.coeffs[i] ^ cprime.coeffs[i];
    }
    diff == 0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ct::{reset_wipe_count, wipe_count};
    use crate::mode2::SigningKey;

    /// Every attempt holds six secret guards (`y1`, `y2`, `z1`, `z2`, `c*s1`,
    /// `c*s2`); `s1` and `s2` add two more per signing call.
    const GUARDS_PER_ATTEMPT: u64 = 6;

    #[test]
    fn rejected_candidates_are_wiped() {
        let (key, vk) = SigningKey::from_seed(&[7u8; 32]);

        let mut saw_rejection = false;
        for i in 0..64u8 {
            let mut rnd = [0u8; SEEDBYTES];
            rnd[0] = i;
            reset_rejection_count();
            reset_wipe_count();

            let sig = key.sign_with_rnd(b"wipe test", b"", &rnd).expect("signing");
            vk.verify(b"wipe test", b"", &sig).expect("verify");

            let attempts = rejection_count() + 1;
            assert!(
                wipe_count() >= GUARDS_PER_ATTEMPT * attempts,
                "randomizer {i}: {attempts} attempt(s) but only {} wipe(s)",
                wipe_count()
            );
            if rejection_count() > 0 {
                saw_rejection = true;
                break;
            }
        }
        assert!(saw_rejection, "no candidate was rejected in 64 randomizers");
    }

    /// Runs real attempts until the real `2^16` nonce budget is spent. Every
    /// candidate is forced rejected, which is the only way this branch can be
    /// reached in practice: the loop performs ~9k genuine sampling, NTT, and
    /// hint attempts (each attempt advances the nonce counter by ~7).
    ///
    /// Ignored by default because it only takes a few seconds in a release
    /// build but minutes in a debug build:
    /// `cargo test --release --lib nonce_exhaustion -- --ignored --nocapture`.
    #[test]
    #[ignore = "~9k real signing attempts; run with --release -- --ignored"]
    fn nonce_exhaustion_at_the_real_limit() {
        let (key, _vk) = SigningKey::from_seed(&[5u8; 32]);
        let mut sig = [0xAAu8; crate::mode2::SIGNATURE_BYTES];
        let rnd = [1u8; SEEDBYTES];

        set_force_reject(true);
        reset_rejection_count();
        reset_wipe_count();
        let result = sign_internal::<2, 4, 3>(
            &crate::params::MODE2,
            &mut sig,
            b"message",
            b"",
            &rnd,
            key.as_bytes(),
        );
        set_force_reject(false);

        assert_eq!(result, Err(Error::NonceExhausted));
        assert!(
            sig.iter().all(|&byte| byte == 0),
            "the signature buffer must be cleared on exhaustion"
        );

        let rejected = rejection_count();
        assert!(rejected > 5_000, "only {rejected} attempts were made");

        // Each rejected attempt wipes six guards. The final attempt that trips
        // the limit wipes only `y1`/`y2` (the check runs before the others are
        // created), and `s1`/`s2` are wiped once on return.
        assert_eq!(
            wipe_count(),
            4 + GUARDS_PER_ATTEMPT * rejected,
            "wipe count does not match the {rejected} rejected attempts"
        );
    }
}
