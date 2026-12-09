//! Typed public API shared by the three parameter sets.
//!
//! Each mode module (`mode2`, `mode3`, `mode5`) exposes its own concrete
//! `SigningKey`, `VerifyingKey`, and `Signature` types with fixed byte sizes.
//! The algorithms themselves are the shared, mode-generic implementation in
//! `crate::sign`.

use crate::params::{MODE2, MODE3, MODE5, Params, SEEDBYTES};
use crate::sign::{keypair_internal, sign_internal, verify_internal};

/// Errors returned by the typed API.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    /// The signature does not verify.
    InvalidSignature,
    /// The context string is longer than 255 bytes.
    ContextTooLong,
    /// The 16-bit nonce counter was exhausted (the signature is cleared).
    NonceExhausted,
    /// The operating system random number generator failed.
    Randomness,
}

impl core::fmt::Display for Error {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::InvalidSignature => "invalid signature",
            Self::ContextTooLong => "context string too long",
            Self::NonceExhausted => "nonce counter exhausted",
            Self::Randomness => "randomness source failed",
        })
    }
}

impl std::error::Error for Error {}

pub(crate) mod sealed {
    pub trait Sealed {}
}

/// A HAETAE parameter set. This trait is sealed.
pub trait Mode: sealed::Sealed {
    /// Number of rows of the matrix `A`.
    const K: usize;
    /// Number of columns of the matrix `A`.
    const L: usize;
    /// Number of secret polynomials `s1` (equal to `L - 1`).
    const M: usize;
    /// Public-key length in bytes.
    const PUBLIC_KEY_BYTES: usize;
    /// Secret-key length in bytes.
    const SECRET_KEY_BYTES: usize;
    /// Signature length in bytes.
    const SIGNATURE_BYTES: usize;

    /// The parameter table for this mode.
    fn params() -> &'static Params;
}

/// Marker for HAETAE mode 2.
#[derive(Clone, Copy, Debug)]
pub struct Mode2;
/// Marker for HAETAE mode 3.
#[derive(Clone, Copy, Debug)]
pub struct Mode3;
/// Marker for HAETAE mode 5.
#[derive(Clone, Copy, Debug)]
pub struct Mode5;

macro_rules! impl_marker {
    ($ty:ty, $params:ident, $k:expr, $l:expr, $m:expr, $pk:expr, $sk:expr, $sig:expr) => {
        impl sealed::Sealed for $ty {}
        impl Mode for $ty {
            const K: usize = $k;
            const L: usize = $l;
            const M: usize = $m;
            const PUBLIC_KEY_BYTES: usize = $pk;
            const SECRET_KEY_BYTES: usize = $sk;
            const SIGNATURE_BYTES: usize = $sig;

            fn params() -> &'static Params {
                &$params
            }
        }
    };
}

impl_marker!(Mode2, MODE2, 2, 4, 3, 992, 1408, 1474);
impl_marker!(Mode3, MODE3, 3, 6, 5, 1472, 2112, 2349);
impl_marker!(Mode5, MODE5, 4, 7, 6, 2080, 2752, 2948);

/// Build `pre = ctxlen || ctx`.
pub(crate) fn prefix(ctx: &[u8]) -> Result<Vec<u8>, Error> {
    if ctx.len() > 255 {
        return Err(Error::ContextTooLong);
    }
    let mut pre = Vec::with_capacity(1 + ctx.len());
    pre.push(ctx.len() as u8);
    pre.extend_from_slice(ctx);
    Ok(pre)
}

/// Generate a key pair from a 32-byte seed.
pub(crate) fn keypair_from_seed<const K: usize, const L: usize, const M: usize>(
    p: &Params,
    seed: &[u8; SEEDBYTES],
    vk: &mut [u8],
    sk: &mut [u8],
) {
    keypair_internal::<K, L, M>(p, seed, vk, sk);
}

/// Sign with an explicit 32-byte randomizer.
pub(crate) fn sign_with_rnd<const K: usize, const L: usize, const M: usize>(
    p: &Params,
    sig: &mut [u8],
    message: &[u8],
    pre: &[u8],
    rnd: &[u8; SEEDBYTES],
    sk: &[u8],
) -> Result<(), Error> {
    sign_internal::<K, L, M>(p, sig, message, pre, rnd, sk)
}

/// Verify a signature.
pub(crate) fn verify<const K: usize, const L: usize, const M: usize>(
    p: &Params,
    sig: &[u8],
    message: &[u8],
    pre: &[u8],
    vk: &[u8],
) -> bool {
    verify_internal::<K, L, M>(p, sig, message, pre, vk)
}

/// Fill a seed from the operating-system random number generator.
pub(crate) fn random_seed() -> Result<[u8; SEEDBYTES], Error> {
    let mut seed = [0u8; SEEDBYTES];
    getrandom::fill(&mut seed).map_err(|_| Error::Randomness)?;
    Ok(seed)
}

/// Defines one public mode module.
#[macro_export]
#[doc(hidden)]
macro_rules! define_mode {
    ($marker:ty, $k:expr, $l:expr, $m:expr, $pk:expr, $sk:expr, $sig:expr) => {
        use $crate::api::{
            Error, Mode, keypair_from_seed, prefix, random_seed, sign_with_rnd, verify,
        };
        use $crate::params::SEEDBYTES;

        /// Public-key length in bytes.
        pub const PUBLIC_KEY_BYTES: usize = $pk;
        /// Secret-key length in bytes.
        pub const SECRET_KEY_BYTES: usize = $sk;
        /// Signature length in bytes.
        pub const SIGNATURE_BYTES: usize = $sig;

        /// A HAETAE public key.
        #[derive(Clone, Copy, PartialEq, Eq)]
        pub struct VerifyingKey([u8; $pk]);

        /// A HAETAE secret key.
        pub struct SigningKey([u8; $sk]);

        /// A HAETAE signature.
        #[derive(Clone, Copy, PartialEq, Eq)]
        pub struct Signature([u8; $sig]);

        impl VerifyingKey {
            /// Parse a public key from its byte encoding.
            pub const fn from_bytes(bytes: [u8; $pk]) -> Self {
                Self(bytes)
            }

            /// The byte encoding of this public key.
            pub const fn as_bytes(&self) -> &[u8; $pk] {
                &self.0
            }

            /// Verify a signature over `message` with context string `ctx`.
            ///
            /// # Errors
            /// Returns [`Error::ContextTooLong`] if `ctx` exceeds 255 bytes, or
            /// [`Error::InvalidSignature`] if the signature does not verify.
            pub fn verify(
                &self,
                message: &[u8],
                ctx: &[u8],
                signature: &Signature,
            ) -> Result<(), Error> {
                let pre = prefix(ctx)?;
                if verify::<$k, $l, $m>(
                    <$marker as Mode>::params(),
                    &signature.0,
                    message,
                    &pre,
                    &self.0,
                ) {
                    Ok(())
                } else {
                    Err(Error::InvalidSignature)
                }
            }
        }

        impl SigningKey {
            /// Generate a key pair from the operating-system RNG.
            ///
            /// # Errors
            /// Returns [`Error::Randomness`] if the OS random number generator fails.
            pub fn generate() -> Result<(Self, VerifyingKey), Error> {
                let seed = random_seed()?;
                Ok(Self::from_seed(&seed))
            }

            /// Generate a key pair from a 32-byte seed.
            pub fn from_seed(seed: &[u8; SEEDBYTES]) -> (Self, VerifyingKey) {
                let mut vk = [0u8; $pk];
                let mut sk = [0u8; $sk];
                keypair_from_seed::<$k, $l, $m>(
                    <$marker as Mode>::params(),
                    seed,
                    &mut vk,
                    &mut sk,
                );
                (Self(sk), VerifyingKey(vk))
            }

            /// Parse a secret key from its byte encoding. The bytes are not
            /// validated, matching the reference implementation.
            pub const fn from_bytes(bytes: [u8; $sk]) -> Self {
                Self(bytes)
            }

            /// The byte encoding of this secret key.
            pub const fn as_bytes(&self) -> &[u8; $sk] {
                &self.0
            }

            /// Derive the matching public key.
            pub fn verifying_key(&self) -> VerifyingKey {
                let mut vk = [0u8; $pk];
                vk.copy_from_slice(&self.0[..$pk]);
                VerifyingKey(vk)
            }

            /// Sign `message` with context string `ctx`.
            ///
            /// # Errors
            /// Returns [`Error::Randomness`] if the OS random number generator fails,
            /// [`Error::ContextTooLong`] if `ctx` exceeds 255 bytes, or
            /// [`Error::NonceExhausted`] if the nonce counter is exhausted.
            pub fn sign(&self, message: &[u8], ctx: &[u8]) -> Result<Signature, Error> {
                // The guard wipes the randomizer on success and on every error
                // path, so no call site has to remember to zeroize it.
                let rnd = $crate::ct::Secret::new(random_seed()?);
                self.sign_with_rnd(message, ctx, &rnd)
            }

            /// Sign with an explicit 32-byte randomizer.
            ///
            /// # Errors
            /// Returns [`Error::ContextTooLong`] if `ctx` exceeds 255 bytes, or
            /// [`Error::NonceExhausted`] if the nonce counter is exhausted.
            pub fn sign_with_rnd(
                &self,
                message: &[u8],
                ctx: &[u8],
                rnd: &[u8; SEEDBYTES],
            ) -> Result<Signature, Error> {
                let pre = prefix(ctx)?;
                let mut sig = [0u8; $sig];
                sign_with_rnd::<$k, $l, $m>(
                    <$marker as Mode>::params(),
                    &mut sig,
                    message,
                    &pre,
                    rnd,
                    &self.0,
                )?;
                Ok(Signature(sig))
            }
        }

        impl Drop for SigningKey {
            fn drop(&mut self) {
                use zeroize::Zeroize;
                self.0.zeroize();
            }
        }

        impl core::fmt::Debug for SigningKey {
            fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
                f.write_str("SigningKey([REDACTED])")
            }
        }

        impl core::fmt::Debug for VerifyingKey {
            fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
                f.debug_tuple("VerifyingKey").field(&self.0).finish()
            }
        }

        impl core::fmt::Debug for Signature {
            fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
                f.debug_tuple("Signature").field(&self.0).finish()
            }
        }

        impl Signature {
            /// Parse a signature from its byte encoding.
            pub const fn from_bytes(bytes: [u8; $sig]) -> Self {
                Self(bytes)
            }

            /// The byte encoding of this signature.
            pub const fn as_bytes(&self) -> &[u8; $sig] {
                &self.0
            }
        }
    };
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ct::{reset_wipe_count, wipe_count};

    #[test]
    fn error_path_wipes_the_randomizer() {
        let (key, _vk) = crate::mode2::SigningKey::from_seed(&[3u8; 32]);
        let long_ctx = [0u8; 256];

        reset_wipe_count();
        let err = key.sign(b"message", &long_ctx).unwrap_err();
        assert_eq!(err, Error::ContextTooLong);
        // `sign()` creates exactly one secret (the randomizer) before the
        // context check rejects the call, so a single wipe proves the error
        // path cleared it.
        assert_eq!(wipe_count(), 1, "randomizer not wiped on the error path");
    }

    #[test]
    fn successful_sign_wipes_randomizer_and_attempt_buffers() {
        let (key, vk) = crate::mode2::SigningKey::from_seed(&[4u8; 32]);

        reset_wipe_count();
        let sig = key.sign(b"message", b"ctx").expect("signing");
        vk.verify(b"message", b"ctx", &sig).expect("verify");
        // 1 randomizer + 2 key vectors + 6 buffers for at least one attempt.
        assert!(wipe_count() >= 9, "only {} wipes", wipe_count());
    }
}
