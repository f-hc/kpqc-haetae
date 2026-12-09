//! Constant-time helpers and secret buffers.
//!
//! The reference C code passes secret masks through a volatile zero barrier so
//! that compilers cannot turn them back into branches. In Rust the equivalent
//! is `core::hint::black_box`, which the optimizer must treat as opaque.

use core::ops::{Deref, DerefMut};
use zeroize::Zeroize;

/// A value that is zeroized when dropped.
///
/// Signing intermediates are wrapped in this so that every exit path — a
/// successful signature, a rejected candidate, nonce exhaustion, or an early
/// return — wipes the buffer, rather than relying on a cleanup call at each
/// site. Deref/DerefMut keep the wrapped value usable in place.
pub struct Secret<T: Zeroize>(T);

impl<T: Zeroize> Secret<T> {
    /// Wrap `value`; it is zeroized when the wrapper is dropped.
    #[inline]
    #[must_use]
    pub const fn new(value: T) -> Self {
        Self(value)
    }
}

impl<T: Zeroize> Deref for Secret<T> {
    type Target = T;

    #[inline]
    fn deref(&self) -> &T {
        &self.0
    }
}

impl<T: Zeroize> DerefMut for Secret<T> {
    #[inline]
    fn deref_mut(&mut self) -> &mut T {
        &mut self.0
    }
}

impl<T: Zeroize> Drop for Secret<T> {
    fn drop(&mut self) {
        self.0.zeroize();
        #[cfg(test)]
        WIPES.with(|c| c.set(c.get() + 1));
    }
}

// Test-only counter of `Secret` drops on the current thread, used to prove
// that rejected signing candidates are wiped.
#[cfg(test)]
std::thread_local! {
    static WIPES: core::cell::Cell<u64> = const { core::cell::Cell::new(0) };
}

#[cfg(test)]
pub fn reset_wipe_count() {
    WIPES.with(|c| c.set(0));
}

#[cfg(test)]
pub fn wipe_count() -> u64 {
    WIPES.with(core::cell::Cell::get)
}

/// C: `ct_value_barrier_i32`.
#[inline]
pub const fn barrier_i32(x: i32) -> i32 {
    core::hint::black_box(x)
}

/// C: `ct_value_barrier_u64`.
#[inline]
pub const fn barrier_u64(x: u64) -> u64 {
    core::hint::black_box(x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::cell::Cell;

    struct Probe<'a>(&'a Cell<u32>);

    impl Zeroize for Probe<'_> {
        fn zeroize(&mut self) {
            self.0.set(self.0.get() + 1);
        }
    }

    #[test]
    fn secret_zeroizes_on_drop() {
        let hits = Cell::new(0);
        {
            let mut secret = Secret::new(Probe(&hits));
            // DerefMut must reach the wrapped value without consuming it.
            secret.zeroize();
            assert_eq!(hits.get(), 1);
        }
        assert_eq!(hits.get(), 2);
    }

    #[test]
    fn secret_drop_is_reached_through_real_types() {
        // `Poly` implements Zeroize; wrapping it must still compile and drop.
        let mut secret = Secret::new(crate::types::Poly::ZERO);
        secret.coeffs.fill(1);
        drop(secret);
    }
}
