//! Wipe tests.
//!
//! The signing path wraps its per-attempt intermediates (`s1`, `s2`, `y`, `z`,
//! `c * s`) in drop guards that call [`Zeroize`], so rejected candidates are
//! wiped too. These tests check the clearing primitives those guards rely on.
//!
//! Whether the guard's `Drop` runs is tested inside the crate against a probe
//! type with observable state; checking a dropped polynomial from here would
//! mean reading freed memory, which is undefined behavior.

use kpqc_haetae::types::{Fp96_76, Poly, Polyfix, Polyfixvec, Polyvec};
use zeroize::Zeroize;

fn filled_poly() -> Poly {
    let mut p = Poly::ZERO;
    for (i, c) in p.coeffs.iter_mut().enumerate() {
        *c = i32::try_from(i).unwrap() - 128;
    }
    p
}

#[test]
fn poly_zeroize_clears_every_coefficient() {
    let mut p = filled_poly();
    p.zeroize();
    assert!(p.coeffs.iter().all(|&c| c == 0));
}

#[test]
fn polyfix_zeroize_clears_every_coefficient() {
    let mut p = Polyfix::ZERO;
    p.coeffs.fill(i32::MIN);
    p.zeroize();
    assert!(p.coeffs.iter().all(|&c| c == 0));
}

#[test]
fn polyvec_zeroize_clears_every_component() {
    let mut v = Polyvec::<3>::zero();
    for p in &mut v.vec {
        *p = filled_poly();
    }
    v.zeroize();
    assert!(v.vec.iter().all(|p| p.coeffs.iter().all(|&c| c == 0)));
}

#[test]
fn polyfixvec_zeroize_clears_every_component() {
    let mut v = Polyfixvec::<2>::zero();
    for p in &mut v.vec {
        p.coeffs.fill(-1);
    }
    v.zeroize();
    assert!(v.vec.iter().all(|p| p.coeffs.iter().all(|&c| c == 0)));
}

#[test]
fn fp96_76_zeroize_clears_both_limbs() {
    let mut x = Fp96_76::new(u64::MAX, 0x0000_ffff_ffff_ffff);
    x.zeroize();
    assert_eq!(x.limb48, [0, 0]);
}
