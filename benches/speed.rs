//! Wall-clock benchmarks for key generation, signing, and verification.

use criterion::{Criterion, criterion_group, criterion_main};
use kpqc_haetae::{mode2, mode3, mode5};

fn bench_mode2(c: &mut Criterion) {
    let seed = [7u8; 32];
    let rnd = [9u8; 32];
    let msg = [0x55u8; 32];
    let ctx = b"bench";
    let (sk, vk) = mode2::SigningKey::from_seed(&seed);
    let sig = sk.sign_with_rnd(&msg, ctx, &rnd).unwrap();

    c.bench_function("mode2 keygen", |b| {
        b.iter(|| mode2::SigningKey::from_seed(&seed));
    });
    c.bench_function("mode2 sign", |b| {
        b.iter(|| sk.sign_with_rnd(&msg, ctx, &rnd).unwrap());
    });
    c.bench_function("mode2 verify", |b| {
        b.iter(|| vk.verify(&msg, ctx, &sig).unwrap());
    });
}

fn bench_mode3(c: &mut Criterion) {
    let seed = [7u8; 32];
    let rnd = [9u8; 32];
    let msg = [0x55u8; 32];
    let ctx = b"bench";
    let (sk, vk) = mode3::SigningKey::from_seed(&seed);
    let sig = sk.sign_with_rnd(&msg, ctx, &rnd).unwrap();

    c.bench_function("mode3 keygen", |b| {
        b.iter(|| mode3::SigningKey::from_seed(&seed));
    });
    c.bench_function("mode3 sign", |b| {
        b.iter(|| sk.sign_with_rnd(&msg, ctx, &rnd).unwrap());
    });
    c.bench_function("mode3 verify", |b| {
        b.iter(|| vk.verify(&msg, ctx, &sig).unwrap());
    });
}

fn bench_mode5(c: &mut Criterion) {
    let seed = [7u8; 32];
    let rnd = [9u8; 32];
    let msg = [0x55u8; 32];
    let ctx = b"bench";
    let (sk, vk) = mode5::SigningKey::from_seed(&seed);
    let sig = sk.sign_with_rnd(&msg, ctx, &rnd).unwrap();

    c.bench_function("mode5 keygen", |b| {
        b.iter(|| mode5::SigningKey::from_seed(&seed));
    });
    c.bench_function("mode5 sign", |b| {
        b.iter(|| sk.sign_with_rnd(&msg, ctx, &rnd).unwrap());
    });
    c.bench_function("mode5 verify", |b| {
        b.iter(|| vk.verify(&msg, ctx, &sig).unwrap());
    });
}

criterion_group!(benches, bench_mode2, bench_mode3, bench_mode5);
criterion_main!(benches);
