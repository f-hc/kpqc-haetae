//! Signing benchmarks.
//!
//! `benches/speed.rs` covers key generation, signing, and verification with one
//! fixed input. This file focuses on signing: how the cost behaves across
//! message sizes, and how much the OS randomizer adds to `sign()`.
//!
//! Signing time is dominated by rejection sampling, so the number of attempts
//! varies between runs and message sizes have little effect. Expect a spread of
//! roughly 2x between modes/runs; use the default criterion settings when you
//! need tight confidence intervals.

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use kpqc_haetae::{mode2, mode3, mode5};

/// Message length barely affects HAETAE signing (the message is absorbed once,
/// then the rejection loop runs on fixed-size polynomials), so a small, a
/// medium, and a large input show the shape without a long run.
const MESSAGE_SIZES: [usize; 3] = [64, 1024, 65_536];

macro_rules! bench_sign_mode {
    ($c:expr, $mode:ident, $label:literal) => {{
        let (sk, _vk) = $mode::SigningKey::from_seed(&[7u8; 32]);
        let rnd = [9u8; 32];

        let mut group = $c.benchmark_group(concat!($label, " sign_with_rnd"));
        for len in MESSAGE_SIZES {
            let msg = vec![0x5au8; len];
            group.throughput(Throughput::Bytes(u64::try_from(len).unwrap()));
            group.bench_with_input(BenchmarkId::from_parameter(len), &msg, |b, msg| {
                b.iter(|| sk.sign_with_rnd(msg, b"bench", &rnd).unwrap());
            });
        }
        group.finish();

        // Randomized signing: adds the OS randomizer and its wipe to the cost.
        $c.bench_function(concat!($label, " sign (OS randomizer)"), |b| {
            b.iter(|| sk.sign(b"bench message", b"bench").unwrap());
        });
    }};
}

// `BenchmarkGroup` must outlive the loop that configures and runs each case;
// clippy's drop-tightening suggestion would end it before `finish()`.
#[allow(clippy::significant_drop_tightening)]
fn bench_signing(c: &mut Criterion) {
    bench_sign_mode!(c, mode2, "mode2");
    bench_sign_mode!(c, mode3, "mode3");
    bench_sign_mode!(c, mode5, "mode5");
}

criterion_group!(benches, bench_signing);
criterion_main!(benches);
