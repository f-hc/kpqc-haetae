//! Byte-exact KAT generation for all three parameter sets.
//!
//! This is a Rust port of the HAETAE-1.2.1 reference `PQCgenKAT_sign` driver,
//! driven the same way as the upstream `kat.sh check`: regenerate the `.req`
//! request file from the fixed entropy input, rebuild the `.rsp` response file
//! from it, and require both to equal the committed reference files exactly.
//!
//! Regeneration follows the C driver: seed the NIST AES-256-CTR DRBG with the
//! 48-byte entropy input, then for each request seed a fresh DRBG and draw the
//! keygen seed, the signing randomizer, the context length, and the context.

use aes::{
    Aes256,
    cipher::{BlockCipherEncrypt, KeyInit},
};
use kpqc_haetae::{mode2, mode3, mode5};
use std::{fs, path::PathBuf};

struct Drbg {
    key: [u8; 32],
    v: [u8; 16],
}

impl Drbg {
    fn new(seed: &[u8; 48]) -> Self {
        let mut d = Self {
            key: [0u8; 32],
            v: [0u8; 16],
        };
        d.update(Some(seed));
        d
    }

    fn increment(&mut self) {
        for j in (0..16).rev() {
            if self.v[j] == 0xff {
                self.v[j] = 0;
            } else {
                self.v[j] += 1;
                break;
            }
        }
    }

    fn encrypt(&self, block: &mut [u8; 16]) {
        let cipher = Aes256::new((&self.key).into());
        cipher.encrypt_block(block.into());
    }

    fn update(&mut self, provided: Option<&[u8; 48]>) {
        let mut temp = [0u8; 48];
        for i in 0..3 {
            self.increment();
            let mut block = self.v;
            self.encrypt(&mut block);
            temp[16 * i..16 * (i + 1)].copy_from_slice(&block);
        }
        if let Some(p) = provided {
            for i in 0..48 {
                temp[i] ^= p[i];
            }
        }
        self.key.copy_from_slice(&temp[..32]);
        self.v.copy_from_slice(&temp[32..]);
    }

    fn fill(&mut self, out: &mut [u8]) {
        let mut i = 0;
        while i < out.len() {
            self.increment();
            let mut block = self.v;
            self.encrypt(&mut block);
            let n = (out.len() - i).min(16);
            out[i..i + n].copy_from_slice(&block[..n]);
            i += n;
        }
        self.update(None);
    }
}

struct Case {
    count: u32,
    seed: [u8; 48],
    mlen: usize,
    msg: Vec<u8>,
}

fn hex(s: &str) -> Vec<u8> {
    assert!(s.len().is_multiple_of(2), "odd hex length");
    (0..s.len() / 2)
        .map(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).expect("hex"))
        .collect()
}

fn hex_upper(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02X}")).collect()
}

/// Read the cases of a `.req` file, as `PQCgenKAT_sign.c` does.
fn parse_req(text: &str) -> Vec<Case> {
    let mut cases: Vec<Case> = Vec::new();
    let mut cur = [0u8; 48];
    for line in text.lines() {
        if let Some(v) = line.strip_prefix("count = ") {
            cases.push(Case {
                count: v.parse().expect("count"),
                seed: [0u8; 48],
                mlen: 0,
                msg: Vec::new(),
            });
        } else if let Some(v) = line.strip_prefix("seed = ") {
            cur.copy_from_slice(&hex(v));
            cases.last_mut().expect("seed before count").seed = cur;
        } else if let Some(v) = line.strip_prefix("mlen = ") {
            cases.last_mut().expect("mlen before count").mlen = v.parse().expect("mlen");
        } else if let Some(v) = line.strip_prefix("msg = ") {
            cases.last_mut().expect("msg before count").msg = hex(v);
        }
    }
    cases
}

/// The `.req` file the C driver writes: 100 cases from the fixed entropy input.
fn generate_req() -> String {
    let mut entropy = [0u8; 48];
    for (i, b) in entropy.iter_mut().enumerate() {
        *b = i as u8;
    }
    let mut drbg = Drbg::new(&entropy);
    let mut out = String::new();
    for i in 0..100usize {
        out.push_str(&format!("count = {i}\n"));
        let mut seed = [0u8; 48];
        drbg.fill(&mut seed);
        out.push_str(&format!("seed = {}\n", hex_upper(&seed)));

        let mlen = 33 * (i + 1);
        let mut msg = vec![0u8; mlen];
        drbg.fill(&mut msg);
        out.push_str(&format!("mlen = {mlen}\n"));
        out.push_str(&format!("msg = {}\n", hex_upper(&msg)));
        out.push_str("pk =\nsk =\nsiglen =\nsig =\n\n");
    }
    out
}

fn assert_matches(path: &PathBuf, generated: &str, label: &str) {
    let expected = fs::read_to_string(path).expect("read committed KAT file");
    if generated == expected {
        return;
    }

    let actual: Vec<&str> = generated.lines().collect();
    let exp: Vec<&str> = expected.lines().collect();
    let at = actual
        .iter()
        .zip(&exp)
        .position(|(a, b)| a != b)
        .unwrap_or(actual.len().min(exp.len()));
    let brief = |line: Option<&&str>| -> String {
        line.map(|s| s.chars().take(80).collect())
            .unwrap_or_default()
    };
    panic!(
        "{label} mismatch at line {}: committed {:?}, generated {:?}",
        at + 1,
        brief(exp.get(at)),
        brief(actual.get(at)),
    );
}

fn kat_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name)
}

fn check_mode<const PK: usize, const SK: usize, const SIG: usize>(
    alg: &str,
    keypair: impl Fn(&[u8; 32]) -> ([u8; SK], [u8; PK]),
    sign: impl Fn(&[u8; SK], &[u8], &[u8], &[u8; 32]) -> [u8; SIG],
    verify: impl Fn(&[u8; PK], &[u8], &[u8], &[u8; SIG]) -> bool,
) {
    let req = generate_req();
    assert_matches(
        &kat_path(&format!("PQCsignKAT_{alg}.req")),
        &req,
        &format!("{alg}.req"),
    );

    let cases = parse_req(&req);
    assert_eq!(cases.len(), 100, "{alg}: expected 100 KAT cases");

    let mut rsp = format!("# {alg}\n\n");
    for case in &cases {
        assert_eq!(case.msg.len(), case.mlen, "{alg}: malformed request");

        let mut drbg = Drbg::new(&case.seed);
        let mut keygen_seed = [0u8; 32];
        drbg.fill(&mut keygen_seed);
        let (sk, pk) = keypair(&keygen_seed);

        let mut rnd = [0u8; 32];
        drbg.fill(&mut rnd);
        let mut ctxlen = [0u8; 1];
        drbg.fill(&mut ctxlen);
        let mut ctx = vec![0u8; ctxlen[0] as usize];
        drbg.fill(&mut ctx);

        let sig = sign(&sk, &case.msg, &ctx, &rnd);
        assert!(
            verify(&pk, &case.msg, &ctx, &sig),
            "{alg}: case {} does not verify",
            case.count
        );

        rsp.push_str(&format!("count = {}\n", case.count));
        rsp.push_str(&format!("seed = {}\n", hex_upper(&case.seed)));
        rsp.push_str(&format!("mlen = {}\n", case.mlen));
        rsp.push_str(&format!("msg = {}\n", hex_upper(&case.msg)));
        rsp.push_str(&format!("pk = {}\n", hex_upper(&pk)));
        rsp.push_str(&format!("sk = {}\n", hex_upper(&sk)));
        rsp.push_str(&format!("siglen = {SIG}\n"));
        rsp.push_str(&format!("sig = {}\n\n", hex_upper(&sig)));
    }
    assert_matches(
        &kat_path(&format!("PQCsignKAT_{alg}.rsp")),
        &rsp,
        &format!("{alg}.rsp"),
    );
}

/// The `scalar` variant is only meaningful if the SIMD dispatch is actually off.
#[cfg(feature = "force-scalar")]
#[test]
fn force_scalar_disables_simd() {
    assert!(!kpqc_haetae::simd_available());
}

#[test]
fn kat_mode2() {
    check_mode::<992, 1408, 1474>(
        "haetae_mode2",
        |seed| {
            let (sk, vk) = mode2::SigningKey::from_seed(seed);
            (*sk.as_bytes(), *vk.as_bytes())
        },
        |sk, msg, ctx, rnd| {
            *mode2::SigningKey::from_bytes(*sk)
                .sign_with_rnd(msg, ctx, rnd)
                .expect("mode2 sign")
                .as_bytes()
        },
        |pk, msg, ctx, sig| {
            mode2::VerifyingKey::from_bytes(*pk)
                .verify(msg, ctx, &mode2::Signature::from_bytes(*sig))
                .is_ok()
        },
    );
}

#[test]
fn kat_mode3() {
    check_mode::<1472, 2112, 2349>(
        "haetae_mode3",
        |seed| {
            let (sk, vk) = mode3::SigningKey::from_seed(seed);
            (*sk.as_bytes(), *vk.as_bytes())
        },
        |sk, msg, ctx, rnd| {
            *mode3::SigningKey::from_bytes(*sk)
                .sign_with_rnd(msg, ctx, rnd)
                .expect("mode3 sign")
                .as_bytes()
        },
        |pk, msg, ctx, sig| {
            mode3::VerifyingKey::from_bytes(*pk)
                .verify(msg, ctx, &mode3::Signature::from_bytes(*sig))
                .is_ok()
        },
    );
}

#[test]
fn kat_mode5() {
    check_mode::<2080, 2752, 2948>(
        "haetae_mode5",
        |seed| {
            let (sk, vk) = mode5::SigningKey::from_seed(seed);
            (*sk.as_bytes(), *vk.as_bytes())
        },
        |sk, msg, ctx, rnd| {
            *mode5::SigningKey::from_bytes(*sk)
                .sign_with_rnd(msg, ctx, rnd)
                .expect("mode5 sign")
                .as_bytes()
        },
        |pk, msg, ctx, sig| {
            mode5::VerifyingKey::from_bytes(*pk)
                .verify(msg, ctx, &mode5::Signature::from_bytes(*sig))
                .is_ok()
        },
    );
}
