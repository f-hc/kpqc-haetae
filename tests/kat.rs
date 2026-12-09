//! Byte-exact KAT replay for all three parameter sets.
//!
//! The `.rsp` files are produced by the HAETAE-1.2.1 reference `PQCgenKAT_sign`
//! driver with the NIST AES-256-CTR DRBG. This test reproduces the driver:
//! initialize the DRBG with the per-case 48-byte seed, draw the keygen seed,
//! the signature randomizer, the context length and the context, then compare
//! public key, secret key, and signature bytes.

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
    seed: [u8; 48],
    msg: Vec<u8>,
    pk: Vec<u8>,
    sk: Vec<u8>,
    sig: Vec<u8>,
}

impl Default for Case {
    fn default() -> Self {
        Self {
            seed: [0u8; 48],
            msg: Vec::new(),
            pk: Vec::new(),
            sk: Vec::new(),
            sig: Vec::new(),
        }
    }
}

fn hex(s: &str) -> Vec<u8> {
    assert!(s.len().is_multiple_of(2), "odd hex length");
    (0..s.len() / 2)
        .map(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).expect("hex"))
        .collect()
}

fn parse(path: &PathBuf) -> Vec<Case> {
    let text = fs::read_to_string(path).expect("read KAT file");
    let mut cases = Vec::new();
    let mut cur = Case::default();
    let mut have = false;
    for line in text.lines() {
        if let Some(v) = line.strip_prefix("seed = ") {
            cur.seed.copy_from_slice(&hex(v));
            have = true;
        } else if let Some(v) = line.strip_prefix("msg = ") {
            cur.msg = hex(v);
        } else if let Some(v) = line.strip_prefix("pk = ") {
            cur.pk = hex(v);
        } else if let Some(v) = line.strip_prefix("sk = ") {
            cur.sk = hex(v);
        } else if let Some(v) = line.strip_prefix("sig = ") {
            cur.sig = hex(v);
        } else if line.starts_with("count = ") && have && !cur.msg.is_empty() {
            cases.push(std::mem::take(&mut cur));
            have = true;
        } else if line.starts_with("count = ") {
            have = true;
        }
    }
    if have && !cur.msg.is_empty() {
        cases.push(cur);
    }
    cases
}

fn run_mode2(cases: &[Case]) {
    for c in cases {
        let mut drbg = Drbg::new(&c.seed);
        let mut keygen_seed = [0u8; 32];
        drbg.fill(&mut keygen_seed);
        let (sk, vk) = mode2::SigningKey::from_seed(&keygen_seed);
        assert_eq!(vk.as_bytes(), &c.pk[..], "mode2 pk mismatch");
        assert_eq!(sk.as_bytes(), &c.sk[..], "mode2 sk mismatch");

        let mut rnd = [0u8; 32];
        drbg.fill(&mut rnd);
        let mut ctxlen = [0u8; 1];
        drbg.fill(&mut ctxlen);
        let mut ctx = vec![0u8; ctxlen[0] as usize];
        drbg.fill(&mut ctx);

        let sig = sk.sign_with_rnd(&c.msg, &ctx, &rnd).expect("mode2 sign");
        assert_eq!(sig.as_bytes(), &c.sig[..], "mode2 sig mismatch");
        vk.verify(&c.msg, &ctx, &sig).expect("mode2 verify");
    }
}

fn run_mode3(cases: &[Case]) {
    for c in cases {
        let mut drbg = Drbg::new(&c.seed);
        let mut keygen_seed = [0u8; 32];
        drbg.fill(&mut keygen_seed);
        let (sk, vk) = mode3::SigningKey::from_seed(&keygen_seed);
        assert_eq!(vk.as_bytes(), &c.pk[..], "mode3 pk mismatch");
        assert_eq!(sk.as_bytes(), &c.sk[..], "mode3 sk mismatch");

        let mut rnd = [0u8; 32];
        drbg.fill(&mut rnd);
        let mut ctxlen = [0u8; 1];
        drbg.fill(&mut ctxlen);
        let mut ctx = vec![0u8; ctxlen[0] as usize];
        drbg.fill(&mut ctx);

        let sig = sk.sign_with_rnd(&c.msg, &ctx, &rnd).expect("mode3 sign");
        assert_eq!(sig.as_bytes(), &c.sig[..], "mode3 sig mismatch");
        vk.verify(&c.msg, &ctx, &sig).expect("mode3 verify");
    }
}

fn run_mode5(cases: &[Case]) {
    for c in cases {
        let mut drbg = Drbg::new(&c.seed);
        let mut keygen_seed = [0u8; 32];
        drbg.fill(&mut keygen_seed);
        let (sk, vk) = mode5::SigningKey::from_seed(&keygen_seed);
        assert_eq!(vk.as_bytes(), &c.pk[..], "mode5 pk mismatch");
        assert_eq!(sk.as_bytes(), &c.sk[..], "mode5 sk mismatch");

        let mut rnd = [0u8; 32];
        drbg.fill(&mut rnd);
        let mut ctxlen = [0u8; 1];
        drbg.fill(&mut ctxlen);
        let mut ctx = vec![0u8; ctxlen[0] as usize];
        drbg.fill(&mut ctx);

        let sig = sk.sign_with_rnd(&c.msg, &ctx, &rnd).expect("mode5 sign");
        assert_eq!(sig.as_bytes(), &c.sig[..], "mode5 sig mismatch");
        vk.verify(&c.msg, &ctx, &sig).expect("mode5 verify");
    }
}

fn kat_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name)
}

#[test]
fn kat_mode2() {
    let cases = parse(&kat_path("PQCsignKAT_haetae_mode2.rsp"));
    assert!(!cases.is_empty());
    run_mode2(&cases);
}

#[test]
fn kat_mode3() {
    let cases = parse(&kat_path("PQCsignKAT_haetae_mode3.rsp"));
    assert!(!cases.is_empty());
    run_mode3(&cases);
}

#[test]
fn kat_mode5() {
    let cases = parse(&kat_path("PQCsignKAT_haetae_mode5.rsp"));
    assert!(!cases.is_empty());
    run_mode5(&cases);
}
