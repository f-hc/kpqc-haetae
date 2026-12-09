//! SHAKE128 / SHAKE256 wrappers matching `symmetric-shake.c`.

use shake::{
    digest::{ExtendableOutput, Update, XofReader},
    {Shake128, Shake256},
};

pub const STREAM128_BLOCKBYTES: usize = 168;
pub const STREAM256_BLOCKBYTES: usize = 136;
pub const XOF256_BLOCKBYTES: usize = STREAM256_BLOCKBYTES;

/// SHAKE128(seed || `nonce_le`) stream.
pub struct Stream128 {
    reader: <Shake128 as ExtendableOutput>::Reader,
}

impl Stream128 {
    pub fn init(seed: &[u8], nonce: u16) -> Self {
        let mut h = Shake128::default();
        h.update(seed);
        h.update(&nonce.to_le_bytes());
        Self {
            reader: h.finalize_xof(),
        }
    }

    pub fn squeezeblocks(&mut self, out: &mut [u8], nblocks: usize) {
        self.reader.read(&mut out[..nblocks * STREAM128_BLOCKBYTES]);
    }
}

/// SHAKE256(seed || `nonce_le`) stream.
pub struct Stream256 {
    reader: <Shake256 as ExtendableOutput>::Reader,
}

impl Stream256 {
    pub fn init(seed: &[u8], nonce: u16) -> Self {
        let mut h = Shake256::default();
        h.update(seed);
        h.update(&nonce.to_le_bytes());
        Self {
            reader: h.finalize_xof(),
        }
    }

    pub fn squeezeblocks(&mut self, out: &mut [u8], nblocks: usize) {
        self.reader.read(&mut out[..nblocks * STREAM256_BLOCKBYTES]);
    }
}

/// Incremental SHAKE256 XOF with one to three absorbs.
pub struct Xof256 {
    reader: <Shake256 as ExtendableOutput>::Reader,
}

impl Xof256 {
    pub fn absorb_once(input: &[u8]) -> Self {
        let mut h = Shake256::default();
        h.update(input);
        Self {
            reader: h.finalize_xof(),
        }
    }

    pub fn absorb_twice(in1: &[u8], in2: &[u8]) -> Self {
        let mut h = Shake256::default();
        h.update(in1);
        h.update(in2);
        Self {
            reader: h.finalize_xof(),
        }
    }

    pub fn absorb_thrice(in1: &[u8], in2: &[u8], in3: &[u8]) -> Self {
        let mut h = Shake256::default();
        h.update(in1);
        h.update(in2);
        h.update(in3);
        Self {
            reader: h.finalize_xof(),
        }
    }

    pub fn squeeze(&mut self, out: &mut [u8]) {
        self.reader.read(out);
    }

    pub fn squeezeblocks(&mut self, out: &mut [u8], nblocks: usize) {
        self.reader.read(&mut out[..nblocks * XOF256_BLOCKBYTES]);
    }
}

/// One-shot SHAKE256 with arbitrary output length.
pub fn shake256(out: &mut [u8], input: &[u8]) {
    let mut h = Shake256::default();
    h.update(input);
    let mut reader = h.finalize_xof();
    reader.read(out);
}

/// One-shot SHAKE128 with arbitrary output length.
#[cfg(test)]
pub fn shake128(out: &mut [u8], input: &[u8]) {
    let mut h = Shake128::default();
    h.update(input);
    let mut reader = h.finalize_xof();
    reader.read(out);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stream128_matches_direct() {
        let seed = [0x42u8; 32];
        let nonce: u16 = 0xabcd;
        let mut joined = Vec::new();
        joined.extend_from_slice(&seed);
        joined.extend_from_slice(&nonce.to_le_bytes());
        let mut expected = [0u8; STREAM128_BLOCKBYTES * 2];
        shake128(&mut expected, &joined);
        let mut stream = Stream128::init(&seed, nonce);
        let mut got = [0u8; STREAM128_BLOCKBYTES * 2];
        stream.squeezeblocks(&mut got, 2);
        assert_eq!(got, expected);
    }

    #[test]
    fn stream256_matches_direct() {
        let seed = [0x24u8; 64];
        let nonce: u16 = 0x1234;
        let mut joined = Vec::new();
        joined.extend_from_slice(&seed);
        joined.extend_from_slice(&nonce.to_le_bytes());
        let mut expected = [0u8; STREAM256_BLOCKBYTES * 3];
        shake256(&mut expected, &joined);
        let mut stream = Stream256::init(&seed, nonce);
        let mut got = [0u8; STREAM256_BLOCKBYTES * 3];
        stream.squeezeblocks(&mut got, 3);
        assert_eq!(got, expected);
    }

    #[test]
    fn xof256_absorb_twice_matches_concat() {
        let a = b"prefix";
        let b = b"suffix";
        let mut joined = Vec::new();
        joined.extend_from_slice(a);
        joined.extend_from_slice(b);
        let mut expected = [0u8; 64];
        shake256(&mut expected, &joined);
        let mut xof = Xof256::absorb_twice(a, b);
        let mut got = [0u8; 64];
        xof.squeeze(&mut got);
        assert_eq!(got, expected);
    }
}
