//! Byte-aligned rANS, 1:1 with `include/rans_byte.h` (public domain, Ryg 2014).

pub const RANS_BYTE_L: u32 = 1 << 23;
pub const SCALE_BITS: u32 = 10;
pub const SCALE: usize = 1 << SCALE_BITS;

/// Backwards-writing rANS encoder over a fixed buffer.
pub struct RansEncoder<const MAX: usize> {
    state: u32,
    buf: [u8; MAX],
    pos: usize,
}

impl<const MAX: usize> RansEncoder<MAX> {
    pub(crate) const fn new() -> Self {
        Self {
            state: RANS_BYTE_L,
            buf: [0u8; MAX],
            pos: MAX,
        }
    }

    /// C: `RansEncPutSymbol`. The exact-division form produces the same
    /// output as the reference reciprocal form.
    pub(crate) const fn put_symbol(&mut self, start: u16, freq: u16) -> bool {
        let x_max = ((RANS_BYTE_L >> SCALE_BITS) << 8).wrapping_mul(freq as u32);
        let mut x = self.state;
        while x >= x_max {
            if self.pos == 0 {
                return false;
            }
            self.pos -= 1;
            self.buf[self.pos] = (x & 0xff) as u8;
            x >>= 8;
        }
        let q = x / freq as u32;
        let r = x % freq as u32;
        self.state = q
            .wrapping_mul(SCALE as u32)
            .wrapping_add(r)
            .wrapping_add(start as u32);
        true
    }

    /// Number of bytes still available before the start of the buffer.
    pub(crate) const fn remaining(&self) -> usize {
        self.pos
    }

    /// C: `RansEncFlush`, then return the written suffix and its start index.
    pub(crate) const fn finish(mut self) -> Option<([u8; MAX], usize)> {
        if self.pos < 4 {
            return None;
        }
        self.pos -= 4;
        let x = self.state;
        self.buf[self.pos] = x as u8;
        self.buf[self.pos + 1] = (x >> 8) as u8;
        self.buf[self.pos + 2] = (x >> 16) as u8;
        self.buf[self.pos + 3] = (x >> 24) as u8;
        Some((self.buf, self.pos))
    }
}

/// Forward-reading rANS decoder.
pub struct RansDecoder<'a> {
    state: u32,
    buf: &'a [u8],
    pos: usize,
}

impl<'a> RansDecoder<'a> {
    /// C: `RansDecInit`.
    pub(crate) fn new(buf: &'a [u8]) -> Option<Self> {
        if buf.len() < 4 {
            return None;
        }
        let x = (buf[0] as u32)
            | ((buf[1] as u32) << 8)
            | ((buf[2] as u32) << 16)
            | ((buf[3] as u32) << 24);
        if !(RANS_BYTE_L..(RANS_BYTE_L << 8)).contains(&x) {
            return None;
        }
        Some(Self {
            state: x,
            buf,
            pos: 4,
        })
    }

    /// C: `RansDecGet`.
    pub(crate) const fn get(&self) -> u32 {
        self.state & ((1 << SCALE_BITS) - 1)
    }

    /// C: `RansDecAdvance`.
    pub(crate) const fn advance(&mut self, start: u16, freq: u16) {
        let mask = (1u32 << SCALE_BITS) - 1;
        let mut x = (freq as u32)
            .wrapping_mul(self.state >> SCALE_BITS)
            .wrapping_add(self.state & mask)
            .wrapping_sub(start as u32);
        if x < RANS_BYTE_L && self.pos < self.buf.len() {
            loop {
                x = (x << 8) | self.buf[self.pos] as u32;
                self.pos += 1;
                if !(x < RANS_BYTE_L && self.pos < self.buf.len()) {
                    break;
                }
            }
        }
        self.state = x;
    }

    /// C: `RansDecVerify`.
    pub(crate) const fn verify(&self) -> bool {
        self.state == RANS_BYTE_L
    }

    pub(crate) const fn consumed(&self) -> usize {
        self.pos
    }
}

/// Symbol whose cumulative range contains `cum`, if any.
pub fn symbol_for(dsyms: &[(u16, u16)], cum: u32) -> Option<u8> {
    for (i, &(start, freq)) in dsyms.iter().enumerate() {
        let start = start as u32;
        if cum >= start && cum < start + freq as u32 {
            return Some(i as u8);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symbol_for_covers_whole_scale() {
        let dsyms = [(0u16, 3u16), (3, 5), (8, 1016)];
        for cum in 0..1024u32 {
            let s = symbol_for(&dsyms, cum).unwrap();
            assert!(cum >= dsyms[s as usize].0 as u32);
        }
    }
}
