//! rANS encoding of the signature vectors, 1:1 with `src/encoding.c`.

use crate::params::{N, Params};
use crate::rans::{RansDecoder, RansEncoder, SCALE, symbol_for};
use crate::tables::{
    MODE2_DSYMS_H, MODE2_DSYMS_HB_Z1, MODE2_M_H, MODE2_M_HB_Z1, MODE2_OFFSET_H, MODE2_OFFSET_HB_Z1,
    MODE3_DSYMS_H, MODE3_DSYMS_HB_Z1, MODE3_M_H, MODE3_M_HB_Z1, MODE3_OFFSET_H, MODE3_OFFSET_HB_Z1,
    MODE5_DSYMS_H, MODE5_DSYMS_HB_Z1, MODE5_M_H, MODE5_M_HB_Z1, MODE5_OFFSET_H, MODE5_OFFSET_HB_Z1,
};

/// rANS model for one mode.
struct Model {
    m_h: usize,
    offset_h: i32,
    m_hb_z1: usize,
    offset_hb_z1: i32,
    dsyms_h: &'static [(u16, u16)],
    dsyms_hb_z1: &'static [(u16, u16)],
}

fn model(p: &Params) -> Model {
    match p.mode {
        2 => Model {
            m_h: MODE2_M_H,
            offset_h: MODE2_OFFSET_H,
            m_hb_z1: MODE2_M_HB_Z1,
            offset_hb_z1: MODE2_OFFSET_HB_Z1,
            dsyms_h: &MODE2_DSYMS_H,
            dsyms_hb_z1: &MODE2_DSYMS_HB_Z1,
        },
        3 => Model {
            m_h: MODE3_M_H,
            offset_h: MODE3_OFFSET_H,
            m_hb_z1: MODE3_M_HB_Z1,
            offset_hb_z1: MODE3_OFFSET_HB_Z1,
            dsyms_h: &MODE3_DSYMS_H,
            dsyms_hb_z1: &MODE3_DSYMS_HB_Z1,
        },
        5 => Model {
            m_h: MODE5_M_H,
            offset_h: MODE5_OFFSET_H,
            m_hb_z1: MODE5_M_HB_Z1,
            offset_hb_z1: MODE5_OFFSET_HB_Z1,
            dsyms_h: &MODE5_DSYMS_H,
            dsyms_hb_z1: &MODE5_DSYMS_HB_Z1,
        },
        _ => unreachable!("invalid HAETAE mode"),
    }
}

/// C: `encode_h`. Returns 0 on failure.
pub fn encode_h(p: &Params, buf: &mut [u8], h: &[i32]) -> usize {
    let m = model(p);
    let h_cut = ((m.m_h - 1) >> 1) as u32;
    let offset_h = m.offset_h as u32;

    let mut enc = RansEncoder::<1024>::new();
    for &coef in h.iter().rev() {
        let mut tmp = coef as u32;
        if h_cut < tmp && tmp <= h_cut + offset_h {
            return 0;
        }
        tmp = if tmp > h_cut + offset_h {
            tmp.wrapping_sub(offset_h)
        } else {
            tmp
        };
        if tmp >= m.m_h as u32 {
            return 0;
        }
        let (start, freq) = m.dsyms_h[tmp as usize];
        if !enc.put_symbol(start, freq) {
            return 0;
        }
        if enc.remaining() < 4 {
            return 0;
        }
    }

    match enc.finish() {
        Some((storage, pos)) => {
            let n = storage.len() - pos;
            buf[..n].copy_from_slice(&storage[pos..]);
            n
        }
        None => 0,
    }
}

/// C: `decode_h`. Returns 0 on success, 1 on malformed input.
pub fn decode_h(p: &Params, h: &mut [i32], buf: &[u8]) -> u8 {
    let m = model(p);
    let h_cut = ((m.m_h - 1) >> 1) as u32;
    let offset_h = m.offset_h as u32;

    if buf.len() < 4 {
        return 1;
    }
    let Some(mut dec) = RansDecoder::new(buf) else {
        return 1;
    };

    for coef in h.iter_mut() {
        let cum = dec.get();
        let Some(s) = symbol_for(m.dsyms_h, cum) else {
            return 1;
        };
        let mut tmp = s as u32;
        if tmp >= m.m_h as u32 {
            return 1;
        }
        tmp = if h_cut < tmp { tmp + offset_h } else { tmp };
        *coef = tmp as i32;
        let (start, freq) = m.dsyms_h[s as usize];
        dec.advance(start, freq);
    }

    if !dec.verify() || dec.consumed() != buf.len() {
        return 1;
    }
    0
}

/// C: `encode_hb_z1`. Returns 0 on failure.
pub fn encode_hb_z1(p: &Params, buf: &mut [u8], hb_z1: &[i32]) -> usize {
    let m = model(p);

    let mut enc = RansEncoder::<1792>::new();
    for &coef in hb_z1.iter().rev() {
        let tmp = coef.wrapping_add(m.offset_hb_z1);
        if tmp < 0 || tmp >= m.m_hb_z1 as i32 {
            return 0;
        }
        let (start, freq) = m.dsyms_hb_z1[tmp as usize];
        if !enc.put_symbol(start, freq) {
            return 0;
        }
        if enc.remaining() < 4 {
            return 0;
        }
    }

    match enc.finish() {
        Some((storage, pos)) => {
            let n = storage.len() - pos;
            buf[..n].copy_from_slice(&storage[pos..]);
            n
        }
        None => 0,
    }
}

/// C: `decode_hb_z1`. Returns 0 on success, 1 on malformed input.
pub fn decode_hb_z1(p: &Params, hb_z1: &mut [i32], buf: &[u8]) -> u8 {
    let m = model(p);

    if buf.len() < 4 {
        return 1;
    }
    let Some(mut dec) = RansDecoder::new(buf) else {
        return 1;
    };

    for coef in hb_z1.iter_mut() {
        let cum = dec.get();
        let Some(s) = symbol_for(m.dsyms_hb_z1, cum) else {
            return 1;
        };
        let tmp = s as u32;
        if tmp >= m.m_hb_z1 as u32 {
            return 1;
        }
        *coef = tmp as i32 - m.offset_hb_z1;
        let (start, freq) = m.dsyms_hb_z1[s as usize];
        dec.advance(start, freq);
    }

    if !dec.verify() || dec.consumed() != buf.len() {
        return 1;
    }
    0
}

const _: usize = N;
const _: usize = SCALE;
