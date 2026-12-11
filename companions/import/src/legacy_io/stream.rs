//! Bounds-checked Qt `QDataStream` reader shared by the `.xfl`, `.fl5` and
//! `.plr` readers.

use std::fmt::Display;
use foiley_core::Vec3;

pub(crate) type Res<T> = Result<T, String>;

/// Largest string / array length accepted.
pub(crate) const MAX_LEN: usize = 50_000_000;

// ---------------------------------------------------------------------------
// bounds-checked QDataStream reader
// ---------------------------------------------------------------------------

pub(crate) struct Rd<'a> {
    pub(crate) b: &'a [u8],
    pub(crate) p: usize,
    pub(crate) le: bool,
    /// `float`s are serialized as 8-byte doubles (Qt >= 4.6 default precision)
    pub(crate) dbl_float: bool,
}

impl<'a> Rd<'a> {
    pub(crate) fn new(b: &'a [u8], le: bool, dbl_float: bool) -> Self {
        Rd { b, p: 0, le, dbl_float }
    }
    pub(crate) fn remaining(&self) -> usize {
        self.b.len() - self.p
    }
    pub(crate) fn fail<T>(&self, at: usize, what: &str, msg: impl Display) -> Res<T> {
        Err(format!("byte offset {at}: {msg} while reading {what}"))
    }
    pub(crate) fn take(&mut self, n: usize, what: &str) -> Res<&'a [u8]> {
        if n > self.remaining() {
            return self.fail(self.p, what, format_args!("unexpected end of data ({n} bytes needed, {} left)", self.remaining()));
        }
        let s = &self.b[self.p..self.p + n];
        self.p += n;
        Ok(s)
    }
    pub(crate) fn arr<const N: usize>(&mut self, what: &str) -> Res<[u8; N]> {
        let s = self.take(N, what)?;
        let mut a = [0u8; N];
        a.copy_from_slice(s);
        Ok(a)
    }
    pub(crate) fn i8(&mut self, what: &str) -> Res<i8> {
        Ok(self.take(1, what)?[0] as i8)
    }
    pub(crate) fn bool(&mut self, what: &str) -> Res<bool> {
        Ok(self.take(1, what)?[0] != 0)
    }
    pub(crate) fn i32(&mut self, what: &str) -> Res<i32> {
        let a = self.arr::<4>(what)?;
        Ok(if self.le { i32::from_le_bytes(a) } else { i32::from_be_bytes(a) })
    }
    pub(crate) fn u32(&mut self, what: &str) -> Res<u32> {
        let a = self.arr::<4>(what)?;
        Ok(if self.le { u32::from_le_bytes(a) } else { u32::from_be_bytes(a) })
    }
    pub(crate) fn f64(&mut self, what: &str) -> Res<f64> {
        let a = self.arr::<8>(what)?;
        Ok(if self.le { f64::from_le_bytes(a) } else { f64::from_be_bytes(a) })
    }
    /// A C++ `float`: 8 bytes in double-precision streams, else 4.
    pub(crate) fn flt(&mut self, what: &str) -> Res<f64> {
        if self.dbl_float {
            return self.f64(what);
        }
        let a = self.arr::<4>(what)?;
        Ok(if self.le { f32::from_le_bytes(a) } else { f32::from_be_bytes(a) } as f64)
    }
    pub(crate) fn flt_size(&self) -> usize {
        if self.dbl_float {
            8
        } else {
            4
        }
    }
    pub(crate) fn v3(&mut self, what: &str) -> Res<Vec3> {
        Ok(Vec3::new(self.f64(what)?, self.f64(what)?, self.f64(what)?))
    }
    pub(crate) fn v3f(&mut self, what: &str) -> Res<Vec3> {
        Ok(Vec3::new(self.flt(what)?, self.flt(what)?, self.flt(what)?))
    }
    /// QString: u32 byte count (0xFFFFFFFF = null) + UTF-16 code units.
    pub(crate) fn qstr(&mut self, what: &str) -> Res<String> {
        let at = self.p;
        let n = self.u32(what)?;
        if n == u32::MAX {
            return Ok(String::new());
        }
        let n = n as usize;
        if n > MAX_LEN || !n.is_multiple_of(2) {
            return self.fail(at, what, format_args!("invalid string length {n}"));
        }
        let s = self.take(n, what)?;
        let le = self.le;
        let units: Vec<u16> = s.as_chunks::<2>().0.iter().map(|&c| if le { u16::from_le_bytes(c) } else { u16::from_be_bytes(c) }).collect();
        Ok(String::from_utf16_lossy(&units))
    }
    /// Legacy MFC string (`xfl::readString`): signed byte count + Latin-1.
    pub(crate) fn cstr(&mut self, what: &str) -> Res<String> {
        let n = self.i8(what)?;
        if n <= 0 {
            return Ok(String::new());
        }
        Ok(self.take(n as usize, what)?.iter().map(|&c| c as char).collect())
    }
    /// QColor / fl5Color / `xfl::readQColor`: 1 + 5 x 2 bytes.
    pub(crate) fn color(&mut self, what: &str) -> Res<()> {
        self.take(11, what).map(|_| ())
    }
    /// A non-negative element count whose elements take at least
    /// `min_size` bytes each (checked against the remaining data).
    pub(crate) fn count(&mut self, what: &str, min_size: usize) -> Res<usize> {
        let at = self.p;
        let n = self.i32(what)?;
        if n < 0 {
            return self.fail(at, what, format_args!("negative count {n}"));
        }
        let n = n as usize;
        if n > MAX_LEN || n.saturating_mul(min_size) > self.remaining() {
            return self.fail(at, what, format_args!("count {n} exceeds the data size"));
        }
        Ok(n)
    }
    /// A count read with C++ `for(i=0; i<n; i++)` semantics (negative = none),
    /// still checked against the remaining data.
    pub(crate) fn loose_count(&mut self, what: &str, min_size: usize) -> Res<usize> {
        let at = self.p;
        let n = self.i32(what)?.max(0) as usize;
        if n > MAX_LEN || n.saturating_mul(min_size) > self.remaining() {
            return self.fail(at, what, format_args!("count {n} exceeds the data size"));
        }
        Ok(n)
    }
    pub(crate) fn skip(&mut self, n: usize, what: &str) -> Res<()> {
        self.take(n, what).map(|_| ())
    }
    pub(crate) fn skip_i32s(&mut self, n: usize, what: &str) -> Res<()> {
        self.skip(n.saturating_mul(4), what)
    }
    pub(crate) fn skip_f64s(&mut self, n: usize, what: &str) -> Res<()> {
        self.skip(n.saturating_mul(8), what)
    }
    pub(crate) fn skip_flts(&mut self, n: usize, what: &str) -> Res<()> {
        self.skip(n.saturating_mul(self.flt_size()), what)
    }
    pub(crate) fn skip_bools(&mut self, n: usize, what: &str) -> Res<()> {
        self.skip(n, what)
    }
    /// Skip values by `spec`, one letter each: i i32, u u32, d f64,
    /// f `float`, b bool, s QString, c QColor, v 3 x f64, w 3 x `float`,
    /// m MFC string.
    pub(crate) fn pass(&mut self, spec: &str, what: &str) -> Res<()> {
        for c in spec.chars() {
            match c {
                'i' | 'u' => self.skip(4, what)?,
                'd' => self.skip(8, what)?,
                'f' => self.skip_flts(1, what)?,
                'b' => self.skip(1, what)?,
                's' => {
                    self.qstr(what)?;
                }
                'c' => self.color(what)?,
                'v' => self.skip_f64s(3, what)?,
                'w' => self.skip_flts(3, what)?,
                'm' => {
                    self.cstr(what)?;
                }
                _ => unreachable!("bad pass spec {spec:?}"),
            }
        }
        Ok(())
    }
    /// Archive format number, checked against the accepted range.
    pub(crate) fn fmt(&mut self, what: &str, lo: i32, hi: i32) -> Res<i32> {
        let at = self.p;
        let f = self.i32(what)?;
        if f < lo || f > hi {
            return self.fail(at, what, format_args!("unsupported format number {f} (expected {lo}..={hi})"));
        }
        Ok(f)
    }
    /// flow5 "dynamic space allocation": int count + ints, int count + doubles.
    pub(crate) fn spares(&mut self, what: &str) -> Res<()> {
        let n = self.loose_count(what, 4)?;
        self.skip_i32s(n, what)?;
        let n = self.loose_count(what, 8)?;
        self.skip_f64s(n, what)
    }
}
