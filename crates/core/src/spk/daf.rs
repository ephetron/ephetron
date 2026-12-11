//! Reader for NAIF Double precision Array Files (DAF), the container format of
//! SPK kernels.
//!
//! Source: NAIF, "DAF Required Reading" (SPICE Toolkit documentation).
//! A DAF is a sequence of 1024-byte records. Record 1 is the file record;
//! summary records form a doubly linked list starting at record `FWARD`, and
//! each summary record is followed by a name record. Array data is addressed
//! in 1-based 8-byte words.

use super::SpkError;

/// Size of one DAF record in bytes.
pub(crate) const RECORD_LEN: usize = 1024;

/// FTP validation string written by the SPICE Toolkit into the file record.
/// If present, it must be intact; damage means the file went through an
/// ASCII-mode transfer.
pub(crate) const FTP_STRING: &[u8] = b"FTPSTR:\r:\n:\r\n:\r\x00:\x81:\x10\xce:ENDFTP";
pub(crate) const FTP_OFFSET: usize = 699;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Endian {
    Little,
    Big,
}

/// One array summary: its double and integer components and its name.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Summary {
    pub(crate) name: String,
    pub(crate) doubles: Vec<f64>,
    pub(crate) ints: Vec<i32>,
}

/// A parsed DAF held in memory.
#[derive(Debug, Clone)]
pub(crate) struct Daf {
    bytes: Vec<u8>,
    endian: Endian,
    nd: usize,
    ni: usize,
    fward: usize,
}

impl Daf {
    /// Parses the file record and checks the file is a usable DAF.
    pub(crate) fn parse(bytes: Vec<u8>) -> Result<Self, SpkError> {
        if bytes.len() < RECORD_LEN {
            return Err(SpkError::Format(
                "file is shorter than one DAF record".into(),
            ));
        }
        if &bytes[0..4] != b"DAF/" {
            return Err(SpkError::Format(
                "not a DAF file (missing 'DAF/' identification word)".into(),
            ));
        }
        let endian = match &bytes[88..96] {
            b"LTL-IEEE" => Endian::Little,
            b"BIG-IEEE" => Endian::Big,
            other => {
                return Err(SpkError::Format(format!(
                    "unsupported binary format '{}'",
                    String::from_utf8_lossy(other).trim_end()
                )));
            }
        };
        if bytes[FTP_OFFSET..].starts_with(b"FTPSTR:")
            && !bytes[FTP_OFFSET..].starts_with(FTP_STRING)
        {
            return Err(SpkError::Format(
                "FTP validation string is damaged; the file was probably \
                 transferred in ASCII mode"
                    .into(),
            ));
        }

        let mut daf = Daf {
            bytes,
            endian,
            nd: 0,
            ni: 0,
            fward: 0,
        };
        let nd = daf.i32_at(8);
        let ni = daf.i32_at(12);
        let fward = daf.i32_at(76);
        if !(0..=124).contains(&nd) || !(2..=250).contains(&ni) || fward < 2 {
            return Err(SpkError::Format(format!(
                "invalid file record (ND={nd}, NI={ni}, FWARD={fward})"
            )));
        }
        // The ranges above make these conversions lossless.
        daf.nd = usize::try_from(nd).unwrap_or_default();
        daf.ni = usize::try_from(ni).unwrap_or_default();
        daf.fward = usize::try_from(fward).unwrap_or_default();
        Ok(daf)
    }

    /// Number of double precision components in each summary.
    pub(crate) fn nd(&self) -> usize {
        self.nd
    }

    /// Number of integer components in each summary.
    pub(crate) fn ni(&self) -> usize {
        self.ni
    }

    /// The comment area's text: records 2 to FWARD − 1, 1000 characters
    /// each, NUL ending each line and EOT (0x04) ending the text.
    pub(crate) fn comments(&self) -> String {
        let mut text = Vec::new();
        for record in 2..self.fward {
            let base = (record - 1) * RECORD_LEN;
            let Some(chunk) = self.bytes.get(base..base + 1000) else {
                break;
            };
            if let Some(end) = chunk.iter().position(|&b| b == 0x04) {
                text.extend_from_slice(&chunk[..end]);
                break;
            }
            text.extend_from_slice(chunk);
        }
        let text: Vec<u8> = text
            .into_iter()
            .map(|b| if b == 0 { b'\n' } else { b })
            .collect();
        String::from_utf8_lossy(&text).into_owned()
    }

    /// The internal file name from the file record.
    pub(crate) fn internal_name(&self) -> String {
        String::from_utf8_lossy(&self.bytes[16..76])
            .trim_end_matches([' ', '\0'])
            .to_owned()
    }

    /// Total number of 8-byte words in the file.
    pub(crate) fn word_count(&self) -> usize {
        self.bytes.len() / 8
    }

    /// Reads the double at 1-based word address `addr`.
    ///
    /// Callers validate addresses once when segments are loaded; this
    /// function still panics rather than reading out of bounds.
    #[inline]
    pub(crate) fn word(&self, addr: usize) -> f64 {
        self.f64_at((addr - 1) * 8)
    }

    #[inline]
    fn f64_at(&self, offset: usize) -> f64 {
        let mut b = [0u8; 8];
        b.copy_from_slice(&self.bytes[offset..offset + 8]);
        match self.endian {
            Endian::Little => f64::from_le_bytes(b),
            Endian::Big => f64::from_be_bytes(b),
        }
    }

    fn i32_at(&self, offset: usize) -> i32 {
        let mut b = [0u8; 4];
        b.copy_from_slice(&self.bytes[offset..offset + 4]);
        match self.endian {
            Endian::Little => i32::from_le_bytes(b),
            Endian::Big => i32::from_be_bytes(b),
        }
    }

    /// Reads every array summary, following the summary record list.
    pub(crate) fn summaries(&self) -> Result<Vec<Summary>, SpkError> {
        // Summary size in doubles, and name size in characters.
        let ss = self.nd + self.ni.div_ceil(2);
        let nc = 8 * ss;
        let per_record = (RECORD_LEN - 24) / (8 * ss);
        let record_count = self.bytes.len() / RECORD_LEN;

        let mut out = Vec::new();
        let mut record = self.fward;
        let mut visited = 0usize;
        while record != 0 {
            visited += 1;
            if visited > record_count {
                return Err(SpkError::Format(
                    "summary record list contains a loop".into(),
                ));
            }
            // The summary record and the name record that follows it.
            if record + 1 > record_count {
                return Err(SpkError::Format(format!(
                    "summary record {record} lies beyond the end of the file"
                )));
            }
            let base = (record - 1) * RECORD_LEN;
            let names = record * RECORD_LEN;
            let next = self.f64_at(base);
            let nsum = self.f64_at(base + 16);
            let (Some(next), Some(nsum)) = (to_count(next), to_count(nsum)) else {
                return Err(SpkError::Format(format!(
                    "summary record {record} has an invalid header"
                )));
            };
            if nsum > per_record {
                return Err(SpkError::Format(format!(
                    "summary record {record} claims {nsum} summaries"
                )));
            }
            for i in 0..nsum {
                let off = base + 24 + i * ss * 8;
                let doubles = (0..self.nd).map(|j| self.f64_at(off + 8 * j)).collect();
                let int_base = off + 8 * self.nd;
                let ints = (0..self.ni)
                    .map(|j| self.i32_at(int_base + 4 * j))
                    .collect();
                let raw = &self.bytes[names + i * nc..names + (i + 1) * nc];
                let name = String::from_utf8_lossy(raw)
                    .trim_end_matches([' ', '\0'])
                    .to_owned();
                out.push(Summary {
                    name,
                    doubles,
                    ints,
                });
            }
            record = next;
        }
        Ok(out)
    }
}

/// Converts a record number or count stored as a double into `usize`.
fn to_count(x: f64) -> Option<usize> {
    if x.is_finite() && x >= 0.0 && x.fract() == 0.0 && x < 1e12 {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        Some(x as usize)
    } else {
        None
    }
}
