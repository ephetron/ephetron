//! Writing a smaller SPK kernel: fewer bodies and a shorter time span.
//!
//! The subset keeps, for each selected segment, the whole Chebyshev records
//! that overlap the requested span, copied bit for bit; only the segment's
//! start (`INIT`) and record count change. Evaluating the subset at any
//! time it covers therefore uses the same record and the same coefficients
//! as the original kernel, and gives the same result.
//!
//! The output is a little-endian DAF (NAIF, "DAF Required Reading"): the
//! file record, the comment area (the original comments after a note naming
//! the subset), the summary and name records, then the segment data.

use std::collections::BTreeSet;
use std::fmt::Write as _;

use super::daf::{FTP_OFFSET, FTP_STRING, RECORD_LEN};
use super::{ChebLayout, Segment, Spk, SpkError};

/// Characters of comment text per comment record.
const COMMENT_CHARS: usize = 1000;
/// Summary size in doubles for SPK (ND = 2, NI = 6): 2 + 6/2.
const SUMMARY_WORDS: usize = 5;
/// Summaries per summary record: (1024 − 24) / (8 · 5).
const SUMMARIES_PER_RECORD: usize = (RECORD_LEN - 24) / (8 * SUMMARY_WORDS);

/// One output segment: its summary values and the original records kept.
struct Piece<'a> {
    seg: &'a Segment,
    layout: ChebLayout,
    start_et: f64,
    end_et: f64,
    first_record: usize,
    records: usize,
}

impl Spk {
    /// A new kernel, as SPK file bytes, holding only the segments needed for
    /// `targets` over `start_et` to `end_et` (TDB seconds past J2000).
    ///
    /// `targets` are NAIF IDs; `None` keeps every body. The segments that
    /// chain each target to the solar-system barycentre are kept too (for
    /// the Moon, 301 → 3 → 0), so the subset works with
    /// [`Ephemeris`](crate::Ephemeris) wherever the original did. Geocentric
    /// positions need the Earth (399) as well; include it.
    ///
    /// The span is clipped to each segment's coverage, and the coverage
    /// written is exactly the span asked for (infinite bounds keep the
    /// segment's own). Records are copied whole and unchanged, so positions
    /// from the subset equal those from the original at every time the
    /// subset covers.
    ///
    /// # Errors
    /// [`SpkError::Subset`] if the span is empty or not a number, a body
    /// has no segment in the kernel or none overlapping the span, or a
    /// segment to cut has a data type other than 2 or 3.
    pub fn subset(
        &self,
        targets: Option<&[i32]>,
        start_et: f64,
        end_et: f64,
    ) -> Result<Vec<u8>, SpkError> {
        if start_et.is_nan() || end_et.is_nan() || start_et >= end_et {
            return Err(SpkError::Subset(format!(
                "the time span {start_et} to {end_et} is empty"
            )));
        }
        let selected = self.select(targets)?;
        let mut pieces = Vec::new();
        for seg in &selected {
            let start = start_et.max(seg.start_et);
            let end = end_et.min(seg.end_et);
            if start > end {
                // Another segment of the body may cover the span.
                continue;
            }
            let Some(layout) = seg.layout else {
                return Err(SpkError::Subset(format!(
                    "segment '{}' (target {}, center {}) has data type {}; only types 2 and 3 can be cut",
                    seg.name, seg.target, seg.center, seg.data_type
                )));
            };
            // The records evaluation uses at the two ends.
            let first = layout.record_index(start);
            let last = layout.record_index(end);
            pieces.push(Piece {
                seg,
                layout,
                start_et: start,
                end_et: end,
                first_record: first,
                records: last - first + 1,
            });
        }
        for seg in &selected {
            if !pieces.iter().any(|p| p.seg.target == seg.target) {
                return Err(SpkError::Subset(format!(
                    "the kernel has no data for body {} in the span {start_et} to {end_et}",
                    seg.target
                )));
            }
        }
        Ok(self.write(&pieces, targets, start_et, end_et))
    }

    /// The segments to keep, in file order: those of the targets and of
    /// every centre on their way to the barycentre.
    fn select(&self, targets: Option<&[i32]>) -> Result<Vec<&Segment>, SpkError> {
        let Some(targets) = targets else {
            return Ok(self.segments.iter().collect());
        };
        let mut keep = BTreeSet::new();
        let mut stack: Vec<i32> = targets.to_vec();
        while let Some(t) = stack.pop() {
            if t == 0 || !keep.insert(t) {
                continue;
            }
            let mut found = false;
            for s in self.segments.iter().filter(|s| s.target == t) {
                found = true;
                stack.push(s.center);
            }
            if !found {
                return Err(SpkError::Subset(format!(
                    "the kernel has no segment for body {t}"
                )));
            }
        }
        Ok(self
            .segments
            .iter()
            .filter(|s| keep.contains(&s.target))
            .collect())
    }

    fn write(
        &self,
        pieces: &[Piece<'_>],
        targets: Option<&[i32]>,
        start_et: f64,
        end_et: f64,
    ) -> Vec<u8> {
        let comments = self.subset_comments(pieces, targets, start_et, end_et);
        let comment_records = comments.len().div_ceil(COMMENT_CHARS);
        let summary_records = pieces.len().div_ceil(SUMMARIES_PER_RECORD).max(1);
        let first_summary = 2 + comment_records;
        let data_record = first_summary + 2 * summary_records;

        let mut out = vec![0u8; (data_record - 1) * RECORD_LEN];

        // Comment area.
        for (i, chunk) in comments.chunks(COMMENT_CHARS).enumerate() {
            let base = (1 + i) * RECORD_LEN;
            out[base..base + chunk.len()].copy_from_slice(chunk);
        }

        // Segment data, and the summaries pointing to it.
        let mut summaries = Vec::with_capacity(pieces.len());
        for p in pieces {
            let start_addr = out.len() / 8 + 1;
            let first_word = p.seg.start_addr + p.first_record * p.layout.record_len;
            for k in 0..p.records * p.layout.record_len {
                out.extend_from_slice(&self.daf.word(first_word + k).to_le_bytes());
            }
            #[allow(clippy::cast_precision_loss)]
            let directory = [
                p.layout.init + p.first_record as f64 * p.layout.interval,
                p.layout.interval,
                p.layout.record_len as f64,
                p.records as f64,
            ];
            for x in directory {
                out.extend_from_slice(&x.to_le_bytes());
            }
            let end_addr = out.len() / 8;
            summaries.push((p, start_addr, end_addr));
        }
        let free = out.len() / 8 + 1;
        out.resize(out.len().div_ceil(RECORD_LEN) * RECORD_LEN, 0);

        // Summary and name records.
        let chunks: Vec<_> = summaries.chunks(SUMMARIES_PER_RECORD).collect();
        let last_summary = first_summary + 2 * (summary_records - 1);
        for r in 0..summary_records {
            let record = first_summary + 2 * r;
            let base = (record - 1) * RECORD_LEN;
            let names = record * RECORD_LEN;
            let next = if r + 1 < summary_records {
                record + 2
            } else {
                0
            };
            let prev = if r == 0 { 0 } else { record - 2 };
            let here: &[_] = chunks.get(r).copied().unwrap_or(&[]);
            #[allow(clippy::cast_precision_loss)]
            let header = [next as f64, prev as f64, here.len() as f64];
            for (j, x) in header.into_iter().enumerate() {
                put(&mut out, base + 8 * j, &x.to_le_bytes());
            }
            for (i, (p, start_addr, end_addr)) in here.iter().enumerate() {
                let off = base + 24 + i * SUMMARY_WORDS * 8;
                put(&mut out, off, &p.start_et.to_le_bytes());
                put(&mut out, off + 8, &p.end_et.to_le_bytes());
                let ints = [
                    p.seg.target,
                    p.seg.center,
                    p.seg.frame,
                    p.seg.data_type,
                    address(*start_addr),
                    address(*end_addr),
                ];
                for (j, v) in ints.into_iter().enumerate() {
                    put(&mut out, off + 16 + 4 * j, &v.to_le_bytes());
                }
                let name_off = names + i * SUMMARY_WORDS * 8;
                let field = &mut out[name_off..name_off + SUMMARY_WORDS * 8];
                field.fill(b' ');
                let n = p.seg.name.len().min(field.len());
                field[..n].copy_from_slice(&p.seg.name.as_bytes()[..n]);
            }
        }

        // File record.
        out[0..8].copy_from_slice(b"DAF/SPK ");
        put(&mut out, 8, &2i32.to_le_bytes());
        put(&mut out, 12, &6i32.to_le_bytes());
        let ifn = &mut out[16..76];
        ifn.fill(b' ');
        let name = format!("{} (subset)", self.daf.internal_name());
        let n = name.len().min(60);
        ifn[..n].copy_from_slice(&name.as_bytes()[..n]);
        put(&mut out, 76, &address(first_summary).to_le_bytes());
        put(&mut out, 80, &address(last_summary).to_le_bytes());
        put(&mut out, 84, &address(free).to_le_bytes());
        out[88..96].copy_from_slice(b"LTL-IEEE");
        out[FTP_OFFSET..FTP_OFFSET + FTP_STRING.len()].copy_from_slice(FTP_STRING);
        out
    }

    /// The comment area's bytes: a note on the subset, then the original
    /// comments; lines end with NUL and the text with EOT.
    fn subset_comments(
        &self,
        pieces: &[Piece<'_>],
        targets: Option<&[i32]>,
        start_et: f64,
        end_et: f64,
    ) -> Vec<u8> {
        let mut note = String::new();
        let _ = writeln!(
            note,
            "Subset of {} written by Ephetron {}.",
            self.daf.internal_name(),
            crate::VERSION
        );
        match targets {
            Some(t) => {
                let ids: Vec<String> = t.iter().map(ToString::to_string).collect();
                let _ = writeln!(
                    note,
                    "Bodies (NAIF IDs): {}, with the segments chaining them to the barycentre.",
                    ids.join(", ")
                );
            }
            None => {
                let _ = writeln!(note, "Bodies: all bodies of the original.");
            }
        }
        let _ = writeln!(
            note,
            "Requested span: {start_et} to {end_et} s TDB past J2000."
        );
        let _ = writeln!(
            note,
            "Segments (target, center, start ET, end ET): {}",
            pieces
                .iter()
                .map(|p| format!(
                    "{} {} {} {}",
                    p.seg.target, p.seg.center, p.start_et, p.end_et
                ))
                .collect::<Vec<_>>()
                .join("; ")
        );
        let _ = writeln!(
            note,
            "Chebyshev records are copied unchanged from the original."
        );
        let original = self.daf.comments();
        if !original.trim().is_empty() {
            let _ = writeln!(note, "\nOriginal comments:\n");
            note.push_str(&original);
        }
        let mut bytes: Vec<u8> = note
            .bytes()
            .map(|b| if b == b'\n' { 0 } else { b })
            .filter(|&b| b != 0x04)
            .collect();
        bytes.push(0x04);
        bytes
    }
}

fn put(out: &mut [u8], offset: usize, bytes: &[u8]) {
    out[offset..offset + bytes.len()].copy_from_slice(bytes);
}

/// A word or record address as the DAF's 32-bit integer.
fn address(a: usize) -> i32 {
    i32::try_from(a).unwrap_or(i32::MAX)
}
