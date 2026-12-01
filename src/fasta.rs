use std::{
    io::{BufRead, Read, Seek, SeekFrom},
    path::Path,
};

use noodles_core::{Position, region::Interval};
use noodles_fasta as fasta;
use rustc_hash::FxHashMap;

use crate::error::FastaError;

pub enum FaType {
    Ref,
    Seq,
}

pub struct FastaReader {
    reader: fasta::io::IndexedReader<fasta::io::BufReader<std::fs::File>>,

    /// Maps raw FASTA seqid → index into the fai::Index Vec.
    name_to_idx: FxHashMap<String, u32>,
}

/// Minimum number of bases read per window extension, so that runs of
/// short, nearby requests do not each cost a seek + read.
const WINDOW_READAHEAD: usize = 64 * 1024;

/// Forward-only window over one sequence, for callers whose requests arrive
/// in non-decreasing start order (transcripts sorted by position).
///
/// Bases before the current request start are discarded, gaps between
/// requests are skipped with a seek, and each base is read from disk at most
/// once. Total I/O is therefore the union of requested spans, and memory is
/// bounded by the widest group of overlapping requests rather than by the
/// sequence length. A request starting before the window restarts it, which
/// stays correct but loses the read-once guarantee.
pub(crate) struct SeqWindow {
    seqid: String,
    seq_len: usize,
    offset: u64,
    line_bases: usize,
    line_width: usize,
    /// 0-based sequence position of `buf[head]`.
    start: usize,
    head: usize,
    buf: Vec<u8>,
    /// Scratch buffer for raw file bytes (with line terminators).
    raw: Vec<u8>,
}

impl FastaReader {
    /// Open a FASTA file. The `.fai` index must exist at `<path>.fai`.
    pub fn open<P: AsRef<Path>>(path: P, _fa_type: FaType) -> Result<Self, FastaError> {
        let reader = fasta::io::indexed_reader::Builder::default().build_from_path(&path)?;

        let mut name_to_idx: FxHashMap<String, u32> = FxHashMap::default();

        for (idx, record) in reader.index().as_ref().iter().enumerate() {
            let name = String::from_utf8_lossy(record.name()).into_owned();

            if name_to_idx.contains_key(&name) {
                return Err(FastaError::DuplicateSeqId(name));
            }

            name_to_idx.insert(
                name,
                u32::try_from(idx).expect("fai index exceeds u32::MAX entries"),
            );
        }

        Ok(Self {
            reader,
            name_to_idx,
        })
    }

    /// Fetch sequence bytes for `seqid` in `[start, end)` (0-based, half-open).
    ///
    /// Returns forward strand by default. When `neg_strand = true`, returns
    /// the reverse complement of the fetched region.
    /// strand 0 == plus; 1 == minus
    pub fn fetch(
        &mut self,
        seqid: &str,
        start: usize,
        end: usize,
        // strand: u8,
        _trim_chr: bool,
    ) -> Result<Vec<u8>, FastaError> {
        let idx =
            self.name_to_idx
                .get(seqid)
                .copied()
                .ok_or_else(|| FastaError::SeqIdNotFound(seqid.to_string()))? as usize;

        let fai_record = &self.reader.index().as_ref()[idx];
        let seq_len = fai_record.length() as usize;

        if end > seq_len {
            return Err(FastaError::OutOfBounds {
                seqid: seqid.to_string(),
                start,
                end,
                seq_len,
            });
        }

        if start == end {
            return Ok(Vec::new());
        }

        // noodles intervals are 1-based, closed [start+1, end]
        let interval_start = Position::try_from(start + 1)
            .map_err(|e| FastaError::InvalidPosition(e.to_string()))?;
        let interval_end =
            Position::try_from(end).map_err(|e| FastaError::InvalidPosition(e.to_string()))?;
        let interval = Interval::from(interval_start..=interval_end);

        // Compute the file offset directly from the fai record — O(1), no linear scan.
        let file_pos = fai_record.query(interval).map_err(FastaError::Io)?;

        let len = end - start;

        // Seek and read using the inner BufReader directly.
        self.reader
            .get_mut()
            .seek(SeekFrom::Start(file_pos))
            .map_err(FastaError::Io)?;

        let seq = read_sequence_stripped(self.reader.get_mut(), len).map_err(FastaError::Io)?;

        Ok(seq)
        // if strand == 1 {
        //     Ok(rev_comp(&seq))
        // } else {
        //     Ok(seq)
        // }
    }

    pub fn fetch_all(&mut self, seqid: &str, trim_chr: bool) -> Result<Vec<u8>, FastaError> {
        let len = self
            .seq_len(seqid)
            .ok_or_else(|| FastaError::SeqIdNotFound(seqid.to_string()))?;

        self.fetch(seqid, 0, len, trim_chr)
    }

    pub fn contains(&self, seqid: &str) -> bool {
        self.name_to_idx.contains_key(seqid)
    }

    pub fn seq_len(&self, seqid: &str) -> Option<usize> {
        let idx = *self.name_to_idx.get(seqid)? as usize;
        Some(self.reader.index().as_ref()[idx].length() as usize)
    }

    pub fn seqids(&self) -> impl Iterator<Item = &str> {
        self.name_to_idx.keys().map(String::as_str)
    }

    /// Create an empty forward-only window over `seqid`. Nothing is read
    /// until the first [`FastaReader::fetch_in_window`] call.
    pub(crate) fn window(&self, seqid: &str) -> Result<SeqWindow, FastaError> {
        let idx = self
            .name_to_idx
            .get(seqid)
            .copied()
            .ok_or_else(|| FastaError::SeqIdNotFound(seqid.to_string()))? as usize;
        let record = &self.reader.index().as_ref()[idx];

        Ok(SeqWindow {
            seqid: seqid.to_string(),
            seq_len: record.length() as usize,
            offset: record.offset(),
            line_bases: record.line_bases() as usize,
            line_width: record.line_width() as usize,
            start: 0,
            head: 0,
            buf: Vec::new(),
            raw: Vec::new(),
        })
    }

    /// Return bases `[start, end)` (0-based, half-open) of the window's
    /// sequence, with the same content as [`FastaReader::fetch`].
    pub(crate) fn fetch_in_window<'w>(
        &mut self,
        window: &'w mut SeqWindow,
        start: usize,
        end: usize,
    ) -> Result<&'w [u8], FastaError> {
        if end > window.seq_len || start > end {
            return Err(FastaError::OutOfBounds {
                seqid: window.seqid.clone(),
                start,
                end,
                seq_len: window.seq_len,
            });
        }

        let mut window_end = window.start + (window.buf.len() - window.head);
        if start < window.start || start >= window_end {
            // Gap (or out-of-order request): skip straight to `start`.
            window.buf.clear();
            window.head = 0;
            window.start = start;
            window_end = start;
        } else {
            // Discard bases no later request can need.
            window.head += start - window.start;
            window.start = start;
            // Compact lazily so the memmove cost stays amortized O(1)/base.
            if window.head > window.buf.len() / 2 {
                window.buf.drain(..window.head);
                window.head = 0;
            }
        }

        if end > window_end {
            let read_end = end.max(window_end + WINDOW_READAHEAD).min(window.seq_len);
            self.read_bases_into(window, window_end, read_end)?;
        }

        Ok(&window.buf[window.head..window.head + (end - start)])
    }

    /// Append bases `[from, to)` of the window's sequence to its buffer,
    /// using one contiguous read and per-line copies to drop terminators.
    fn read_bases_into(
        &mut self,
        window: &mut SeqWindow,
        from: usize,
        to: usize,
    ) -> Result<(), FastaError> {
        let (offset, line_bases, line_width) =
            (window.offset, window.line_bases, window.line_width);
        let file_pos = |pos: usize| offset + ((pos / line_bases) * line_width + pos % line_bases) as u64;

        let raw_start = file_pos(from);
        let raw_len = (file_pos(to - 1) + 1 - raw_start) as usize;
        window.raw.resize(raw_len, 0);

        let inner = self.reader.get_mut();
        inner
            .seek(SeekFrom::Start(raw_start))
            .map_err(FastaError::Io)?;
        inner.read_exact(&mut window.raw).map_err(FastaError::Io)?;

        window.buf.reserve(to - from);
        let mut pos = from;
        while pos < to {
            let take = (line_bases - pos % line_bases).min(to - pos);
            let raw_idx = (file_pos(pos) - raw_start) as usize;
            window
                .buf
                .extend_from_slice(&window.raw[raw_idx..raw_idx + take]);
            pos += take;
        }
        Ok(())
    }
}

/// Read exactly `len` bases from the reader, skipping newline characters.
fn read_sequence_stripped<R: BufRead>(reader: &mut R, len: usize) -> std::io::Result<Vec<u8>> {
    let mut buf = Vec::with_capacity(len);
    while buf.len() < len {
        let need = len - buf.len();
        let available = reader.fill_buf()?;
        if available.is_empty() {
            break;
        }
        let chunk = &available[..available.len().min(
            need + available
                .iter()
                .filter(|&&b| b == b'\n' || b == b'\r')
                .count(),
        )];
        for &b in chunk {
            if b != b'\n' && b != b'\r' {
                buf.push(b);
                if buf.len() == len {
                    break;
                }
            }
        }
        let consumed = chunk.len();
        reader.consume(consumed);
    }
    Ok(buf)
}
