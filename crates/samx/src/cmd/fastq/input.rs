//! `bam2fq`'s input (`sam_open_format` + `sam_read1`) as raw BAM records: BAM straight from the
//! BGZF stream (inflated on worker threads), CRAM through samx's raw CRAM decoder, SAM parsed and
//! encoded.
//!
//! samtools tells the CRAM decoder which fields it needs (`CRAM_OPT_REQUIRED_FIELDS`) and turns
//! off MD/NM generation (`CRAM_OPT_DECODE_MD = 0`). Both are visible: without `SAM_AUX` a CRAM
//! record has no aux data at all (only `RG` with `SAM_RGAUX`), and `MD`/`NM` appear only when
//! the file stores them.

use std::io::{self, BufRead, BufReader, Read};
use std::path::PathBuf;

use noodles::bam;
use noodles::sam::alignment::io::Write as _;
use samx_core::filter::RecordFilter;
use samx_core::header::Header;
use samx_core::io::{AlignmentReader, Format, ReaderOptions};
use samx_core::sort::normalize_sam_record;
use samx_core::sort::record::{RawRecord, aux_get, from_bam_block, skip_aux};

use super::Fail;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InKind {
    Bam,
    Sam,
    Cram,
}

/// Which aux data CRAM decoding produces.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CramAux {
    /// `SAM_AUX`
    All,
    /// `SAM_RGAUX` only.
    RgOnly,
    None,
}

/// A record from the reader: a buffer the consumer may take (swap), or borrowed bytes.
pub enum RawIn<'a> {
    Owned(&'a mut Vec<u8>),
    Borrowed(&'a [u8]),
}

pub struct Source {
    reader: AlignmentReader,
    /// The input has no bytes at all (`sam_hdr_read` fails).
    empty: bool,
    cram_aux: CramAux,
    /// `filter=` on CRAM records (see [`Self::set_filter`]).
    filter: Option<RecordFilter>,
}

impl Source {
    /// `sam_open_format(fn, "r", &ga.in)`: `-` is stdin.
    pub fn open(path: &str, reference: Option<PathBuf>, threads: usize) -> io::Result<Self> {
        let path = path.split_once("##idx##").map_or(path, |(p, _)| p);
        let eof;
        let is_remote = samx_core::remote::is_url(path);
        let stream: Box<dyn Read> = if path == "-" {
            eof =
                samx_core::hts_log::check_eof_path(path).map(samx_core::hts_log::OpenedEof::Local);
            Box::new(io::stdin())
        } else if is_remote {
            let s = samx_core::io::open_stream(path).inspect_err(|e| {
                samx_core::hts_log::open_failed_io(path, e);
            })?;
            eof = s.remote_eof().map(samx_core::hts_log::OpenedEof::Remote);
            Box::new(s)
        } else {
            let mut f = samx_core::io::open_file(path).inspect_err(|e| {
                samx_core::hts_log::open_failed_io(path, e);
            })?;
            if f.metadata().is_ok_and(|m| m.is_dir()) {
                let e = samx_core::hts_log::os_error(21);
                samx_core::hts_log::open_failed_io(path, &e);
                return Err(e);
            }
            eof = samx_core::hts_log::check_eof(&mut f).map(samx_core::hts_log::OpenedEof::Local);
            Box::new(f)
        };
        let mut br = BufReader::with_capacity(1 << 16, stream);
        let empty = br.fill_buf()?.is_empty();
        let opts = ReaderOptions {
            reference,
            fai_list: None,
            threads,
            minimal: false,
            shared_reference: false,
        };
        samx_core::hts_log::set_opened_eof_state(eof);
        let reader = AlignmentReader::from_reader(Box::new(br), &opts);
        samx_core::hts_log::take_opened_eof_state();
        let mut reader =
            reader.inspect_err(|e| samx_core::hts_log::reference_open_failed(path, e))?;
        if reader.format() == Format::Cram {
            reader.disable_cram_md();
        }
        Ok(Self {
            reader,
            empty,
            cram_aux: CramAux::All,
            filter: None,
        })
    }

    /// `CRAM_OPT_REQUIRED_FIELDS`: without `SAM_AUX` the CRAM tags are not decoded at all (the
    /// read group still comes from the RG series); what is left is stripped as before.
    pub fn set_cram_aux(&mut self, a: CramAux) {
        self.cram_aux = a;
        self.reader.set_cram_skip_tags(a != CramAux::All);
    }

    pub fn set_ignore_md5(&mut self, on: bool) {
        self.reader.set_ignore_md5(on);
    }

    pub fn set_raw_name_prefix(&mut self, prefix: &[u8]) {
        self.reader.set_raw_name_prefix(prefix);
    }

    /// `--input-fmt-option filter=`: `sam_read1` drops the SAM/BAM/CRAM records it rejects
    /// (FASTA/FASTQ input is not filtered). A CRAM record is filtered as decoded with the
    /// required fields ([`Self::set_cram_aux`]: without `SAM_AUX` it has no tags, or only `RG`).
    pub fn set_filter(&mut self, filter: Option<RecordFilter>) {
        if self.reader.format() == Format::Cram {
            self.filter = filter;
        } else {
            self.reader.set_filter(filter);
        }
    }

    pub fn kind(&self) -> InKind {
        match self.reader.format() {
            Format::Bam => InKind::Bam,
            Format::Cram => InKind::Cram,
            Format::Sam | Format::SamGz | Format::Fastq | Format::Fasta => InKind::Sam,
        }
    }

    /// `sam_hdr_read`
    pub fn read_header(&mut self) -> io::Result<Header> {
        if self.empty {
            return Err(samx_core::hts_log::os_error(32));
        }
        self.reader.read_header()
    }

    /// Call `f` with every record (`sam_read1` until EOF). A read failure is `Fail::Read`.
    pub fn for_each<F>(&mut self, header: &Header, mut f: F) -> Result<(), Fail>
    where
        F: FnMut(RawIn<'_>) -> Result<(), Fail>,
    {
        // A filter that failed to evaluate printed htslib's line itself.
        let read_err = |e: io::Error| match samx_core::filter::as_filter_error(&e) {
            Some(_) => Fail::Read(None),
            None => Fail::Read(Some(e.to_string())),
        };
        let n_targets = header.parsed().reference_sequences().len() as i32;
        match self.reader.format() {
            Format::Bam => {
                let mut rec = Vec::new();
                while self
                    .reader
                    .next_raw_bam(n_targets, &mut rec)
                    .ok_or(Fail::Read(None))?
                    .map_err(read_err)?
                {
                    f(RawIn::Owned(&mut rec))?;
                }
                Ok(())
            }
            Format::Cram => {
                let cram_aux = self.cram_aux;
                let mut scratch = Vec::new();
                let mut stop: Option<Fail> = None;
                let filter = self.filter.as_ref();
                let res = self.reader.for_each_raw_cram(header.parsed(), |raw| {
                    let raw = if cram_aux == CramAux::All {
                        raw
                    } else {
                        strip_aux(raw, cram_aux == CramAux::RgOnly, &mut scratch);
                        &scratch[..]
                    };
                    if let Some(flt) = filter
                        && !flt.keep_raw(raw)?
                    {
                        return Ok(true);
                    }
                    let r = if cram_aux == CramAux::All {
                        f(RawIn::Borrowed(raw))
                    } else {
                        f(RawIn::Owned(&mut scratch))
                    };
                    match r {
                        Ok(()) => Ok(true),
                        Err(e) => {
                            stop = Some(e);
                            Ok(false)
                        }
                    }
                });
                if let Some(e) = stop {
                    return Err(e);
                }
                res.map_err(read_err)?;
                Ok(())
            }
            Format::Fastq | Format::Fasta => {
                let r = self.reader.fastx_reader().ok_or(Fail::Read(None))?;
                let mut rec = Vec::new();
                while r.read(&mut rec).map_err(read_err)? {
                    f(RawIn::Owned(&mut rec))?;
                }
                Ok(())
            }
            Format::Sam | Format::SamGz => {
                let parsed = header.parsed().clone();
                let mut w = bam::io::Writer::from(Vec::new());
                let mut rec = Vec::new();
                let mut stop: Option<Fail> = None;
                let res = self.reader.for_each_record(&parsed, |rb| {
                    let normalized;
                    let rb = match normalize_sam_record(rb) {
                        Some(n) => {
                            normalized = n;
                            &normalized
                        }
                        None => rb,
                    };
                    w.get_mut().clear();
                    if let Err(e) = w.write_alignment_record(&parsed, rb) {
                        stop = Some(Fail::Read(Some(e.to_string())));
                        return Ok(false);
                    }
                    rec.clear();
                    rec.extend_from_slice(&w.get_ref()[4..]);
                    if let Err(e) = from_bam_block(&mut rec, n_targets) {
                        stop = Some(Fail::Read(Some(e.0)));
                        return Ok(false);
                    }
                    match f(RawIn::Owned(&mut rec)) {
                        Ok(()) => Ok(true),
                        Err(e) => {
                            stop = Some(e);
                            Ok(false)
                        }
                    }
                });
                if let Some(e) = stop {
                    return Err(e);
                }
                res.map_err(read_err)
            }
        }
    }
}

/// `raw` without its aux data (keeping the `RG` field with `keep_rg`), into `out`.
fn strip_aux(raw: &[u8], keep_rg: bool, out: &mut Vec<u8>) {
    let aux = raw.aux();
    let aux_off = raw.len() - aux.len();
    out.clear();
    out.extend_from_slice(&raw[..aux_off]);
    if keep_rg
        && let Ok(Some(s)) = aux_get(aux, *b"RG")
        && let Some(e) = skip_aux(aux, s)
    {
        out.extend_from_slice(&aux[s - 2..e]);
    }
}
