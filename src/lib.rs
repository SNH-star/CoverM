pub mod bam_generator;
pub mod bam_reads;
pub mod cli;
pub mod contig;
pub mod coverage_printer;
pub mod coverage_takers;
pub mod external_command_checker;
pub mod filter;
pub mod genes;
pub mod genome;
pub mod genome_exclusion;
pub mod genome_parsing;
pub mod genomes_and_contigs;
pub mod mapping_index_maintenance;
pub mod mapping_parameters;
pub mod mosdepth_genome_coverage_estimators;
pub mod shard_bam_reader;
pub mod strobealign_aemb;

use rust_htslib::bam::record::Record;
use std::sync::Arc;

extern crate bio;
#[macro_use]
extern crate log;

extern crate env_logger;
extern crate nix;
extern crate rand;
extern crate rust_htslib;
extern crate tempdir;
extern crate tempfile;
#[macro_use]
extern crate serde;
extern crate clap;
extern crate clap_complete;
#[macro_use]
extern crate lazy_static;
extern crate bird_tool_utils;
extern crate bird_tool_utils_man;
extern crate csv;
extern crate galah;
extern crate needletail;
extern crate roff;
extern crate version_compare;

pub const CONCATENATED_FASTA_FILE_SEPARATOR: &str = "~";

pub const AUTHOR: &str =
    "Ben J. Woodcroft, Centre for Microbiome Research, School of Biomedical Sciences, Faculty of Health, Queensland University of Technology";
pub const AUTHOR_AND_EMAIL: &str =
    "Ben J. Woodcroft, Centre for Microbiome Research, School of Biomedical Sciences, Faculty of Health, Queensland University of Technology <benjwoodcroft near gmail.com>";

#[derive(PartialEq, Debug, Clone)]
pub struct ReadsMapped {
    num_mapped_reads: u64,
    num_reads: u64,
}

#[derive(Clone, Debug)]
pub struct FlagFilter {
    pub include_improper_pairs: bool,
    pub include_supplementary: bool,
    pub include_secondary: bool,
}

impl FlagFilter {
    pub fn passes(&self, record: &Record) -> bool {
        if !self.include_secondary && record.is_secondary() {
            return false;
        }
        if !self.include_supplementary && record.is_supplementary() {
            return false;
        }
        if !self.include_improper_pairs && !record.is_proper_pair() {
            return false;
        }
        true
    }
}

pub struct OutputWriter {
    // Buffered for both files and stdout: output is written in many small pieces
    // (one per field), and an unbuffered writer turns each into a write syscall.
    // Flushed, with errors checked, by CoveragePrinter::finalise_printing.
    pub output_file: Option<Arc<std::sync::Mutex<std::io::BufWriter<std::fs::File>>>>,
    stdout_buf: Option<Arc<std::sync::Mutex<std::io::BufWriter<std::io::Stdout>>>>,
}

impl OutputWriter {
    pub fn generate(file_path_opt: Option<&str>) -> OutputWriter {
        debug!("Generating output writer from path {file_path_opt:?}");
        match file_path_opt {
            Some(file_path) => {
                if file_path == "-" {
                    info!("Outputing to STDOUT");
                    OutputWriter {
                        output_file: None,
                        stdout_buf: Some(Arc::new(std::sync::Mutex::new(
                            std::io::BufWriter::with_capacity(64 * 1024, std::io::stdout()),
                        ))),
                    }
                } else {
                    let path = std::path::Path::new(&file_path);
                    info!("Writing output to file: {file_path}");
                    OutputWriter {
                        output_file: Some(Arc::new(std::sync::Mutex::new(
                            std::io::BufWriter::with_capacity(
                                64 * 1024,
                                std::fs::File::create(path).unwrap_or_else(|_| {
                                    panic!("Failed to create output file: {}", file_path)
                                }),
                            ),
                        ))),
                        stdout_buf: None,
                    }
                }
            }
            None => {
                debug!("Outputing to STDOUT");
                OutputWriter {
                    output_file: None,
                    stdout_buf: Some(Arc::new(std::sync::Mutex::new(
                        std::io::BufWriter::with_capacity(64 * 1024, std::io::stdout()),
                    ))),
                }
            }
        }
    }
}

impl std::io::Write for OutputWriter {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match &mut self.output_file {
            Some(f) => f.lock().expect("failed to unlock output file").write(buf),
            None => match &mut self.stdout_buf {
                Some(s) => s.lock().expect("failed to unlock stdout buffer").write(buf),
                None => std::io::stdout().write(buf),
            },
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match &mut self.output_file {
            Some(f) => f.lock().expect("failed to unlock output file").flush(),
            None => match &mut self.stdout_buf {
                Some(s) => s.lock().expect("failed to unlock stdout buffer").flush(),
                None => std::io::stdout().flush(),
            },
        }
    }
}

impl Clone for OutputWriter {
    fn clone(&self) -> OutputWriter {
        OutputWriter {
            output_file: self.output_file.as_ref().cloned(),
            stdout_buf: self.stdout_buf.as_ref().cloned(),
        }
    }
}

/// Returns true if any estimator in `estimators` uses per-read NM edit distance
/// (either `MeanGenomeCoverageEstimator { exclude_mismatches: true, .. }` or
/// `AverageIdentityEstimator`). Skipping `nm(&record)` when false avoids an
/// FFI aux-tag linear scan on every mapped read.
pub(crate) fn estimators_need_nm(
    estimators: &[mosdepth_genome_coverage_estimators::CoverageEstimator],
) -> bool {
    estimators.iter().any(|e| {
        matches!(
            e,
            mosdepth_genome_coverage_estimators::CoverageEstimator::MeanGenomeCoverageEstimator {
                exclude_mismatches: true,
                ..
            } | mosdepth_genome_coverage_estimators::CoverageEstimator::AverageIdentityEstimator { .. }
        )
    })
}

/// Zero-allocation CIGAR traversal directly over htslib's packed `u32` CIGAR
/// array (`op = c & 0xF`, `len = c >> 4`). Updates `ups_and_downs` delta array
/// and returns `(aligned_len, indels)` matching `Cigar` enum traversal identically.
#[inline]
pub(crate) fn apply_raw_cigar(
    raw_cigar: &[u32],
    start_pos: usize,
    ups_and_downs: &mut [i32],
) -> (u64, u64) {
    let mut cursor = start_pos;
    let mut aligned_len: u64 = 0;
    let mut indels: u64 = 0;
    let contig_len = ups_and_downs.len();
    for &c in raw_cigar {
        let op = c & 0xF;
        let len = (c >> 4) as usize;
        match op {
            // 0 = M, 7 = '=', 8 = X
            0 | 7 | 8 => {
                if cursor < contig_len {
                    ups_and_downs[cursor] += 1;
                }
                let final_pos = cursor + len;
                if final_pos < contig_len {
                    ups_and_downs[final_pos] -= 1;
                }
                cursor = final_pos;
                aligned_len += len as u64;
            }
            // 2 = D
            2 => {
                cursor += len;
                indels += len as u64;
                aligned_len += len as u64;
            }
            // 3 = N (RefSkip)
            3 => {
                cursor += len;
            }
            // 1 = I
            1 => {
                indels += len as u64;
                aligned_len += len as u64;
            }
            // 4 = S, 5 = H, 6 = P
            _ => {}
        }
    }
    (aligned_len, indels)
}

// Verbose to do this many times throughout the code so making a function to
// abstract.
fn nm(record: &rust_htslib::bam::Record) -> u64 {
    match record.aux("NM".as_bytes()) {
        Ok(value) => match value {
            rust_htslib::bam::record::Aux::U8(v) => v as u64,
            rust_htslib::bam::record::Aux::U16(v) => v as u64,
            rust_htslib::bam::record::Aux::U32(v) => v as u64,
            rust_htslib::bam::record::Aux::I8(v) => v.max(0) as u64,
            rust_htslib::bam::record::Aux::I16(v) => v.max(0) as u64,
            rust_htslib::bam::record::Aux::I32(v) => v.max(0) as u64,
            _ => panic!(
                "Unexpected data type of NM aux tag, found {:?} from record {:?}",
                value, record
            ),
        },
        Err(e) => {
            panic!(
                "Mapping record encountered that does not have an 'NM' \
                        auxiliary tag in the SAM/BAM format. This is required \
                        to work out some coverage statistics. Error was {}",
                e
            )
        }
    }
}

fn aux_as(record: &rust_htslib::bam::Record) -> i64 {
    match record.aux("AS".as_bytes()) {
        Ok(value) => match value {
            rust_htslib::bam::record::Aux::U8(v) => v as i64,
            rust_htslib::bam::record::Aux::U16(v) => v as i64,
            rust_htslib::bam::record::Aux::U32(v) => v as i64,
            rust_htslib::bam::record::Aux::I8(v) => v as i64,
            rust_htslib::bam::record::Aux::I16(v) => v as i64,
            rust_htslib::bam::record::Aux::I32(v) => v as i64,
            _ => panic!("Unexpected data type of AS aux tag, found {:?}", value),
        },
        Err(e) => {
            panic!(
                "Mapping record encountered that does not have an 'AS' \
                        auxiliary tag in the SAM/BAM format. This is required \
                        for ranking pairs of alignments. Error was {}",
                e
            )
        }
    }
}
