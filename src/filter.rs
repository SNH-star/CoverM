use std::collections::HashMap;
use std::str;

use nm;
use FlagFilter;

use rust_htslib::bam;
#[cfg(test)]
use rust_htslib::bam::record::Cigar;
use rust_htslib::bam::Read;
use rust_htslib::errors::Result as HtslibResult;

const MAPQ_UNAVAILABLE: u8 = 255;

pub struct ReferenceSortedBamFilter {
    first_set: HashMap<Box<[u8]>, bam::Record>,
    current_reference: i32,
    known_next_read: Option<bam::Record>,
    pub reader: bam::Reader,
    filter_single_reads: bool,
    min_aligned_length_single: u32,
    min_percent_identity_single: f32,
    min_aligned_percent_single: f32,
    min_mapq_single: u8, // 255 indicates no filtering
    filter_pairs: bool,
    min_aligned_length_pair: u32,
    min_percent_identity_pair: f32,
    min_aligned_percent_pair: f32,
    pub num_detected_primary_alignments: u64,
    flag_filters: FlagFilter,
    filter_out: bool, // true if we are filtering out reads
}

impl ReferenceSortedBamFilter {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        reader: bam::Reader,
        flag_filters: FlagFilter,
        min_aligned_length_single: u32,
        min_percent_identity_single: f32,
        min_aligned_percent_single: f32,
        min_mapq_single: u8,
        min_aligned_length_pair: u32,
        min_percent_identity_pair: f32,
        min_aligned_percent_pair: f32,
        filter_out: bool,
    ) -> ReferenceSortedBamFilter {
        let filtering_single_initial = min_aligned_length_single > 0
            || min_percent_identity_single > 0.0
            || min_aligned_percent_single > 0.0;
        let filtering_pairs_initial = min_aligned_length_pair > 0
            || min_percent_identity_pair > 0.0
            || min_aligned_percent_pair > 0.0;
        // MAPQ filtering is only applied if the MAPQ is not 255.
        // MAPQ filtering doesn't require both single and pair filtering to be enabled, but at least one of them
        let filtering_single = filtering_single_initial
            || (!filtering_pairs_initial && min_mapq_single != MAPQ_UNAVAILABLE);
        // When MAPQ filtering is enabled, filter pairs if we are filtering out proper pairs
        let filtering_pairs = filtering_pairs_initial
            || ((!filtering_single || !flag_filters.include_improper_pairs)
                && min_mapq_single != MAPQ_UNAVAILABLE);
        debug!("filtering_single: {filtering_single}, filtering_pairs: {filtering_pairs}");

        ReferenceSortedBamFilter {
            first_set: HashMap::new(),
            current_reference: -1,
            known_next_read: None,
            reader,
            filter_single_reads: filtering_single,
            min_aligned_length_single,
            min_percent_identity_single,
            min_aligned_percent_single,
            min_mapq_single,
            filter_pairs: filtering_pairs,
            min_aligned_length_pair,
            min_percent_identity_pair,
            min_aligned_percent_pair,
            num_detected_primary_alignments: 0,
            flag_filters,
            filter_out,
        }
    }
}

impl ReferenceSortedBamFilter {
    pub fn read(&mut self, record: &mut bam::record::Record) -> Option<HtslibResult<()>> {
        // if doing only singles, remove filter them and return
        if self.filter_single_reads && !self.filter_pairs {
            loop {
                let res = self.reader.read(record);
                if res.is_none() {
                    return res;
                }
                if !record.is_supplementary() && !record.is_secondary() {
                    self.num_detected_primary_alignments += 1;
                }
                if record.is_unmapped() && !self.filter_out {
                    return res;
                }
                let passes_filter1 = !record.is_unmapped()
                    && (self.flag_filters.include_supplementary || !record.is_supplementary())
                    && (self.flag_filters.include_secondary || !record.is_secondary())
                    && (self.flag_filters.include_improper_pairs || record.is_proper_pair());
                if passes_filter1 {
                    let passes_filter2 = single_read_passes_filter(
                        record,
                        self.min_aligned_length_single,
                        self.min_percent_identity_single,
                        self.min_aligned_percent_single,
                        self.min_mapq_single,
                    );
                    if passes_filter2 == self.filter_out {
                        return res;
                    }
                } else if !self.filter_out
                    && !record.is_unmapped()
                    && !record.is_supplementary()
                    && !record.is_secondary()
                    && !self.flag_filters.include_improper_pairs
                    && !record.is_proper_pair()
                {
                    return res;
                }
                // else this read shall not pass, try another
            }
        } else if self.known_next_read.is_none() {
            // else doing pairs, so do as before except maybe filter out single reads too
            while self.reader.read(record) == Some(Ok(())) {
                debug!("record: {record:?}");

                debug!(
                    "passed flags, {} {} {}",
                    record.is_secondary(),
                    record.is_supplementary(),
                    !record.is_proper_pair()
                );

                if !record.is_supplementary() && !record.is_secondary() {
                    self.num_detected_primary_alignments += 1;
                }

                if record.is_unmapped() && !self.filter_out {
                    return Some(Ok(()));
                }

                // TODO: make usage ensure flag_filtering when mapping
                if record.is_secondary() || record.is_supplementary() {
                    continue;
                }
                if !record.is_proper_pair() {
                    if self.filter_out {
                        continue;
                    } else {
                        return Some(Ok(()));
                    }
                }

                // if a new reference ID is encountered, instantiate a new first read set
                if record.tid() != self.current_reference {
                    if !self.first_set.is_empty() {
                        warn!(
                            "After processing reference tid '{}', there were pairs \
                               of reads marked as proper, but appear to be improperly \
                               mapped since only one read was found mapping to this \
                               reference",
                            self.current_reference
                        );
                    }
                    self.current_reference = record.tid();
                    self.first_set.clear();
                    if self.first_set.capacity() > 4096 {
                        self.first_set.shrink_to(1024);
                    }
                }

                match self.first_set.remove(record.qname()) {
                    None => {
                        if record.mtid() == self.current_reference {
                            // add to first read set
                            let qname_box: Box<[u8]> = record.qname().into();
                            self.first_set.insert(qname_box, record.clone());
                        // continue the loop without returning as we need to see the second record
                        }
                        // pairs from different contigs are ignored.
                        else {
                            warn!(
                                "Found a mapping record marked as being a proper pair, \
                                 but mtid != tid, indicating it was an improper pair. Record was {record:?} with name {:?}",
                                str::from_utf8(record.qname()).unwrap_or("<invalid-utf8>")
                            );
                        }
                    }
                    Some(mut record1) => {
                        // Compute NM and aligned lengths once per mate, reusing across
                        // single-read and paired-read checks when both are active.
                        let passes_filter = pair_and_singles_pass_filter(
                            &record1,
                            record,
                            self.filter_single_reads,
                            self.min_aligned_length_single,
                            self.min_percent_identity_single,
                            self.min_aligned_percent_single,
                            self.min_mapq_single,
                            self.min_aligned_length_pair,
                            self.min_percent_identity_pair,
                            self.min_aligned_percent_pair,
                        );
                        if passes_filter == self.filter_out {
                            debug!("Read pair passed QC");
                            std::mem::swap(record, &mut record1);
                            self.known_next_read = Some(record1);
                            debug!("Returning..");
                            return Some(Ok(()));
                        } else {
                            debug!("Read pair did not pass QC");
                        }
                    }
                }
            }

            // No more records, we are finished.
            None
        } else {
            let next_rec = self.known_next_read.take().unwrap();
            *record = next_rec;
            Some(Ok(()))
        }
    }

    pub fn set_threads(&mut self, n_threads: usize) {
        if n_threads > 1 {
            self.reader.set_threads(n_threads - 1).unwrap();
        }
    }
}

fn single_read_passes_filter(
    record: &bam::Record,
    min_aligned_length_single: u32,
    min_percent_identity_single: f32,
    min_aligned_percent_single: f32,
    min_mapq_single: u8,
) -> bool {
    if min_mapq_single != MAPQ_UNAVAILABLE
        && (record.mapq() < min_mapq_single || record.mapq() == MAPQ_UNAVAILABLE)
    {
        return false;
    }

    let (aligned, alignment_columns) = aligned_lengths(record);
    if aligned < min_aligned_length_single {
        return false;
    }
    if min_aligned_percent_single > 0.0 {
        let seq_len = record.seq_len();
        if seq_len == 0 || (aligned as f32 / seq_len as f32) < min_aligned_percent_single {
            return false;
        }
    }
    if min_percent_identity_single > 0.0 {
        let edit_distance1 = nm(record);
        if alignment_columns == 0
            || (1.0 - edit_distance1 as f32 / alignment_columns as f32)
                < min_percent_identity_single
        {
            return false;
        }
    }
    true
}

/// Returns (aligned read bases, alignment columns) for a record using zero-alloc
/// raw CIGAR decoding (`op = c & 0xF`, `len = c >> 4`).
///
/// Aligned read bases count only bases from the read itself (M, I, =, X), so
/// they never exceed the read length; these are used for the minimum aligned
/// length and aligned percent thresholds. Alignment columns additionally
/// include deleted reference bases (D), which matches how NM counts edits, and
/// are used as the denominator for percent identity.
#[inline]
fn aligned_lengths(record: &bam::Record) -> (u32, u32) {
    let mut aligned: u32 = 0;
    let mut deleted: u32 = 0;
    for &c in record.raw_cigar() {
        let op = c & 0xF;
        let len = c >> 4;
        match op {
            // 0 = M, 1 = I, 7 = '=', 8 = X
            0 | 1 | 7 | 8 => aligned += len,
            // 2 = D
            2 => deleted += len,
            _ => {}
        }
    }
    (aligned, aligned + deleted)
}

#[allow(clippy::too_many_arguments)]
fn pair_and_singles_pass_filter(
    record1: &bam::Record,
    record2: &bam::Record,
    filter_single_reads: bool,
    min_aligned_length_single: u32,
    min_percent_identity_single: f32,
    min_aligned_percent_single: f32,
    min_mapq_single: u8,
    min_aligned_length_pair: u32,
    min_percent_identity_pair: f32,
    min_aligned_percent_pair: f32,
) -> bool {
    if min_mapq_single != MAPQ_UNAVAILABLE
        && (record1.mapq() < min_mapq_single
            || record2.mapq() < min_mapq_single
            || record1.mapq() == MAPQ_UNAVAILABLE
            || record2.mapq() == MAPQ_UNAVAILABLE)
    {
        return false;
    }

    let (aligned1, cols1) = aligned_lengths(record1);
    let (aligned2, cols2) = aligned_lengths(record2);
    let seq_len1 = record1.seq_len();
    let seq_len2 = record2.seq_len();

    let need_nm = (filter_single_reads && min_percent_identity_single > 0.0)
        || min_percent_identity_pair > 0.0;
    let (edit1, edit2) = if need_nm {
        (nm(record1), nm(record2))
    } else {
        (0, 0)
    };

    if filter_single_reads {
        if aligned1 < min_aligned_length_single || aligned2 < min_aligned_length_single {
            return false;
        }
        if min_aligned_percent_single > 0.0
            && (seq_len1 == 0
                || seq_len2 == 0
                || (aligned1 as f32 / seq_len1 as f32) < min_aligned_percent_single
                || (aligned2 as f32 / seq_len2 as f32) < min_aligned_percent_single)
        {
            return false;
        }
        if min_percent_identity_single > 0.0
            && (cols1 == 0
                || cols2 == 0
                || 1.0 - (edit1 as f32 / cols1 as f32) < min_percent_identity_single
                || 1.0 - (edit2 as f32 / cols2 as f32) < min_percent_identity_single)
        {
            return false;
        }
    }

    let aligned = aligned1 + aligned2;
    let alignment_columns = cols1 + cols2;
    if aligned < min_aligned_length_pair {
        return false;
    }
    if min_aligned_percent_pair > 0.0 {
        let total_seq = seq_len1 + seq_len2;
        if total_seq == 0 || (aligned as f32 / total_seq as f32) < min_aligned_percent_pair {
            return false;
        }
    }
    if min_percent_identity_pair > 0.0
        && (alignment_columns == 0
            || 1.0 - ((edit1 + edit2) as f32 / alignment_columns as f32)
                < min_percent_identity_pair)
    {
        return false;
    }
    true
}

#[cfg(test)]
fn read_pair_passes_filter(
    record1: &bam::Record,
    record2: &bam::Record,
    min_aligned_length_pair: u32,
    min_percent_identity_pair: f32,
    min_aligned_percent_pair: f32,
    min_mapq_single: u8,
) -> bool {
    pair_and_singles_pass_filter(
        record1,
        record2,
        false,
        0,
        0.0,
        0.0,
        min_mapq_single,
        min_aligned_length_pair,
        min_percent_identity_pair,
        min_aligned_percent_pair,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hello_world() {
        let reader =
            bam::Reader::from_path("tests/data/7seqs.reads_for_seq1_and_seq2.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            90,
            0.99,
            0.0,
            true,
        );
        let queries = vec![
            "9", "9", "12", "12", "7", "7", "11", "11", "10", "10", "8", "8", "4", "4", "6", "6",
            "1", "1", "2", "2", "3", "3", "5", "5",
        ];
        let mut record = bam::record::Record::new();
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
        assert!(sorted.read(&mut record).is_none())
    }

    #[test]
    fn test_hello_world_inverse() {
        let reader =
            bam::Reader::from_path("tests/data/7seqs.reads_for_seq1_and_seq2.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            90,
            0.99,
            0.0,
            false,
        );
        let queries: Vec<&str> = vec![];
        let mut record = bam::record::Record::new();
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
        assert!(sorted.read(&mut record).is_none())
    }

    #[test]
    fn test_one_bad_read() {
        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            250,
            0.995,
            0.0,
            true,
        ); // perc too high
        let queries = vec!["2", "2", "3", "3"];
        let mut record = bam::record::Record::new();
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }

        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            300,
            0.98,
            0.0,
            true,
        ); // aligned length too high
        let queries = vec!["2", "2", "3", "3"];
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }

        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.with_extra.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            0,
            0.98,
            0.94,
            true,
        ); // aligned percent too high
        let queries = vec!["2", "2", "3", "3"];
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }

        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            299,
            0.98,
            0.0,
            true,
        );
        let queries = vec!["1", "1", "2", "2"];
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_one_bad_read_inverse() {
        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            250,
            0.995,
            0.0,
            false,
        ); // perc too high
        let queries = vec!["1", "1"];
        let mut record = bam::record::Record::new();
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }

        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            300,
            0.98,
            0.0,
            false,
        ); // aligned length too high
        let queries = vec!["1", "1"];
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }

        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.with_extra.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            0,
            0.98,
            0.94,
            false,
        ); // aligned percent too high
        let queries = vec!["1", "1"];
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }

        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.0,
            0.0,
            0,
            299,
            0.98,
            0.0,
            false,
        );
        let queries: Vec<&str> = vec![];
        for i in queries {
            println!("query: {i}");
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_filter_single_reads() {
        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: true,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.99,
            0.0,
            0,
            0,
            0.0,
            0.0,
            true,
        ); // perc too high
        assert!(sorted.filter_single_reads);
        assert!(!sorted.filter_pairs);
        let queries = vec!["2", "3", "4", "1"];
        let mut record = bam::record::Record::new();
        println!("query: {queries:?}");
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_filter_single_reads_inverse() {
        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: true,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.99,
            0.0,
            0,
            0,
            0.0,
            0.0,
            false,
        ); // perc too high
        assert!(sorted.filter_single_reads);
        assert!(!sorted.filter_pairs);
        let queries = vec!["1"];
        let mut record = bam::record::Record::new();
        println!("query: {queries:?}");
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_filter_single_and_paired_reads() {
        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.95,
            0.0,
            0,
            300,
            0.0,
            0.0,
            true,
        ); // perc OK, but pair fails on length
        assert!(sorted.filter_single_reads);
        assert!(sorted.filter_pairs);
        let queries = vec!["2", "2", "3", "3", "4", "4"];
        let mut record = bam::record::Record::new();
        println!("query: {queries:?}");
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_filter_single_and_paired_reads_inverse() {
        let reader = bam::Reader::from_path("tests/data/2seqs.bad_read.1.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            0,
            0.95,
            0.0,
            0,
            300,
            0.0,
            0.0,
            false,
        ); // perc OK, but pair fails on length
        assert!(sorted.filter_single_reads);
        assert!(sorted.filter_pairs);
        let queries = vec!["1", "1"];
        let mut record = bam::record::Record::new();
        println!("query: {queries:?}");
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_first_encountered_read_having_negative_insert_length() {
        // Rare, I think.
        let reader = bam::Reader::from_path("tests/data/eg2.bam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: false,
                include_secondary: false,
                include_supplementary: false,
            },
            // 1 base required from reads mapped in proper pair, all pass.
            0,
            0.0,
            0.0,
            0,
            1,
            0.0,
            0.0,
            true,
        );
        assert!(!sorted.filter_single_reads);
        assert!(sorted.filter_pairs);
        let mut num_passing: u64 = 0;
        let mut record = bam::record::Record::new();
        while sorted.read(&mut record) == Some(Ok(())) {
            num_passing += 1;
        }
        assert_eq!(11192, num_passing);
    }

    #[test]
    fn test_mapq_filtering_single_reads_no_bads() {
        let reader = bam::Reader::from_path("tests/data/mapq_test.sam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: true,
                include_secondary: false,
                include_supplementary: false,
            },
            // 1 base required from reads mapped in proper pair, all pass.
            0,
            0.0,
            0.0,
            1,
            0,
            0.0,
            0.0,
            true,
        );
        assert!(sorted.filter_single_reads);
        assert!(!sorted.filter_pairs);
        let queries = vec!["1", "1", "2", "2"];
        let mut record = bam::record::Record::new();
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_mapq_filtering_single_reads_single_bad() {
        let reader = bam::Reader::from_path("tests/data/mapq_test.sam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: true,
                include_secondary: false,
                include_supplementary: false,
            },
            // 1 base required from reads mapped in proper pair, all pass.
            0,
            0.0,
            0.0,
            51,
            0,
            0.0,
            0.0,
            true,
        );
        assert!(sorted.filter_single_reads);
        assert!(!sorted.filter_pairs);
        let queries = vec!["1", "2", "2"];
        let mut record = bam::record::Record::new();
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    #[test]
    fn test_mapq_filtering_pairs_one_bad() {
        let reader = bam::Reader::from_path("tests/data/mapq_test.sam").unwrap();
        let mut sorted = ReferenceSortedBamFilter::new(
            reader,
            FlagFilter {
                include_improper_pairs: true,
                include_secondary: false,
                include_supplementary: false,
            },
            // 1 base required from reads mapped in proper pair, all pass.
            0,
            0.0,
            0.0,
            51,
            1,
            0.0,
            0.0,
            true,
        );
        assert!(!sorted.filter_single_reads);
        assert!(sorted.filter_pairs);
        let queries = vec!["2", "2"]; // Only the first of the first pair passes, so both removed
        let mut record = bam::record::Record::new();
        for i in queries {
            sorted.read(&mut record).expect("").expect("");
            assert_eq!(i, str::from_utf8(record.qname()).unwrap());
        }
    }

    /// A 10bp read aligned as 5M2D5M with NM:2, i.e. a 2bp deletion
    /// relative to the reference and otherwise identical.
    fn read_with_deletion(qname: &[u8]) -> bam::Record {
        use rust_htslib::bam::record::{Aux, CigarString};
        let mut record = bam::Record::new();
        record.set(
            qname,
            Some(&CigarString(vec![
                Cigar::Match(5),
                Cigar::Del(2),
                Cigar::Match(5),
            ])),
            b"ACGTACGTAC",
            &[30; 10],
        );
        record.set_mapq(60);
        record.push_aux(b"NM", Aux::U8(2)).unwrap();
        record
    }

    #[test]
    fn test_aligned_lengths_exclude_deletions() {
        let record = read_with_deletion(b"r1");
        assert_eq!((10, 12), aligned_lengths(&record));
    }

    #[test]
    fn test_single_read_with_deletion_aligned_percent_not_over_100() {
        let record = read_with_deletion(b"r1");
        // Aligned length is 10 (deletions don't count towards read bases)
        assert!(single_read_passes_filter(&record, 10, 0.0, 0.0, 0));
        assert!(!single_read_passes_filter(&record, 11, 0.0, 0.0, 0));
        // Aligned percent is exactly 100%, not 120%
        assert!(single_read_passes_filter(&record, 0, 0.0, 1.0, 0));
        assert!(!single_read_passes_filter(&record, 0, 0.0, 1.01, 0));
        // Percent identity is 1 - 2/12 = 0.8333 (deletions count as columns)
        assert!(single_read_passes_filter(&record, 0, 0.83, 0.0, 0));
        assert!(!single_read_passes_filter(&record, 0, 0.84, 0.0, 0));
    }

    #[test]
    fn test_read_pair_with_deletion_consistent_with_single() {
        let record1 = read_with_deletion(b"r1");
        let record2 = read_with_deletion(b"r1");
        // Aligned length 20, aligned percent 100%
        assert!(read_pair_passes_filter(&record1, &record2, 20, 0.0, 0.0, 0));
        assert!(!read_pair_passes_filter(
            &record1, &record2, 21, 0.0, 0.0, 0
        ));
        assert!(read_pair_passes_filter(&record1, &record2, 0, 0.0, 1.0, 0));
        assert!(!read_pair_passes_filter(
            &record1, &record2, 0, 0.0, 1.01, 0
        ));
        // Percent identity is 1 - 4/24 = 0.8333, same as for each single read
        assert!(read_pair_passes_filter(&record1, &record2, 0, 0.83, 0.0, 0));
        assert!(!read_pair_passes_filter(
            &record1, &record2, 0, 0.84, 0.0, 0
        ));
    }
}
