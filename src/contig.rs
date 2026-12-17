use std;

use rust_htslib::bam;

use bam_generator::*;
use coverage_takers::*;
use mosdepth_genome_coverage_estimators::*;
use nm;
use FlagFilter;
use ReadsMapped;

/// Parallel multi-BAM variant of `contig_coverage` for `Send` BAM-file generators.
/// Processes multiple BAMs concurrently with a bounded worker pool while replaying
/// results into `coverage_taker` in exact original BAM order (byte-identical output).
pub fn contig_coverage_parallel<
    R: NamedBamReader,
    G: NamedBamReaderGenerator<R> + Send,
    T: CoverageTaker,
>(
    bam_readers: Vec<G>,
    coverage_taker: &mut T,
    coverage_estimators: &mut Vec<CoverageEstimator>,
    print_zero_coverage_contigs: bool,
    flag_filters: &FlagFilter,
    threads: u16,
) -> Vec<ReadsMapped> {
    let num_bams = bam_readers.len();
    if num_bams <= 1 || threads <= 1 {
        return contig_coverage(
            bam_readers,
            coverage_taker,
            coverage_estimators,
            print_zero_coverage_contigs,
            flag_filters,
            threads,
        );
    }

    let total_threads = threads as usize;
    // A single BAM saturates up to ~8 BGZF threads; only fan out across multiple
    // BAMs when enough threads are available (>= 16) so each worker still gets
    // ~8 threads and avoids low-concurrency BGZF stalls and extra buffering RAM.
    let num_workers = (total_threads / 8).min(num_bams);
    if num_workers <= 1 {
        return contig_coverage(
            bam_readers,
            coverage_taker,
            coverage_estimators,
            print_zero_coverage_contigs,
            flag_filters,
            threads,
        );
    }
    let threads_per_worker = (total_threads / num_workers).max(1) as u16;
    debug!(
        "Processing {} BAM files in parallel with {} workers ({} threads/worker)",
        num_bams, num_workers, threads_per_worker
    );

    let queue: std::sync::Mutex<std::collections::VecDeque<(usize, G)>> =
        std::sync::Mutex::new(bam_readers.into_iter().enumerate().collect());
    let results: std::sync::Mutex<Vec<Option<(RecordedCoverageTaker, ReadsMapped)>>> =
        std::sync::Mutex::new((0..num_bams).map(|_| None).collect());

    std::thread::scope(|s| {
        for _ in 0..num_workers {
            let queue_ref = &queue;
            let results_ref = &results;
            let base_estimators = coverage_estimators.clone();
            s.spawn(move || loop {
                let item = {
                    let mut q = queue_ref.lock().unwrap();
                    q.pop_front()
                };
                let (idx, bam_gen) = match item {
                    Some(v) => v,
                    None => break,
                };
                let mut local_estimators = base_estimators.clone();
                let mut recorder = RecordedCoverageTaker::new();
                let mut rm = contig_coverage(
                    vec![bam_gen],
                    &mut recorder,
                    &mut local_estimators,
                    print_zero_coverage_contigs,
                    flag_filters,
                    threads_per_worker,
                );
                let reads_mapped = rm.pop().expect("Expected 1 ReadsMapped per BAM");
                let mut res = results_ref.lock().unwrap();
                res[idx] = Some((recorder, reads_mapped));
            });
        }
    });

    let mut reads_mapped_vector = Vec::with_capacity(num_bams);
    for slot in results.into_inner().unwrap() {
        let (recorder, reads_mapped) = slot.expect("Missing parallel BAM result");
        recorder.replay_into(coverage_taker);
        reads_mapped_vector.push(reads_mapped);
    }
    reads_mapped_vector
}

pub fn contig_coverage<R: NamedBamReader, G: NamedBamReaderGenerator<R>, T: CoverageTaker>(
    bam_readers: Vec<G>,
    coverage_taker: &mut T,
    coverage_estimators: &mut Vec<CoverageEstimator>,
    print_zero_coverage_contigs: bool,
    flag_filters: &FlagFilter,
    threads: u16,
) -> Vec<ReadsMapped> {
    let mut reads_mapped_vector = vec![];
    for bam_generator in bam_readers {
        let mut bam_generated = bam_generator.start();
        bam_generated.set_threads(threads as usize);

        let stoit_name = &(bam_generated.name().to_string());
        coverage_taker.start_stoit(stoit_name);
        let mut record: bam::record::Record = bam::record::Record::new();
        let mut last_tid: i32 = -2; // no such tid in a real BAM file
        let mut ups_and_downs: Vec<i32> = Vec::new();
        let header = bam_generated.header().clone();
        let target_names = header.target_names();

        let mut num_mapped_reads_total: u64 = 0;
        let mut num_mapped_reads_in_current_contig: u64 = 0;
        let mut total_indels_in_current_contig: u64 = 0;
        let mut total_edit_distance_in_current_contig: u64 = 0;
        let mut sum_identity_in_current_contig: f64 = 0.0;

        let mut process_previous_contigs =
            |last_tid,
             tid,
             coverage_estimators: &mut Vec<CoverageEstimator>,
             ups_and_downs: &[i32],
             num_mapped_reads_in_current_contig,
             total_edit_distance_in_current_contig: u64,
             total_indels_in_current_contig: u64,
             sum_identity_in_current_contig: &mut f64,
             num_mapped_reads_total: &mut u64| {
                if last_tid != -2 {
                    debug!(
                        "Found {num_mapped_reads_in_current_contig} reads mapped to tid {last_tid}, with total edit \
                        distance {total_edit_distance_in_current_contig} and {total_indels_in_current_contig} indels"
                    );
                    CoverageEstimator::add_contig_to_estimators(
                        coverage_estimators,
                        ups_and_downs,
                        num_mapped_reads_in_current_contig,
                        total_edit_distance_in_current_contig
                            .saturating_sub(total_indels_in_current_contig),
                        *sum_identity_in_current_contig,
                    );
                    let coverages: Vec<f32> = coverage_estimators
                        .iter_mut()
                        .map(|estimator| estimator.calculate_coverage(&[0]))
                        .collect();
                    let has_nonzero_coverage = coverages.iter().any(|&coverage| coverage > 0.0);
                    debug!("Found coverages {coverages:?}");
                    debug!("Found nonzero coverage?: {has_nonzero_coverage}");
                    if has_nonzero_coverage {
                        *num_mapped_reads_total += num_mapped_reads_in_current_contig;
                    }
                    if print_zero_coverage_contigs || has_nonzero_coverage {
                        coverage_taker.start_entry(
                            last_tid as usize,
                            std::str::from_utf8(target_names[last_tid as usize]).unwrap(),
                        );
                        for (coverage, estimator) in
                            coverages.into_iter().zip(coverage_estimators.iter_mut())
                        {
                            estimator.print_coverage(coverage, coverage_taker);
                        }
                        coverage_taker.finish_entry();
                    }
                    // Reset coverage estimators
                    for estimator in coverage_estimators.iter_mut() {
                        estimator.setup();
                    }
                    *sum_identity_in_current_contig = 0.0;
                }
                if print_zero_coverage_contigs {
                    print_previous_zero_coverage_contigs(
                        match last_tid {
                            -2 => -1,
                            _ => last_tid,
                        },
                        tid,
                        coverage_estimators,
                        &target_names,
                        coverage_taker,
                        &header,
                    );
                }
            };

        // for record in records
        loop {
            match bam_generated.read(&mut record) {
                None => {
                    break;
                }
                Some(Ok(())) => {}
                Some(e) => {
                    panic!("Error reading BAM record: {:?}", e)
                }
            }

            trace!("Starting with a new read.. {record:?}");
            if !flag_filters.passes(&record) {
                trace!("Skipping read based on flag filtering");
                continue;
            }
            // if reference has changed, print the last record
            let tid = record.tid();
            if !record.is_unmapped() {
                // if mapped
                // if reference has changed, print the last record
                if tid != last_tid {
                    if tid < last_tid {
                        error!("BAM file appears to be unsorted. Input BAM files must be sorted by reference (i.e. by samtools sort)");
                        panic!("BAM file appears to be unsorted. Input BAM files must be sorted by reference (i.e. by samtools sort)");
                    }
                    process_previous_contigs(
                        last_tid,
                        tid,
                        coverage_estimators,
                        &ups_and_downs,
                        num_mapped_reads_in_current_contig,
                        total_edit_distance_in_current_contig,
                        total_indels_in_current_contig,
                        &mut sum_identity_in_current_contig,
                        &mut num_mapped_reads_total,
                    );
                    let target_len = header.target_len(tid as u32).expect("Corrupt BAM file?") as usize;
                    ups_and_downs.clear();
                    ups_and_downs.resize(target_len, 0);
                    debug!(
                        "Working on new reference {}",
                        std::str::from_utf8(target_names[tid as usize]).unwrap()
                    );
                    last_tid = tid;
                    num_mapped_reads_in_current_contig = 0;
                    total_edit_distance_in_current_contig = 0;
                    total_indels_in_current_contig = 0;
                    sum_identity_in_current_contig = 0.0;
                }

                let is_primary = !record.is_supplementary() && !record.is_secondary();
                if is_primary {
                    num_mapped_reads_in_current_contig += 1;
                }

                let (aligned_len, indels) = crate::apply_raw_cigar(
                    record.raw_cigar(),
                    record.pos() as usize,
                    &mut ups_and_downs,
                );
                total_indels_in_current_contig += indels;

                // Only scan the NM aux tag when an estimator actually uses mismatches or ANIr.
                if crate::estimators_need_nm(coverage_estimators) {
                    let edit = nm(&record);
                    total_edit_distance_in_current_contig += edit;
                    if is_primary && aligned_len > 0 {
                        sum_identity_in_current_contig +=
                            (aligned_len as f64 - edit as f64) / aligned_len as f64;
                    }
                }

                trace!("At end of loop")
            }
        }

        process_previous_contigs(
            last_tid,
            target_names.len() as i32,
            coverage_estimators,
            &ups_and_downs,
            num_mapped_reads_in_current_contig,
            total_edit_distance_in_current_contig,
            total_indels_in_current_contig,
            &mut sum_identity_in_current_contig,
            &mut num_mapped_reads_total,
        );

        let reads_mapped = ReadsMapped {
            num_mapped_reads: num_mapped_reads_total,
            num_reads: bam_generated.num_detected_primary_alignments(),
        };
        info!(
            "In sample '{}', found {} reads mapped out of {} total ({:.*}%)",
            stoit_name,
            reads_mapped.num_mapped_reads,
            reads_mapped.num_reads,
            2,
            (reads_mapped.num_mapped_reads * 100) as f64 / reads_mapped.num_reads as f64
        );
        reads_mapped_vector.push(reads_mapped);

        if bam_generated.num_detected_primary_alignments() == 0 {
            warn!(
                "No primary alignments were observed for sample {stoit_name} \
                   - perhaps something went wrong in the mapping?"
            );
        }

        bam_generated.finish();
    }
    reads_mapped_vector
}

fn print_previous_zero_coverage_contigs<T: CoverageTaker>(
    last_tid: i32,
    current_tid: i32,
    coverage_estimators: &[CoverageEstimator],
    target_names: &[&[u8]],
    coverage_taker: &mut T,
    header: &bam::HeaderView,
) {
    let mut my_tid = last_tid + 1;
    while my_tid < current_tid {
        debug!("printing zero coverage for tid {my_tid}");
        coverage_taker.start_entry(
            my_tid as usize,
            std::str::from_utf8(target_names[my_tid as usize]).unwrap(),
        );
        for coverage_estimator in coverage_estimators.iter() {
            coverage_estimator
                .print_zero_coverage(coverage_taker, header.target_len(my_tid as u32).unwrap());
        }
        coverage_taker.finish_entry();
        my_tid += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use genome_exclusion::*;
    use mapping_index_maintenance::MappingIndex;
    use mapping_index_maintenance::VanillaIndexStruct;
    use mapping_parameters::*;
    use shard_bam_reader::*;
    use std::str;
    use OutputWriter;

    fn test_with_stream<R: NamedBamReader, G: NamedBamReaderGenerator<R>>(
        expected: &str,
        bam_readers: Vec<G>,
        coverage_estimators: &mut Vec<CoverageEstimator>,
        print_zero_coverage_contigs: bool,
        proper_pairs_only: bool,
    ) -> Vec<ReadsMapped> {
        let tf: tempfile::NamedTempFile = tempfile::NamedTempFile::new().unwrap();
        let t = tf.path().to_str().unwrap();

        let flag_filters = FlagFilter {
            include_improper_pairs: !proper_pairs_only,
            include_secondary: false,
            include_supplementary: false,
        };
        let reads_mapped_vec;
        {
            let mut coverage_taker =
                CoverageTakerType::new_single_float_coverage_streaming_coverage_printer(
                    OutputWriter::generate(Some(t)),
                );
            reads_mapped_vec = contig_coverage(
                bam_readers,
                &mut coverage_taker,
                coverage_estimators,
                print_zero_coverage_contigs,
                &flag_filters,
                1,
            );
        }
        assert_eq!(expected, std::fs::read_to_string(tf.path()).unwrap());
        reads_mapped_vec
    }

    #[test]
    fn test_one_genome_two_contigs_first_covered_no_zeros() {
        test_with_stream(
            "7seqs.reads_for_seq1_and_seq2\tgenome2~seq1\t1.2\n7seqs.reads_for_seq1_and_seq2\tgenome5~seq2\t1.2\n",
            generate_named_bam_readers_from_bam_files(
                vec!["tests/data/7seqs.reads_for_seq1_and_seq2.bam"]),
            &mut vec![CoverageEstimator::new_estimator_mean(0.0,0,false)],
            false,
            false);
    }

    #[test]
    fn test_one_genome_two_contigs_first_covered() {
        test_with_stream(
            "7seqs.reads_for_seq1_and_seq2\tgenome1~random_sequence_length_11000\t0\n7seqs.reads_for_seq1_and_seq2\tgenome1~random_sequence_length_11010\t0\n7seqs.reads_for_seq1_and_seq2\tgenome2~seq1\t1.2\n7seqs.reads_for_seq1_and_seq2\tgenome3~random_sequence_length_11001\t0\n7seqs.reads_for_seq1_and_seq2\tgenome4~random_sequence_length_11002\t0\n7seqs.reads_for_seq1_and_seq2\tgenome5~seq2\t1.2\n7seqs.reads_for_seq1_and_seq2\tgenome6~random_sequence_length_11003\t0\n",
            generate_named_bam_readers_from_bam_files(
                vec!["tests/data/7seqs.reads_for_seq1_and_seq2.bam"]),
            &mut vec![CoverageEstimator::new_estimator_mean(0.0,0,false)],
            true,
            false);
    }

    #[test]
    fn test_sharded_bams_some_not_covered() {
        test_with_stream(
            "shard1|shard2\tgenome3~random_sequence_length_11001\t0.10908099\
            \nshard1|shard2\tgenome4~random_sequence_length_11002\t0.109071076\
            \nshard1|shard2\tgenome5~seq2\t0\
            \nshard1|shard2\tgenome6~random_sequence_length_11003\t0.10906117\
            \nshard1|shard2\tgenome1~random_sequence_length_11000\t0.10909091\
            \nshard1|shard2\tgenome1~random_sequence_length_11010\t0.108991824\
            \nshard1|shard2\tgenome2~seq1\t0\n",
            generate_sharded_bam_reader_from_bam_files(
                vec!["tests/data/shard1.bam", "tests/data/shard2.bam"],
                4,
                &NoExclusionGenomeFilter {},
            ),
            &mut vec![CoverageEstimator::new_estimator_mean(0.0, 0, false)],
            true,
            false,
        );
    }

    #[test]
    fn test_proper_pairs_only() {
        test_with_stream(
            "",
            generate_named_bam_readers_from_bam_files(vec!["tests/data/1.bam"]),
            &mut vec![CoverageEstimator::new_estimator_mean(0.0, 0, false)],
            false,
            true,
        );
    }

    #[test]
    fn test_one_contig_variance() {
        test_with_stream(
            &("2seqs.reads_for_seq1\tseq1\t0.9489489\n".to_owned()
                + "2seqs.reads_for_seq1\tseq2\t0\n"),
            generate_named_bam_readers_from_bam_files(vec!["tests/data/2seqs.reads_for_seq1.bam"]),
            &mut vec![CoverageEstimator::new_estimator_variance(0.0, 0)],
            true,
            false,
        );
    }

    fn vanilla_index(path_str: &str) -> Box<dyn MappingIndex> {
        Box::new(VanillaIndexStruct::new(path_str))
    }

    #[test]
    fn test_streaming_bam_file() {
        test_with_stream(
            "7seqs.fna.bwa1/reads_for_seq1_and_seq2.1.fq.gz\tgenome2~seq1\t1.2\n\
             7seqs.fna.bwa1/reads_for_seq1_and_seq2.1.fq.gz\tgenome5~seq2\t1.2\n",
            vec![generate_named_bam_readers_from_reads(
                MappingProgram::BWA_MEM,
                vanilla_index("tests/data/7seqs.fna.bwa1").as_ref(),
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                Some("tests/data/reads_for_seq1_and_seq2.2.fq.gz"),
                ReadFormat::Coupled,
                4,
                None,
                false,
                None,
                true,
            )],
            &mut vec![CoverageEstimator::new_estimator_mean(0.0, 0, false)],
            false,
            false,
        );
    }

    #[test]
    fn test_multiple_coverage_methods() {
        test_with_stream(
            &("2seqs.reads_for_seq1\tseq1\t1.2\t0.9489489\n".to_owned()
                + "2seqs.reads_for_seq1\tseq2\t0\t0\n"),
            generate_named_bam_readers_from_bam_files(vec!["tests/data/2seqs.reads_for_seq1.bam"]),
            &mut vec![
                CoverageEstimator::new_estimator_mean(0.0, 0, false),
                CoverageEstimator::new_estimator_variance(0.0, 0),
            ],
            true,
            false,
        );
    }

    #[test]
    fn test_julian_error() {
        test_with_stream(
            "2seqs.reads_for_seq1.with_unmapped\tseq1\t1.497\n\
             2seqs.reads_for_seq1.with_unmapped\tseq2\t1.5\n",
            // has unmapped reads, which caused problems with --proper-pairs-only.
            generate_named_bam_readers_from_bam_files(vec![
                "tests/data/2seqs.reads_for_seq1.with_unmapped.bam",
            ]),
            &mut vec![CoverageEstimator::new_estimator_mean(0.0, 0, true)],
            true,
            false,
        );
    }

    #[test]
    fn test_trimmed_mean_bug() {
        test_with_stream(
            &("2seqs.reads_for_seq1\tseq1\t0\n".to_owned() + "2seqs.reads_for_seq1\tseq2\t0\n"),
            generate_named_bam_readers_from_bam_files(vec!["tests/data/2seqs.reads_for_seq1.bam"]),
            &mut vec![CoverageEstimator::new_estimator_trimmed_mean(
                0.0, 0.05, 0.0, 0,
            )],
            true,
            false,
        );
    }

    #[test]
    fn test_multiple_outputs_one_zero_no_print_zeroes() {
        test_with_stream(
            "2seqs.reads_for_seq1\tseq1\t1.2\t0\n",
            generate_named_bam_readers_from_bam_files(vec!["tests/data/2seqs.reads_for_seq1.bam"]),
            &mut vec![
                CoverageEstimator::new_estimator_mean(0.0, 0, false),
                // covered fraction is 0.727, so go lower so trimmed mean is 0,
                // mean > 0.
                CoverageEstimator::new_estimator_trimmed_mean(0.0, 0.05, 0.0, 0),
            ],
            false,
            false,
        );
    }

    #[test]
    fn test_multiple_outputs_one_zero_no_print_zeroes_reverse_order() {
        test_with_stream(
            "2seqs.reads_for_seq1\tseq1\t0\t1.2\n",
            generate_named_bam_readers_from_bam_files(vec!["tests/data/2seqs.reads_for_seq1.bam"]),
            &mut vec![
                // covered fraction is 0.727, so go lower so trimmed mean is 0,
                // mean > 0.
                CoverageEstimator::new_estimator_trimmed_mean(0.0, 0.05, 0.0, 0),
                CoverageEstimator::new_estimator_mean(0.0, 0, false),
            ],
            false,
            false,
        );
    }

    #[test]
    fn test_contig_end_exclusion() {
        // From https://bitbucket.org/berkeleylab/metabat/issues/48/jgi_summarize_bam_contig_depths-coverage
        test_with_stream(
            &("7seqs.reads_for_seq1_and_seq2\tgenome2~seq1\t1.4117647\t1.3049262\n".to_owned()
                + "7seqs.reads_for_seq1_and_seq2\tgenome5~seq2\t1.2435294\t0.68620664\n"),
            generate_named_bam_readers_from_bam_files(vec![
                "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
            ]),
            &mut vec![
                CoverageEstimator::new_estimator_mean(0.0, 75, false),
                // covered fraction is 0.727, so go lower so trimmed mean is 0,
                // mean > 0.
                CoverageEstimator::new_estimator_variance(0.0, 75),
            ],
            false,
            false,
        );
    }

    #[test]
    fn test_one_read_of_pair_mapped() {
        // In the second read, tid is != -1, because the first in the pair is assigned somewhere.
        test_with_stream(
            "1read_of_pair_mapped\t73.20100900_E1D.16_contig_9606\t0.011293635\n",
            generate_named_bam_readers_from_bam_files(vec!["tests/data/1read_of_pair_mapped.bam"]),
            &mut vec![CoverageEstimator::new_estimator_mean(0.0, 75, true)],
            false,
            false,
        );
    }

    #[test]
    fn test_variance_estimator_all_bases_covered() {
        // In the past this threw up a underflow error
        test_with_stream(
            "k141_2005182	k141_2005182	5.1073875\n",
            generate_named_bam_readers_from_bam_files(vec!["tests/data/k141_2005182.bam"]),
            &mut vec![CoverageEstimator::new_estimator_variance(0.0, 75)],
            false,
            false,
        );
    }

    #[test]
    fn test_reads_not_counting_when_sufficient_min_covered() {
        // In the past this threw up a underflow error
        let reads_mapped = test_with_stream(
            "2seqs.reads_for_seq1_and_seq2	seq1	1.3049262\n\
               2seqs.reads_for_seq1_and_seq2	seq2	0.68620664\n",
            generate_named_bam_readers_from_bam_files(vec![
                "tests/data/2seqs.reads_for_seq1_and_seq2.bam",
            ]),
            &mut vec![CoverageEstimator::new_estimator_variance(0.0, 75)],
            false,
            false,
        );
        assert_eq!(
            vec!(ReadsMapped {
                num_mapped_reads: 24,
                num_reads: 24
            }),
            reads_mapped
        );
    }

    #[test]
    fn test_reads_not_counting_when_insufficient_min_covered() {
        // In the past this threw up a underflow error
        let reads_mapped = test_with_stream(
            "",
            generate_named_bam_readers_from_bam_files(vec![
                "tests/data/2seqs.reads_for_seq1_and_seq2.bam",
            ]),
            &mut vec![CoverageEstimator::new_estimator_variance(0.99, 75)],
            false,
            false,
        );
        assert_eq!(
            vec!(ReadsMapped {
                num_mapped_reads: 0,
                num_reads: 24
            }),
            reads_mapped
        );
    }

    #[test]
    fn test_reads_per_base_estimator() {
        test_with_stream(
            "7seqs.fna.bwa1/reads_for_seq1_and_seq2.1.fq.gz\tgenome1~random_sequence_length_11000\t0\n\
             7seqs.fna.bwa1/reads_for_seq1_and_seq2.1.fq.gz\tgenome1~random_sequence_length_11010\t0\n\
             7seqs.fna.bwa1/reads_for_seq1_and_seq2.1.fq.gz\tgenome2~seq1\t0.012\n\
             7seqs.fna.bwa1/reads_for_seq1_and_seq2.1.fq.gz\tgenome3~random_sequence_length_11001\t0\n\
             7seqs.fna.bwa1/reads_for_seq1_and_seq2.1.fq.gz\tgenome4~random_sequence_length_11002\t0\n\
             7seqs.fna.bwa1/reads_for_seq1_and_seq2.1.fq.gz\tgenome5~seq2\t0.012\n\
             7seqs.fna.bwa1/reads_for_seq1_and_seq2.1.fq.gz\tgenome6~random_sequence_length_11003\t0\n",
            vec![generate_named_bam_readers_from_reads(
                MappingProgram::BWA_MEM,
                vanilla_index("tests/data/7seqs.fna.bwa1").as_ref(),
                "tests/data/reads_for_seq1_and_seq2.1.fq.gz",
                Some("tests/data/reads_for_seq1_and_seq2.2.fq.gz"),
                ReadFormat::Coupled,
                4,
                None,
                false,
                None,
                true,
            )],
            &mut vec![CoverageEstimator::new_estimator_reads_per_base()],
            true,
            false,
        );
    }

    #[test]
    fn test_parallel_multi_bam_matches_sequential() {
        let bams = vec![
            "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
            "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
            "tests/data/7seqs.reads_for_seq1_and_seq2.bam",
        ];
        let flag_filters = FlagFilter {
            include_improper_pairs: true,
            include_secondary: false,
            include_supplementary: true,
        };
        let make_estimators = || {
            vec![
                CoverageEstimator::new_estimator_mean(0.0, 75, false),
                CoverageEstimator::new_estimator_variance(0.0, 75),
                CoverageEstimator::new_estimator_trimmed_mean(0.05, 0.95, 0.0, 75),
            ]
        };

        let mut seq_taker = CoverageTakerType::new_cached_single_float_coverage_taker(3);
        let mut seq_est = make_estimators();
        let seq_reads = contig_coverage(
            generate_named_bam_readers_from_bam_files(bams.clone()),
            &mut seq_taker,
            &mut seq_est,
            true,
            &flag_filters,
            1,
        );

        // threads = 16 forces num_workers = (16 / 8).min(3) = 2, exercising the parallel path.
        let mut par_taker = CoverageTakerType::new_cached_single_float_coverage_taker(3);
        let mut par_est = make_estimators();
        let par_reads = contig_coverage_parallel(
            generate_named_bam_readers_from_bam_files(bams),
            &mut par_taker,
            &mut par_est,
            true,
            &flag_filters,
            16,
        );

        assert_eq!(seq_reads, par_reads);
        let seq_file = tempfile::NamedTempFile::new().unwrap();
        let par_file = tempfile::NamedTempFile::new().unwrap();
        let mut printer = crate::coverage_printer::CoveragePrinter::DenseCachedCoveragePrinter {
            entry_type: Some("Contig".to_string()),
            estimator_headers: Some(vec![
                "Mean".to_string(),
                "Variance".to_string(),
                "Trimmed Mean".to_string(),
            ]),
        };
        printer.finalise_printing(
            &mut seq_taker,
            &mut OutputWriter::generate(Some(seq_file.path().to_str().unwrap())),
            None,
            &vec![],
            None,
            None,
        );
        printer.finalise_printing(
            &mut par_taker,
            &mut OutputWriter::generate(Some(par_file.path().to_str().unwrap())),
            None,
            &vec![],
            None,
            None,
        );
        assert_eq!(
            std::fs::read(seq_file.path()).unwrap(),
            std::fs::read(par_file.path()).unwrap(),
            "parallel multi-BAM contig output differed from sequential output"
        );
    }
}
