use coverage_takers::CoverageTaker;

#[derive(Clone, Debug)]
pub enum CoverageEstimator {
    MeanGenomeCoverageEstimator {
        total_count: u64,
        total_bases: u64,
        num_covered_bases: u64,
        num_mapped_reads: u64,
        total_mismatches: u64,
        min_fraction_covered_bases: f32,
        contig_end_exclusion: u64,
        exclude_mismatches: bool,
    },
    TrimmedMeanGenomeCoverageEstimator {
        counts: Vec<u64>,
        observed_contig_length: u64,
        num_covered_bases: u64,
        num_mapped_reads: u64,
        min: f32,
        max: f32,
        min_fraction_covered_bases: f32,
        contig_end_exclusion: u64,
    },
    PileupCountsGenomeCoverageEstimator {
        counts: Vec<u64>,
        observed_contig_length: u64,
        num_covered_bases: u64,
        num_mapped_reads: u64,
        min_fraction_covered_bases: f32,
        contig_end_exclusion: u64,
    },
    CoverageFractionGenomeCoverageEstimator {
        total_bases: u64,
        num_covered_bases: u64,
        num_mapped_reads: u64,
        min_fraction_covered_bases: f32,
    },
    NumCoveredBasesCoverageEstimator {
        total_bases: u64,
        num_covered_bases: u64,
        num_mapped_reads: u64,
        min_fraction_covered_bases: f32,
    },
    RPKMCoverageEstimator {
        total_bases: u64,
        num_covered_bases: u64,
        num_mapped_reads: u64,
        min_fraction_covered_bases: f32,
    },
    TPMCoverageEstimator {
        total_bases: u64,
        num_covered_bases: u64,
        num_mapped_reads: u64,
        min_fraction_covered_bases: f32,
    },
    VarianceGenomeCoverageEstimator {
        counts: Vec<u64>,
        observed_contig_length: u64,
        num_covered_bases: u64,
        num_mapped_reads: u64,
        min_fraction_covered_bases: f32,
        contig_end_exclusion: u64,
    },
    ReferenceLengthCalculator {
        observed_contig_length: u64,
        num_mapped_reads: u64,
    },
    ReadCountCalculator {
        num_mapped_reads: u64,
    },
    ReadsPerBaseCalculator {
        observed_contig_length: u64,
        num_mapped_reads: u64,
    },
    AverageIdentityEstimator {
        sum_identity: f64,
        num_reads: u64,
    },
    StrobealignAembEstimator {},
}

impl CoverageEstimator {
    pub fn column_headers(&self) -> Vec<&str> {
        match self {
            CoverageEstimator::MeanGenomeCoverageEstimator { .. } => vec!["Mean"],
            CoverageEstimator::TrimmedMeanGenomeCoverageEstimator { .. } => vec!["Trimmed Mean"],
            CoverageEstimator::PileupCountsGenomeCoverageEstimator { .. } => {
                vec!["Coverage", "Bases"]
            }
            CoverageEstimator::CoverageFractionGenomeCoverageEstimator { .. } => {
                vec!["Covered Fraction"]
            }
            CoverageEstimator::NumCoveredBasesCoverageEstimator { .. } => vec!["Covered Bases"],
            CoverageEstimator::RPKMCoverageEstimator { .. } => vec!["RPKM"],
            CoverageEstimator::TPMCoverageEstimator { .. } => vec!["TPM"],
            CoverageEstimator::VarianceGenomeCoverageEstimator { .. } => vec!["Variance"],
            CoverageEstimator::ReferenceLengthCalculator { .. } => vec!["Length"],
            CoverageEstimator::ReadCountCalculator { .. } => vec!["Read Count"],
            CoverageEstimator::ReadsPerBaseCalculator { .. } => vec!["Reads per base"],
            CoverageEstimator::AverageIdentityEstimator { .. } => vec!["ANIr"],
            CoverageEstimator::StrobealignAembEstimator { .. } => vec!["Strobealign aemb"],
        }
    }
}

impl CoverageEstimator {
    pub fn new_estimator_mean(
        min_fraction_covered_bases: f32,
        contig_end_exclusion: u64,
        exclude_mismatches: bool,
    ) -> CoverageEstimator {
        CoverageEstimator::MeanGenomeCoverageEstimator {
            total_count: 0,
            total_bases: 0,
            num_covered_bases: 0,
            num_mapped_reads: 0,
            total_mismatches: 0,
            min_fraction_covered_bases,
            contig_end_exclusion,
            exclude_mismatches,
        }
    }
    pub fn new_estimator_trimmed_mean(
        min: f32,
        max: f32,
        min_fraction_covered_bases: f32,
        contig_end_exclusion: u64,
    ) -> CoverageEstimator {
        CoverageEstimator::TrimmedMeanGenomeCoverageEstimator {
            counts: vec![],
            observed_contig_length: 0,
            num_covered_bases: 0,
            num_mapped_reads: 0,
            min_fraction_covered_bases,
            min,
            max,
            contig_end_exclusion,
        }
    }
    pub fn new_estimator_pileup_counts(
        min_fraction_covered_bases: f32,
        contig_end_exclusion: u64,
    ) -> CoverageEstimator {
        CoverageEstimator::PileupCountsGenomeCoverageEstimator {
            counts: vec![],
            observed_contig_length: 0,
            num_covered_bases: 0,
            num_mapped_reads: 0,
            min_fraction_covered_bases,
            contig_end_exclusion,
        }
    }
    pub fn new_estimator_covered_fraction(min_fraction_covered_bases: f32) -> CoverageEstimator {
        CoverageEstimator::CoverageFractionGenomeCoverageEstimator {
            total_bases: 0,
            num_covered_bases: 0,
            num_mapped_reads: 0,
            min_fraction_covered_bases,
        }
    }
    pub fn new_estimator_rpkm(min_fraction_covered_bases: f32) -> CoverageEstimator {
        CoverageEstimator::RPKMCoverageEstimator {
            total_bases: 0,
            num_covered_bases: 0,
            num_mapped_reads: 0,
            min_fraction_covered_bases,
        }
    }
    pub fn new_estimator_tpm(min_fraction_covered_bases: f32) -> CoverageEstimator {
        CoverageEstimator::TPMCoverageEstimator {
            total_bases: 0,
            num_covered_bases: 0,
            num_mapped_reads: 0,
            min_fraction_covered_bases,
        }
    }
    pub fn new_estimator_covered_bases(min_fraction_covered_bases: f32) -> CoverageEstimator {
        CoverageEstimator::NumCoveredBasesCoverageEstimator {
            total_bases: 0,
            num_covered_bases: 0,
            num_mapped_reads: 0,
            min_fraction_covered_bases,
        }
    }
    pub fn new_estimator_variance(
        min_fraction_covered_bases: f32,
        contig_end_exclusion: u64,
    ) -> CoverageEstimator {
        CoverageEstimator::VarianceGenomeCoverageEstimator {
            counts: vec![],
            observed_contig_length: 0,
            num_covered_bases: 0,
            num_mapped_reads: 0,
            min_fraction_covered_bases,
            contig_end_exclusion,
        }
    }
    pub fn new_estimator_length() -> CoverageEstimator {
        CoverageEstimator::ReferenceLengthCalculator {
            observed_contig_length: 0,
            num_mapped_reads: 0,
        }
    }
    pub fn new_estimator_read_count() -> CoverageEstimator {
        CoverageEstimator::ReadCountCalculator {
            num_mapped_reads: 0,
        }
    }
    pub fn new_estimator_reads_per_base() -> CoverageEstimator {
        CoverageEstimator::ReadsPerBaseCalculator {
            observed_contig_length: 0,
            num_mapped_reads: 0,
        }
    }
    pub fn new_estimator_anir() -> CoverageEstimator {
        CoverageEstimator::AverageIdentityEstimator {
            sum_identity: 0.0,
            num_reads: 0,
        }
    }
    pub fn new_estimator_strobealign_aemb() -> CoverageEstimator {
        CoverageEstimator::StrobealignAembEstimator {}
    }

    fn calculate_unobserved_bases(
        unobserved_contig_lengths: &[u64],
        contig_end_exclusion: u64,
    ) -> u64 {
        let e = 2 * contig_end_exclusion;
        unobserved_contig_lengths
            .iter()
            .map(|&l| if l <= e { 0 } else { l - e })
            .sum()
    }
}

pub trait MosdepthGenomeCoverageEstimator {
    fn setup(&mut self);

    fn add_contig(
        &mut self,
        ups_and_downs: &[i32],
        num_mapped_reads: u64,
        total_mismatches: u64,
        sum_identity: f64,
    );

    fn calculate_coverage(&mut self, unobserved_contig_lengths: &[u64]) -> f32;

    fn print_coverage<T: CoverageTaker>(&self, coverage: f32, coverage_taker: &mut T);

    fn print_zero_coverage<T: CoverageTaker>(&self, coverage_taker: &mut T, entry_length: u64);

    fn copy(&self) -> CoverageEstimator;

    fn num_mapped_reads(&self) -> u64;
}

impl MosdepthGenomeCoverageEstimator for CoverageEstimator {
    fn setup(&mut self) {
        debug!("Running setup..");
        match self {
            CoverageEstimator::MeanGenomeCoverageEstimator {
                ref mut total_count,
                ref mut total_bases,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ref mut total_mismatches,
                ..
            } => {
                *total_count = 0;
                *total_bases = 0;
                *num_covered_bases = 0;
                *num_mapped_reads = 0;
                *total_mismatches = 0;
            }
            CoverageEstimator::TrimmedMeanGenomeCoverageEstimator {
                ref mut counts,
                ref mut observed_contig_length,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ..
            }
            | CoverageEstimator::PileupCountsGenomeCoverageEstimator {
                ref mut counts,
                ref mut observed_contig_length,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ..
            }
            | CoverageEstimator::VarianceGenomeCoverageEstimator {
                ref mut observed_contig_length,
                ref mut counts,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ..
            } => {
                counts.clear();
                *observed_contig_length = 0;
                *num_covered_bases = 0;
                *num_mapped_reads = 0;
            }
            CoverageEstimator::CoverageFractionGenomeCoverageEstimator {
                ref mut total_bases,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ..
            }
            | CoverageEstimator::NumCoveredBasesCoverageEstimator {
                ref mut total_bases,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ..
            }
            | CoverageEstimator::RPKMCoverageEstimator {
                ref mut total_bases,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ..
            }
            | CoverageEstimator::TPMCoverageEstimator {
                ref mut total_bases,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ..
            } => {
                *total_bases = 0;
                *num_covered_bases = 0;
                *num_mapped_reads = 0;
            }
            CoverageEstimator::ReferenceLengthCalculator {
                ref mut observed_contig_length,
                ref mut num_mapped_reads,
            }
            | CoverageEstimator::ReadsPerBaseCalculator {
                ref mut observed_contig_length,
                ref mut num_mapped_reads,
            } => {
                *observed_contig_length = 0;
                *num_mapped_reads = 0;
            }
            CoverageEstimator::ReadCountCalculator {
                ref mut num_mapped_reads,
            } => {
                *num_mapped_reads = 0;
            }
            CoverageEstimator::AverageIdentityEstimator {
                sum_identity,
                num_reads,
            } => {
                *sum_identity = 0.0;
                *num_reads = 0;
            }
            CoverageEstimator::StrobealignAembEstimator { .. } => panic!("Programming error"),
        }
    }

    fn add_contig(
        &mut self,
        ups_and_downs: &[i32],
        num_mapped_reads_in_contig: u64,
        total_mismatches_in_contig: u64,
        sum_identity_in_contig: f64,
    ) {
        match self {
            CoverageEstimator::MeanGenomeCoverageEstimator {
                ref mut total_count,
                ref mut total_bases,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ref mut total_mismatches,
                contig_end_exclusion,
                ..
            } => {
                *num_mapped_reads += num_mapped_reads_in_contig;
                let len = ups_and_downs.len();
                match *contig_end_exclusion * 2 < len as u64 {
                    true => {
                        *total_bases += len as u64 - 2 * *contig_end_exclusion;
                        *total_mismatches += total_mismatches_in_contig;
                    }
                    false => {
                        debug!("Contig too short - less than twice the contig-end-exclusion");
                        return; //contig is all ends, too short
                    }
                }
                let mut cumulative_sum: i32 = 0;
                let start_from = *contig_end_exclusion as usize;
                let end_at = len - *contig_end_exclusion as usize - 1;
                for &current in &ups_and_downs[..start_from] {
                    cumulative_sum += current;
                }
                for &current in &ups_and_downs[start_from..=end_at] {
                    cumulative_sum += current;
                    if cumulative_sum > 0 {
                        *num_covered_bases += 1
                    }
                    *total_count += cumulative_sum as u64;
                }
                debug!(
                    "After adding contig, have total_count {total_count}, total_bases {total_bases}, \
                        num_covered_bases {num_covered_bases}, mismatches {total_mismatches_in_contig}"
                );
            }
            CoverageEstimator::TrimmedMeanGenomeCoverageEstimator {
                ref mut counts,
                ref mut observed_contig_length,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                contig_end_exclusion,
                ..
            }
            | CoverageEstimator::PileupCountsGenomeCoverageEstimator {
                ref mut counts,
                ref mut observed_contig_length,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                contig_end_exclusion,
                ..
            }
            | CoverageEstimator::VarianceGenomeCoverageEstimator {
                ref mut counts,
                ref mut observed_contig_length,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                contig_end_exclusion,
                ..
            } => {
                *num_mapped_reads += num_mapped_reads_in_contig;
                let len1 = ups_and_downs.len();
                match *contig_end_exclusion * 2 < len1 as u64 {
                    true => {
                        debug!("Adding len1 {len1}");
                        *observed_contig_length += len1 as u64 - 2 * *contig_end_exclusion
                    }
                    false => {
                        debug!("Contig too short - less than twice the contig-end-exclusion");
                        return; //contig is all ends, too short
                    }
                }
                debug!("Total observed length now {}", *observed_contig_length);
                let mut cumulative_sum: i32 = 0;
                let start_from = *contig_end_exclusion as usize;
                let end_at = len1 - *contig_end_exclusion as usize - 1;
                debug!("ups and downs {ups_and_downs:?}");
                for &current in &ups_and_downs[..start_from] {
                    cumulative_sum += current;
                }
                for &current in &ups_and_downs[start_from..=end_at] {
                    cumulative_sum += current;
                    if cumulative_sum > 0 {
                        *num_covered_bases += 1
                    }
                    let depth = cumulative_sum as usize;
                    if counts.len() <= depth {
                        counts.resize(depth + 1, 0);
                    }
                    counts[depth] += 1;
                }
            }
            CoverageEstimator::CoverageFractionGenomeCoverageEstimator {
                ref mut total_bases,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ..
            }
            | CoverageEstimator::NumCoveredBasesCoverageEstimator {
                ref mut total_bases,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ..
            }
            | CoverageEstimator::RPKMCoverageEstimator {
                ref mut total_bases,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ..
            }
            | CoverageEstimator::TPMCoverageEstimator {
                ref mut total_bases,
                ref mut num_covered_bases,
                ref mut num_mapped_reads,
                ..
            } => {
                *num_mapped_reads += num_mapped_reads_in_contig;
                let len = ups_and_downs.len();
                *total_bases += len as u64;
                let mut cumulative_sum: i32 = 0;

                for current in ups_and_downs.iter() {
                    cumulative_sum += current;
                    if cumulative_sum > 0 {
                        *num_covered_bases += 1
                    }
                }
            }
            CoverageEstimator::ReferenceLengthCalculator {
                ref mut observed_contig_length,
                ref mut num_mapped_reads,
            }
            | CoverageEstimator::ReadsPerBaseCalculator {
                ref mut observed_contig_length,
                ref mut num_mapped_reads,
            } => {
                *observed_contig_length += ups_and_downs.len() as u64;
                *num_mapped_reads += num_mapped_reads_in_contig;
            }
            CoverageEstimator::ReadCountCalculator {
                ref mut num_mapped_reads,
            } => {
                *num_mapped_reads += num_mapped_reads_in_contig;
            }
            CoverageEstimator::AverageIdentityEstimator {
                sum_identity,
                num_reads,
            } => {
                *num_reads += num_mapped_reads_in_contig;
                *sum_identity += sum_identity_in_contig;
            }
            CoverageEstimator::StrobealignAembEstimator { .. } => unreachable!(),
        }
    }

    fn calculate_coverage(&mut self, unobserved_contig_lengths: &[u64]) -> f32 {
        match self {
            CoverageEstimator::MeanGenomeCoverageEstimator {
                total_count,
                total_bases,
                num_covered_bases,
                num_mapped_reads: _,
                total_mismatches,
                contig_end_exclusion,
                min_fraction_covered_bases,
                exclude_mismatches,
            } => {
                let final_total_bases = *total_bases
                    + CoverageEstimator::calculate_unobserved_bases(
                        unobserved_contig_lengths,
                        *contig_end_exclusion,
                    );
                debug!(
                    "Calculating coverage with unobserved {unobserved_contig_lengths:?}, \
                        total bases {total_bases}, num_covered_bases {num_covered_bases}, total_count {total_count}, \
                        total_mismatches {total_mismatches}, final_total_bases {final_total_bases}",
                );
                if final_total_bases == 0
                    || (*num_covered_bases as f32 / final_total_bases as f32)
                        < *min_fraction_covered_bases
                {
                    0.0
                } else {
                    let calculated_coverage = match exclude_mismatches {
                        true => total_count.saturating_sub(*total_mismatches) as f32,
                        false => *total_count as f32,
                    } / final_total_bases as f32;
                    debug!("Found mean coverage {calculated_coverage}");
                    calculated_coverage
                }
            }
            CoverageEstimator::TrimmedMeanGenomeCoverageEstimator {
                counts,
                observed_contig_length,
                num_covered_bases,
                num_mapped_reads: _,
                contig_end_exclusion,
                min_fraction_covered_bases,
                min,
                max,
            } => {
                let unobserved_contig_length = CoverageEstimator::calculate_unobserved_bases(
                    unobserved_contig_lengths,
                    *contig_end_exclusion,
                );
                let total_bases = *observed_contig_length + unobserved_contig_length;
                debug!("Calculating coverage with num_covered_bases {num_covered_bases}, observed_length {observed_contig_length}, unobserved_length {unobserved_contig_lengths:?} and counts {counts:?}");

                match total_bases {
                    0 => 0.0,
                    _ => {
                        if (*num_covered_bases as f32 / total_bases as f32)
                            < *min_fraction_covered_bases
                        {
                            0.0
                        } else {
                            let min_index: usize = (*min * total_bases as f32).floor() as usize;
                            let max_index: usize =
                                ((*max * total_bases as f32).ceil() as usize).min(total_bases as usize);
                            if *num_covered_bases == 0 || max_index <= min_index {
                                return 0.0;
                            }
                            counts[0] += unobserved_contig_length;

                            let mut prev: usize = 0;
                            let mut total: u128 = 0;
                            for (depth, &num_covered) in counts.iter().enumerate() {
                                let next = prev + num_covered as usize;
                                let lo = prev.max(min_index);
                                let hi = next.min(max_index);
                                if hi > lo {
                                    total += (hi - lo) as u128 * depth as u128;
                                }
                                prev = next;
                                if prev >= max_index {
                                    break;
                                }
                            }
                            (total as f64 / (max_index - min_index) as f64) as f32
                        }
                    }
                }
            }
            CoverageEstimator::PileupCountsGenomeCoverageEstimator {
                counts: _,
                observed_contig_length,
                num_covered_bases,
                num_mapped_reads: _,
                contig_end_exclusion,
                min_fraction_covered_bases,
            } => {
                // No need to actually calculate any kind of coverage, just return
                // whether any coverage was detected
                match observed_contig_length {
                    0 => 0.0,
                    _ => {
                        let total_bases = *observed_contig_length
                            + CoverageEstimator::calculate_unobserved_bases(
                                unobserved_contig_lengths,
                                *contig_end_exclusion,
                            );
                        if (*num_covered_bases as f32 / total_bases as f32)
                            < *min_fraction_covered_bases
                        {
                            0.0
                        } else {
                            // Hack: Return the number of zero coverage bases as the
                            // coverage, plus 1 so it is definitely non-zero, so that
                            // the print_genome function knows this info.
                            (total_bases - *num_covered_bases + 1) as f32
                        }
                    }
                }
            }
            CoverageEstimator::CoverageFractionGenomeCoverageEstimator {
                total_bases,
                num_covered_bases,
                num_mapped_reads: _,
                min_fraction_covered_bases,
            } => {
                let final_total_bases: u64 =
                    *total_bases + unobserved_contig_lengths.iter().sum::<u64>();
                if final_total_bases == 0
                    || (*num_covered_bases as f32 / final_total_bases as f32)
                        < *min_fraction_covered_bases
                {
                    0.0
                } else {
                    *num_covered_bases as f32 / final_total_bases as f32
                }
            }
            CoverageEstimator::NumCoveredBasesCoverageEstimator {
                total_bases,
                num_covered_bases,
                num_mapped_reads: _,
                min_fraction_covered_bases,
            } => {
                let final_total_bases: u64 =
                    *total_bases + unobserved_contig_lengths.iter().sum::<u64>();
                if final_total_bases == 0
                    || (*num_covered_bases as f32 / final_total_bases as f32)
                        < *min_fraction_covered_bases
                {
                    0.0
                } else {
                    *num_covered_bases as f32
                }
            }
            CoverageEstimator::RPKMCoverageEstimator {
                total_bases,
                num_covered_bases,
                num_mapped_reads,
                min_fraction_covered_bases,
            } => {
                let final_total_bases: u64 =
                    *total_bases + unobserved_contig_lengths.iter().sum::<u64>();
                if final_total_bases == 0
                    || (*num_covered_bases as f32 / final_total_bases as f32)
                        < *min_fraction_covered_bases
                {
                    0.0
                } else {
                    // Here we do not know the number of mapped reads total.
                    // Instead we divide by that later.
                    debug!("RPKM: {num_mapped_reads} {final_total_bases}");
                    match final_total_bases == 0 {
                        true => 0.0,
                        false => {
                            (*num_mapped_reads * (10u64.pow(9))) as f32 / final_total_bases as f32
                        }
                    }
                }
            }
            CoverageEstimator::TPMCoverageEstimator {
                total_bases,
                num_covered_bases,
                num_mapped_reads,
                min_fraction_covered_bases,
            } => {
                let final_total_bases: u64 =
                    *total_bases + unobserved_contig_lengths.iter().sum::<u64>();
                if final_total_bases == 0
                    || (*num_covered_bases as f32 / final_total_bases as f32)
                        < *min_fraction_covered_bases
                {
                    0.0
                } else {
                    // Here we do not know the number of mapped reads total.
                    // Instead we divide by that later.
                    debug!("TPM: {num_mapped_reads} {final_total_bases}");
                    match final_total_bases == 0 {
                        true => 0.0,
                        false => {
                            ((*num_mapped_reads as f64).ln() - (final_total_bases as f64).ln())
                                .exp() as f32
                        }
                    }
                }
            }
            CoverageEstimator::VarianceGenomeCoverageEstimator {
                observed_contig_length,
                ref mut counts,
                num_covered_bases,
                num_mapped_reads: _,
                contig_end_exclusion,
                min_fraction_covered_bases,
            } => {
                let unobserved_contig_length = CoverageEstimator::calculate_unobserved_bases(
                    unobserved_contig_lengths,
                    *contig_end_exclusion,
                );
                let total_bases = *observed_contig_length + unobserved_contig_length;
                debug!("Calculating coverage with observed length {num_covered_bases}, unobserved_length {unobserved_contig_lengths:?} and counts {counts:?}");
                match total_bases {
                    0 => 0.0,
                    _ => {
                        if (*num_covered_bases as f32 / total_bases as f32)
                            < *min_fraction_covered_bases || total_bases < 3 ||
                            // no mapped reads
                            counts.is_empty()
                        {
                            0.0
                        } else {
                            counts[0] += unobserved_contig_length;
                            // Calculate variance using the shifted method
                            let mut k = 0;
                            // Ensure K is within the range of coverages - take the
                            // lowest coverage.
                            while counts[k] == 0 {
                                k += 1;
                            }
                            // Use u128 to prevent ex * ex overflow on high-coverage / large genomes
                            // while preserving exact f32 output compatibility.
                            let mut ex: u128 = 0;
                            let mut ex2: u128 = 0;
                            for (x, num_covered) in counts.iter().enumerate() {
                                if *num_covered == 0 {
                                    continue;
                                }
                                let nc = *num_covered as u128;
                                let dx = (x - k) as u128;
                                ex += dx * nc;
                                ex2 += dx * dx * nc;
                            }
                            // Return sample variance not population variance since
                            // almost all MAGs are incomplete. Compute in f64 to avoid
                            // f32 catastrophic cancellation on large high-coverage MAGs.
                            let n = total_bases as f64;
                            let ex_f = ex as f64;
                            let num = (ex2 as f64 - (ex_f * ex_f) / n).max(0.0);
                            (num / (total_bases - 1) as f64) as f32
                        }
                    }
                }
            }
            CoverageEstimator::ReferenceLengthCalculator {
                observed_contig_length,
                ..
            } => (*observed_contig_length + unobserved_contig_lengths.iter().sum::<u64>()) as f32,
            CoverageEstimator::ReadCountCalculator { num_mapped_reads } => *num_mapped_reads as f32,
            CoverageEstimator::ReadsPerBaseCalculator {
                observed_contig_length,
                num_mapped_reads,
            } => {
                *num_mapped_reads as f32
                    / (*observed_contig_length + unobserved_contig_lengths.iter().sum::<u64>())
                        as f32
            }
            CoverageEstimator::AverageIdentityEstimator {
                sum_identity,
                num_reads,
            } => {
                if *num_reads == 0 {
                    0.0
                } else {
                    (*sum_identity / *num_reads as f64) as f32
                }
            }
            CoverageEstimator::StrobealignAembEstimator {} => unreachable!(),
        }
    }

    fn copy(&self) -> CoverageEstimator {
        match self {
            CoverageEstimator::MeanGenomeCoverageEstimator {
                total_count: _,
                total_bases: _,
                num_covered_bases: _,
                num_mapped_reads: _,
                total_mismatches: _,
                contig_end_exclusion,
                min_fraction_covered_bases,
                exclude_mismatches,
            } => CoverageEstimator::new_estimator_mean(
                *min_fraction_covered_bases,
                *contig_end_exclusion,
                *exclude_mismatches,
            ),
            CoverageEstimator::TrimmedMeanGenomeCoverageEstimator {
                counts: _,
                observed_contig_length: _,
                num_covered_bases: _,
                num_mapped_reads: _,
                contig_end_exclusion,
                min_fraction_covered_bases,
                min,
                max,
            } => CoverageEstimator::new_estimator_trimmed_mean(
                *min,
                *max,
                *min_fraction_covered_bases,
                *contig_end_exclusion,
            ),
            CoverageEstimator::PileupCountsGenomeCoverageEstimator {
                counts: _,
                observed_contig_length: _,
                num_covered_bases: _,
                num_mapped_reads: _,
                contig_end_exclusion,
                min_fraction_covered_bases,
            } => CoverageEstimator::new_estimator_pileup_counts(
                *min_fraction_covered_bases,
                *contig_end_exclusion,
            ),
            CoverageEstimator::CoverageFractionGenomeCoverageEstimator {
                total_bases: _,
                num_covered_bases: _,
                num_mapped_reads: _,
                min_fraction_covered_bases,
            } => CoverageEstimator::new_estimator_covered_fraction(*min_fraction_covered_bases),
            CoverageEstimator::NumCoveredBasesCoverageEstimator {
                total_bases: _,
                num_covered_bases: _,
                num_mapped_reads: _,
                min_fraction_covered_bases,
            } => CoverageEstimator::new_estimator_covered_bases(*min_fraction_covered_bases),
            CoverageEstimator::RPKMCoverageEstimator {
                total_bases: _,
                num_covered_bases: _,
                num_mapped_reads: _,
                min_fraction_covered_bases,
            } => CoverageEstimator::new_estimator_rpkm(*min_fraction_covered_bases),
            CoverageEstimator::TPMCoverageEstimator {
                total_bases: _,
                num_covered_bases: _,
                num_mapped_reads: _,
                min_fraction_covered_bases,
            } => CoverageEstimator::new_estimator_tpm(*min_fraction_covered_bases),
            CoverageEstimator::VarianceGenomeCoverageEstimator {
                observed_contig_length: _,
                counts: _,
                num_covered_bases: _,
                num_mapped_reads: _,
                contig_end_exclusion,
                min_fraction_covered_bases,
            } => CoverageEstimator::new_estimator_variance(
                *min_fraction_covered_bases,
                *contig_end_exclusion,
            ),
            CoverageEstimator::ReferenceLengthCalculator { .. } => {
                CoverageEstimator::new_estimator_length()
            }
            CoverageEstimator::ReadCountCalculator { .. } => {
                CoverageEstimator::new_estimator_read_count()
            }
            CoverageEstimator::ReadsPerBaseCalculator { .. } => {
                CoverageEstimator::new_estimator_reads_per_base()
            }
            CoverageEstimator::AverageIdentityEstimator { .. } => {
                CoverageEstimator::new_estimator_anir()
            }
            CoverageEstimator::StrobealignAembEstimator { .. } => {
                CoverageEstimator::new_estimator_strobealign_aemb()
            }
        }
    }

    fn print_coverage<T: CoverageTaker>(&self, coverage: f32, coverage_taker: &mut T) {
        match self {
            CoverageEstimator::MeanGenomeCoverageEstimator { .. }
            | CoverageEstimator::TrimmedMeanGenomeCoverageEstimator { .. }
            | CoverageEstimator::CoverageFractionGenomeCoverageEstimator { .. }
            | CoverageEstimator::NumCoveredBasesCoverageEstimator { .. }
            | CoverageEstimator::RPKMCoverageEstimator { .. }
            | CoverageEstimator::TPMCoverageEstimator { .. }
            | CoverageEstimator::VarianceGenomeCoverageEstimator { .. }
            | CoverageEstimator::ReferenceLengthCalculator { .. }
            | CoverageEstimator::ReadCountCalculator { .. }
            | CoverageEstimator::ReadsPerBaseCalculator { .. }
            | CoverageEstimator::AverageIdentityEstimator { .. }
            | CoverageEstimator::StrobealignAembEstimator { .. } => {
                coverage_taker.add_single_coverage(coverage);
            }
            CoverageEstimator::PileupCountsGenomeCoverageEstimator { counts, .. } => {
                debug!("{counts:?}");
                for (i, num_covered) in counts.iter().enumerate() {
                    let cov: u64 = match i {
                        0 => {
                            let c = coverage.floor() as u64;
                            match c {
                                0 => 0,
                                _ => c - 1,
                            }
                        }
                        _ => *num_covered,
                    };
                    coverage_taker.add_coverage_entry(i, cov);
                }
            }
        }
    }

    fn print_zero_coverage<T: CoverageTaker>(&self, coverage_taker: &mut T, entry_length: u64) {
        match self {
            CoverageEstimator::MeanGenomeCoverageEstimator { .. }
            | CoverageEstimator::TrimmedMeanGenomeCoverageEstimator { .. }
            | CoverageEstimator::CoverageFractionGenomeCoverageEstimator { .. }
            | CoverageEstimator::NumCoveredBasesCoverageEstimator { .. }
            | CoverageEstimator::RPKMCoverageEstimator { .. }
            | CoverageEstimator::TPMCoverageEstimator { .. }
            | CoverageEstimator::VarianceGenomeCoverageEstimator { .. }
            | CoverageEstimator::ReadCountCalculator { .. }
            | CoverageEstimator::ReadsPerBaseCalculator { .. }
            | CoverageEstimator::AverageIdentityEstimator { .. }
            | CoverageEstimator::StrobealignAembEstimator { .. } => {
                coverage_taker.add_single_coverage(0.0);
            }
            CoverageEstimator::PileupCountsGenomeCoverageEstimator { .. } => {}
            CoverageEstimator::ReferenceLengthCalculator { .. } => {
                coverage_taker.add_single_coverage(entry_length as f32);
            }
        }
    }

    fn num_mapped_reads(&self) -> u64 {
        match self {
            CoverageEstimator::MeanGenomeCoverageEstimator {
                total_count: _,
                total_bases: _,
                num_covered_bases: _,
                num_mapped_reads,
                ..
            }
            | CoverageEstimator::TrimmedMeanGenomeCoverageEstimator {
                counts: _,
                observed_contig_length: _,
                num_covered_bases: _,
                num_mapped_reads,
                ..
            }
            | CoverageEstimator::PileupCountsGenomeCoverageEstimator {
                counts: _,
                observed_contig_length: _,
                num_covered_bases: _,
                num_mapped_reads,
                ..
            }
            | CoverageEstimator::CoverageFractionGenomeCoverageEstimator {
                total_bases: _,
                num_covered_bases: _,
                num_mapped_reads,
                ..
            }
            | CoverageEstimator::NumCoveredBasesCoverageEstimator {
                total_bases: _,
                num_covered_bases: _,
                num_mapped_reads,
                ..
            }
            | CoverageEstimator::RPKMCoverageEstimator {
                total_bases: _,
                num_covered_bases: _,
                num_mapped_reads,
                ..
            }
            | CoverageEstimator::TPMCoverageEstimator {
                total_bases: _,
                num_covered_bases: _,
                num_mapped_reads,
                ..
            }
            | CoverageEstimator::VarianceGenomeCoverageEstimator {
                observed_contig_length: _,
                counts: _,
                num_covered_bases: _,
                num_mapped_reads,
                ..
            }
            | CoverageEstimator::ReferenceLengthCalculator {
                observed_contig_length: _,
                num_mapped_reads,
            }
            | CoverageEstimator::ReadCountCalculator { num_mapped_reads }
            | CoverageEstimator::ReadsPerBaseCalculator {
                observed_contig_length: _,
                num_mapped_reads,
            } => *num_mapped_reads,
            CoverageEstimator::AverageIdentityEstimator { num_reads, .. } => *num_reads,
            CoverageEstimator::StrobealignAembEstimator { .. } => {
                panic!("Strobealign AEMB does not calculate number of mapped reads")
            }
        }
    }
}

impl CoverageEstimator {
    pub fn add_contig_to_estimators(
        estimators: &mut [CoverageEstimator],
        ups_and_downs: &[i32],
        num_mapped_reads_in_contig: u64,
        total_mismatches_in_contig: u64,
        sum_identity_in_contig: f64,
    ) {
        const MAX_FUSED: usize = 16;
        if estimators.len() <= 1 || estimators.len() > MAX_FUSED {
            for estimator in estimators.iter_mut() {
                estimator.add_contig(
                    ups_and_downs,
                    num_mapped_reads_in_contig,
                    total_mismatches_in_contig,
                    sum_identity_in_contig,
                );
            }
            return;
        }

        let len = ups_and_downs.len();
        let len_u64 = len as u64;

        let mut primary_excl: Option<u64> = None;
        let mut need_full_covered = false;
        let mut need_excl_scan = false;
        let mut histogram_indices = [0usize; MAX_FUSED];
        let mut num_histograms = 0usize;
        let mut fallback_mask: u16 = 0;

        for (idx, est) in estimators.iter().enumerate() {
            match est {
                CoverageEstimator::MeanGenomeCoverageEstimator {
                    contig_end_exclusion,
                    ..
                } => {
                    let excl = *contig_end_exclusion;
                    match primary_excl {
                        None => {
                            primary_excl = Some(excl);
                            need_excl_scan = true;
                        }
                        Some(pe) if pe == excl => {
                            need_excl_scan = true;
                        }
                        Some(_) => {
                            fallback_mask |= 1u16 << idx;
                        }
                    }
                }
                CoverageEstimator::TrimmedMeanGenomeCoverageEstimator {
                    contig_end_exclusion,
                    ..
                }
                | CoverageEstimator::PileupCountsGenomeCoverageEstimator {
                    contig_end_exclusion,
                    ..
                }
                | CoverageEstimator::VarianceGenomeCoverageEstimator {
                    contig_end_exclusion,
                    ..
                } => {
                    let excl = *contig_end_exclusion;
                    match primary_excl {
                        None => {
                            primary_excl = Some(excl);
                            need_excl_scan = true;
                            histogram_indices[num_histograms] = idx;
                            num_histograms += 1;
                        }
                        Some(pe) if pe == excl => {
                            need_excl_scan = true;
                            histogram_indices[num_histograms] = idx;
                            num_histograms += 1;
                        }
                        Some(_) => {
                            fallback_mask |= 1u16 << idx;
                        }
                    }
                }
                CoverageEstimator::CoverageFractionGenomeCoverageEstimator { .. }
                | CoverageEstimator::NumCoveredBasesCoverageEstimator { .. }
                | CoverageEstimator::RPKMCoverageEstimator { .. }
                | CoverageEstimator::TPMCoverageEstimator { .. } => {
                    need_full_covered = true;
                }
                CoverageEstimator::ReferenceLengthCalculator { .. }
                | CoverageEstimator::ReadsPerBaseCalculator { .. }
                | CoverageEstimator::ReadCountCalculator { .. }
                | CoverageEstimator::AverageIdentityEstimator { .. } => {}
                CoverageEstimator::StrobealignAembEstimator { .. } => unreachable!(),
            }
        }

        let excl_valid = primary_excl.map_or(false, |e| e * 2 < len_u64);
        let mut full_covered_bases: u64 = 0;
        let mut excl_covered_bases: u64 = 0;
        let mut excl_total_count: u64 = 0;

        if need_excl_scan && excl_valid {
            let excl = primary_excl.unwrap() as usize;
            let start_from = excl;
            let end_at = len - excl - 1;
            let mut cumulative_sum: i32 = 0;

            if need_full_covered {
                for &current in &ups_and_downs[..start_from] {
                    cumulative_sum += current;
                    if cumulative_sum > 0 {
                        full_covered_bases += 1;
                    }
                }
            } else {
                for &current in &ups_and_downs[..start_from] {
                    cumulative_sum += current;
                }
            }

            let hists = &histogram_indices[..num_histograms];
            match hists {
                [] => {
                    for &current in &ups_and_downs[start_from..=end_at] {
                        cumulative_sum += current;
                        if cumulative_sum > 0 {
                            excl_covered_bases += 1;
                        }
                        excl_total_count += cumulative_sum as u64;
                    }
                }
                &[hist_idx] => {
                    let counts = match &mut estimators[hist_idx] {
                        CoverageEstimator::TrimmedMeanGenomeCoverageEstimator {
                            counts, ..
                        }
                        | CoverageEstimator::PileupCountsGenomeCoverageEstimator {
                            counts, ..
                        }
                        | CoverageEstimator::VarianceGenomeCoverageEstimator { counts, .. } => {
                            counts
                        }
                        _ => unreachable!(),
                    };
                    for &current in &ups_and_downs[start_from..=end_at] {
                        cumulative_sum += current;
                        if cumulative_sum > 0 {
                            excl_covered_bases += 1;
                        }
                        excl_total_count += cumulative_sum as u64;
                        let depth = cumulative_sum as usize;
                        if counts.len() <= depth {
                            counts.resize(depth + 1, 0);
                        }
                        counts[depth] += 1;
                    }
                }
                _ => {
                    for &current in &ups_and_downs[start_from..=end_at] {
                        cumulative_sum += current;
                        if cumulative_sum > 0 {
                            excl_covered_bases += 1;
                        }
                        excl_total_count += cumulative_sum as u64;
                        let depth = cumulative_sum as usize;
                        for &hist_idx in hists {
                            let counts = match &mut estimators[hist_idx] {
                                CoverageEstimator::TrimmedMeanGenomeCoverageEstimator {
                                    counts,
                                    ..
                                }
                                | CoverageEstimator::PileupCountsGenomeCoverageEstimator {
                                    counts,
                                    ..
                                }
                                | CoverageEstimator::VarianceGenomeCoverageEstimator {
                                    counts,
                                    ..
                                } => counts,
                                _ => unreachable!(),
                            };
                            if counts.len() <= depth {
                                counts.resize(depth + 1, 0);
                            }
                            counts[depth] += 1;
                        }
                    }
                }
            }

            if need_full_covered {
                full_covered_bases += excl_covered_bases;
                for &current in &ups_and_downs[end_at + 1..] {
                    cumulative_sum += current;
                    if cumulative_sum > 0 {
                        full_covered_bases += 1;
                    }
                }
            }
        } else if need_full_covered {
            let mut cumulative_sum: i32 = 0;
            for &current in ups_and_downs.iter() {
                cumulative_sum += current;
                if cumulative_sum > 0 {
                    full_covered_bases += 1;
                }
            }
        }

        let excl_bases = if excl_valid {
            len_u64 - 2 * primary_excl.unwrap()
        } else {
            0
        };
        for (idx, est) in estimators.iter_mut().enumerate() {
            if (fallback_mask & (1u16 << idx)) != 0 {
                est.add_contig(
                    ups_and_downs,
                    num_mapped_reads_in_contig,
                    total_mismatches_in_contig,
                    sum_identity_in_contig,
                );
                continue;
            }
            match est {
                CoverageEstimator::MeanGenomeCoverageEstimator {
                    total_count,
                    total_bases,
                    num_covered_bases,
                    num_mapped_reads,
                    total_mismatches,
                    ..
                } => {
                    *num_mapped_reads += num_mapped_reads_in_contig;
                    if excl_valid {
                        *total_bases += excl_bases;
                        *total_mismatches += total_mismatches_in_contig;
                        *num_covered_bases += excl_covered_bases;
                        *total_count += excl_total_count;
                    }
                }
                CoverageEstimator::TrimmedMeanGenomeCoverageEstimator {
                    observed_contig_length,
                    num_covered_bases,
                    num_mapped_reads,
                    ..
                }
                | CoverageEstimator::PileupCountsGenomeCoverageEstimator {
                    observed_contig_length,
                    num_covered_bases,
                    num_mapped_reads,
                    ..
                }
                | CoverageEstimator::VarianceGenomeCoverageEstimator {
                    observed_contig_length,
                    num_covered_bases,
                    num_mapped_reads,
                    ..
                } => {
                    *num_mapped_reads += num_mapped_reads_in_contig;
                    if excl_valid {
                        *observed_contig_length += excl_bases;
                        *num_covered_bases += excl_covered_bases;
                    }
                }
                CoverageEstimator::CoverageFractionGenomeCoverageEstimator {
                    total_bases,
                    num_covered_bases,
                    num_mapped_reads,
                    ..
                }
                | CoverageEstimator::NumCoveredBasesCoverageEstimator {
                    total_bases,
                    num_covered_bases,
                    num_mapped_reads,
                    ..
                }
                | CoverageEstimator::RPKMCoverageEstimator {
                    total_bases,
                    num_covered_bases,
                    num_mapped_reads,
                    ..
                }
                | CoverageEstimator::TPMCoverageEstimator {
                    total_bases,
                    num_covered_bases,
                    num_mapped_reads,
                    ..
                } => {
                    *num_mapped_reads += num_mapped_reads_in_contig;
                    *total_bases += len_u64;
                    *num_covered_bases += full_covered_bases;
                }
                CoverageEstimator::ReferenceLengthCalculator {
                    observed_contig_length,
                    num_mapped_reads,
                }
                | CoverageEstimator::ReadsPerBaseCalculator {
                    observed_contig_length,
                    num_mapped_reads,
                } => {
                    *observed_contig_length += len_u64;
                    *num_mapped_reads += num_mapped_reads_in_contig;
                }
                CoverageEstimator::ReadCountCalculator { num_mapped_reads } => {
                    *num_mapped_reads += num_mapped_reads_in_contig;
                }
                CoverageEstimator::AverageIdentityEstimator {
                    sum_identity,
                    num_reads,
                } => {
                    *num_reads += num_mapped_reads_in_contig;
                    *sum_identity += sum_identity_in_contig;
                }
                CoverageEstimator::StrobealignAembEstimator { .. } => unreachable!(),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_trimmed_mean_uniform_exact() {
        let mut est = CoverageEstimator::new_estimator_trimmed_mean(0.05, 0.95, 0.0, 0);
        let mut ud = vec![0i32; 100];
        ud[0] = 10;
        est.add_contig(&ud, 10, 0, 0.0);
        let cov = est.calculate_coverage(&[]);
        assert_eq!(cov, 10.0);
    }

    #[test]
    fn test_variance_large_high_coverage_no_cancellation() {
        let mut est = CoverageEstimator::new_estimator_variance(0.0, 0);
        // Half at 100x, half at 102x across 2_000_000 bases -> exact variance is ~1.0
        let mut ud = vec![0i32; 2_000_000];
        ud[0] = 100;
        ud[1_000_000] = 2;
        est.add_contig(&ud, 1000, 0, 0.0);
        let var = est.calculate_coverage(&[]);
        assert!(
            (var - 1.0).abs() < 1e-4,
            "expected variance ~1.0, got {}",
            var
        );
    }

    #[test]
    fn test_exclude_mismatches_short_contig_no_underflow() {
        let mut est = CoverageEstimator::new_estimator_mean(0.0, 75, true);
        // Short contig (len 100 <= 2 * 75) with mismatches must not leak into total_mismatches
        let short_ud = vec![0i32; 100];
        est.add_contig(&short_ud, 5, 500, 0.0);
        // Normal contig with 10x coverage and 0 mismatches
        let mut normal_ud = vec![0i32; 250];
        normal_ud[0] = 10;
        est.add_contig(&normal_ud, 10, 0, 0.0);
        let cov = est.calculate_coverage(&[]);
        assert_eq!(cov, 10.0);
    }

    #[test]
    fn test_unobserved_short_contig_consistent_with_observed() {
        // Contig shorter than 2 * 75 contributes 0 bases whether observed or unobserved
        let mut est = CoverageEstimator::new_estimator_mean(0.0, 75, false);
        let mut normal_ud = vec![0i32; 250];
        normal_ud[0] = 10;
        est.add_contig(&normal_ud, 10, 0, 0.0);
        let cov = est.calculate_coverage(&[100, 150]);
        assert_eq!(cov, 10.0);
    }

    #[test]
    fn test_fused_add_contig_matches_sequential() {
        let build_estimators = || {
            vec![
                CoverageEstimator::new_estimator_mean(0.0, 75, false),
                CoverageEstimator::new_estimator_trimmed_mean(0.05, 0.95, 0.0, 75),
                CoverageEstimator::new_estimator_variance(0.0, 75),
                CoverageEstimator::new_estimator_covered_fraction(0.0),
                CoverageEstimator::new_estimator_covered_bases(0.0),
                CoverageEstimator::new_estimator_read_count(),
                CoverageEstimator::new_estimator_length(),
                // Differing contig_end_exclusion to exercise fallback path
                CoverageEstimator::new_estimator_mean(0.0, 10, true),
            ]
        };

        let mut fused = build_estimators();
        let mut seq = build_estimators();

        // Contig 1: normal length with varying depth across ends and middle
        let mut ud1 = vec![0i32; 400];
        ud1[10] += 5;
        ud1[100] += 7;
        ud1[200] -= 3;
        ud1[350] -= 9;

        // Contig 2: short contig (< 2 * 75, >= 2 * 10)
        let mut ud2 = vec![0i32; 120];
        ud2[5] += 4;
        ud2[100] -= 4;

        for (ud, reads, mm, id) in [(&ud1, 25u64, 3u64, 24.5f64), (&ud2, 8u64, 1u64, 7.8f64)] {
            CoverageEstimator::add_contig_to_estimators(&mut fused, ud, reads, mm, id);
            for est in seq.iter_mut() {
                est.add_contig(ud, reads, mm, id);
            }
        }

        for (i, (f, s)) in fused.iter_mut().zip(seq.iter_mut()).enumerate() {
            let fc = f.calculate_coverage(&[50]);
            let sc = s.calculate_coverage(&[50]);
            assert_eq!(fc.to_bits(), sc.to_bits(), "estimator {} mismatch: {} vs {}", i, fc, sc);
        }
    }
}
