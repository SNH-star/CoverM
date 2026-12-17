use std::collections::VecDeque;

use crate::bam_generator::{complete_processes, name_stoit};
use crate::bam_reads::BamReadsToFastq;
use crate::mapping_parameters::{MappingParameters, ReadFormat};
use crate::{coverage_printer, coverage_takers::*, OutputWriter};
// use crate::mosdepth_genome_coverage_estimators::*;

use csv;

struct MappingResultStruct {
    tmpfile: tempfile::TempPath,
    stoit_name: String,
}

pub fn strobealign_aemb_coverage(
    mapping_parameters: MappingParameters,
    coverage_taker: &mut CoverageTakerType,
    // _coverage_estimators: &mut [CoverageEstimator],
    // print_zero_coverage_contigs: bool,
    threads: u16,
    coverage_printer: &mut coverage_printer::CoveragePrinter,
    print_stream: &mut OutputWriter,
) {
    struct AembJob {
        reference: String,
        reads_args: String,
        extra_opts: String,
        result_path: String,
        log_path: String,
        log_file: tempfile::TempPath,
        bam_reads_converter: Option<BamReadsToFastq>,
    }

    let mut jobs: Vec<AembJob> = vec![];
    let mut mapping_results: Vec<MappingResultStruct> = vec![];
    for p1 in mapping_parameters {
        for p2 in p1 {
            debug!("Processing mapping parameters: {p2:?}");
            // Close file descriptors immediately via into_temp_path() so large
            // multi-sample runs do not exhaust ulimit -n (EMFILE) while queued.
            let mapping_result = tempfile::Builder::new()
                .prefix("coverm-strobealign-aemb-mapping-result")
                .tempfile()
                .unwrap_or_else(|_| panic!("Failed to create strobealign-aemb result tempfile"))
                .into_temp_path();
            let mapping_log = tempfile::Builder::new()
                .prefix("coverm-strobealign-aemb-mapping-log")
                .tempfile()
                .unwrap_or_else(|_| panic!("Failed to create strobealign-aemb log tempfile"))
                .into_temp_path();
            let bam_reads_converter = match p2.read_format {
                ReadFormat::SingleBam => Some(BamReadsToFastq::new(p2.read1, false)),
                ReadFormat::InterleavedBam => Some(BamReadsToFastq::new(p2.read1, true)),
                ReadFormat::Coupled | ReadFormat::Interleaved | ReadFormat::Single => None,
            };
            let read1 = match &bam_reads_converter {
                Some(converter) => converter
                    .fastq_path()
                    .to_str()
                    .expect("Failed to convert named pipe path to str")
                    .to_string(),
                None => p2.read1.to_string(),
            };
            let reads_args = match p2.read_format {
                ReadFormat::Coupled => format!("'{}' '{}'", read1, p2.read2.unwrap()),
                ReadFormat::Interleaved | ReadFormat::InterleavedBam => {
                    format!("--interleaved '{}'", read1)
                }
                ReadFormat::Single | ReadFormat::SingleBam => format!("'{}'", read1),
            };
            let extra_opts = p2
                .mapping_options
                .map(|o| format!(" {}", o))
                .unwrap_or_default();
            let result_path = mapping_result
                .to_str()
                .expect("Failed to get strobealign-aemb result path")
                .to_string();
            let log_path = mapping_log
                .to_str()
                .expect("Failed to get strobealign-aemb log path")
                .to_string();
            jobs.push(AembJob {
                reference: p2.reference.to_string(),
                reads_args,
                extra_opts,
                result_path,
                log_path,
                log_file: mapping_log,
                bam_reads_converter,
            });
            mapping_results.push(MappingResultStruct {
                tmpfile: mapping_result,
                stoit_name: name_stoit(p2.reference, p2.read1, true),
            });
        }
    }

    // Run strobealign-aemb jobs in parallel with bounded concurrency (capped at 2
    // concurrent processes so peak live memory stays <= 2x the strobealign reference
    // index on large coassemblies) while splitting the thread budget across workers.
    // Output order remains deterministic because `mapping_results` is iterated in
    // submission order below.
    let num_jobs = jobs.len();
    let total_threads = (threads as usize).max(1);
    let num_workers = if num_jobs <= 1 || total_threads <= 1 {
        1
    } else {
        num_jobs.min((total_threads / 2).max(1)).min(2)
    };
    let threads_per_job = (total_threads / num_workers).max(1);

    let run_job = |job: AembJob| {
        let cmd_string = format!(
            "strobealign --aemb -t {}{} '{}' {} > '{}' 2> '{}'{}",
            threads_per_job,
            job.extra_opts,
            job.reference,
            job.reads_args,
            job.result_path,
            job.log_path,
            match &job.bam_reads_converter {
                Some(converter) => format!(" && {}", converter.finish_command()),
                None => "".to_string(),
            },
        );
        if let Some(converter) = job.bam_reads_converter {
            converter.start();
        }
        debug!("Queuing cmd_string: {cmd_string}");
        let mut cmd = std::process::Command::new("bash");
        cmd.arg("-c")
            .arg(&cmd_string)
            .stderr(std::process::Stdio::piped());
        let process = cmd.spawn().expect("Unable to execute bash");
        complete_processes(
            vec![process],
            vec![cmd_string],
            vec!["strobealign-aemb log file".to_string()],
            vec![job.log_file],
            None,
        );
    };

    if num_workers == 1 {
        for job in jobs {
            run_job(job);
        }
    } else {
        info!(
            "Running {} strobealign-aemb jobs in parallel with {} concurrent processes ({} threads/process; peak RAM ~{}x reference index)",
            num_jobs, num_workers, threads_per_job, num_workers
        );
        let queue: std::sync::Mutex<VecDeque<AembJob>> =
            std::sync::Mutex::new(jobs.into_iter().collect());
        std::thread::scope(|s| {
            for _ in 0..num_workers {
                let queue_ref = &queue;
                let run_ref = &run_job;
                s.spawn(move || loop {
                    let next_job = {
                        let mut q = queue_ref.lock().unwrap();
                        q.pop_front()
                    };
                    match next_job {
                        Some(job) => run_ref(job),
                        None => break,
                    }
                });
            }
        });
    }

    // Read the mapping results and pass them to the coverage taker
    for mapping_result_tempfile in mapping_results {
        debug!("Starting stoid {}", mapping_result_tempfile.stoit_name);
        coverage_taker.start_stoit(&mapping_result_tempfile.stoit_name);
        // Read the TSV format
        let file = std::fs::File::open(&mapping_result_tempfile.tmpfile)
            .expect("Failed to open strobealign-aemb mapping result");
        let mut rdr = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .has_headers(false)
            .from_reader(file);
        for (i, result) in rdr.records().enumerate() {
            let record = result.expect("Failed to read strobealign-aemb mapping result");
            if record.len() != 2 {
                panic!(
                    "Unexpected number of columns in strobealign-aemb mapping result line {}: {:?}",
                    i, record
                );
            }
            coverage_taker.start_entry(i, &record[0]);
            coverage_taker.add_single_coverage(
                record[1]
                    .parse()
                    .expect("Failed to parse strobealign-aemb coverage"),
            );
            coverage_taker.finish_entry();
        }
    }
    coverage_printer.finalise_printing(coverage_taker, print_stream, None, &vec![], None, None);
}
