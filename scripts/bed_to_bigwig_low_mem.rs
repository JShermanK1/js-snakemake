#!rust-script
//!
//! ```cargo
//! [dependencies]
//! polars = "0.20"
//! rayon= "1.5.1"
//! ```
//! 
//! 

use std::fs::{self, File};
use polars::prelude::*;
use rayon::prelude::*;
use std::process::{Command, Stdio};
use std::path::{PathBuf};
use std::io::{ErrorKind,
              BufWriter,
              BufReader,
              Write,
              BufRead,
              Error};


fn get_scaling_factor(max_reads: f64, totalreads: f64, genome_size: f64, spikecount: f64) -> f64 {
    let max_over_total = totalreads / max_reads;
    return (max_over_total * genome_size ) / ( max_over_total * spikecount )
}

fn main() -> Result<()> {
    println!("Starting rust script");
    let df;
    let spikecount: Option<&ChunkedArray<Float64Type>>;
    {
        
        let spikeins = PathBuf::from(&snakemake.input.spike_ins);
        df = CsvReader::from_path(spikeins)?
                        .infer_schema(None)
                            .has_header(false)
                            .finish().unwrap_or(DataFrame::default());
        if !df.is_empty() {                    
        spikecount = Some(df[0].f64().expect("spike count did not contain f64's"));
        println!("Got spikeins, scaling bedgraphs")
        } else {
        spikecount = None;
        println!("No spikein")
        }
        
    }

    println!("Counting human reads");
    let mut humancount = vec![0f64; snakemake.input.beds.len()];
    snakemake.input.beds.par_iter().zip(&mut humancount).for_each(|(bed, count): (&String, &mut f64)| {
        let bed_count =  Command::new("/home/gdtheisenlab/lab/expts/snakemake/working/etc/xsv/bin/xsv")
                                .args(["count", bed])
                                .output()
                                .expect("Error counting bed entries");
        let value = String::from_utf8(bed_count.stdout).unwrap()
                            .trim_end()
                            .to_string();
        println!("{} : {}", bed, value);
        *count = value.parse::<f64>()
                    .expect("error parsing bed count");
    } );
    println!("Got humancount");
    let genome_size = std::str::from_utf8(&fs::read(PathBuf::from(&snakemake.input.genome_size))?)
                        .unwrap()
                        .parse::<f64>()
                        .expect("error parsing genome size");

    let mut scaling_factors;
    let totalreads;
    if let Some(spikecount_arr) = &spikecount {
        totalreads = spikecount_arr.into_iter().zip(&humancount)
                        .map(|(spike, human)| spike.unwrap_or(0f64) + human)
                        .collect::<Series>();
    let max_reads = totalreads.max().unwrap();
    scaling_factors = totalreads.f64().unwrap()
                        .into_iter().zip(spikecount_arr.into_iter())
                        .map(|(total, spike)| {
                            vec![get_scaling_factor(max_reads, total.unwrap_or(0f64), genome_size, spike.unwrap_or(0f64)); 
                                    &snakemake.input.size_beds.len() / &snakemake.input.beds.len()]
                        }).collect::<Vec<Vec<f64>>>()
                        .concat();
    let max = scaling_factors.clone()
                            .into_iter()
                            .reduce(f64::max)
                            .unwrap();
    for mut factor in scaling_factors.iter_mut() {
        *factor /= max;
    }
    } else {
        scaling_factors = vec![1f64; snakemake.input.size_beds.len()];
    };
    println!("Got scaling factors: {:?}", scaling_factors);
 
    snakemake.output.bedgraphs.par_iter()
                                .zip(&scaling_factors)
                                .zip(&snakemake.input.size_beds)
                                .zip(&snakemake.output.bigwigs)
                                .for_each(|(((bedgraph, scaling_factor), bed), bigwig)| {
                                    println!("{} {} {} {}", bedgraph, bed, bigwig, scaling_factor);
                                    {
                                        let bedgraph_f = File::create(PathBuf::from(bedgraph.to_string())).expect("Error parsing bedgraph file path");
                                        let coverage = Command::new("genomeCoverageBed")
                                                                .args(["-bg", "-i", &bed, "-scale", &scaling_factor.to_string(), "-g", &snakemake.params.chrom_info])
                                                                .stdout(Stdio::piped())
                                                                .spawn().unwrap()
                                                                .stdout
                                                                .ok_or_else(|| Error::new(ErrorKind::Other, "Could not capture stdout for CoverageBed"))
                                                                .unwrap();
                                        
                                        let mut writer = BufWriter::with_capacity(1024 * 1024 * 100, bedgraph_f);
                                        let reader = BufReader::new(coverage);

                                        reader.lines().for_each(|l| writer.write_all((l.unwrap() + "\n").as_bytes()).expect("error writing bedgraph"));
                                        writer.flush().unwrap();
                                    }

                                    let status = Command::new("bedGraphToBigWig")
                                                            .args([&bedgraph, &snakemake.params.chrom_info, &bigwig])
                                                            .status()
                                                            .expect("bedGraphToBigWig initialization error");
                                    assert!(status.success());
                                });
    {                            
    let mut norm_f = File::create(PathBuf::from(&snakemake.output.norm_csv.to_string()))
                      .expect("error parsing norm_csv path");
    for factor in scaling_factors {
        norm_f.write_all((factor.to_string() + "\n").as_bytes()).expect("error writing norm_csv");
    }
    }
    Ok(())
}