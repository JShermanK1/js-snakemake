#!rust-script
//!
//! ```cargo
//! [dependencies]
//! polars = "0.20"
//! rayon= "1.5.1"
//! xsv = "0.13.0"
//! ```
//! 
//! 

use std::fs::{self, File, write};
use polars::prelude::*;
use rayon::prelude::*;
use std::process::{Command, Stdio};
use std::path::{PathBuf};
use std::io::{Write, BufWriter, BufReader, self};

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
        } else {
        spikecount = None;
        }
        println!("Got spikeins");
    }

    let mut humancount = vec![0f64; snakemake.input.beds.len()];
    snakemake.input.beds.par_iter().zip(&mut humancount).for_each(|(bed, count): (&String, &mut f64)| {
        let bed_count =  Command::new("/home/gdtheisenlab/lab/expts/snakemake/working/etc/xsv/bin/xsv")
                                    .args(["count", bed])
                                    .output()
                                    .expect("Error counting bed entries");
        let value = String::from_utf8(bed_count.stdout).unwrap()
                            .trim_end()
                            .to_string();
        println!("{}", value);
        *count = value.parse::<f64>()
                        .expect("error parsing bed count");
    } );
    println!("Got humancount");
    let genome_size = std::str::from_utf8(&fs::read(PathBuf::from(&snakemake.input.genome_size))?)
                        .unwrap()
                        .parse::<f64>()
                        .expect("error parsing genome size");

    let scaling_factors;
    let totalreads;
    if let Some(spikecount_arr) = &spikecount {
        totalreads = spikecount_arr.into_iter().zip(&humancount)
                        .map(|(spike, human)| spike.unwrap_or(0f64) + human)
                        .collect::<Series>();
    let max_reads = totalreads.max().unwrap();
    scaling_factors = totalreads.f64().unwrap()
                        .into_iter().zip(spikecount_arr.into_iter())
                        .map(|(total, spike)| {
                            get_scaling_factor(max_reads, total.unwrap_or(0f64), genome_size, spike.unwrap_or(0f64))
                        }).collect::<Vec<f64>>();
    } else {
        scaling_factors = vec![1f64; snakemake.input.beds.len()]
    };
    println!("Got scaling factors");
 
    snakemake.output.bedgraphs.par_iter()
                                .zip(scaling_factors)
                                .zip(&snakemake.input.beds)
                                .zip(&snakemake.output.bigwigs)
                                .for_each(|(((bedgraph, scaling_factor), bed), bigwig)| {
                                    println!("{}", bedgraph);
                                    {
                                                                    
                                        let coverage = Command::new("genomeCoverageBed")
                                                                .args(["-bg", "-i", &bed, "-scale", &scaling_factor.to_string(), "-g", &snakemake.params.chrom_info])
                                                                .output() //puts whole bedgraph in mem
                                                                .expect("genomeCoverageBed initializiation error");
                                        
                                        assert!(coverage.status.success());
                                        
                                        //Write the whole bedgraph from mem to file
                                        fs::write(PathBuf::from(bedgraph.to_string()), coverage.stdout).expect("Error writing bedgraph");
                                    }
                                    let status = Command::new("bedGraphToBigWig")
                                                            .args([&bedgraph, &snakemake.params.chrom_info, &bigwig])
                                                            .status()
                                                            .expect("bedGraphToBigWig initialization error");
                                    assert!(status.success());
                                });
    
    Ok(())
}