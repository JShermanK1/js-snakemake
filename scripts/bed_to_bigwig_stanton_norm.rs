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
use std::iter::repeat;


fn get_scaling_factor(max_reads: f64, totalreads: f64, genome_size: f64, spikecount: f64) -> f64 {
    let max_over_total = totalreads / max_reads;
    return (max_over_total * genome_size ) / ( max_over_total * spikecount )
}

fn main() -> Result<()> {
    println!("Starting rust script");
    let df;
    let spikecount: Option<Vec<f64>>;
    {
        
        let spikeins = PathBuf::from(&snakemake.input.spike_ins);
        df = CsvReader::from_path(spikeins)?
                            .infer_schema(None)
                            .has_header(false)
                            .finish().unwrap_or(DataFrame::default());
        if !df.is_empty() {                    
        spikecount = Some(df[0].f64().expect("spike count did not contain f64's")
                               .into_no_null_iter()
                               .collect());
        println!("Got spikeins, scaling bedgraphs")
        } else {
        spikecount = None;
        println!("No spikein")
        }
        
    }

    let scaling_factors: Vec<f64>;
    if let Some(spikecount_arr) = &spikecount {
    
        let min = spikecount_arr.clone()
                                 .into_iter()
                                 .reduce(f64::min)
                                 .unwrap();
        scaling_factors = spikecount_arr.into_iter()
            .map(|factor| {
            let scaled_factor = min / factor;
            repeat(scaled_factor).take(4)
            }).flatten().collect();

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

    let mut out_buf = BufWriter::with_capacity(100 * 1024_usize.pow(2), norm_f);
    for factor in scaling_factors {
        out_buf.write_all((factor.to_string() + "\n").as_bytes()).expect("error writing norm_csv");
    }
    out_buf.flush();
    }
    Ok(())
}