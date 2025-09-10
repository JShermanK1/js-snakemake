#!rust-script
//!
//! ```cargo
//! [dependencies]
//! polars = { version ="0.20" }
//! rayon= "1.5.1"
//! ```
//! 

use polars::prelude::*;
use rayon::ThreadPoolBuilder;
use std::fs::File;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::io::{BufReader, 
              BufWriter,
              Write,
              BufRead};

fn main() -> Result<()> {
    ThreadPoolBuilder::new()
                      .num_threads(snakemake.threads.clone() as usize)
                      .build_global()
                      .expect("failed to build threadpool");

    let mut no_m;
    {

        let mut bed = CsvReader::from_path(PathBuf::from(&snakemake.input[0].to_string()))?
                            .infer_schema(Some(5))
                            .with_projection(Some(vec![0, 1, 3, 5, 8, 9]))
                            //.with_n_threads(Some(snakemake.threads.clone() as usize))
                            .with_delimiter('\t' as u8)
                            .has_header(false)
                            .finish()?;
        println!("{}", bed);
        bed.set_column_names(&["chrom1", "start1", "chrom2", "end2", "strand1", "strand2"])?;

        no_m = bed.filter(&bed["chrom1"].not_equal("chrM"))?
                    .sort(&["chrom1", "start1"], vec![false, false])?;
    }
    let total = no_m.height() as f64;

    no_m.with_row_count_mut("index", Some(1));

    let distinct_frame = no_m.distinct_stable(Some(&["chrom1".to_string(), 
                                                     "start1".to_string(),
                                                     "chrom2".to_string(),
                                                     "end2".to_string(),
                                                     "strand1".to_string(),
                                                     "strand2".to_string()]), DistinctKeepStrategy::Last)?;
    let distinct = distinct_frame.height() as f64;

    let idx = distinct_frame.column("index")?;
    let shift = idx.shift(-1);
    println!("idx:{}", idx.head(Some(10)));
    println!("shift:{}", shift.head(Some(10)));
    let mut counts = &shift - idx;
    counts = counts.shift(1);
    counts = counts.u32()?
                    .fill_null_with_values(idx.u32()?.get(0).unwrap())?
                    .into_series();
    let counts_table = counts.value_counts()?;
    println!("{}", counts_table);
    
    let unique = counts_table["counts"].u32()?.get(0).unwrap() as f64;
    let pairs = counts_table["counts"].u32()?.get(1).unwrap_or(0) as f64;

    
    let nrf = distinct / total;
    let pbc1 = unique / distinct;
    let pbc2 = unique / pairs;
    
    let mut output = File::create(PathBuf::from(&snakemake.output[0])).expect("Error creating outputfile");

    output.write(format!("{}\t{}\t{}\t{}\t{}\t{}\t{}", total, distinct, unique, pairs, nrf, pbc1, pbc2).as_bytes())?;
                                
    Ok(())
}