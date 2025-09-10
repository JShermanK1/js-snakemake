#!rust-script
//!
//! 
//! 

use std::fs::{self, File};
use std::process::{Command, Stdio};
use std::path::{PathBuf};
use std::io::{BufWriter,
              BufReader,
              Write,
              BufRead};
use std::error::Error;


fn main() -> Result<(), Box<dyn Error>> {
    println!("Starting rust script");
    let out_f = File::create(PathBuf::from(&snakemake.output))
                    .expect("failed to open output");
    let mut out_buf = BufWriter::with_capacity(100 * 1024.pow(2), out_f);
    let in_f = File::open(PathBuf::from(&snakemake.input.bed))
                    .expect("failed to open input");
    let mut in_buf = BufReader::with_capacity(100 * 1024.pow(2), in_f);

    let lines = in_buf.lines();

    for line in lines {
        let mut data: Vec<String> = line.split_whitespace()
                       .collect();

        let count = data[3].parse::<f64>()
                        .expect("data colum 4 did not contain float");
        count *= &snakemake.params.scale;
        data[3] = count.to_string();

        let line_out = data.join("\t") + "\n";
        out_buf.write_all(line_out)
                .expect("error writing output");
    }

    out_buf.flush();

    Ok(())
}