#!rust-script
//!
//! ```cargo
//! [dependencies]
//! 
//! ```
//! 
//! 

use std::fs::File;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::io::{BufReader, 
              BufWriter,
              Write,
              BufRead};
use std::error::Error;
use std::boxed::Box;

fn main() -> Result<(), Box<dyn Error>> {
    
    let bed_f = File::create(PathBuf::from(&snakemake.output[0].to_string())).expect("Error parsing bam file path");
    let mut bed_child = Command::new("bedtools")
                            .args(["bamtobed", "-bedpe", "-i", &snakemake.input[0].to_string()])
                            .stdout(Stdio::piped())
                            .spawn().expect("failed to execute bamtobed");
    
    let mut writer = BufWriter::with_capacity(1024 * 1024 * 100, bed_f);
    let reader = BufReader::new(bed_child.stdout
                                         .take()
                                         .expect("failed to capture process stdout"));

    reader.lines().for_each(|l| writer.write_all((l.unwrap() + "\n").as_bytes()).unwrap());
    writer.flush().unwrap();

    let exit_stat = bed_child.wait()
                             .expect("error waiting on process");

    assert!(exit_stat.success());

    Ok(())
}