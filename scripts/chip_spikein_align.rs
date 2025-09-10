#!rust-script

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
    
    let sam_f = File::create(PathBuf::from(&snakemake.output[0].to_string())).expect("Error parsing bam file path");
    let mut bow_child = Command::new("bowtie2")
                            .args(["--very-sensitive",
                                   "--no-unal",
                                   "--no-mixed",
                                   "--no-discordant",
                                   "--dovetail",
                                   "--phred33",
                                   "-q", 
                                   "-I", "10",
                                   "-X", "700",
                                   "-x", &snakemake.params.genome.to_string(),
                                   "--threads", &snakemake.threads.to_string(),
                                   "-1", &snakemake.input.read1.to_string(),
                                   "-2", &snakemake.input.read2.to_string()])
                            .stdout(Stdio::piped())
                            .spawn().expect("failed to execute bowtie2");
    
    let mut writer = BufWriter::with_capacity(1024 * 1024 * 100, sam_f);
    let reader = BufReader::new(bow_child.stdout
                                         .take()
                                         .expect("failed to capture process stdout"));

    reader.lines().for_each(|l| writer.write_all((l.unwrap() + "\n").as_bytes()).unwrap());
    writer.flush().unwrap();

    let exit_stat = bow_child.wait()
                             .expect("error waiting on process");

    assert!(exit_stat.success());

    Ok(())
}