#!rust-script
//!
//! ```cargo
//! [dependencies]
//! crossbeam-channel = "0.5.4"
//! flate2 = {version = "1.0.22"}
//! ```

use std::error::Error;
use std::boxed::Box;
use std::thread;
use crossbeam_channel::unbounded;
use std::io::{BufReader,
              BufWriter,
              BufRead,
              Write};
use std::process::{Stdio,
                   Command};
use std::fs::File;
use std::path::PathBuf;
use flate2::{GzBuilder, Compression};

fn main() -> Result<(), Box<dyn Error>> {

    let mut bed_child = Command::new("bedtools")
                                .args(["bamtobed", "-bedpe", "-mate1", "-i", &snakemake.input[0].to_string()])
                                .stdout(Stdio::piped())
                                .spawn().expect("failed to execute bamtobed");

    let out = bed_child.stdout
                       .take().unwrap();

    let (gzip_s, mut gzip_r) = unbounded();
    let (tag_s, mut tag_r) = unbounded();
    let bed_buf = BufReader::new(out).lines();

    let gz_hdl = thread::Builder::new()
                    .name("bed_gzip".to_string())
                    .spawn(move || {

        let bedgz_f = File::create(PathBuf::from(&snakemake.output.bedgz.to_string()))
                            .expect("failed to open bedpe.gz file");
        let mut bedgz_buf = BufWriter::with_capacity(100 * 1024 * 1024, bedgz_f);

        let mut bedgz_e = GzBuilder::new()
                                .filename((&snakemake.wildcards.sample).to_string() + ".bedpe")
                                .write(bedgz_buf, Compression::default());
        
        
        gzip_r.iter().for_each(|line: String| {
            bedgz_e.write_all(line.as_bytes())
                    .expect("error writing to bedgz");
        });
        

        let mut bedgz_buf = bedgz_e.finish()
                                   .expect("error finishing bedpe encoding");
        bedgz_buf.flush()
                .expect("error finishing write to bedgz");

        ()
    }).expect("failed to start bed_gzip thread");

    let tag_hdl = thread::Builder::new()
                        .name("tagAlign".to_string())
                        .spawn(move || {

        let tagz_f = File::create(PathBuf::from(&snakemake.output.tagz.to_string()))
                        .expect("failed to open ta.gz file");
        let tagz_buf = BufWriter::with_capacity(100 * 1024 * 1024, tagz_f);

        let mut tagz_e = GzBuilder::new()
                            .filename((&snakemake.wildcards.sample).to_string() + ".ta")
                            .write(tagz_buf, Compression::default());
        

        tag_r.iter().for_each(|line: String| {
            tagz_e.write_all(line.as_bytes())
                    .expect("error writing to tagz");
            });
        
        
        let mut tagz_buf = tagz_e.finish()
                                .expect("error finishing encoding ta.gz");
        tagz_buf.flush()
              .expect("error finishing write to tagz_buf");
        ()
    }).expect("failed to start tagAlign thread");
       
    
    bed_buf.for_each(|l| {
        let line = l.unwrap();
        let gzip_line = line.clone() + "\n";
        gzip_s.send(gzip_line)
            .expect("error sending on gzip_s");

        let bed_split: Vec<&str> = line.split("\t").collect();
        let tag_line = format!("{}\t{}\t{}\tN\t1000\t{}\n{}\t{}\t{}\tN\t1000\t{}\n",
                                bed_split[0],
                                bed_split[1],
                                bed_split[2],
                                bed_split[8],
                                bed_split[3],
                                bed_split[4],
                                bed_split[5],
                                bed_split[9]
                                );

        tag_s.send(tag_line)
            .expect("error sending on tag_s");
    });
    drop(gzip_s);
    drop(tag_s);

    let gz_status = gz_hdl.join();
    let tag_status = tag_hdl.join();
    assert!(gz_status.is_ok());
    assert!(tag_status.is_ok());

    Ok(())
}