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
extern crate clap;
use clap::Arg;

fn cli() -> clap::Command<'static> {
    clap::Command::new("bamToTagalign")
                   .args(&[
                       Arg::new("input")
                            .long("input")
                            .short('i')
                            .required(true)
                            .takes_value(true)
                            .value_name("FILE"),
                        Arg::new("bedpe")
                             .long("bedpe")
                             .short('b')
                             .required(true)
                             .takes_value(true)
                             .value_name("FILE"),
                        Arg::new("tagalign")
                             .long("tag")
                             .short('t')
                             .required(true)
                             .takes_value(true)
                             .value_name("FILE"),
                   ])
}

fn main() -> Result<(), Box<dyn Error>> {

    let matches = cli().get_matches();

    let input = matches.value_of("input")
                       .expect("error parsing input")
                       .to_string();
    let bedpe = matches.value_of("bedpe")
                       .expect("error parsing bedpe path")
                       .to_string();
    let tag = matches.value_of("tagalign")
                     .expect("error parsing tagalign path")
                     .to_string();

    let mut bed_child = Command::new("bedtools")
                                .args(["bamtobed", "-bedpe", "-mate1", "-i", &input])
                                .stdout(Stdio::piped())
                                .spawn().expect("failed to execute bamtobed");

    let out = bed_child.stdout
                       .take().unwrap();

    let (gzip_s, gzip_r) = unbounded();
    let (tag_s, tag_r) = unbounded();
    let bed_buf = BufReader::new(out).lines();

    let gz_hdl = thread::Builder::new()
                    .name("bed_gzip".to_string())
                    .spawn(move || {

        let bedgz_f = File::create(PathBuf::from(bedpe.clone()))
                            .expect("failed to open bedpe.gz file");
        let bedgz_buf = BufWriter::with_capacity(100 * 1024 * 1024, bedgz_f);

        let mut bedgz_e = GzBuilder::new()
                                .filename(bedpe.rsplit_once('/').unwrap().1
                                               .rsplit_once('.').unwrap().0)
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

        let tagz_f = File::create(PathBuf::from(tag.clone()))
                        .expect("failed to open ta.gz file");
        let tagz_buf = BufWriter::with_capacity(100 * 1024 * 1024, tagz_f);

        let mut tagz_e = GzBuilder::new()
                            .filename(tag.rsplit_once('/').unwrap().1
                                         .rsplit_once('.').unwrap().0)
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