use anyhow::{Result, ensure};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::ops::Range;
use std::path::Path;

const BUFFER_SIZE: usize = 64 * 1024;

pub fn open(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut file = BufReader::with_capacity(BUFFER_SIZE, File::open(path)?);
    if file.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
        Ok(Box::new(BufReader::with_capacity(
            BUFFER_SIZE,
            MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(file))
    }
}

#[derive(Default)]
pub struct Record {
    header: Vec<u8>,
    pub sequence: Vec<u8>,
    separator: Vec<u8>,
    pub quality: Vec<u8>,
}

impl Record {
    pub fn read(&mut self, reader: &mut dyn BufRead) -> Result<bool> {
        if !line(reader, &mut self.header)? {
            return Ok(false);
        }
        ensure!(
            line(reader, &mut self.sequence)?
                && line(reader, &mut self.separator)?
                && line(reader, &mut self.quality)?,
            "Truncated FASTQ record"
        );
        ensure!(
            self.header.starts_with(b"@")
                && self.separator.starts_with(b"+")
                && self.sequence.len() == self.quality.len()
                && !self.sequence.is_empty(),
            "Malformed FASTQ record"
        );
        ensure!(
            self.quality
                .iter()
                .all(|quality| (33..=126).contains(quality)),
            "Invalid Phred+33 byte in FASTQ record"
        );
        Ok(true)
    }

    pub fn write_slice(&self, writer: &mut impl Write, range: Range<usize>) -> Result<()> {
        for row in [
            &self.header[..],
            &self.sequence[range.clone()],
            &self.separator[..],
            &self.quality[range],
        ] {
            writer.write_all(row)?;
            writer.write_all(b"\n")?;
        }
        Ok(())
    }
}

fn line(reader: &mut dyn BufRead, buffer: &mut Vec<u8>) -> Result<bool> {
    buffer.clear();
    let read = reader.read_until(b'\n', buffer)?;
    if buffer.last() == Some(&b'\n') {
        buffer.pop();
    }
    if buffer.last() == Some(&b'\r') {
        buffer.pop();
    }
    Ok(read != 0)
}
