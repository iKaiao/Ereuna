use crate::fastq::{self, Record};
use anyhow::{Context, Result, ensure};
use flate2::{Compression, write::GzEncoder};
use rayon::{ThreadPool, ThreadPoolBuilder, prelude::*};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::ops::Range;
use std::path::Path;

const SEED_LEN: usize = 16;
const SEED_MISMATCHES: u32 = 2;
const SIMPLE_SCORE: f32 = 10.0;
const PALINDROME_SCORE: f32 = 30.0;
const MIN_READ_THROUGH: usize = 8;
const MATCH_SCORE: f32 = std::f32::consts::LOG10_2 * 2.0;
const MIN_LENGTH: usize = 36;
const WINDOW: usize = 4;
const WINDOW_QUALITY: u16 = 15;
const BATCH_SIZE: usize = 1024;
const LOW_BITS: u32 = 0x5555_5555;

// Read-through motifs for the paired-end TruSeq DNA/RNA profile. Each prefix
// used in the overlap calculation is the reverse complement of the other
// mate's read-through motif.
const TRUSEQ_READ1: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC";
const TRUSEQ_READ2: &[u8] = b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA";

pub struct Trimmer {
    adapters: Adapters,
    pool: ThreadPool,
}

impl Trimmer {
    pub fn new(adapter: Option<&Path>, threads: u32) -> Result<Self> {
        let adapters = match adapter {
            Some(path) => Adapters::from_fasta(path)
                .with_context(|| format!("Reading adapter FASTA {}", path.display()))?,
            None => Adapters {
                prefixes: vec![[
                    reverse_complement(TRUSEQ_READ2),
                    reverse_complement(TRUSEQ_READ1),
                ]],
                simple: Default::default(),
            },
        };
        Ok(Self {
            adapters,
            pool: ThreadPoolBuilder::new()
                .num_threads(threads as usize)
                .build()?,
        })
    }

    pub fn run(&self, input: [&Path; 2], output: [&Path; 4], log: &mut File) -> Result<()> {
        let [mut forward, mut reverse] = [
            fastq::open(input[0]).with_context(|| format!("Opening {}", input[0].display()))?,
            fastq::open(input[1]).with_context(|| format!("Opening {}", input[1].display()))?,
        ];
        let mut writers = output
            .iter()
            .map(|path| {
                Ok(GzEncoder::new(
                    BufWriter::new(File::create(path)?),
                    Compression::fast(),
                ))
            })
            .collect::<Result<Vec<_>>>()?;
        let mut pairs: Vec<Pair> = (0..BATCH_SIZE).map(|_| Pair::default()).collect();
        let mut total = 0usize;
        let mut retained = [0usize; 3];
        loop {
            let mut count = 0;
            for pair in &mut pairs {
                let index = total + count + 1;
                let a = pair.reads[0]
                    .read(&mut *forward)
                    .with_context(|| format!("{} record {index}", input[0].display()))?;
                let b = pair.reads[1]
                    .read(&mut *reverse)
                    .with_context(|| format!("{} record {index}", input[1].display()))?;
                ensure!(
                    a == b,
                    "Paired FASTQ inputs have different lengths at record {index}"
                );
                if !a {
                    break;
                }
                count += 1;
            }
            if count == 0 {
                break;
            }
            let batch = &mut pairs[..count];
            self.pool.install(|| -> Result<()> {
                batch
                    .par_iter_mut()
                    .for_each_init(Scratch::default, |scratch, pair| {
                        pair.kept = self.adapters.trim_pair(&pair.reads, scratch);
                    });
                writers
                    .par_iter_mut()
                    .enumerate()
                    .try_for_each(|(stream, writer)| {
                        let mate = stream / 2;
                        let paired = stream.is_multiple_of(2);
                        for pair in batch.iter() {
                            if pair.kept[1 - mate].is_some() == paired
                                && let Some(range) = pair.kept[mate].clone()
                            {
                                pair.reads[mate].write_slice(writer, range)?;
                            }
                        }
                        Ok(())
                    })
            })?;
            for pair in batch {
                match pair.kept.each_ref().map(Option::is_some) {
                    [true, true] => retained[0] += 1,
                    [true, false] => retained[1] += 1,
                    [false, true] => retained[2] += 1,
                    [false, false] => {}
                }
            }
            total += count;
            if count < pairs.len() {
                break;
            }
        }
        for writer in writers {
            writer.finish()?.flush()?;
        }
        let dropped = total - retained.iter().sum::<usize>();
        writeln!(
            log,
            "Input pairs: {total}\nPaired: {}\nR1 only: {}\nR2 only: {}\nDropped: {dropped}",
            retained[0], retained[1], retained[2]
        )?;
        Ok(())
    }
}

#[derive(Default)]
struct Pair {
    reads: [Record; 2],
    kept: [Option<Range<usize>>; 2],
}

struct Adapters {
    prefixes: Vec<[Vec<u8>; 2]>,
    // Index 0 is R1, index 1 is R2, and index 2 is shared.
    simple: [Vec<SimpleAdapter>; 3],
}

struct SimpleAdapter {
    sequence: Vec<u8>,
    seeds: Vec<Seed>,
    stride: usize,
}

impl Adapters {
    fn from_fasta(path: &Path) -> Result<Self> {
        let content = fs::read_to_string(path)?;
        let mut entries = BTreeMap::<&str, Vec<u8>>::new();
        let mut name = None;
        for line in content
            .lines()
            .map(str::trim)
            .filter(|line| !line.is_empty())
        {
            if let Some(header) = line.strip_prefix('>') {
                let header = header
                    .split_whitespace()
                    .next()
                    .context("Empty FASTA header")?;
                entries.insert(header, Vec::new());
                name = Some(header);
            } else {
                let sequence = entries
                    .get_mut(name.context("Adapter FASTA must start with a header")?)
                    .context("Missing FASTA record")?;
                sequence.extend(
                    line.bytes()
                        .filter(|b| !b.is_ascii_whitespace())
                        .map(|b| b.to_ascii_uppercase()),
                );
            }
        }
        ensure!(!entries.is_empty(), "The adapter FASTA has no records");
        ensure!(
            entries.values().all(|sequence| !sequence.is_empty()),
            "The adapter FASTA contains an empty sequence"
        );
        let mut prefixes = Vec::new();
        let paired: Vec<_> = entries
            .keys()
            .filter_map(|name| {
                let prefix = name.strip_suffix("/1")?.strip_prefix("Prefix")?;
                let mate = format!("Prefix{prefix}/2");
                entries.contains_key(mate.as_str()).then_some((*name, mate))
            })
            .collect();
        for (a, b) in paired {
            let mut one = entries.remove(a).expect("prefix was found above");
            let mut two = entries.remove(b.as_str()).expect("mate was found above");
            let shared = one.len().min(two.len());
            one.drain(..one.len() - shared);
            two.drain(..two.len() - shared);
            prefixes.push([one, two]);
        }
        let mut simple: [Vec<SimpleAdapter>; 3] = Default::default();
        for (name, sequence) in entries {
            let index = if name.ends_with("/1") {
                0
            } else if name.ends_with("/2") {
                1
            } else {
                2
            };
            if !simple[index]
                .iter()
                .any(|adapter| adapter.sequence == sequence)
            {
                let mut seeds = Vec::new();
                pack_seeds(&sequence, &mut seeds);
                let stride = if sequence.len() >= 24 { 4 } else { 1 };
                simple[index].push(SimpleAdapter {
                    sequence,
                    seeds,
                    stride,
                });
            }
        }
        Ok(Self { prefixes, simple })
    }

    fn trim_pair(&self, reads: &[Record; 2], scratch: &mut Scratch) -> [Option<Range<usize>>; 2] {
        let overlap = self
            .prefixes
            .iter()
            .filter_map(|p| palindrome(reads, p, scratch))
            .min();
        std::array::from_fn(|mate| {
            if mate == 1 && overlap.is_some() {
                return None;
            }
            if !self.simple[mate].is_empty() || !self.simple[2].is_empty() {
                pack_seeds(&reads[mate].sequence, &mut scratch.seeds_a);
            }
            let clip = self.simple[mate]
                .iter()
                .chain(&self.simple[2])
                .filter_map(|adapter| simple_clip(&reads[mate], &scratch.seeds_a, adapter))
                .min();
            let end = overlap
                .into_iter()
                .chain(clip)
                .min()
                .unwrap_or(reads[mate].sequence.len())
                .min(reads[mate].sequence.len());
            quality_clip(&reads[mate], end)
        })
    }
}

#[derive(Default)]
struct Scratch {
    forward: Vec<u8>,
    reverse: Vec<u8>,
    seeds_a: Vec<Seed>,
    seeds_b: Vec<Seed>,
}

fn palindrome(reads: &[Record; 2], prefix: &[Vec<u8>; 2], scratch: &mut Scratch) -> Option<usize> {
    let [len_a, len_b] = reads.each_ref().map(|read| read.sequence.len());
    let shortest_read = len_a.min(len_b);
    let longest_read = len_a.max(len_b);
    if shortest_read < SEED_LEN {
        return None;
    }
    let maximum_insert = longest_read.checked_sub(MIN_READ_THROUGH)?;
    let prefix_length = prefix[0].len();
    scratch.forward.clear();
    scratch.forward.extend_from_slice(&prefix[0]);
    scratch
        .forward
        .extend(reads[0].sequence.iter().map(u8::to_ascii_uppercase));
    scratch.reverse.clear();
    scratch.reverse.extend(
        reads[1]
            .sequence
            .iter()
            .rev()
            .chain(prefix[1].iter().rev())
            .map(|&b| complement(b)),
    );
    let a = &scratch.forward;
    let b = &scratch.reverse;
    pack_seeds(a, &mut scratch.seeds_a);
    pack_seeds(b, &mut scratch.seeds_b);
    let max_anchor = shortest_read + prefix_length - SEED_LEN;
    let first_insert = SEED_LEN.saturating_sub(prefix_length);
    let initial_scan = prefix_length.saturating_sub(SEED_LEN);
    (first_insert..=maximum_insert).find(|&insert| {
        let overlap = 2 * prefix_length + insert;
        // This keeps the seed near the middle as the proposed overlap grows,
        // even when only the longer mate extends past the insert.
        let scan = prefix_length + insert - SEED_LEN;
        let anchor = (prefix_length + scan / 2 - initial_scan / 2).min(max_anchor);
        let other_side = overlap - anchor - SEED_LEN;
        let first = aligned_seed(
            &scratch.seeds_a,
            &scratch.seeds_b,
            anchor,
            b.len() as isize - (other_side + SEED_LEN) as isize,
        );
        let second = aligned_seed(
            &scratch.seeds_b,
            &scratch.seeds_a,
            b.len() - anchor - SEED_LEN,
            other_side as isize,
        );
        if !first && !second {
            return false;
        }
        let offset = overlap as isize - b.len() as isize;
        let lo = offset.max(0) as usize;
        let hi = a.len().min(overlap);
        if (hi - lo) as f32 * MATCH_SCORE < PALINDROME_SCORE {
            return false;
        }
        let mut score = 0.0;
        for (i, &base) in a.iter().enumerate().take(hi).skip(lo) {
            let j = (i as isize - offset) as usize;
            let mate = b[j];
            if base == b'N' || mate == b'N' {
                continue;
            }
            if base == mate {
                score += MATCH_SCORE;
            } else {
                let q1 = i
                    .checked_sub(prefix[0].len())
                    .map_or(100, |k| phred(&reads[0], k));
                let q2 = reads[1]
                    .sequence
                    .len()
                    .checked_sub(j + 1)
                    .map_or(100, |k| phred(&reads[1], k));
                score -= f32::from(q1.min(q2) / 10);
            }
        }
        score >= PALINDROME_SCORE
    })
}

#[derive(Clone, Copy)]
struct Seed {
    bits: u32,
    missing: u32,
}

fn pack_seeds(sequence: &[u8], seeds: &mut Vec<Seed>) {
    seeds.clear();
    let mut bits = 0u32;
    let mut missing = 0u32;
    for (i, &base) in sequence.iter().enumerate() {
        let code = base_code(base);
        bits = (bits << 2) | u32::from(code & 3);
        missing = (missing << 2) | u32::from(code == 4);
        if i + 1 >= SEED_LEN {
            seeds.push(Seed { bits, missing });
        }
    }
}

fn aligned_seed(a: &[Seed], b: &[Seed], a_start: usize, b_start: isize) -> bool {
    let (Some(a), Some(b)) = (a.get(a_start), b.get(b_start as usize)) else {
        return false;
    };
    let xor = a.bits ^ b.bits;
    let called_differences = ((xor | xor >> 1) & LOW_BITS) & !(a.missing | b.missing);
    2 * called_differences.count_ones() + (a.missing ^ b.missing).count_ones()
        <= 2 * SEED_MISMATCHES
}

fn simple_clip(read: &Record, read_seeds: &[Seed], adapter: &SimpleAdapter) -> Option<usize> {
    let minimum_match = (SIMPLE_SCORE / MATCH_SCORE).ceil() as usize;
    if read.sequence.len() < minimum_match || adapter.sequence.len() < minimum_match {
        return None;
    }
    let min = minimum_match as isize;
    let max_end = (read.sequence.len() as isize) - min;
    let max_left = (adapter.sequence.len() as isize) - min;
    for shift in -max_left..=max_end {
        let (r, a) = (shift.max(0) as usize, (-shift).max(0) as usize);
        let overlap = (read.sequence.len() - r).min(adapter.sequence.len() - a);
        let bases = &read.sequence[r..r + overlap];
        let motif = &adapter.sequence[a..a + overlap];
        let first = a.next_multiple_of(adapter.stride);
        let seeded = (first..=a + overlap - SEED_LEN)
            .step_by(adapter.stride)
            .any(|start| aligned_seed(read_seeds, &adapter.seeds, r + start - a, start as isize));
        if !seeded {
            continue;
        }
        let mut score = 0.0f32;
        for (i, (&base, &motif)) in bases.iter().zip(motif).enumerate() {
            if same_base(base, motif) {
                score += MATCH_SCORE;
            } else if base_code(motif) != 4 && phred(read, r + i) != 0 {
                score = 0.0;
            }
            if score >= SIMPLE_SCORE {
                return Some(r);
            }
        }
    }
    None
}

fn quality_clip(read: &Record, end: usize) -> Option<Range<usize>> {
    let start = (0..end).find(|&i| phred(read, i) >= 3)?;
    let mut end = (start..end).rfind(|&i| phred(read, i) >= 3)? + 1;
    if end - start < MIN_LENGTH {
        return None;
    }
    let q = |i| u16::from(phred(read, i));
    let minimum = WINDOW_QUALITY * WINDOW as u16;
    let mut sum: u16 = (start..start + WINDOW).map(q).sum();
    if sum < minimum {
        return None;
    }
    for i in start + WINDOW..end {
        sum = sum + q(i) - q(i - WINDOW);
        if sum < minimum {
            end = i + 1;
            break;
        }
    }
    while end > start && q(end - 1) < WINDOW_QUALITY {
        end -= 1;
    }
    (end - start >= MIN_LENGTH).then_some(start..end)
}

fn phred(read: &Record, index: usize) -> u8 {
    if base_code(read.sequence[index]) == 4 {
        0
    } else {
        read.quality[index] - 33
    }
}

fn same_base(a: u8, b: u8) -> bool {
    let a = base_code(a);
    a != 4 && a == base_code(b)
}

fn base_code(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

fn complement(base: u8) -> u8 {
    match base_code(base) {
        0 => b'T',
        1 => b'G',
        2 => b'C',
        3 => b'A',
        _ => b'N',
    }
}

fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
    sequence.iter().rev().map(|&b| complement(b)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_through_in_only_the_longer_mate_still_clips_the_pair() -> Result<()> {
        let fragment = b"TTAGTTGTGCCGCAGCGAAGTAGTGCTTGAAATATGCGACCCCTAAGTAGG";
        let mut reads = [Record::default(), Record::default()];
        reads[0].sequence.extend_from_slice(fragment);
        reads[0].sequence.extend_from_slice(&TRUSEQ_READ1[..11]);
        reads[1].sequence = reverse_complement(fragment);
        reads[1].sequence.extend_from_slice(&TRUSEQ_READ2[..3]);
        for read in &mut reads {
            read.quality.resize(read.sequence.len(), b'I');
        }
        let trimmer = Trimmer::new(None, 1)?;
        let kept = trimmer.adapters.trim_pair(&reads, &mut Scratch::default());
        assert_eq!(kept, [Some(0..fragment.len()), None]);
        Ok(())
    }

    #[test]
    fn quality_trim_removes_ambiguous_ends_and_stops_at_a_low_window() {
        let mut read = Record::default();
        read.sequence.resize(60, b'C');
        read.sequence[..2].fill(b'N');
        read.quality.resize(60, b'I');
        read.quality[42..47].fill(b'+');
        assert_eq!(quality_clip(&read, 60), Some(2..42));
    }
}
