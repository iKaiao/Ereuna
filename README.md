# Ereuna

[![Rust 1.97.1+](https://img.shields.io/badge/Rust-1.97.1%2B-orange)](Cargo.toml)
[![Apache License 2.0](https://img.shields.io/badge/License-Apache%202.0-blue)](LICENSE)

Ereuna is a Rust command-line tool for reference-based differential expression analysis of paired-end bacterial RNA-seq. It takes paired FASTQ reads, a sample manifest, and a reference genome in FASTA format. You can supply a matching GFF3 annotation or generate one with Prokka.

Ereuna calls Trimmomatic to trim paired reads, starts the native Bowtie2 aligner, and counts reads per gene with featureCounts. Its Rust code sorts and indexes BAM files, computes quality reports, runs DESeq2-compatible differential expression through rsdeseq2, and renders PCA, sample correlation, MA, and volcano plots.

Copyright © 2026 Topunit. Ereuna is available under the [Apache License 2.0](LICENSE). [Third-party notices](THIRD_PARTY_NOTICES.md) cover the Rust dependencies of the Ereuna binary. Trimmomatic, Bowtie2, featureCounts, and optional Prokka are installed separately and carry their own licenses. For questions and bug reports, use [GitHub Issues](https://github.com/iKaiao/Ereuna/issues).

## Repository files

| File or directory | Purpose |
| --- | --- |
| [src/](src/) | Rust workflow source. The command-line entry point is [main.rs](src/main.rs). |
| [Cargo.toml](Cargo.toml) and [Cargo.lock](Cargo.lock) | Cargo package metadata and locked Rust dependencies. |
| [bacterial_rnaseq.yml](bacterial_rnaseq.yml) | Conda environment for running a Cargo build. |
| [conda/](conda/) | Recipe and compiler configuration for building a local Conda package. |
| [samples.example.tsv](samples.example.tsv) | Template for sample names, conditions, and paired FASTQ paths. |

## Building and installing

Build with [Cargo](INSTALL.md#build-from-source) or [package and install with Conda](INSTALL.md#build-and-install-the-conda-package). The [installation guide](INSTALL.md) lists the runtime tools and platform requirements.

## Usage

Run `ereuna --help` to list available workflows. Use `ereuna rnaseq` for paired-end bacterial RNA-seq and `ereuna rnaseq --help` for its options.

- [Prepare the inputs](docs/usage.md#prepare-the-inputs)
- [Run the workflow](docs/usage.md#run-the-workflow)
- [Read the output files](docs/usage.md#output-files)
- [Resume a run](docs/usage.md#resuming-an-interrupted-run)
