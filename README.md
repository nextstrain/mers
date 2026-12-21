# Nextstrain repository for MERS-CoV

This repository contains two workflows for the analysis of Middle East respiratory syndrome coronavirus (MERS-CoV) data:

- [`ingest/`](./ingest) - Download data from NCBI GenBank, clean and curate metadata (including host and geographic standardization), and upload to S3
- [`phylogenetic/`](./phylogenetic) - Filter sequences, align to `NC_019843.3`, construct time-resolved phylogenies, infer ancestral host and geographic traits, and export Auspice datasets for visualization

Each folder contains a `README.md` with more information. The results of running both workflows are intended to be publicly visible at [nextstrain.org/mers](https://nextstrain.org/mers):

- [nextstrain.org/mers/genome](https://nextstrain.org/mers/genome) — Full-genome phylogeny (`≥70%` coverage of `NC_019843.3`, 30,119 bp), annotated with MERS-CoV Clades A, B, C, C1, and C2
- [nextstrain.org/mers/spike](https://nextstrain.org/mers/spike) — Spike (`S`) gene phylogeny (`≥80%` coverage of the 4,062 bp `S` coding sequence), incorporating additional spike-only GenBank submissions

## Installation

Follow the [standard installation instructions](https://docs.nextstrain.org/en/latest/install.html) for Nextstrain's suite of software tools.

After you've installed the Nextstrain CLI, you can set up `mers` (once registered) with:

    nextstrain setup mers

## Quickstart

Run the default phylogenetic workflow via:

    nextstrain run mers phylogenetic mers-analysis
    nextstrain view mers-analysis

Or from a local clone of this repository:

    cd ingest && nextstrain build .
    cd ../phylogenetic && nextstrain build . \
        --config metadata_url=../ingest/results/metadata.tsv \
                 sequences_url=../ingest/results/sequences.fasta
    nextstrain view .

## Planned modeling improvements

This initial release builds a single maximum-likelihood / TreeTime phylogeny per target (`genome` and `spike`) with discrete trait analysis (DTA) for both geography (`region`, `country`) and host (`Camel`, `Human`). Two well-known biological features of MERS-CoV are prioritized for future iterations:

1. **Structured coalescent host dynamics ([Dudas et al. 2018](https://bedford.io/pdfs/papers/dudas-mers-structure.pdf)):** MERS-CoV circulates endemically in dromedary camels while humans act largely as transient dead-end hosts driven by repeated zoonotic spillover. Because human outbreaks are densely sampled relative to camel surveillance, symmetric DTA tends to misassign internal backbone nodes to humans and infer spurious `Human → Camel` jumps. Future iterations plan to replace or complement DTA with a structured coalescent model (e.g., MASCOT / BEAST2 integration following [`blab/mers-structure`](https://github.com/blab/mers-structure) and [`nextstrain/mers-beast-tutorial`](https://github.com/nextstrain/mers-beast-tutorial)).
2. **Recombination:** MERS-CoV undergoes frequent recombination within camel reservoirs. Future work can explore recombination-aware partitioning or screening while maintaining full-genome and spike tracking.

## Documentation

- [Running a pathogen workflow](https://docs.nextstrain.org/en/latest/tutorials/running-a-workflow.html)
- [Contributor documentation](./CONTRIBUTING.md)
