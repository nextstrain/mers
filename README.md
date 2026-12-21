# Nextstrain repository for MERS-CoV

This repository contains two workflows for the analysis of Middle East respiratory syndrome coronavirus (MERS-CoV) data:

- [`ingest/`](./ingest) - Download data from NCBI GenBank, clean and curate metadata (including host standardization and travel-case location of acquisition), and upload to S3
- [`phylogenetic/`](./phylogenetic) - Filter full genomes, align to `NC_019843.3`, construct a time-resolved phylogeny, infer ancestral host and geographic traits, and export for visualization

Each folder contains a `README.md` with more information. The results of running both workflows are publicly visible at [nextstrain.org/mers](https://nextstrain.org/mers).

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

## Modeling & planned improvements

This build partitions full-genome MERS-CoV sequences into non-recombining clusters (`auspice/mers.json`), reconstructs independent maximum-likelihood trees per cluster dated under a shared molecular clock, hides the basal polytomy branches connecting independent clusters, and infers ancestral geography (`region`, `country`) and host (`Camel`, `Human`) via discrete trait analysis (DTA).

- **Structured coalescent host dynamics ([Dudas et al. 2018](https://bedford.io/pdfs/papers/dudas-mers-structure.pdf)):** MERS-CoV circulates endemically in dromedary camels while humans act largely as transient dead-end hosts driven by repeated zoonotic spillover. Because human outbreaks are densely sampled relative to camel surveillance, symmetric DTA can still underestimate camel-to-human spillover frequency and infer spurious `Human → Camel` transitions within human-heavy clusters. Future iterations plan to replace or complement DTA with a multi-tree structured coalescent model across the non-recombining clusters (e.g., MASCOT / BEAST2 integration following [`blab/mers-structure`](https://github.com/blab/mers-structure) and [`nextstrain/mers-beast-tutorial`](https://github.com/nextstrain/mers-beast-tutorial)).

## Documentation

- [Running a pathogen workflow](https://docs.nextstrain.org/en/latest/tutorials/running-a-workflow.html)
- [Contributor documentation](./CONTRIBUTING.md)
