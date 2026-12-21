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

## Modeling

This build partitions full-genome MERS-CoV sequences into non-recombining clusters (`auspice/mers.json`), reconstructs independent maximum-likelihood trees per cluster dated under a shared molecular clock, hides the basal polytomy branches connecting independent clusters, infers ancestral geography (`region`, `country`) via discrete trait analysis (DTA), and models ancestral host dynamics (`Camel → Human`) with a fixed-tree unidirectional structured coalescent:

- **Fixed-tree unidirectional structured coalescent host dynamics ([Müller et al. 2018](https://doi.org/10.1093/molbev/msy186); [Dudas et al. 2018](https://bedford.io/pdfs/papers/dudas-mers-structure.pdf)):** MERS-CoV circulates endemically in dromedary camels while humans act largely as transient dead-end hosts driven by repeated zoonotic spillover. `phylogenetic/scripts/infer_host_structured_coalescent.py` fits a 2-deme unidirectional MASCOT ODE model ($\gamma_C = 1/N_{e,\text{Camel}}$, $\gamma_H = 1/N_{e,\text{Human}}$, backward $m_{H\to C}^{\text{back}}$ with $m_{C\to H}^{\text{back}} = 0$) jointly by maximum likelihood across the non-recombining cluster timetrees, then computes exact inhomogeneous forward-backward marginal host posteriors and `Camel → Human` spillover branch labels. Unlike full BEAST2 MASCOT (e.g., [`blab/mers-structure`](https://github.com/blab/mers-structure)), this conditions on fixed TreeTime cluster timetrees so it runs in seconds within automated Nextstrain builds.

## Documentation

- [Running a pathogen workflow](https://docs.nextstrain.org/en/latest/tutorials/running-a-workflow.html)
- [Contributor documentation](./CONTRIBUTING.md)
