# nextstrain.org/mers/ingest

This is the ingest pipeline for Middle East respiratory syndrome coronavirus (MERS-CoV) sequences from NCBI GenBank (taxon ID `1335626`).

## Software requirements

Follow the [standard installation instructions](https://docs.nextstrain.org/en/latest/install.html) for Nextstrain's suite of software tools.

## Usage

### With `nextstrain run`

If you haven't set up the `mers` pathogen, then set it up with:

    nextstrain setup mers

Otherwise, make sure you have the latest set up with:

    nextstrain update mers

Run the ingest workflow with:

    nextstrain run mers ingest <analysis-directory>

Your `<analysis-directory>` will contain the workflow's intermediate files and two final outputs:

- `results/metadata.tsv`
- `results/sequences.fasta`

### With `nextstrain build`

If you don't have a local copy of the `mers` repository, use Git to download it:

    git clone https://github.com/nextstrain/mers.git

Otherwise, update your local copy of the workflow with:

    cd mers
    git pull --ff-only origin main

Run the ingest workflow with:

    cd ingest
    nextstrain build .

The `ingest` directory will contain the workflow's intermediate files and two final outputs:

- `results/metadata.tsv`
- `results/sequences.fasta`

## Configuration and curation

The default configuration is in [`defaults/config.yaml`](./defaults/config.yaml).
The workflow is contained in [Snakefile](Snakefile) with included [rules](rules).

Key MERS-specific curation steps:

- **Host standardization** ([`scripts/curate-mers-metadata.py`](./scripts/curate-mers-metadata.py)): Preserves the raw GenBank `host-name` in `host_species` while standardizing `host` into clean epidemiological groups (`Human`, `Camel`, `Bat`, `Llama`, `Sheep`, `Goat`, `Donkey`, `Bovidae`).
- **Geolocation rules** ([`defaults/geolocation-rules.tsv`](./defaults/geolocation-rules.tsv)): Separates `West Asia` (Arabian Peninsula, Levant, Iraq, Iran, Turkey) from `East Asia`, `Southeast Asia`, `South Asia`, and `Central Asia`, fills missing region metadata for Jordan, and normalizes subnational locations in Saudi Arabia, Iraq, Iran, and France.
- **Record annotations** ([`defaults/annotations.tsv`](./defaults/annotations.tsv)): Adds verified Jeddah, Saudi Arabia location metadata for `HCoV-EMC/2012` (`NC_019843`, `JX869059`) and overrides `region`/`country`/`division`/`location` for travel-associated cases to reflect **location of acquisition** (derived from GenBank `/note`, `/isolation_source`, and WHO/published outbreak reports), while preserving the original GenBank sampling country in `sampling_country`.

### Nextstrain automated workflow

The Nextstrain automated workflow uploads results to AWS S3 with:

    nextstrain build \
        --env AWS_ACCESS_KEY_ID \
        --env AWS_SECRET_ACCESS_KEY \
        . \
            upload_all \
            --configfile build-configs/nextstrain-automation/config.yaml

## Input data

### GenBank data

GenBank sequences and metadata are fetched via [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/download-and-install/) for NCBI taxonomy ID `1335626` (*Middle East respiratory syndrome-related coronavirus*). Note that this taxon includes some divergent bat MERS-like merbecoviruses and patent records, which are preserved in ingest outputs and excluded downstream by the phylogenetic workflow's curation and divergence filters.
