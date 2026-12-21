"""
This part of the workflow prepares sequences for constructing the phylogenetic tree
for each build target (e.g. `genome` and `spike`).

REQUIRED INPUTS:

    metadata    = results/metadata.tsv
    sequences   = results/sequences.fasta
    reference   = defaults/reference.fasta (NC_019843.3)

OUTPUTS:

    prepared_sequences = results/{build}/aligned.fasta

Steps per build:
    1. prefilter: exclude known problematic/duplicate accessions, require valid
       date >= min_date and minimum raw sequence length for the target.
    2. align: align candidate sequences against NC_019843.3 with Nextclade.
    3. extract_and_qc: slice the target region (full genome or spike gene),
       mask terminal UTR sites if configured, and enforce minimum non-ambiguous
       coverage and maximum nucleotide divergence vs NC_019843.3 (automatically
       excluding divergent bat merbecoviruses or synthetic constructs).
    4. subsample: subsample QC-passing aligned sequences per group (e.g.
       country/year/month) with `augur filter`.
"""


def get_build_param(wildcards, key, default=None):
    return config["build_params"][wildcards.build].get(key, default)


rule prefilter:
    """
    Pre-filtering sequences for build `{wildcards.build}`:
      - from {params.min_date} onwards
      - excluding accessions in {input.exclude}
      - minimum raw sequence length of {params.min_length} bp
    """
    input:
        sequences = "results/sequences.fasta",
        metadata = "results/metadata.tsv",
        exclude = resolve_config_path(config["exclude"]),
    output:
        sequences = temp("results/{build}/prefiltered.fasta"),
    params:
        min_date = config["filter"]["min_date"],
        min_length = lambda w: get_build_param(w, "min_length"),
    log:
        "logs/{build}/prefilter.txt",
    benchmark:
        "benchmarks/{build}/prefilter.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        augur filter \
            --sequences {input.sequences:q} \
            --metadata {input.metadata:q} \
            --metadata-id-columns id \
            --exclude {input.exclude:q} \
            --output-sequences {output.sequences:q} \
            --min-date {params.min_date:q} \
            --min-length {params.min_length:q}
        """


rule align:
    """
    Aligning candidate sequences for `{wildcards.build}` to NC_019843.3 using Nextclade
    """
    input:
        sequences = "results/{build}/prefiltered.fasta",
        reference = resolve_config_path(config["reference_fasta"]),
    output:
        alignment = temp("results/{build}/nextclade_aligned.fasta"),
        tsv = "results/{build}/nextclade.tsv",
    log:
        "logs/{build}/align.txt",
    benchmark:
        "benchmarks/{build}/align.txt"
    threads: 8
    shell:
        r"""
        exec &> >(tee {log:q})

        nextclade run \
            --jobs {threads} \
            --input-ref {input.reference:q} \
            --output-fasta {output.alignment:q} \
            --output-tsv {output.tsv:q} \
            {input.sequences:q}
        """


rule extract_and_qc:
    """
    Extracting target region ({params.region_start}..{params.region_end}) and applying
    coverage (>={params.min_coverage}) and divergence (<={params.max_divergence}) QC for `{wildcards.build}`
    """
    input:
        alignment = "results/{build}/nextclade_aligned.fasta",
        reference = resolve_config_path(config["reference_fasta"]),
    output:
        alignment = temp("results/{build}/qc_aligned.fasta"),
    params:
        region_start = lambda w: get_build_param(w, "region_start", 0),
        region_end = lambda w: get_build_param(w, "region_end"),
        min_coverage = lambda w: get_build_param(w, "min_coverage", 0.7),
        max_divergence = lambda w: get_build_param(w, "max_divergence", 0.05),
        mask_from_beginning = lambda w: get_build_param(w, "mask_from_beginning", 0),
        mask_from_end = lambda w: get_build_param(w, "mask_from_end", 0),
    log:
        "logs/{build}/extract_and_qc.txt",
    benchmark:
        "benchmarks/{build}/extract_and_qc.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        python3 {workflow.basedir:q}/scripts/extract_and_qc_alignment.py \
            --alignment {input.alignment:q} \
            --reference {input.reference:q} \
            --output {output.alignment:q} \
            --region-start {params.region_start:q} \
            --region-end {params.region_end:q} \
            --min-coverage {params.min_coverage:q} \
            --max-divergence {params.max_divergence:q} \
            --mask-from-beginning {params.mask_from_beginning:q} \
            --mask-from-end {params.mask_from_end:q}
        """


rule subsample:
    """
    Subsampling QC-passing `{wildcards.build}` alignment to
      - {params.sequences_per_group} sequence(s) per {params.group_by!s}
    """
    input:
        sequences = "results/{build}/qc_aligned.fasta",
        metadata = "results/metadata.tsv",
    output:
        alignment = "results/{build}/aligned.fasta",
    params:
        group_by = as_list(config["filter"]["group_by"]),
        sequences_per_group = config["filter"]["sequences_per_group"],
    log:
        "logs/{build}/subsample.txt",
    benchmark:
        "benchmarks/{build}/subsample.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        augur filter \
            --sequences {input.sequences:q} \
            --metadata {input.metadata:q} \
            --metadata-id-columns id \
            --output-sequences {output.alignment:q} \
            --group-by {params.group_by:q} \
            --sequences-per-group {params.sequences_per_group:q}
        """
