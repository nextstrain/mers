"""
This part of the workflow prepares sequences for constructing the phylogenetic tree.

REQUIRED INPUTS:

    metadata        = results/metadata.tsv
    sequences       = results/sequences.fasta
    reference_fasta = defaults/reference.fasta (NC_019843.3)

OUTPUTS:

    prepared_sequences = results/aligned.fasta

Steps:
    1. prefilter: exclude known problematic/duplicate accessions, require valid
       date >= min_date and minimum raw sequence length.
    2. align: align candidate sequences against NC_019843.3 with Nextclade.
    3. qc_alignment: mask terminal UTR sites and enforce minimum non-ambiguous
       genome coverage and maximum nucleotide divergence vs NC_019843.3
       (automatically excluding divergent bat merbecoviruses or synthetic constructs).
    4. subsample: subsample QC-passing aligned sequences per group with `augur filter`.
"""


rule prefilter:
    """
    Pre-filtering sequences to
      - from {params.min_date} onwards
      - excluding accessions in {input.exclude}
      - minimum raw sequence length of {params.min_length} bp
    """
    input:
        sequences = "results/sequences.fasta",
        metadata = "results/metadata.tsv",
        exclude = resolve_config_path(config["exclude"]),
    output:
        sequences = temp("results/prefiltered.fasta"),
    params:
        min_date = config["filter"]["min_date"],
        min_length = config["filter"]["min_length"],
    log:
        "logs/prefilter.txt",
    benchmark:
        "benchmarks/prefilter.txt"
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
    Aligning candidate sequences to NC_019843.3 using Nextclade
    """
    input:
        sequences = "results/prefiltered.fasta",
        reference = resolve_config_path(config["reference_fasta"]),
    output:
        alignment = temp("results/nextclade_aligned.fasta"),
        tsv = "results/nextclade.tsv",
    log:
        "logs/align.txt",
    benchmark:
        "benchmarks/align.txt"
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


rule qc_alignment:
    """
    Masking terminal UTR sites and applying coverage (>={params.min_coverage}) and
    divergence (<={params.max_divergence}) QC against NC_019843.3
    """
    input:
        alignment = "results/nextclade_aligned.fasta",
        reference = resolve_config_path(config["reference_fasta"]),
    output:
        alignment = temp("results/qc_aligned.fasta"),
    params:
        min_coverage = config["qc"]["min_coverage"],
        max_divergence = config["qc"]["max_divergence"],
        mask_from_beginning = config["qc"]["mask_from_beginning"],
        mask_from_end = config["qc"]["mask_from_end"],
    log:
        "logs/qc_alignment.txt",
    benchmark:
        "benchmarks/qc_alignment.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        python3 {workflow.basedir:q}/scripts/extract_and_qc_alignment.py \
            --alignment {input.alignment:q} \
            --reference {input.reference:q} \
            --output {output.alignment:q} \
            --min-coverage {params.min_coverage:q} \
            --max-divergence {params.max_divergence:q} \
            --mask-from-beginning {params.mask_from_beginning:q} \
            --mask-from-end {params.mask_from_end:q}
        """


rule subsample:
    """
    Subsampling QC-passing alignment to
      - {params.sequences_per_group} sequence(s) per {params.group_by!s}
    """
    input:
        sequences = "results/qc_aligned.fasta",
        metadata = "results/metadata.tsv",
    output:
        alignment = "results/aligned.fasta",
    params:
        group_by = as_list(config["filter"]["group_by"]),
        sequences_per_group = config["filter"]["sequences_per_group"],
    log:
        "logs/subsample.txt",
    benchmark:
        "benchmarks/subsample.txt"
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
