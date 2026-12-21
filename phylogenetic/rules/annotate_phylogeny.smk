"""
This part of the workflow creates additional annotations for the phylogenetic tree.

REQUIRED INPUTS:

    metadata            = results/metadata.tsv
    prepared_sequences  = results/{build}/aligned.fasta
    tree                = results/{build}/tree.nwk

OUTPUTS:

    node_data = results/{build}/*.json

This part of the workflow includes:

    - augur ancestral
    - augur translate
    - augur traits (discrete trait analysis for geography and host)

See Augur's usage docs for these commands for more details.
"""


def conditional(option, argument):
    """Used for config-defined arguments whose presence necessitates a command-line option
    (e.g. --foo) prepended and whose absence should result in no option/arguments in the CLI command.
    """
    if not argument:
        return ""
    if argument is True:  # must come before `isinstance(argument, int)` as bool is a subclass of int
        return [option]
    if isinstance(argument, list):
        return [option, *argument]
    if isinstance(argument, int) or isinstance(argument, float) or isinstance(argument, str):
        return [option, argument]
    raise WorkflowError(
        f"Workflow function conditional() received an argument value of unexpected type: {type(argument).__name__}"
    )


def resolve_build_reference(wildcards):
    ref_path = config["build_params"][wildcards.build]["reference"]
    return resolve_config_path(ref_path)(wildcards)


def resolve_build_clades(wildcards):
    clades_path = config["build_params"][wildcards.build]["clades"]
    return resolve_config_path(clades_path)(wildcards)


rule ancestral:
    """Reconstructing ancestral sequences and mutations for `{wildcards.build}`"""
    input:
        tree = "results/{build}/tree.nwk",
        alignment = "results/{build}/aligned.fasta",
    output:
        node_data = "results/{build}/nt_muts.json",
    params:
        inference = config["ancestral"]["inference"],
    log:
        "logs/{build}/ancestral.txt",
    benchmark:
        "benchmarks/{build}/ancestral.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        augur ancestral \
            --tree {input.tree:q} \
            --alignment {input.alignment:q} \
            --output-node-data {output.node_data:q} \
            --inference {params.inference:q}
        """


rule translate:
    """Translating amino acid sequences for `{wildcards.build}`"""
    input:
        tree = "results/{build}/tree.nwk",
        node_data = "results/{build}/nt_muts.json",
        reference = resolve_build_reference,
    output:
        node_data = "results/{build}/aa_muts.json",
    log:
        "logs/{build}/translate.txt",
    benchmark:
        "benchmarks/{build}/translate.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        augur translate \
            --tree {input.tree:q} \
            --ancestral-sequences {input.node_data:q} \
            --reference-sequence {input.reference:q} \
            --output-node-data {output.node_data:q}
        """


rule traits:
    """
    Inferring ancestral traits for `{wildcards.build}` ({params.columns!s})
      - increase uncertainty of reconstruction by {params.sampling_bias_correction} to partially account for sampling bias
    """
    input:
        tree = "results/{build}/tree.nwk",
        metadata = "results/metadata.tsv",
    output:
        node_data = "results/{build}/traits.json",
    params:
        columns = as_list(config["traits"]["columns"]),
        sampling_bias_correction = config["traits"]["sampling_bias_correction"],
        branch_labels = conditional("--branch-labels", config["traits"].get("branch_labels", False)),
        branch_confidence = conditional("--branch-confidence", config["traits"].get("branch_confidence", False)),
    log:
        "logs/{build}/traits.txt",
    benchmark:
        "benchmarks/{build}/traits.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        augur traits \
            --tree {input.tree:q} \
            --metadata {input.metadata:q} \
            --metadata-id-columns id \
            --output-node-data {output.node_data:q} \
            --columns {params.columns:q} \
            --confidence \
            {params.branch_labels:q} {params.branch_confidence:q} \
            --sampling-bias-correction {params.sampling_bias_correction:q}
        """


rule clades:
    """Assigning MERS-CoV clades (A, B, C, C1, C2) for `{wildcards.build}`"""
    input:
        tree = "results/{build}/tree.nwk",
        nt_muts = "results/{build}/nt_muts.json",
        aa_muts = "results/{build}/aa_muts.json",
        clades = resolve_build_clades,
    output:
        node_data = "results/{build}/clades.json",
    log:
        "logs/{build}/clades.txt",
    benchmark:
        "benchmarks/{build}/clades.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        augur clades \
            --tree {input.tree:q} \
            --mutations {input.nt_muts:q} {input.aa_muts:q} \
            --clades {input.clades:q} \
            --output-node-data {output.node_data:q}
        """
