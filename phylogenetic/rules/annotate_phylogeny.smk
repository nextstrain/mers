"""
This part of the workflow creates additional annotations for the phylogenetic tree.

REQUIRED INPUTS:

    metadata            = results/metadata.tsv
    prepared_sequences  = results/aligned.fasta
    tree                = results/tree.nwk

OUTPUTS:

    node_data = results/*.json

This part of the workflow includes:

    - augur ancestral
    - augur translate
    - augur traits (discrete trait analysis for geography)
    - fixed-tree unidirectional structured coalescent (MASCOT ODEs for Camel → Human host reconstruction)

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


rule ancestral:
    """Reconstructing ancestral sequences and mutations"""
    input:
        tree = "results/tree.nwk",
        alignment = "results/aligned.fasta",
    output:
        node_data = "results/nt_muts.json",
    params:
        inference = config["ancestral"]["inference"],
    log:
        "logs/ancestral.txt",
    benchmark:
        "benchmarks/ancestral.txt"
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
    """Translating amino acid sequences"""
    input:
        tree = "results/tree.nwk",
        node_data = "results/nt_muts.json",
        reference = resolve_config_path(config["reference"]),
    output:
        node_data = "results/aa_muts.json",
    log:
        "logs/translate.txt",
    benchmark:
        "benchmarks/translate.txt"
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
    Inferring ancestral traits for {params.columns!s}
      - increase uncertainty of reconstruction by {params.sampling_bias_correction} to partially account for sampling bias
    """
    input:
        tree = "results/tree.nwk",
        metadata = "results/metadata.tsv",
    output:
        node_data = "results/traits.json",
    params:
        columns = as_list(config["traits"]["columns"]),
        sampling_bias_correction = config["traits"]["sampling_bias_correction"],
        branch_labels = conditional("--branch-labels", config["traits"].get("branch_labels", False)),
        branch_confidence = conditional("--branch-confidence", config["traits"].get("branch_confidence", False)),
    log:
        "logs/traits.txt",
    benchmark:
        "benchmarks/traits.txt"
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


rule host_traits:
    """Inferring ancestral host states and Camel → Human spillovers via fixed-tree unidirectional MASCOT"""
    input:
        tree = "results/tree.nwk",
        branch_lengths = "results/branch_lengths.json",
        metadata = "results/metadata.tsv",
        clusters = "results/clusters.tsv",
    output:
        node_data = "results/host_traits.json",
    params:
        branch_labels = conditional("--branch-labels", config.get("host_traits", {}).get("branch_labels", True)),
        branch_confidence = conditional("--branch-confidence", config.get("host_traits", {}).get("branch_confidence", False)),
        min_dt = config.get("host_traits", {}).get("min_dt", 0.001),
    log:
        "logs/host_traits.txt",
    benchmark:
        "benchmarks/host_traits.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        python3 {workflow.basedir}/scripts/infer_host_structured_coalescent.py \
            --tree {input.tree:q} \
            --branch-lengths {input.branch_lengths:q} \
            --metadata {input.metadata:q} \
            --metadata-id-columns id \
            --clusters {input.clusters:q} \
            --min-dt {params.min_dt:q} \
            {params.branch_labels:q} {params.branch_confidence:q} \
            --output {output.node_data:q}
        """


rule annotate_clusters:
    """Annotating non-recombining cluster memberships onto phylogeny"""
    input:
        tree = "results/tree.nwk",
        clusters = "results/clusters.tsv",
    output:
        node_data = "results/clusters.json",
    log:
        "logs/annotate_clusters.txt",
    shell:
        r"""
        exec &> >(tee {log:q})

        python3 {workflow.basedir}/scripts/annotate_clusters.py \
            --tree {input.tree:q} \
            --clusters {input.clusters:q} \
            --output {output.node_data:q}
        """
