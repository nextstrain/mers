"""
This part of the workflow collects the non-recombining clusters phylogeny and
annotations, exports an Auspice v2 JSON, and hides basal polytomy branches
connecting independent clusters.

REQUIRED INPUTS:

    metadata        = results/metadata.tsv
    tree            = results/tree.nwk
    branch_lengths  = results/branch_lengths.json
    node_data       = results/*.json

OUTPUTS:

    auspice_json = auspice/mers.json
"""


rule export:
    """Exporting raw Auspice dataset"""
    input:
        tree = "results/tree.nwk",
        metadata = "results/metadata.tsv",
        branch_lengths = "results/branch_lengths.json",
        traits = "results/traits.json",
        nt_muts = "results/nt_muts.json",
        aa_muts = "results/aa_muts.json",
        clusters = "results/clusters.json",
        colors = resolve_config_path(config["colors"]),
        lat_longs = resolve_config_path(config["lat_longs"]),
        auspice_config = resolve_config_path(config["auspice_config"]),
        description = resolve_config_path(config["description"]),
    output:
        auspice_json = "results/mers_raw.json",
    log:
        "logs/export.txt",
    benchmark:
        "benchmarks/export.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        augur export v2 \
            --tree {input.tree:q} \
            --metadata {input.metadata:q} \
            --metadata-id-columns id \
            --node-data {input.branch_lengths:q} {input.traits:q} {input.nt_muts:q} {input.aa_muts:q} {input.clusters:q} \
            --colors {input.colors:q} \
            --lat-longs {input.lat_longs:q} \
            --auspice-config {input.auspice_config:q} \
            --description {input.description:q} \
            --include-root-sequence-inline \
            --output {output.auspice_json:q}
        """


rule hide_basal_branches:
    """Hiding basal polytomy branches connecting independent non-recombining clusters"""
    input:
        auspice_json = "results/mers_raw.json",
    output:
        auspice_json = "auspice/mers.json",
    log:
        "logs/hide_basal_branches.txt",
    shell:
        r"""
        exec &> >(tee {log:q})

        python3 {workflow.basedir}/scripts/hide_basal_branches.py \
            --input {input.auspice_json:q} \
            --output {output.auspice_json:q}

        augur validate export-v2 {output.auspice_json:q}
        """
