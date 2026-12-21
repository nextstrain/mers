"""
This part of the workflow collects the phylogenetic tree and annotations to
export a Nextstrain dataset for each build target.

REQUIRED INPUTS:

    metadata        = results/metadata.tsv
    tree            = results/{build}/tree.nwk
    branch_lengths  = results/{build}/branch_lengths.json
    node_data       = results/{build}/*.json

OUTPUTS:

    auspice_json = auspice/mers_{build}.json
"""


def export_node_data(wildcards):
    files = [
        f"results/{wildcards.build}/branch_lengths.json",
        f"results/{wildcards.build}/traits.json",
        f"results/{wildcards.build}/nt_muts.json",
        f"results/{wildcards.build}/aa_muts.json",
    ]
    if config["build_params"][wildcards.build].get("clades"):
        files.append(f"results/{wildcards.build}/clades.json")
    return files


def resolve_build_auspice_config(wildcards):
    cfg_path = config["build_params"][wildcards.build].get(
        "auspice_config", config["auspice_config"]
    )
    return resolve_config_path(cfg_path)(wildcards)


rule export:
    """Exporting data files for auspice (`{wildcards.build}`)"""
    input:
        tree = "results/{build}/tree.nwk",
        metadata = "results/metadata.tsv",
        node_data = export_node_data,
        colors = resolve_config_path(config["colors"]),
        lat_longs = resolve_config_path(config["lat_longs"]),
        auspice_config = resolve_build_auspice_config,
        description = resolve_config_path(config["description"]),
    output:
        auspice_json = "auspice/mers_{build}.json",
    params:
        title = lambda w: config["build_params"][w.build]["title"],
    log:
        "logs/{build}/export.txt",
    benchmark:
        "benchmarks/{build}/export.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        augur export v2 \
            --tree {input.tree:q} \
            --metadata {input.metadata:q} \
            --metadata-id-columns id \
            --node-data {input.node_data:q} \
            --colors {input.colors:q} \
            --lat-longs {input.lat_longs:q} \
            --auspice-config {input.auspice_config:q} \
            --title {params.title:q} \
            --description {input.description:q} \
            --include-root-sequence-inline \
            --output {output.auspice_json:q}
        """
