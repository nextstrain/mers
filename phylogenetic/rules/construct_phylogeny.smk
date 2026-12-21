"""
This part of the workflow constructs the phylogenetic tree.

REQUIRED INPUTS:

    metadata            = results/metadata.tsv
    prepared_sequences  = results/{build}/aligned.fasta

OUTPUTS:

    tree            = results/{build}/tree.nwk
    branch_lengths  = results/{build}/branch_lengths.json

This part of the workflow includes:

    - augur tree
    - augur refine

See Augur's usage docs for these commands for more details.
"""


rule tree:
    """Building maximum-likelihood tree for `{wildcards.build}`"""
    input:
        alignment = "results/{build}/aligned.fasta",
    output:
        tree = "results/{build}/tree_raw.nwk",
    log:
        "logs/{build}/tree.txt",
    benchmark:
        "benchmarks/{build}/tree.txt"
    threads: 8
    shell:
        r"""
        exec &> >(tee {log:q})

        augur tree \
            --nthreads {threads} \
            --alignment {input.alignment:q} \
            --output {output.tree:q}
        """


rule refine:
    """
    Refining tree for `{wildcards.build}`
      - estimate timetree
      - use {params.coalescent} coalescent timescale
      - estimate {params.date_inference} node dates
      - filter tips more than {params.clock_filter_iqd} IQDs from clock expectation
    """
    input:
        tree = "results/{build}/tree_raw.nwk",
        alignment = "results/{build}/aligned.fasta",
        metadata = "results/metadata.tsv",
    output:
        tree = "results/{build}/tree.nwk",
        node_data = "results/{build}/branch_lengths.json",
    params:
        coalescent = config["refine"]["coalescent"],
        date_inference = config["refine"]["date_inference"],
        clock_filter_iqd = lambda w: config["build_params"][w.build].get(
            "clock_filter_iqd", config["refine"]["clock_filter_iqd"]
        ),
        root = lambda w: config["build_params"][w.build].get(
            "root", config["refine"].get("root", "best")
        ),
        stochastic_resolve = "--stochastic-resolve" if config["refine"].get("stochastic_resolve", True) else "--greedy-resolve",
    log:
        "logs/{build}/refine.txt",
    benchmark:
        "benchmarks/{build}/refine.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        augur refine \
            --tree {input.tree:q} \
            --alignment {input.alignment:q} \
            --metadata {input.metadata:q} \
            --metadata-id-columns id \
            --output-tree {output.tree:q} \
            --output-node-data {output.node_data:q} \
            --timetree \
            --root {params.root:q} \
            --coalescent {params.coalescent:q} \
            --date-confidence \
            --date-inference {params.date_inference:q} \
            --clock-filter-iqd {params.clock_filter_iqd:q} \
            {params.stochastic_resolve}
        """
