"""
This part of the workflow constructs the recombination-aware MERS-CoV phylogeny:

1. Build and clock-filter a full-genome guide tree (`guide_tree` -> `guide_refine`
   -> `guide_ancestral`) to obtain the clock-validated tip set and ancestral root
   sequence.
2. Partition the guide tree into non-recombining clusters, infer an independent
   maximum-likelihood phylogeny per cluster rooted on the ancestral root sequence,
   and graft all cluster subtrees onto a basal polytomy (`non_recombining_clusters`).
3. Estimate a shared-clock timetree across all grafted clusters preserving the
   basal polytomy and ML stem lengths (`refine`).

REQUIRED INPUTS:

    metadata            = results/metadata.tsv
    prepared_sequences  = results/aligned.fasta

OUTPUTS:

    tree            = results/tree.nwk
    branch_lengths  = results/branch_lengths.json
    clusters        = results/clusters.tsv
"""


rule guide_tree:
    """Building full-genome maximum-likelihood guide tree"""
    input:
        alignment = "results/aligned.fasta",
    output:
        tree = "results/guide/tree_raw.nwk",
    log:
        "logs/guide_tree.txt",
    benchmark:
        "benchmarks/guide_tree.txt"
    threads: 8
    shell:
        r"""
        exec &> >(tee {log:q})

        augur tree \
            --nthreads {threads} \
            --alignment {input.alignment:q} \
            --output {output.tree:q}
        """


rule guide_refine:
    """
    Refining guide tree for rooting and clock-outlier filtering
      - estimate timetree
      - use {params.coalescent} coalescent timescale
      - estimate {params.date_inference} node dates
      - filter tips more than {params.clock_filter_iqd} IQDs from clock expectation
    """
    input:
        tree = "results/guide/tree_raw.nwk",
        alignment = "results/aligned.fasta",
        metadata = "results/metadata.tsv",
    output:
        tree = "results/guide/tree.nwk",
        node_data = "results/guide/branch_lengths.json",
    params:
        coalescent = config["refine"]["coalescent"],
        date_inference = config["refine"]["date_inference"],
        clock_filter_iqd = config["refine"]["clock_filter_iqd"],
        root = config["refine"].get("root", "best"),
        stochastic_resolve = (
            "--stochastic-resolve"
            if config["refine"].get("stochastic_resolve", True)
            else "--greedy-resolve"
        ),
    log:
        "logs/guide_refine.txt",
    benchmark:
        "benchmarks/guide_refine.txt"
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


rule guide_ancestral:
    """Reconstructing ancestral root sequence on guide tree"""
    input:
        tree = "results/guide/tree.nwk",
        alignment = "results/aligned.fasta",
    output:
        node_data = "results/guide/nt_muts.json",
    params:
        inference = config["ancestral"]["inference"],
    log:
        "logs/guide_ancestral.txt",
    benchmark:
        "benchmarks/guide_ancestral.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        augur ancestral \
            --tree {input.tree:q} \
            --alignment {input.alignment:q} \
            --output-node-data {output.node_data:q} \
            --inference {params.inference:q}
        """


rule non_recombining_clusters:
    """Partitioning phylogeny into non-recombining clusters and grafting ML subtrees"""
    input:
        tree = "results/guide/tree.nwk",
        alignment = "results/aligned.fasta",
        ancestral = "results/guide/nt_muts.json",
    output:
        tree = "results/tree_raw.nwk",
        clusters = "results/clusters.tsv",
        summary = "results/clusters_summary.json",
    params:
        max_long_4g = config["clusters"]["max_long_4g"],
        max_excess_4g = config["clusters"]["max_excess_4g"],
        max_flat_4g = config["clusters"]["max_flat_4g"],
        min_ci = config["clusters"]["min_ci"],
        min_excess_muts = config["clusters"]["min_excess_muts"],
        merge_max_pdist = config["clusters"]["merge_max_pdist"],
        merge_min_pval = config["clusters"]["merge_min_pval"],
        tree_builder = config["clusters"]["tree_builder"],
    log:
        "logs/non_recombining_clusters.txt",
    benchmark:
        "benchmarks/non_recombining_clusters.txt"
    threads: 8
    shell:
        r"""
        exec &> >(tee {log:q})

        python3 {workflow.basedir}/scripts/build_non_recombining_clusters.py \
            --tree {input.tree:q} \
            --alignment {input.alignment:q} \
            --ancestral {input.ancestral:q} \
            --output-tree {output.tree:q} \
            --output-clusters {output.clusters:q} \
            --output-summary {output.summary:q} \
            --max-long-4g {params.max_long_4g:q} \
            --max-excess-4g {params.max_excess_4g:q} \
            --max-flat-4g {params.max_flat_4g:q} \
            --min-ci {params.min_ci:q} \
            --min-excess-muts {params.min_excess_muts:q} \
            --merge-max-pdist {params.merge_max_pdist:q} \
            --merge-min-pval {params.merge_min_pval:q} \
            --tree-builder {params.tree_builder:q} \
            --threads {threads}
        """


rule refine:
    """
    Refining grafted non-recombining clusters tree
      - preserve basal polytomy and ML cluster stem lengths
      - estimate shared-clock timetree with {params.coalescent} coalescent prior
    """
    input:
        tree = "results/tree_raw.nwk",
        alignment = "results/aligned.fasta",
        metadata = "results/metadata.tsv",
    output:
        tree = "results/tree.nwk",
        node_data = "results/branch_lengths.json",
    params:
        coalescent = config["clusters"]["coalescent"],
        date_inference = config["refine"]["date_inference"],
    log:
        "logs/refine.txt",
    benchmark:
        "benchmarks/refine.txt"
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
            --keep-root \
            --keep-polytomies \
            --branch-length-inference input \
            --coalescent {params.coalescent:q} \
            --date-confidence \
            --date-inference {params.date_inference:q}
        """
