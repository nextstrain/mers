#!/usr/bin/env python3
"""
Convert a tip-to-cluster TSV (`id`, `cluster`, `cluster_size`) into an Auspice
node-data JSON for a given Newick tree.

Every tip receives its `cluster` label, and any non-root internal node whose
descendant tips all share the exact same cluster label (other than `singleton`)
also receives that `cluster` label so entire monophyletic clusters color cleanly
in Auspice.
"""

import argparse
import csv
import json
import os
from Bio import Phylo


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", required=True, help="Refined tree (Newick)")
    parser.add_argument("--clusters", required=True, help="Tip-to-cluster TSV")
    parser.add_argument("--output", required=True, help="Output node-data JSON")
    args = parser.parse_args()

    tip_cluster: dict[str, str] = {}
    with open(args.clusters) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tip_cluster[row["id"]] = row["cluster"]

    tree = Phylo.read(args.tree, "newick")
    nodes: dict[str, dict] = {}

    def annotate(clade, is_root: bool = False) -> set[str]:
        if clade.is_terminal():
            c = tip_cluster.get(clade.name)
            if c is not None:
                nodes[clade.name] = {"cluster": c}
                return {c}
            return set()
        child_clusters: set[str] = set()
        for ch in clade.clades:
            child_clusters |= annotate(ch, is_root=False)
        if not is_root and len(child_clusters) == 1:
            only = next(iter(child_clusters))
            if only != "singleton" and clade.name:
                nodes[clade.name] = {"cluster": only}
        return child_clusters

    annotate(tree.root, is_root=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w") as fh:
        json.dump(
            {
                "nodes": nodes,
            },
            fh,
            indent=2,
            sort_keys=True,
        )


if __name__ == "__main__":
    main()
