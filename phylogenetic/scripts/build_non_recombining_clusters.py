#!/usr/bin/env python3
"""
Partition a MERS-CoV phylogeny into non-recombining clusters, infer an independent
ML tree per cluster rooted on the ancestral root sequence, and graft all cluster
subtrees onto a single basal polytomy.

Algorithm
---------
1. Top-down recursive splitting on the guide tree:
   Descend from the root and stop when a clade satisfies BOTH:
     (a) Low long-range (>=6 kb) 4-gamete incompatibility (<= max_long_4g, or
         flat recurrent homoplasy with long-short excess <= max_excess_4g and
         inc_long <= max_flat_4g, preserving deep clonal clades like African Clade C), AND
     (b) High within-clade Fitch Consistency Index (CI >= min_ci, or < min_excess_muts
         excess parsimony steps, catching small-n / single-taxon mosaic recombinants).
2. Bottom-up compatibility merge:
   Greedily merge the closest pair of clusters (by consensus p-distance <= merge_max_pdist)
   whenever their cross-cluster divergence is uniform across the genome (4-quarter and
   2-half chi-square p >= merge_min_pval) AND their union still satisfies both (a) and (b).
   This repairs cases where an intervening recombinant splits compatible sister clades.
3. Per-cluster ML reconstruction & basal-polytomy grafting:
   For each cluster, build an independent ML phylogeny including the ancestral __ROOT__
   sequence (from `augur ancestral`), root at __ROOT__, remove __ROOT__ while preserving
   the stem branch length from __ROOT__ to the cluster MRCA, and graft all cluster
   subtrees onto a single basal polytomy root.
"""

import argparse
import csv
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from Bio import Phylo, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from scipy.stats import chi2

LUT = np.full(256, 255, dtype=np.uint8)
for _b, _i in zip(b"ACGT", range(4)):
    LUT[_b] = _i


def jc69_dist(seq_a: str, seq_b: str) -> float:
    """Compute Jukes-Cantor evolutionary distance between two aligned sequences."""
    a = LUT[np.frombuffer(seq_a.upper().encode("ascii"), dtype=np.uint8)]
    b = LUT[np.frombuffer(seq_b.upper().encode("ascii"), dtype=np.uint8)]
    valid = (a < 4) & (b < 4)
    n_valid = int(valid.sum())
    if n_valid == 0:
        return 1e-6
    p = float(((a != b) & valid).sum()) / n_valid
    return max(float(-0.75 * np.log(max(1.0 - 4.0 * p / 3.0, 1e-6))), 1e-6)


def subgroup_4g(mat: np.ndarray, idxs: list[int], min_mac: int = 2, min_hap: int = 2) -> dict:
    """Vectorized 4-gamete incompatibility test stratified by genomic distance."""
    n_sub = len(idxs)
    if n_sub < 6:
        return {
            "n": n_sub,
            "snps": 0,
            "inc_short": 0.0,
            "inc_long": 0.0,
            "excess": 0.0,
            "long_pairs": 0,
        }
    sub = mat[idxs]
    ok_cols = np.where((sub < 4).sum(axis=0) >= 0.7 * n_sub)[0]
    if len(ok_cols) < 4:
        return {
            "n": n_sub,
            "snps": 0,
            "inc_short": 0.0,
            "inc_long": 0.0,
            "excess": 0.0,
            "long_pairs": 0,
        }
    sub_ok = sub[:, ok_cols]
    counts = np.vstack([(sub_ok == b).sum(axis=0) for b in range(4)])
    order = np.argsort(counts, axis=0)
    keep = np.where(counts[order[2], np.arange(len(ok_cols))] >= min_mac)[0]
    if len(keep) < 4:
        return {
            "n": n_sub,
            "snps": len(keep),
            "inc_short": 0.0,
            "inc_long": 0.0,
            "excess": 0.0,
            "long_pairs": 0,
        }

    sites = ok_cols[keep]
    cols_k = sub_ok[:, keep]
    a0 = (cols_k == order[3, keep][None, :]).T.astype(np.float32)
    a1 = (cols_k == order[2, keep][None, :]).T.astype(np.float32)
    inc = (
        ((a0 @ a0.T) >= min_hap)
        & ((a0 @ a1.T) >= min_hap)
        & ((a1 @ a0.T) >= min_hap)
        & ((a1 @ a1.T) >= min_hap)
    )
    m_sites = len(sites)
    triu = np.triu(np.ones((m_sites, m_sites), dtype=bool), k=1)
    dist = np.abs(sites[:, None] - sites[None, :])
    m_short = triu & (dist < 2000)
    m_long = triu & (dist >= 6000)
    ish = float(inc[m_short].mean()) if m_short.sum() > 0 else 0.0
    ilg = float(inc[m_long].mean()) if m_long.sum() > 0 else 0.0
    return {
        "n": n_sub,
        "snps": m_sites,
        "inc_short": ish,
        "inc_long": ilg,
        "excess": ilg - ish,
        "long_pairs": int(inc[m_long].sum()),
    }


def passes_4g(
    mat: np.ndarray,
    idxs: list[int],
    max_long_4g: float,
    max_excess_4g: float,
    max_flat_4g: float,
) -> tuple[bool, dict]:
    m = subgroup_4g(mat, idxs)
    if m["n"] < 6 or m["long_pairs"] <= 2:
        return True, m
    if m["inc_long"] <= max_long_4g:
        return True, m
    if m["excess"] <= max_excess_4g and m["inc_long"] <= max_flat_4g:
        return True, m
    return False, m


def fitch_ci_on_clade(mat: np.ndarray, id_to_idx: dict[str, int], clade, tip_names: list[str]) -> tuple[float, int, int]:
    """Compute exact vectorized Fitch parsimony Consistency Index on parsimony-informative sites."""
    if len(tip_names) < 4:
        return 1.0, 0, 0
    idxs = [id_to_idx[x] for x in tip_names]
    sub = mat[idxs]
    cnts = np.vstack([(sub == b).sum(axis=0) for b in range(4)])
    pi_cols = np.where((cnts >= 2).sum(axis=0) >= 2)[0]
    if len(pi_cols) == 0:
        return 1.0, 0, 0
    min_steps = int(((cnts[:, pi_cols] > 0).sum(axis=0) - 1).sum())
    tset = set(tip_names)
    obs = [0]

    def dfs(node):
        if node.is_terminal():
            if node.name in tset:
                row = mat[id_to_idx[node.name], pi_cols]
                return np.where(row < 4, np.left_shift(1, np.minimum(row, 3)), 15).astype(np.uint8)
            return None
        res = None
        for ch in node.clades:
            cm = dfs(ch)
            if cm is None:
                continue
            if res is None:
                res = cm
            else:
                inter = res & cm
                empty = inter == 0
                obs[0] += int(empty.sum())
                res = np.where(empty, res | cm, inter)
        return res

    dfs(clade)
    ci = (min_steps / obs[0]) if obs[0] > 0 else 1.0
    return ci, obs[0] - min_steps, len(pi_cols)


def cluster_consensus(mat: np.ndarray, idxs: list[int]) -> np.ndarray:
    sub = mat[idxs]
    counts = np.vstack([(sub == b).sum(axis=0) for b in range(4)])
    best = counts.argmax(axis=0).astype(np.uint8)
    best[counts.max(axis=0) == 0] = 255
    return best


def block_uniformity_ok(
    cons_a: np.ndarray,
    cons_b: np.ndarray,
    quarters: list[tuple[int, int]],
    max_pdist: float,
    min_pval: float,
) -> tuple[bool, float]:
    """Check whether divergence between two cluster consensuses is uniform across genomic blocks."""
    ok = (cons_a < 4) & (cons_b < 4)
    n_all = int(ok.sum())
    if n_all < max(1000, int(0.5 * len(cons_a))):
        return False, 1.0
    tot = int(((cons_a != cons_b) & ok).sum())
    pdist = tot / n_all
    if pdist > max_pdist:
        return False, pdist
    if tot < 8:
        return True, pdist

    obs = np.array([int(((cons_a[s:e] != cons_b[s:e]) & ok[s:e]).sum()) for s, e in quarters], dtype=float)
    lens = np.array([int(ok[s:e].sum()) for s, e in quarters], dtype=float)
    if (lens <= 0).any():
        return False, pdist
    exp = tot * (lens / lens.sum())
    p4 = float(chi2.sf(float(np.sum((obs - exp) ** 2 / np.maximum(exp, 1e-9))), df=3))

    o2 = np.array([obs[0] + obs[1], obs[2] + obs[3]])
    l2 = np.array([lens[0] + lens[1], lens[2] + lens[3]])
    e2 = tot * (l2 / l2.sum())
    p2 = float(chi2.sf(float(np.sum((o2 - e2) ** 2 / np.maximum(e2, 1e-9))), df=1))
    return (p4 >= min_pval and p2 >= min_pval), pdist


def _extract_rooted_newick(subt, root_id: str) -> str:
    """Root a cluster tree on `root_id`, remove `root_id`, and return Newick snippet with stem length."""
    subt.root_with_outgroup(root_id)
    root_bl = 0.0
    others = []
    for ch in subt.root.clades:
        if ch.is_terminal() and ch.name == root_id:
            root_bl = ch.branch_length or 0.0
        else:
            others.append(ch)

    if len(others) == 1:
        cl = others[0]
        cl.branch_length = max((cl.branch_length or 0.0) + root_bl, 1e-6)
    else:
        cl = Phylo.BaseTree.Clade(branch_length=max(root_bl, 1e-6), clades=others)

    # Clear internal node support labels so TreeTime assigns clean NODE_0000xxx names
    for node in cl.get_nonterminals():
        node.name = None
        node.confidence = None
        if node.branch_length is None or node.branch_length < 0:
            node.branch_length = 1e-6
    for tip in cl.get_terminals():
        if tip.branch_length is None or tip.branch_length < 0:
            tip.branch_length = 1e-6

    buf = io.StringIO()
    Phylo.write(Phylo.BaseTree.Tree(root=cl), buf, "newick")
    return buf.getvalue().strip().rstrip(";")


def build_cluster_subtree(
    cid: int,
    tips: list[str],
    recs: dict[str, SeqRecord],
    root_seq: str,
    tree_builder: str,
    workdir: str,
) -> tuple[int, str]:
    """Infer an independent ML subtree for one non-recombining cluster rooted on `__ROOT__`."""
    root_id = "__ROOT__"

    if len(tips) == 1:
        sid = tips[0]
        d = jc69_dist(str(recs[sid].seq), root_seq)
        return cid, f"{sid}:{d:.6f}"

    if len(tips) == 2:
        a, b = tips
        sa, sb = str(recs[a].seq), str(recs[b].seq)
        d_ra = jc69_dist(root_seq, sa)
        d_rb = jc69_dist(root_seq, sb)
        d_ab = jc69_dist(sa, sb)
        stem = max(0.5 * (d_ra + d_rb - d_ab), 1e-6)
        b_a = max(0.5 * (d_ra + d_ab - d_rb), 1e-6)
        b_b = max(0.5 * (d_rb + d_ab - d_ra), 1e-6)
        return cid, f"({a}:{b_a:.6f},{b}:{b_b:.6f}):{stem:.6f}"

    cdir = os.path.join(workdir, f"c_{cid:03d}")
    os.makedirs(cdir, exist_ok=True)
    fa = os.path.join(cdir, "aln.fasta")
    out_recs = [SeqRecord(Seq(root_seq), id=root_id, description="")]
    unique_seqs = {root_seq.upper()}
    for t in tips:
        out_recs.append(SeqRecord(recs[t].seq, id=t, description=""))
        unique_seqs.add(str(recs[t].seq).upper())
    SeqIO.write(out_recs, fa, "fasta")

    iqtree_bin = shutil.which("iqtree3") or shutil.which("iqtree2") or shutil.which("iqtree")
    use_iqtree = (
        tree_builder in ("iqtree", "iqtree2")
        and len(unique_seqs) >= 4
        and iqtree_bin is not None
    )
    if use_iqtree:
        prefix = os.path.join(cdir, "iqtree")
        cmd = [
            iqtree_bin,
            "-s", fa,
            "-m", "GTR",
            "-T", "1",
            "-seed", "42",
            "-quiet",
            "-redo",
            "-pre", prefix,
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        treefile = f"{prefix}.treefile"
        if res.returncode == 0 and os.path.exists(treefile):
            subt = Phylo.read(treefile, "newick")
            return cid, _extract_rooted_newick(subt, root_id)

    # Fallback (or when FastTree is requested / <4 unique sequences): FastTree or BioPython NJ
    ft_bin = (
        shutil.which("FastTree")
        or shutil.which("fasttree")
        or shutil.which("FastTreeMP")
        or shutil.which("fasttreeMP")
    )
    if ft_bin is not None:
        res = subprocess.run(
            [ft_bin, "-quiet", "-nt", "-gtr", fa],
            capture_output=True,
            text=True,
            check=True,
        )
        subt = Phylo.read(io.StringIO(res.stdout), "newick")
        return cid, _extract_rooted_newick(subt, root_id)

    # Pure-Python JC69 star/additive fallback when <4 unique sequences and no FastTree binary
    d_list = [(t, jc69_dist(root_seq, str(recs[t].seq))) for t in tips]
    min_d = max(min(d for _, d in d_list), 1e-6)
    leaves = ",".join(f"{t}:{max(d - min_d, 1e-6):.6f}" for t, d in d_list)
    return cid, f"({leaves}):{min_d:.6f}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", required=True, help="Rooted guide tree (Newick, e.g. results/tree.nwk)")
    parser.add_argument("--alignment", required=True, help="Full-genome alignment (FASTA)")
    parser.add_argument("--ancestral", required=True, help="Ancestral sequences JSON (from augur ancestral)")
    parser.add_argument("--output-tree", required=True, help="Output grafted polytomy tree (Newick)")
    parser.add_argument("--output-clusters", required=True, help="Output tip-to-cluster assignment TSV")
    parser.add_argument("--output-summary", required=False, help="Optional JSON summary of cluster stats")
    parser.add_argument("--max-long-4g", type=float, default=0.01, help="Max long-range (>=6kb) 4-gamete rate")
    parser.add_argument("--max-excess-4g", type=float, default=0.002, help="Max long-minus-short 4G excess for flat clonal clades")
    parser.add_argument("--max-flat-4g", type=float, default=0.025, help="Max long-range 4G rate for flat clonal clades")
    parser.add_argument("--min-ci", type=float, default=0.80, help="Minimum Fitch Consistency Index per cluster")
    parser.add_argument("--min-excess-muts", type=int, default=10, help="Minimum excess parsimony steps before CI triggers split")
    parser.add_argument("--merge-max-pdist", type=float, default=0.0030, help="Max consensus p-distance for bottom-up merging")
    parser.add_argument("--merge-min-pval", type=float, default=0.05, help="Min chi-square p-value for cross-block divergence uniformity")
    parser.add_argument("--tree-builder", choices=["iqtree", "iqtree2", "fasttree"], default="iqtree")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    recs = {r.id: r for r in SeqIO.parse(args.alignment, "fasta")}
    tree = Phylo.read(args.tree, "newick")
    tree_tips = [t.name for t in tree.get_terminals() if t.name in recs]
    if not tree_tips:
        sys.exit("ERROR: No overlapping tips between --tree and --alignment.")

    id_to_idx = {sid: i for i, sid in enumerate(tree_tips)}
    n_tips = len(tree_tips)
    seq_len = len(recs[tree_tips[0]].seq)
    mat = np.array(
        [LUT[np.frombuffer(str(recs[sid].seq).upper().encode("ascii"), dtype=np.uint8)] for sid in tree_tips]
    )

    q = seq_len // 4
    quarters = [(0, q), (q, 2 * q), (2 * q, 3 * q), (3 * q, seq_len)]

    # 1. Top-down recursive splitting
    raw_clusters: list[list[str]] = []

    def split_node(clade):
        ts = [t.name for t in clade.get_terminals() if t.name in id_to_idx]
        if len(ts) < 4 or clade.is_terminal():
            if ts:
                raw_clusters.append(ts)
            return
        idxs = [id_to_idx[t] for t in ts]
        ok4, _ = passes_4g(mat, idxs, args.max_long_4g, args.max_excess_4g, args.max_flat_4g)
        ci, exc, _ = fitch_ci_on_clade(mat, id_to_idx, clade, ts)
        ok_ci = (ci >= args.min_ci) or (exc < args.min_excess_muts)
        if ok4 and ok_ci:
            raw_clusters.append(ts)
        else:
            for ch in clade.clades:
                split_node(ch)

    split_node(tree.root)
    print(
        f"[clusters] Top-down split: {len(raw_clusters)} initial clusters "
        f"(singletons={sum(len(c) == 1 for c in raw_clusters)})",
        flush=True,
    )

    # 2. Bottom-up compatibility merge
    clusters = [sorted(c) for c in raw_clusters]
    clist = [cluster_consensus(mat, [id_to_idx[t] for t in c]) for c in clusters]
    merges = 0
    while len(clusters) > 1:
        best_pair = None
        best_pd = 1.0
        n_cl = len(clusters)
        for i in range(n_cl):
            for j in range(i + 1, n_cl):
                ok_u, pd = block_uniformity_ok(
                    clist[i], clist[j], quarters, args.merge_max_pdist, args.merge_min_pval
                )
                if ok_u and pd < best_pd:
                    u_ts = clusters[i] + clusters[j]
                    u_idx = [id_to_idx[t] for t in u_ts]
                    ok4, _ = passes_4g(mat, u_idx, args.max_long_4g, args.max_excess_4g, args.max_flat_4g)
                    if ok4:
                        ci, exc, _ = fitch_ci_on_clade(mat, id_to_idx, tree.root, u_ts)
                        if ci >= args.min_ci or exc < args.min_excess_muts:
                            best_pd = pd
                            best_pair = (i, j)
        if best_pair is None:
            break
        i, j = best_pair
        clusters[i] = sorted(clusters[i] + clusters[j])
        clist[i] = cluster_consensus(mat, [id_to_idx[t] for t in clusters[i]])
        clusters.pop(j)
        clist.pop(j)
        merges += 1

    # Deterministic ordering: largest clusters first, tie-break by earliest accession ID
    clusters.sort(key=lambda c: (-len(c), c[0]))
    sizes = [len(c) for c in clusters]
    n_multi = sum(1 for s in sizes if s >= 2)
    n_sing = sizes.count(1)
    print(
        f"[clusters] After bottom-up merge ({merges} merges): {len(clusters)} total "
        f"({n_multi} multi-tip clusters, {n_sing} singletons; "
        f"in>=5: {sum(s for s in sizes if s >= 5)}/{n_tips})",
        flush=True,
    )

    # Assign human-readable cluster IDs (cluster_01..cluster_NN for size>=2, singleton for size==1)
    os.makedirs(os.path.dirname(os.path.abspath(args.output_clusters)), exist_ok=True)
    cluster_labels: list[str] = []
    with open(args.output_clusters, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["id", "cluster", "cluster_size"])
        multi_idx = 0
        for c in clusters:
            if len(c) >= 2:
                multi_idx += 1
                label = f"cluster_{multi_idx:02d}"
            else:
                label = "singleton"
            cluster_labels.append(label)
            for sid in c:
                w.writerow([sid, label, len(c)])

    # 3. Build independent ML tree per cluster rooted on ancestral root sequence
    nt_muts = json.load(open(args.ancestral))["nodes"]
    root_name = tree.root.name
    if root_name in nt_muts and "sequence" in nt_muts[root_name]:
        root_seq = nt_muts[root_name]["sequence"]
    else:
        # Fallback to consensus of alignment if root name not found
        cons_arr = cluster_consensus(mat, list(range(n_tips)))
        alphabet = np.array(list("ACGT"))
        root_seq = "".join(alphabet[b] if b < 4 else "N" for b in cons_arr)

    with tempfile.TemporaryDirectory(prefix="mers_clusters_") as tmpdir:
        tasks = [
            (idx + 1, c, recs, root_seq, args.tree_builder, tmpdir)
            for idx, c in enumerate(clusters)
        ]
        with ThreadPoolExecutor(max_workers=max(1, args.threads)) as ex:
            results = list(ex.map(lambda a: build_cluster_subtree(*a), tasks))

    results.sort(key=lambda x: x[0])
    subtrees = [nwk for _, nwk in results]
    if len(subtrees) == 1:
        grafted_nwk = subtrees[0] + ";\n"
    else:
        grafted_nwk = "(" + ",".join(subtrees) + ");\n"

    os.makedirs(os.path.dirname(os.path.abspath(args.output_tree)), exist_ok=True)
    with open(args.output_tree, "w") as fh:
        fh.write(grafted_nwk)
    print(f"[clusters] Wrote grafted tree ({len(subtrees)} root children) -> {args.output_tree}", flush=True)

    if args.output_summary:
        summary_rows = []
        for label, c in zip(cluster_labels, clusters):
            idxs = [id_to_idx[t] for t in c]
            m = subgroup_4g(mat, idxs)
            ci, exc, pi = fitch_ci_on_clade(mat, id_to_idx, tree.root, c)
            summary_rows.append(
                {
                    "cluster": label,
                    "size": len(c),
                    "pi_sites": pi,
                    "fitch_ci_guide": round(ci, 4),
                    "excess_muts_guide": exc,
                    "inc_short_4g": round(m["inc_short"], 4),
                    "inc_long_4g": round(m["inc_long"], 4),
                }
            )
        with open(args.output_summary, "w") as fh:
            json.dump(
                {
                    "n_tips": n_tips,
                    "n_clusters_total": len(clusters),
                    "n_multi_tip_clusters": n_multi,
                    "n_singletons": n_sing,
                    "clusters": summary_rows,
                },
                fh,
                indent=2,
            )


if __name__ == "__main__":
    main()
