#!/usr/bin/env python3
"""
Hide basal polytomy branches connecting independent non-recombining clusters in an
Auspice v2 JSON dataset (adapted from James Hadfield's `annotate_hidden_nodes.py`
in `seattleflu/augur-build`).

How Auspice renders `node_attrs.hidden = "always"` (see `phyloTree/renderers.ts`):
  - On any node `N`, `hidden: "always"` hides the incoming horizontal branch from
    `N`'s parent (`branchS`) and, for internal nodes, the vertical tee connecting
    `N`'s children (`branchT`).

Therefore, for a basal polytomy root `R`:
  1. Mark `R` with `hidden: "always"` to hide the basal polytomy vertical bar,
     and remove ancestral `country`/`region`/`host` from `R` so the map panel
     does not draw spurious transmission arcs radiating from the hidden root.
  2. Wrap EVERY basal child `C` (both multi-tip cluster roots and singleton tips)
     in a hidden unary stub parent (`stub_<cluster>` or `stub_<tip>`) placed a
     short uniform distance before `C` (`stub_time_length` / `stub_div_length`).
     - The long stem `R -> stub` is hidden (`stub.node_attrs.hidden = "always"`).
     - The short branch `stub -> C` remains visible as a clean "handle" on every
       cluster and singleton (colored solidly with `C`'s traits, with no map arc
       since `stub` matches `C`'s geo state and `R` has none).
     - Stem mutations from `R -> C` are moved onto the hidden `stub` node so
       genotype (`gt`) coloring and Shannon entropy stay exact while the visible
       handle carries no basal mutations or trait-change labels.
  3. Sort `R`'s children ascending by `(cluster_mrca_date, median_tip_date)` so
     Auspice's reverse child traversal renders the most recent clusters highest
     on the page.
  4. Shift `R`'s `num_date` and `div` to the earliest visible node so Auspice
     uses the full canvas width without empty whitespace on the left.
"""

import argparse
import copy
import json
import os
import statistics


def _tip_dates(node: dict) -> list[float]:
    if not node.get("children"):
        d = node.get("node_attrs", {}).get("num_date", {}).get("value")
        return [d] if d is not None else []
    out: list[float] = []
    for ch in node["children"]:
        out.extend(_tip_dates(ch))
    return out


def _cluster_sort_key(child: dict) -> tuple[float, float, str]:
    """Sort key so oldest clusters are at index 0 (bottom) and newest at -1 (top) in Auspice."""
    target = child["children"][0] if child.get("name", "").startswith("stub_") and child.get("children") else child
    mrca = target.get("node_attrs", {}).get("num_date", {}).get("value")
    tds = _tip_dates(target)
    med = statistics.median(tds) if tds else (mrca if mrca is not None else 0.0)
    return (mrca if mrca is not None else med, med, target.get("name", ""))


def hide_basal_branches(
    auspice_data: dict,
    stub_time_length: float = 0.25,
    stub_div_length: float = 0.0002,
) -> dict:
    data = copy.deepcopy(auspice_data)
    root = data["tree"]
    children = root.get("children", [])

    # Nothing to hide if there is no basal polytomy
    if len(children) <= 1:
        return data

    # Hide basal root vertical connector and clear spurious root geo/host states & labels
    root_attrs = root.setdefault("node_attrs", {})
    root_attrs["hidden"] = "always"
    for trait in ("country", "region", "division", "location", "host"):
        root_attrs.pop(trait, None)
    if "branch_attrs" in root and "labels" in root["branch_attrs"]:
        root["branch_attrs"].pop("labels", None)

    new_children = []
    visible_dates = []
    visible_divs = []
    used_stub_names: set[str] = set()
    stub_counter = 0

    for child in children:
        c_attrs = child.setdefault("node_attrs", {})
        c_date = c_attrs.get("num_date", {}).get("value")
        c_div = c_attrs.get("div")

        stub_counter += 1
        if child.get("children"):
            cluster_val = c_attrs.get("cluster", {}).get("value", f"clade_{stub_counter:02d}")
            stub_name = f"stub_{cluster_val}"
        else:
            stub_name = f"stub_{child['name']}"
        if stub_name in used_stub_names:
            stub_name = f"{stub_name}_{stub_counter:02d}"
        used_stub_names.add(stub_name)

        stub_attrs = {
            "hidden": "always",
        }
        if c_date is not None:
            stub_date = round(c_date - stub_time_length, 6)
            stub_attrs["num_date"] = {"value": stub_date}
            visible_dates.append(stub_date)
        if c_div is not None:
            stub_div = round(max(0.0, c_div - stub_div_length), 6)
            stub_attrs["div"] = stub_div
            visible_divs.append(stub_div)

        # Copy display traits onto the stub so the visible handle renders in a solid
        # color matching the cluster/singleton without creating spurious map arcs.
        for trait in ("cluster", "host", "country", "region", "division", "sampling_country"):
            if trait in c_attrs:
                stub_attrs[trait] = copy.deepcopy(c_attrs[trait])

        # Move stem mutations onto the hidden stub so root->tip genotype (`gt`)
        # reconstruction and Shannon entropy stay exact, while keeping the visible
        # handle free of misleading basal mutations and trait-change labels.
        stub_branch_attrs = {}
        old_branch_attrs = child.get("branch_attrs", {})
        if "mutations" in old_branch_attrs:
            stub_branch_attrs["mutations"] = old_branch_attrs["mutations"]
        child["branch_attrs"] = {}

        stub_node = {
            "name": stub_name,
            "node_attrs": stub_attrs,
            "children": [child],
        }
        if stub_branch_attrs:
            stub_node["branch_attrs"] = stub_branch_attrs
        new_children.append(stub_node)

    # Auspice traverses root["children"] in reverse (from index -1 to 0) when
    # assigning top-to-bottom displayOrder (orientation[1] == +1), so sorting
    # ascending places the oldest clusters at the bottom and most recent at the top.
    new_children.sort(key=_cluster_sort_key)
    root["children"] = new_children

    # Shift hidden basal root date & div up to the earliest visible node so Auspice
    # uses the full horizontal axis cleanly.
    if visible_dates:
        min_date = min(visible_dates)
        cur_date = root_attrs.get("num_date", {}).get("value")
        if cur_date is None or cur_date < min_date:
            root_attrs["num_date"] = {"value": round(min_date, 6)}
    if visible_divs:
        min_div = min(visible_divs)
        cur_div = root_attrs.get("div")
        if cur_div is None or cur_div < min_div:
            root_attrs["div"] = round(min_div, 6)

    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Input Auspice v2 JSON from augur export v2")
    parser.add_argument("--output", required=True, help="Output Auspice v2 JSON with basal branches hidden")
    parser.add_argument("--stub-time-length", type=float, default=0.25, help="Length of cluster/singleton root handle in years")
    parser.add_argument("--stub-div-length", type=float, default=0.0002, help="Length of cluster/singleton root handle in subs/site")
    args = parser.parse_args()

    with open(args.input) as fh:
        data = json.load(fh)

    updated = hide_basal_branches(
        data,
        stub_time_length=args.stub_time_length,
        stub_div_length=args.stub_div_length,
    )

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w") as fh:
        json.dump(updated, fh, separators=(",", ":"))


if __name__ == "__main__":
    main()
