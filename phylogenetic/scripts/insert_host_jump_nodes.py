#!/usr/bin/env python3
"""
Insert unary host-transition nodes into an Auspice v2 JSON dataset at the exact
continuous-time pointwise MAP crossover time (`t_map50`, where P(Camel) = 0.5,
equal to the conditional posterior median spillover time) along each
Camel → Human spillover branch inferred by `infer_host_structured_coalescent.py`.

Because Auspice colors each branch `parent -> child` by `child`'s trait value,
inserting a unary `Camel` node at `t_map50`:

    parent (Camel, t_p) ──[Camel]──▶ spillover_<child> (Camel, t_map50) ──[Human]──▶ child (Human, t_c)

renders the portion of each branch where P(Camel) > 0.5 in Camel color and only
the final segment where P(Human) > 0.5 in Human color, while preserving:
  - exact tip dates, divergences, and tree topology
  - exact root-to-tip mutations, genotype (`gt`) coloring, and diversity/entropy
    counts (all `branch_attrs.mutations` and `branch_attrs.labels` remain on `child`)
  - exact map transmission arcs (`parent`'s geographic traits are copied onto
    `spillover_<child>`, so `parent -> spillover_<child>` creates no spurious arc)
  - 95% credible intervals of the inferred spillover time on `spillover_<child>.node_attrs.num_date`.
"""

import argparse
import copy
import json
import math
import os
import sys


def insert_host_jump_nodes(
    auspice_data: dict,
    transitions: dict[str, dict],
    timing_key: str = "t_map50",
    min_segment_years: float = 0.01,
) -> tuple[dict, int]:
    data = copy.deepcopy(auspice_data)
    used_names: set[str] = set()

    def collect_names(node: dict) -> None:
        if "name" in node:
            used_names.add(node["name"])
        for ch in node.get("children", []):
            collect_names(ch)

    collect_names(data["tree"])
    inserted = 0

    def walk(node: dict) -> None:
        nonlocal inserted
        children = node.get("children")
        if not children:
            return

        p_attrs = node.get("node_attrs", {})
        t_p = p_attrs.get("num_date", {}).get("value")
        div_p = p_attrs.get("div")

        new_children = []
        for child in children:
            # Recurse into child's subtree first
            walk(child)

            c_name = child.get("name", "")
            tr = transitions.get(c_name)
            if tr is None or t_p is None:
                new_children.append(child)
                continue

            c_attrs = child.get("node_attrs", {})
            t_c = c_attrs.get("num_date", {}).get("value")
            div_c = c_attrs.get("div")
            if t_c is None or t_c <= t_p:
                new_children.append(child)
                continue

            t_jump = float(tr.get(timing_key, tr.get("t_map50", t_c)))
            # Only insert a unary transition node when both segments are meaningfully nonzero
            if (t_jump - t_p) < min_segment_years or (t_c - t_jump) < min_segment_years:
                new_children.append(child)
                continue

            t_q025 = float(tr.get("t_q025", t_p))
            t_q975 = float(tr.get("t_q975", t_c))
            ci_low = max(t_p, min(t_q025, t_jump))
            ci_high = min(t_c, max(t_q975, t_jump))

            jump_name = f"spillover_{c_name}"
            suffix = 2
            while jump_name in used_names:
                jump_name = f"spillover_{c_name}_{suffix}"
                suffix += 1
            used_names.add(jump_name)

            jump_attrs: dict = {
                "num_date": {
                    "value": round(t_jump, 6),
                    "confidence": [round(ci_low, 6), round(ci_high, 6)],
                },
                "host": {
                    "value": "Camel",
                    "confidence": {"Camel": 0.5, "Human": 0.5},
                    "entropy": round(math.log(2.0), 6),
                },
            }
            if div_p is not None and div_c is not None:
                frac = (t_jump - t_p) / (t_c - t_p)
                jump_attrs["div"] = round(div_p + frac * (div_c - div_p), 6)

            # Inherit parent's cluster and geographic traits so parent -> jump creates no map arc
            for trait in ("cluster", "country", "region", "division"):
                if trait in p_attrs:
                    jump_attrs[trait] = copy.deepcopy(p_attrs[trait])

            jump_node = {
                "name": jump_name,
                "node_attrs": jump_attrs,
                "branch_attrs": {},
                "children": [child],
            }
            new_children.append(jump_node)
            inserted += 1

        node["children"] = new_children

    walk(data["tree"])
    return data, inserted


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Input Auspice v2 JSON")
    parser.add_argument("--host-traits", required=True, help="Input host_traits.json from infer_host_structured_coalescent.py")
    parser.add_argument("--timing-key", default="t_map50", choices=("t_map50", "t_median", "t_mean"), help="Jump timing summary to place unary nodes at")
    parser.add_argument("--min-segment-years", type=float, default=0.01, help="Minimum segment length (years) required on both sides of a jump node")
    parser.add_argument("--output", required=True, help="Output Auspice v2 JSON with unary spillover transition nodes")
    args = parser.parse_args()

    with open(args.input) as fh:
        auspice_data = json.load(fh)
    with open(args.host_traits) as fh:
        host_data = json.load(fh)

    transitions = host_data.get("models", {}).get("host", {}).get("transitions", {})
    updated, n_inserted = insert_host_jump_nodes(
        auspice_data,
        transitions,
        timing_key=args.timing_key,
        min_segment_years=args.min_segment_years,
    )
    print(
        f"Inserted {n_inserted}/{len(transitions)} unary spillover transition nodes (timing={args.timing_key})",
        file=sys.stderr,
    )

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w") as fh:
        json.dump(updated, fh, separators=(",", ":"))


if __name__ == "__main__":
    main()
