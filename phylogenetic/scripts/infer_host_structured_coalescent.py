#!/usr/bin/env python3
"""
Fixed-tree 2-deme unidirectional structured coalescent (MASCOT ODEs;
Müller, Rasmussen & Stadler 2018, MBE) for MERS-CoV ancestral host inference.

Models strictly unidirectional spillover from the dromedary camel reservoir
into humans:
  - Camel coalescent rate:  gamma_C = 1 / Ne_Camel   (yr^-1)
  - Human coalescent rate:  gamma_H = 1 / Ne_Human   (yr^-1)
  - Backward migration:     m_{H->C}^{back} >= 0     (yr^-1; forward C->H spillover)
                            m_{C->H}^{back} = 0      (no Human->Camel back-transmission)

Across independent non-recombining cluster timetrees sharing (gamma_C, gamma_H,
m_back), this script:
  1. Estimates global (gamma_C, gamma_H, m_back) by joint maximum likelihood
     using the exact closed-form 2x2 upper-triangular matrix exponential along
     backward internode substeps (multi-locus MASCOT likelihood).
  2. Computes exact inhomogeneous forward-backward marginal posteriors
     P(Camel | tree, hosts) and P(Human | tree, hosts) at every node, conditioning
     each independent non-recombining cluster root on the camel reservoir.
  3. Writes an Augur-compatible node-data JSON containing `host`,
     `host_confidence`, `host_entropy`, optional `Camel → Human` branch labels,
     and fitted model summary parameters.
"""

import argparse
import csv
import json
import math
import os
import sys

import numpy as np
from Bio import Phylo
from scipy.optimize import minimize

VALID_HOSTS = ("Camel", "Human")


def load_metadata(metadata_path: str, id_column: str, host_column: str) -> dict[str, str | None]:
    """Return tip_id -> 'Camel' | 'Human' | None (unobserved/other)."""
    tip_hosts: dict[str, str | None] = {}
    with open(metadata_path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tid = row.get(id_column, "").strip()
            if not tid:
                continue
            val = row.get(host_column, "").strip()
            tip_hosts[tid] = val if val in VALID_HOSTS else None
    return tip_hosts


def load_clusters(clusters_path: str | None) -> dict[str, str]:
    if not clusters_path or not os.path.exists(clusters_path):
        return {}
    mapping: dict[str, str] = {}
    with open(clusters_path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tid = row.get("id", "").strip()
            cid = row.get("cluster", "").strip()
            if tid and cid:
                mapping[tid] = cid
    return mapping


def build_subtree_struct(
    clade,
    bl_nodes: dict[str, dict],
    tip_hosts: dict[str, str | None],
    tip_clusters: dict[str, str],
    min_dt: float = 1e-3,
    basal_root_date: float | None = None,
) -> dict:
    """Flatten a Bio.Phylo clade into preorder node records with monotonic dates."""
    nodes: list[dict] = []

    def dfs(cl, parent_idx: int) -> None:
        i = len(nodes)
        name = cl.name or f"INTERNAL_{i}"
        is_tip = cl.is_terminal()
        numdate = bl_nodes.get(name, {}).get("numdate")
        if numdate is None:
            if parent_idx >= 0:
                bl = cl.branch_length if (cl.branch_length is not None and cl.branch_length > 0) else min_dt
                numdate = nodes[parent_idx]["date"] + bl
            else:
                numdate = 0.0
        obs_host = tip_hosts.get(name) if is_tip else None
        nodes.append({
            "idx": i,
            "name": name,
            "parent": parent_idx,
            "children": [],
            "date": float(numdate),
            "is_tip": is_tip,
            "obs_host": obs_host,
        })
        if parent_idx >= 0:
            nodes[parent_idx]["children"].append(i)
        for ch in cl.clades:
            dfs(ch, i)

    dfs(clade, -1)

    # Enforce strictly monotonic node dates top-down so zero-length branches or tiny
    # TreeTime marginal-date rounding inversions remain well-posed for the ODE pass.
    for nd in nodes:
        if nd["parent"] >= 0:
            pdate = nodes[nd["parent"]]["date_mono"]
            nd["date_mono"] = max(nd["date"], pdate + min_dt)
            nd["dt"] = nd["date_mono"] - pdate
        else:
            nd["date_mono"] = nd["date"]
            nd["dt"] = 0.0

    # Duration of the hidden stem branch connecting the basal reservoir root to this
    # cluster's MRCA (0.0 for a single unified tree without a basal polytomy).
    if basal_root_date is not None:
        t_stem = max(nodes[0]["date_mono"] - basal_root_date, 0.5)
    else:
        t_stem = 0.0

    tip_names = [nd["name"] for nd in nodes if nd["is_tip"]]
    cid = tip_clusters.get(tip_names[0], "cluster") if tip_names else "cluster"
    return {"cid": cid, "nodes": nodes, "n_tips": len(tip_names), "t_stem": t_stem}


def extract_cluster_subtrees(
    tree,
    bl_nodes: dict[str, dict],
    tip_hosts: dict[str, str | None],
    tip_clusters: dict[str, str],
    min_dt: float = 1e-3,
) -> tuple[bool, list[dict]]:
    """
    Detect whether `tree.root` is a basal polytomy connecting independent
    non-recombining clusters (or a single unified tree), and return
    `(has_basal_polytomy, subtrees)`.
    """
    root_children = list(tree.root.clades)
    distinct_clusters = {c for c in tip_clusters.values() if c}
    has_basal_polytomy = len(root_children) > 2 or (
        len(root_children) >= 2 and len(distinct_clusters) >= 2
    )
    if has_basal_polytomy:
        basal_date_raw = bl_nodes.get(tree.root.name, {}).get("numdate")
        basal_root_date = float(basal_date_raw) if basal_date_raw is not None else None
        subtrees = [
            build_subtree_struct(
                ch,
                bl_nodes,
                tip_hosts,
                tip_clusters,
                min_dt=min_dt,
                basal_root_date=basal_root_date,
            )
            for ch in root_children
        ]
    else:
        subtrees = [
            build_subtree_struct(
                tree.root,
                bl_nodes,
                tip_hosts,
                tip_clusters,
                min_dt=min_dt,
                basal_root_date=None,
            )
        ]
    return has_basal_polytomy, subtrees


def mascot_eval(
    multi_trees: list[dict],
    gamma_C: float,
    gamma_H: float,
    m_back: float,
    substeps_max_dt: float = 0.05,
    compute_posteriors: bool = False,
    root_camel_prior: bool = True,
) -> tuple[float, dict[str, float], dict[str, dict]]:
    """
    Evaluate the exact fixed-tree 2-deme unidirectional MASCOT log-likelihood
    across all multi-tip non-recombining clusters, and optionally compute:
      - exact inhomogeneous forward-backward marginal posteriors P(Camel) for every node
      - exact per-branch spillover jump timing summaries (`t_map50`, `t_median`,
        `t_mean`, and 95% credible interval `[t_q025, t_q975]`) for every
        Camel -> Human transition branch.
    """
    total_ll = 0.0
    p_camel: dict[str, float] = {}
    jump_timings: dict[str, dict] = {}

    for st in multi_trees:
        nodes = st["nodes"]
        M = len(nodes)

        # Chronological events ordered backward in time (newest -> oldest).
        # At identical timestamps, sampling events (0) precede coalescences (1).
        events = [
            (nd["date_mono"], 0 if nd["is_tip"] else 1, nd["idx"])
            for nd in nodes
        ]
        events.sort(key=lambda e: (-e[0], e[1]))

        active: dict[int, np.ndarray] = {}
        M_br = [np.eye(2, dtype=np.float64) for _ in range(M)] if compute_posteriors else None
        br_steps: list[list[tuple[float, float, np.ndarray, float, float]]] | None = (
            [[] for _ in range(M)] if compute_posteriors else None
        )
        p_back = np.zeros((M, 2), dtype=np.float64)

        cur_t = events[0][0]
        tree_ll = 0.0

        for ev_t, _ev_type, u in events:
            dt_tot = cur_t - ev_t
            if dt_tot > 1e-12 and active:
                n_steps = max(1, int(math.ceil(dt_tot / substeps_max_dt)))
                h = dt_tot / n_steps
                act_keys = list(active.keys())
                P = np.array([active[k] for k in act_keys], dtype=np.float64)
                t_now = cur_t

                # Kingman polytomy lineage weights: when m >= 3 active lineages are direct
                # siblings of the same unresolved polytomy parent, weighting each sibling by
                # w = 1 / sqrt(m - 1) matches the exact Kingman-expected average number of
                # uncoalesced pairs (m / 2 instead of m(m - 1) / 2), eliminating quadratic
                # no-coalescence over-penalization on star polytomies while reducing
                # identically to w = 1.0 for every binary node (m <= 2).
                par_counts: dict[int, int] = {}
                for k in act_keys:
                    p_idx = nodes[k]["parent"]
                    par_counts[p_idx] = par_counts.get(p_idx, 0) + 1
                W = np.array(
                    [1.0 / math.sqrt(max(par_counts[nodes[k]["parent"]] - 1, 1)) for k in act_keys],
                    dtype=np.float64,
                )

                for _ in range(n_steps):
                    # 2nd-order exponential midpoint step (unconditionally positive & O(h^2) accurate):
                    # 1. Half-step predictor for lineage probabilities at t + h/2
                    wP0 = W * P[:, 0]
                    wP1 = W * P[:, 1]
                    k_C0 = float(wP0.sum())
                    k_H0 = float(wP1.sum())
                    r_C0 = gamma_C * W * np.maximum(k_C0 - wP0, 0.0)
                    r_H0 = gamma_H * W * np.maximum(k_H0 - wP1, 0.0)
                    half_h = 0.5 * h
                    eh00 = np.exp(-r_C0 * half_h)
                    eh11 = np.exp(-(m_back + r_H0) * half_h)
                    denom0 = (m_back + r_H0) - r_C0
                    small0 = np.abs(denom0) < 1e-8
                    safe_d0 = np.where(small0, 1.0, denom0)
                    eh01 = np.where(small0, m_back * half_h * eh00, m_back * (eh00 - eh11) / safe_d0)
                    mid_P0 = eh00 * P[:, 0] + eh01 * P[:, 1]
                    mid_P1 = eh11 * P[:, 1]
                    mid_norm = np.maximum(mid_P0 + mid_P1, 1e-300)
                    P_mid0 = mid_P0 / mid_norm
                    P_mid1 = mid_P1 / mid_norm

                    # 2. Evaluate midpoint coalescent field & interval no-coalescence likelihood (Müller et al. 2018, Eq. 2)
                    wPm0 = W * P_mid0
                    wPm1 = W * P_mid1
                    k_C = float(wPm0.sum())
                    k_H = float(wPm1.sum())
                    sum_pC2 = float(np.dot(wPm0, wPm0))
                    sum_pH2 = float(np.dot(wPm1, wPm1))
                    rate_coal = (
                        0.5 * gamma_C * max(k_C * k_C - sum_pC2, 0.0)
                        + 0.5 * gamma_H * max(k_H * k_H - sum_pH2, 0.0)
                    )
                    tree_ll -= rate_coal * h

                    # 3. Full step h using exact closed-form matrix exponential of upper-triangular
                    #    2x2 midpoint generator A_i = [[-r_C_i, m_back], [0, -(m_back + r_H_i)]]
                    r_C = gamma_C * W * np.maximum(k_C - wPm0, 0.0)
                    r_H = gamma_H * W * np.maximum(k_H - wPm1, 0.0)
                    e00 = np.exp(-r_C * h)
                    e11 = np.exp(-(m_back + r_H) * h)
                    denom = (m_back + r_H) - r_C
                    small = np.abs(denom) < 1e-8
                    safe_d = np.where(small, 1.0, denom)
                    e01 = np.where(small, m_back * h * e00, m_back * (e00 - e11) / safe_d)

                    new_P0 = e00 * P[:, 0] + e01 * P[:, 1]
                    new_P1 = e11 * P[:, 1]
                    norm = np.maximum(new_P0 + new_P1, 1e-300)
                    P[:, 0] = new_P0 / norm
                    P[:, 1] = new_P1 / norm

                    if compute_posteriors and M_br is not None and br_steps is not None:
                        t_prev = t_now - h
                        for idx_k, node_k in enumerate(act_keys):
                            step_M = np.array(
                                [[e00[idx_k], e01[idx_k]], [0.0, e11[idx_k]]],
                                dtype=np.float64,
                            )
                            br_steps[node_k].append(
                                (t_prev, t_now, step_M, float(r_C[idx_k]), float(r_H[idx_k]))
                            )
                            mat = step_M @ M_br[node_k]
                            mx = float(mat.max())
                            if mx > 0.0:
                                mat /= mx
                            M_br[node_k] = mat
                    t_now -= h

                for idx_k, node_k in enumerate(act_keys):
                    active[node_k] = P[idx_k]

            cur_t = ev_t
            nd = nodes[u]
            if nd["is_tip"]:
                if nd["obs_host"] == "Camel":
                    p0 = np.array([1.0, 0.0], dtype=np.float64)
                elif nd["obs_host"] == "Human":
                    p0 = np.array([0.0, 1.0], dtype=np.float64)
                else:
                    p0 = np.array([0.5, 0.5], dtype=np.float64)
                active[u] = p0
                p_back[u] = p0
            else:
                chs = nd["children"]
                ch_vecs = [active.pop(c) for c in chs]
                cur_v = ch_vecs[0]
                for nxt_v in ch_vecs[1:]:
                    v_C = gamma_C * float(cur_v[0]) * float(nxt_v[0])
                    v_H = gamma_H * float(cur_v[1]) * float(nxt_v[1])
                    tot = v_C + v_H
                    if tot <= 1e-300:
                        return -1e18, {}, {}
                    tree_ll += math.log(tot)
                    cur_v = np.array([v_C / tot, v_H / tot], dtype=np.float64)
                p_back[u] = cur_v
                if nd["parent"] >= 0:
                    active[u] = cur_v

        t_stem = float(st.get("t_stem", 0.0))
        p_h2c_stem = 1.0 - math.exp(-m_back * t_stem) if t_stem > 0.0 else 0.0
        if root_camel_prior:
            root_prob = float(p_back[0, 0] + p_h2c_stem * p_back[0, 1])
            if root_prob <= 1e-300:
                return -1e18, {}, {}
            tree_ll += math.log(root_prob)

        total_ll += tree_ll

        if compute_posteriors and M_br is not None and br_steps is not None:
            # Exact sum-product (forward-backward) marginal posteriors using the
            # exact inhomogeneous branch operators M_br[c] (row=parent, col=child)
            # and coalescent node factors diag([gamma_C^(deg-1), gamma_H^(deg-1)]).
            L = np.ones((M, 2), dtype=np.float64)
            for u in range(M - 1, -1, -1):
                nd = nodes[u]
                if nd["is_tip"]:
                    if nd["obs_host"] == "Camel":
                        L[u] = [1.0, 0.0]
                    elif nd["obs_host"] == "Human":
                        L[u] = [0.0, 1.0]
                    else:
                        L[u] = [1.0, 1.0]
                else:
                    deg = len(nd["children"])
                    v = np.array([gamma_C ** (deg - 1), gamma_H ** (deg - 1)], dtype=np.float64)
                    for c in nd["children"]:
                        v *= M_br[c] @ L[c]
                    mx = float(v.max())
                    if mx > 0.0:
                        v /= mx
                    L[u] = v

            up = np.zeros((M, 2), dtype=np.float64)
            up[0] = np.array([1.0, p_h2c_stem]) if root_camel_prior else np.array([0.5, 0.5])
            post_all = np.zeros((M, 2), dtype=np.float64)
            msg_ex: dict[int, np.ndarray] = {}

            for u in range(M):
                nd = nodes[u]
                post = up[u] * L[u]
                s_post = float(post.sum())
                if s_post > 0.0:
                    post /= s_post
                else:
                    post = p_back[u]
                post_all[u] = post
                p_camel[nd["name"]] = float(np.clip(post[0], 0.0, 1.0))

                chs = nd["children"]
                deg = len(chs)
                if deg > 0:
                    coal_w = np.array([gamma_C ** (deg - 1), gamma_H ** (deg - 1)], dtype=np.float64)
                    for c in chs:
                        msg_u = up[u] * coal_w
                        for sib in chs:
                            if sib != c:
                                msg_u *= M_br[sib] @ L[sib]
                        mx_m = float(msg_u.max())
                        if mx_m > 0.0:
                            msg_u /= mx_m
                        msg_ex[c] = msg_u
                        up_c = msg_u @ M_br[c]
                        mx = float(up_c.max())
                        if mx > 0.0:
                            up_c /= mx
                        up[c] = up_c

            # Compute exact continuous-time spillover jump timing along every Camel -> Human branch:
            # Because Human -> Camel is forbidden, P(X(t) = Camel | entire tree) decreases
            # monotonically from post[parent][0] >= 0.5 down to post[child][0] < 0.5, giving a
            # unique pointwise MAP crossing time t_map50 (equal to the conditional posterior median
            # jump time when branch endpoints are certain C -> H).
            for u in range(1, M):
                nd = nodes[u]
                if nd["is_tip"] and nd["obs_host"] is None:
                    continue
                p_idx = nd["parent"]
                if post_all[p_idx, 0] >= 0.5 and post_all[u, 0] < 0.5 and br_steps[u]:
                    steps_fwd = list(reversed(br_steps[u]))
                    K = len(steps_fwd)
                    t_grid = [steps_fwd[0][0]] + [s[1] for s in steps_fwd]

                    M_left = [np.eye(2, dtype=np.float64)] * (K + 1)
                    for k in range(K):
                        mat = M_left[k] @ steps_fwd[k][2]
                        mx = float(mat.max())
                        M_left[k + 1] = mat / mx if mx > 0.0 else mat

                    M_right = [np.eye(2, dtype=np.float64)] * (K + 1)
                    for k in range(K - 1, -1, -1):
                        mat = steps_fwd[k][2] @ M_right[k + 1]
                        mx = float(mat.max())
                        M_right[k] = mat / mx if mx > 0.0 else mat

                    # Exact unconditional marginal P(X(t_k) = Camel | entire tree)
                    pC_curve = []
                    for k in range(K + 1):
                        v_up = msg_ex[u] @ M_left[k]
                        v_dn = M_right[k] @ L[u]
                        pv = v_up * v_dn
                        s_pv = float(pv.sum())
                        pC_curve.append(float(pv[0] / s_pv) if s_pv > 0.0 else float(post_all[u, 0]))

                    t_p = float(t_grid[0])
                    t_c = float(t_grid[-1])
                    t_map50 = t_c
                    for k in range(K):
                        if pC_curve[k] >= 0.5 >= pC_curve[k + 1]:
                            denom_p = pC_curve[k] - pC_curve[k + 1]
                            frac = (pC_curve[k] - 0.5) / denom_p if denom_p > 1e-12 else 0.5
                            t_map50 = t_grid[k] + frac * (t_grid[k + 1] - t_grid[k])
                            break

                    # Exact conditional jump-time posterior density p(t* | X_p=C, X_c=H)
                    log_dens = np.zeros(K, dtype=np.float64)
                    cum_haz = 0.0
                    for k in range(K - 1, -1, -1):
                        t0, t1, _sM, rC, rH = steps_fwd[k]
                        dt_k = t1 - t0
                        log_dens[k] = -(cum_haz + 0.5 * (m_back + rH - rC) * dt_k)
                        cum_haz += (m_back + rH - rC) * dt_k
                    log_dens -= float(log_dens.max())
                    dts = np.array([s[1] - s[0] for s in steps_fwd], dtype=np.float64)
                    t_mids = np.array([0.5 * (s[0] + s[1]) for s in steps_fwd], dtype=np.float64)
                    weights = np.exp(log_dens) * dts
                    w_sum = float(weights.sum())
                    if w_sum > 0.0:
                        weights /= w_sum
                        t_mean = float(np.sum(weights * t_mids))
                        cdf_x = np.concatenate(([0.0], np.cumsum(weights)))
                        cdf_t = np.array(t_grid, dtype=np.float64)
                        t_med = float(np.interp(0.5, cdf_x, cdf_t))
                        t_q025 = float(np.interp(0.025, cdf_x, cdf_t))
                        t_q975 = float(np.interp(0.975, cdf_x, cdf_t))
                    else:
                        t_mean = t_med = t_map50
                        t_q025, t_q975 = t_p, t_c

                    jump_timings[nd["name"]] = {
                        "parent": nodes[p_idx]["name"],
                        "t_parent": round(t_p, 6),
                        "t_child": round(t_c, 6),
                        "t_map50": round(float(np.clip(t_map50, t_p, t_c)), 6),
                        "t_median": round(float(np.clip(t_med, t_p, t_c)), 6),
                        "t_mean": round(float(np.clip(t_mean, t_p, t_c)), 6),
                        "t_q025": round(float(np.clip(t_q025, t_p, t_c)), 6),
                        "t_q975": round(float(np.clip(t_q975, t_p, t_c)), 6),
                        "time_in_human_days": round(max(0.0, (t_c - t_map50) * 365.25), 2),
                    }

    return total_ll, p_camel, jump_timings


def fit_mascot_mle(
    multi_trees: list[dict],
    substeps_opt_dt: float = 0.05,
    root_camel_prior: bool = True,
) -> tuple[float, float, float, float]:
    """
    Deterministic multi-start joint MLE of (gamma_C, gamma_H, m_back) in log-space.
    Bounds keep optimization well-posed even on small CI datasets.
    """
    bounds = {
        "gC": (0.02, 50.0),    # Ne_C in [0.02, 50] yr
        "gH": (0.02, 500.0),   # Ne_H in [0.73 days, 50 yr]
        "mb": (0.01, 50.0),    # mean back-time in [7.3 days, 100 yr]
    }

    def neg_ll(x: np.ndarray) -> float:
        try:
            gC = math.exp(float(x[0]))
            gH = math.exp(float(x[1]))
            mb = math.exp(float(x[2]))
        except OverflowError:
            return 1e18
        if not (
            bounds["gC"][0] <= gC <= bounds["gC"][1]
            and max(gC, bounds["gH"][0]) <= gH <= bounds["gH"][1]
            and bounds["mb"][0] <= mb <= bounds["mb"][1]
        ):
            return 1e18
        ll, _, _ = mascot_eval(
            multi_trees,
            gC,
            gH,
            mb,
            substeps_max_dt=substeps_opt_dt,
            compute_posteriors=False,
            root_camel_prior=root_camel_prior,
        )
        return -ll

    # Deterministic starting points spanning plausible MERS-CoV parameter space
    starts = [
        [math.log(0.4), math.log(2.0), math.log(2.0)],
        [math.log(0.3), math.log(4.0), math.log(1.0)],
        [math.log(1.0), math.log(10.0), math.log(3.0)],
    ]

    best_nll = 1e18
    best_x = np.array(starts[0], dtype=np.float64)
    for x0 in starts:
        res = minimize(
            neg_ll,
            x0,
            method="Nelder-Mead",
            options={"maxiter": 300, "xatol": 1e-3, "fatol": 1e-3},
        )
        if res.fun < best_nll:
            best_nll = float(res.fun)
            best_x = res.x.copy()

    return (
        math.exp(float(best_x[0])),
        math.exp(float(best_x[1])),
        math.exp(float(best_x[2])),
        -best_nll,
    )


def format_host_entry(p_camel: float) -> dict:
    """Format an Augur-compatible host node_data record (state, confidence, entropy)."""
    pc = float(np.clip(p_camel, 0.0, 1.0))
    ph = float(np.clip(1.0 - pc, 0.0, 1.0))
    host = "Camel" if pc >= 0.5 else "Human"

    conf: dict[str, float] = {}
    if pc >= 1e-4:
        conf["Camel"] = round(pc, 6)
    if ph >= 1e-4:
        conf["Human"] = round(ph, 6)
    if not conf:
        conf[host] = 1.0
    elif len(conf) == 1:
        only_key = next(iter(conf))
        conf[only_key] = 1.0

    entropy = 0.0
    if pc > 1e-15:
        entropy -= pc * math.log(pc)
    if ph > 1e-15:
        entropy -= ph * math.log(ph)
    # augur export v2 checks `if not entropy`, which treats exact 0.0 as falsy and drops confidence
    entropy = max(1e-12, entropy)

    return {
        "host": host,
        "host_confidence": conf,
        "host_entropy": round(entropy, 6) if entropy >= 1e-6 else entropy,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", required=True, help="Refined timetree (Newick)")
    parser.add_argument("--branch-lengths", required=True, help="Augur branch_lengths.json")
    parser.add_argument("--metadata", required=True, help="Metadata TSV")
    parser.add_argument("--metadata-id-columns", default="id", help="Tip ID column in metadata TSV")
    parser.add_argument("--host-column", default="host", help="Host column in metadata TSV")
    parser.add_argument("--clusters", default=None, help="Optional clusters.tsv from non-recombining clusters")
    parser.add_argument("--min-dt", type=float, default=1e-3, help="Minimum enforced branch duration in years")
    parser.add_argument("--substeps-opt-dt", type=float, default=0.05, help="Max ODE substep during MLE (years)")
    parser.add_argument("--substeps-post-dt", type=float, default=0.01, help="Max ODE substep for posteriors and jump timings (years)")
    parser.add_argument("--branch-labels", action="store_true", help="Annotate Camel → Human spillover branch labels")
    parser.add_argument(
        "--branch-confidence",
        type=float,
        default=0.0,
        help="Minimum confidence of both parent and child host states to emit a branch label",
    )
    parser.add_argument("--output", required=True, help="Output Augur node-data JSON")
    args = parser.parse_args()

    tree = Phylo.read(args.tree, "newick")
    with open(args.branch_lengths) as fh:
        bl_nodes = json.load(fh)["nodes"]
    tip_hosts = load_metadata(args.metadata, args.metadata_id_columns, args.host_column)
    tip_clusters = load_clusters(args.clusters)

    has_basal_polytomy, subtrees = extract_cluster_subtrees(
        tree, bl_nodes, tip_hosts, tip_clusters, min_dt=args.min_dt
    )
    multi_trees = [st for st in subtrees if st["n_tips"] >= 2]
    singletons = [st for st in subtrees if st["n_tips"] == 1]

    n_camel = sum(
        1 for st in subtrees for nd in st["nodes"] if nd["is_tip"] and nd["obs_host"] == "Camel"
    )
    n_human = sum(
        1 for st in subtrees for nd in st["nodes"] if nd["is_tip"] and nd["obs_host"] == "Human"
    )
    n_unknown = sum(
        1 for st in subtrees for nd in st["nodes"] if nd["is_tip"] and nd["obs_host"] is None
    )
    print(
        f"Loaded {len(multi_trees)} multi-tip clusters + {len(singletons)} singletons "
        f"(Camel={n_camel}, Human={n_human}, Unknown={n_unknown}; basal_polytomy={has_basal_polytomy})",
        file=sys.stderr,
    )

    p_camel_map: dict[str, float] = {}
    jump_timings: dict[str, dict] = {}
    if multi_trees and n_human > 0 and n_camel > 0:
        gC, gH, mb, _ll_opt = fit_mascot_mle(
            multi_trees, substeps_opt_dt=args.substeps_opt_dt, root_camel_prior=True
        )
        ll_final, p_camel_map, jump_timings = mascot_eval(
            multi_trees,
            gC,
            gH,
            mb,
            substeps_max_dt=args.substeps_post_dt,
            compute_posteriors=True,
            root_camel_prior=True,
        )
    elif multi_trees and n_human > 0:
        # Degenerate human-only dataset: still fit unidirectional MASCOT with Camel root prior
        gC, gH, mb, _ll_opt = fit_mascot_mle(
            multi_trees, substeps_opt_dt=args.substeps_opt_dt, root_camel_prior=True
        )
        ll_final, p_camel_map, jump_timings = mascot_eval(
            multi_trees,
            gC,
            gH,
            mb,
            substeps_max_dt=args.substeps_post_dt,
            compute_posteriors=True,
            root_camel_prior=True,
        )
    else:
        # Camel-only or trivial dataset
        gC, gH, mb, ll_final = 0.5, 2.0, 0.01, 0.0
        for st in multi_trees:
            for nd in st["nodes"]:
                p_camel_map[nd["name"]] = 1.0

    nodes_out: dict[str, dict] = {}

    # Basal polytomy root represents the camel reservoir ancestor (hidden by hide_basal_branches.py)
    if has_basal_polytomy and tree.root.name:
        nodes_out[tree.root.name] = format_host_entry(1.0)

    # Multi-tip clusters: emit inferred host for internal nodes and observed tips;
    # leave unobserved tips without an imputed host so Auspice displays them honestly as missing.
    for st in multi_trees:
        for nd in st["nodes"]:
            if nd["is_tip"] and nd["obs_host"] is None:
                continue
            pc = p_camel_map.get(nd["name"], 1.0)
            nodes_out[nd["name"]] = format_host_entry(pc)

    # Singletons
    singleton_human_spillovers = 0
    for st in singletons:
        nd = st["nodes"][0]
        if nd["obs_host"] == "Camel":
            nodes_out[nd["name"]] = format_host_entry(1.0)
        elif nd["obs_host"] == "Human":
            nodes_out[nd["name"]] = format_host_entry(0.0)
            singleton_human_spillovers += 1

    # Audit within-cluster transitions and collect Camel → Human branch labels
    n_c_to_h = 0
    n_h_to_c = 0
    cluster_root_human_spillovers = 0
    spillover_events: list[tuple[float, str, str, float, float]] = []
    for st in multi_trees:
        nodes = st["nodes"]
        if has_basal_polytomy and p_camel_map.get(nodes[0]["name"], 1.0) < 0.5:
            cluster_root_human_spillovers += 1
        for nd in nodes:
            if nd["parent"] < 0:
                continue
            if nd["is_tip"] and nd["obs_host"] is None:
                continue
            p_nd = nodes[nd["parent"]]
            p_pc = p_camel_map.get(p_nd["name"], 1.0)
            c_pc = p_camel_map.get(nd["name"], 1.0)
            p_host = "Camel" if p_pc >= 0.5 else "Human"
            c_host = "Camel" if c_pc >= 0.5 else "Human"
            if p_host != c_host:
                if p_host == "Camel" and c_host == "Human":
                    n_c_to_h += 1
                    p_conf = p_pc
                    c_conf = 1.0 - c_pc
                    if p_conf >= args.branch_confidence and c_conf >= args.branch_confidence:
                        t_order = jump_timings.get(nd["name"], {}).get("t_map50", nd["date_mono"])
                        spillover_events.append((t_order, nd["name"], st["cid"], p_conf, c_conf))
                else:
                    n_h_to_c += 1

    # Number spillover branch labels chronologically so earlier introductions get smaller indices
    spillover_events.sort(key=lambda item: (item[0], item[1]))
    branches_out: dict[str, dict] = {}
    if args.branch_labels:
        for idx, (_dt, name, _cid, _pc, _cc) in enumerate(spillover_events, start=1):
            branches_out[name] = {
                "labels": {
                    "host": f"Camel → Human {idx}",
                }
            }

    total_spillovers = n_c_to_h + cluster_root_human_spillovers + singleton_human_spillovers
    print(
        f"Fitted fixed-tree unidirectional MASCOT: "
        f"Ne_Camel={1.0 / gC:.2f} yr (gamma_C={gC:.3f}/yr), "
        f"Ne_Human={1.0 / gH:.3f} yr ({365.25 / gH:.0f} days, gamma_H={gH:.3f}/yr), "
        f"m_H->C_back={mb:.3f}/yr (mean back-time={365.25 / mb:.0f} days), "
        f"LL={ll_final:.2f}",
        file=sys.stderr,
    )
    print(
        f"Transitions within clusters: Camel→Human={n_c_to_h}, Human→Camel={n_h_to_c} "
        f"(+ {cluster_root_human_spillovers} Human cluster root + {singleton_human_spillovers} singleton Human "
        f"= {total_spillovers} total spillovers)",
        file=sys.stderr,
    )

    payload: dict = {
        "models": {
            "host": {
                "model": "fixed_tree_unidirectional_structured_coalescent_mascot",
                "states": list(VALID_HOSTS),
                "ne_camel_years": round(1.0 / gC, 6),
                "ne_human_years": round(1.0 / gH, 6),
                "gamma_camel_per_year": round(gC, 6),
                "gamma_human_per_year": round(gH, 6),
                "migration_human_to_camel_back_per_year": round(mb, 6),
                "migration_camel_to_human_back_per_year": 0.0,
                "log_likelihood": round(ll_final, 4),
                "n_clusters": len(multi_trees),
                "n_singletons": len(singletons),
                "n_camel_to_human_within_clusters": n_c_to_h,
                "n_human_to_camel_within_clusters": n_h_to_c,
                "n_cluster_root_human_spillovers": cluster_root_human_spillovers,
                "n_singleton_human_spillovers": singleton_human_spillovers,
                "n_total_spillovers": total_spillovers,
                "transitions": jump_timings,
            }
        },
        "nodes": nodes_out,
    }
    if branches_out:
        payload["branches"] = branches_out

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)


if __name__ == "__main__":
    main()
