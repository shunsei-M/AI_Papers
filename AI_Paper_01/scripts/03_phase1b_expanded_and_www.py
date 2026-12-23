#!/usr/bin/env python3
"""Phase 1B Comprehensive Validation Suite for AI_Paper_01.

Implements three targeted, high-value experiments with clean stopping criteria:
  1B-1. External zero-refit validation of Phase 1A P0/P0b on ~25+ brand-new GenIce3
        non-FK frameworks (zeolites, clathrasils, porous clathrates, PCOD, ice polymorphs)
        relaxed to 0 K in exact Stillinger-Weber mW (with exact E_2b vs E_3b breakdown).
  1B-2. True graph-level per-ring puckered curvature S_bih_ring (recomputing vertex
        curvature kappa_tilde_i from each individual ring's puckered angle BEFORE solving
        the biharmonic graph Laplacian!) tested on:
          (a) all expanded non-FK frameworks, and
          (b) direct relaxed WWW 4/7-ring bond-switch defects in CS2 & CS1.
  1B-3. Pre-relaxation topological screening benchmark (Phase 2 readiness gate):
        compares raw unrelaxed GenIce3 coordinates vs relaxed mW geometry for ranking
        low-strain candidate frameworks before atomistic MD/vdwp.cage.

Outputs:
  - AI_Paper_01/data/phase1b_expanded_nonfk.json
  - AI_Paper_01/figures/fig2_phase1b_external_and_www.png
"""

from __future__ import annotations

import json
import logging
import math
import os
import time
from collections import deque
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl")
logging.disable(logging.CRITICAL)  # silence GenIce3 verbose INFO logs

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pairlist as pl
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.stats import spearmanr

from mw_relax import (
    COS_TET,
    genice3_oxygen_cell,
    relax_mw_structure,
)

ROOT = Path(__file__).resolve().parent.parent
OUT_DATA = ROOT / "data"
OUT_FIGS = ROOT / "figures"

R0_MW = 2.6855
THETA_T = math.acos(1.0 / 3.0)
Q0 = 2.0 * math.pi / THETA_T
DELTA_6_ABS = abs((Q0 - 6.0) * THETA_T)
COS_6_PLANAR = -0.5  # -cos(2*pi/6)
E_IH_MW = -51.789552
K_3B_MW = 6.0 * 23.15 * (6.189 * 4.184) * math.exp(2.0 * 1.20 / (R0_MW / 2.3925 - 1.80))  # 104.12 kJ/mol
ZC_CHAIR = R0_MW / 6.0  # 0.44758 A

# Locked Phase 1A coefficients (ZERO refitting on new GenIce3 structures!)
PHASE1A_JSON = OUT_DATA / "phase1_unified_model.json"


def eff_cos_strain(q: int, z_rms: float, r0: float = R0_MW) -> float:
    c2pi = math.cos(2.0 * math.pi / q)
    cos_a = -c2pi + (4.0 * (z_rms ** 2) / (r0 ** 2)) * (1.0 + c2pi)
    if q >= 6:
        cos_a = min(cos_a, COS_TET)
    cos_a = max(-1.0, min(1.0, cos_a))
    return cos_a - COS_TET


def eff_ring_delta(q: int, z_rms: float, r0: float = R0_MW) -> float:
    """Effective signed Regge curvature for an individual ring of size q and puckering z_rms.

    Matches exact planar delta_q on FK 5/6-rings (up to constant affine shift canceled by
    centering kappa_c = kappa - kappa_bar), while smoothly relaxing q>=6 rings to 0 as
    they pucker toward the ideal tetrahedral angle theta_tet!
    """
    # Exact signed cos deviation: positive for q<6 (tight angle), negative for q>=6 (wide angle)
    # Scaled so planar q=6 (cos_a=-0.5, strain=-1/6) maps to -DELTA_6_ABS = (q0-6)*theta_T.
    d_cos = eff_cos_strain(q, z_rms, r0)
    return d_cos * (DELTA_6_ABS / abs(COS_6_PLANAR - COS_TET))


def build_periodic_graph(H3: np.ndarray, X: np.ndarray, rcut: float = 3.35) -> nx.Graph:
    H3_inv = np.linalg.inv(H3)
    S = np.ascontiguousarray((X @ H3_inv.T) % 1.0)
    cell_rows = np.ascontiguousarray(H3.T)
    G = nx.Graph()
    G.add_nodes_from(range(len(X)))
    for i, j, _ in pl.pairs_iter(S, rcut, cell_rows):
        G.add_edge(int(i), int(j))
    return G


def exact_pinv_solve(L: sparse.csr_matrix, rhs: np.ndarray) -> np.ndarray:
    rhs_c = rhs - float(np.mean(rhs))
    if np.allclose(rhs_c, 0.0, atol=1e-14):
        return np.zeros_like(rhs_c)
    L_red = L[1:, 1:].tocsc()
    sol_red = spsolve(L_red, rhs_c[1:])
    sol = np.empty_like(rhs_c)
    sol[0] = 0.0
    sol[1:] = sol_red
    sol -= float(np.mean(sol))
    return sol


def screened_biharmonic(L: sparse.csr_matrix, rhs: np.ndarray, xi: float) -> float:
    rhs_c = rhs - float(np.mean(rhs))
    if np.allclose(rhs_c, 0.0, atol=1e-14):
        return 0.0
    N = L.shape[0]
    A = (L + (1.0 / (xi ** 2)) * sparse.eye(N, format="csc")).tocsc()
    u = spsolve(A, rhs_c)
    return float(np.dot(u, u) / N)


def ring_puckering_rmsd(cyc: list[int], X: np.ndarray, H3: np.ndarray, H3_inv: np.ndarray) -> float:
    q = len(cyc)
    pts = np.zeros((q, 3), dtype=float)
    pts[0] = X[cyc[0]]
    for k in range(1, q):
        dv = X[cyc[k]] - X[cyc[k - 1]]
        ds = H3_inv @ dv
        ds -= np.round(ds)
        pts[k] = pts[k - 1] + H3 @ ds
    pts -= pts.mean(axis=0, keepdims=True)
    sv = np.linalg.svd(pts, compute_uv=False)
    return float(sv[-1] / math.sqrt(q))


def replicate_cell(H3: np.ndarray, X: np.ndarray, reps: tuple[int, int, int]) -> tuple[np.ndarray, np.ndarray]:
    rx, ry, rz = reps
    if reps == (1, 1, 1):
        return H3.copy(), X.copy()
    X_list = []
    for ix in range(rx):
        for iy in range(ry):
            for iz in range(rz):
                shift = H3 @ np.array([ix, iy, iz], dtype=float)
                X_list.append(X + shift[None, :])
    H3_new = H3.copy()
    H3_new[:, 0] *= rx
    H3_new[:, 1] *= ry
    H3_new[:, 2] *= rz
    return H3_new, np.vstack(X_list)


def extract_graph_and_puckered_descriptors(
    H3: np.ndarray,
    X: np.ndarray,
    rcut: float = 3.35,
    min_rep_height: float = 13.0,
) -> dict:
    """Extract both planar M2026F descriptors and per-ring puckered curvature descriptors."""
    H3_inv = np.linalg.inv(H3)
    heights = 1.0 / np.linalg.norm(H3_inv, axis=1)
    reps = tuple(max(1, int(math.ceil(min_rep_height / h))) for h in heights)
    H3_r, X_r = replicate_cell(H3, X, reps)
    H3_inv_r = np.linalg.inv(H3_r)

    G = build_periodic_graph(H3_r, X_r, rcut=rcut)
    degs = [d for _, d in G.degree()]
    if min(degs) != 4 or max(degs) != 4:
        return {"ok_4coord": False, "min_deg": min(degs), "max_deg": max(degs)}

    N = G.number_of_nodes()
    adj = {u: list(G.neighbors(u)) for u in range(N)}

    kappa_planar = np.zeros(N, dtype=float)
    kappa_ring_puck = np.zeros(N, dtype=float)
    b_eff_per_ring_sum = 0.0
    b_planar_sum = 0.0
    z_all_sum = 0.0
    ring_counts_ang = {4: 0, 5: 0, 6: 0, 7: 0, 8: 0}
    puck_by_q: dict[int, list[float]] = {}
    n_angles = 0

    # Cache shortest-path ring puckering by canonical cycle tuple
    puck_cache: dict[tuple[int, ...], float] = {}

    def shortest_cycle_through_angle(center: int, u: int, v: int, max_len: int = 12) -> list[int] | None:
        # BFS from u to v avoiding center
        parent = {u: -1}
        dist = {u: 0}
        dq = deque([u])
        while dq:
            cur = dq.popleft()
            d_cur = dist[cur]
            if d_cur >= max_len - 2:
                continue
            for nxt in adj[cur]:
                if nxt == center:
                    continue
                if nxt == v:
                    # Reconstruct cycle [center, u, ..., cur, v]
                    path = [v, cur]
                    p = parent[cur]
                    while p != -1:
                        path.append(p)
                        p = parent[p]
                    path.append(center)
                    path.reverse()
                    return path
                if nxt not in dist:
                    dist[nxt] = d_cur + 1
                    parent[nxt] = cur
                    dq.append(nxt)
        return None

    for i in range(N):
        nbrs = adj[i]
        kp_i = 0.0
        kr_i = 0.0
        for a in range(4):
            for b in range(a + 1, 4):
                cyc = shortest_cycle_through_angle(i, nbrs[a], nbrs[b], max_len=12)
                if cyc is None:
                    q = 12
                    z_r = 0.65
                else:
                    q = len(cyc)
                    # Canonical cycle key (rotation & reversal invariant)
                    m_idx = int(np.argmin(cyc))
                    rot1 = cyc[m_idx:] + cyc[:m_idx]
                    rot2 = [rot1[0]] + rot1[1:][::-1]
                    key = tuple(rot1 if rot1 < rot2 else rot2)
                    if key not in puck_cache:
                        puck_cache[key] = ring_puckering_rmsd(cyc, X_r, H3_r, H3_inv_r)
                    z_r = puck_cache[key]

                kp_i += (Q0 - q) * THETA_T
                kr_i += eff_ring_delta(q, z_r, R0_MW)
                b_eff_per_ring_sum += eff_cos_strain(q, z_r, R0_MW) ** 2
                b_planar_sum += eff_cos_strain(q, 0.0, R0_MW) ** 2
                z_all_sum += z_r
                puck_by_q.setdefault(q, []).append(z_r)
                ring_counts_ang[min(q, 8)] = ring_counts_ang.get(min(q, 8), 0) + 1
                n_angles += 1

        kappa_planar[i] = kp_i / 6.0
        kappa_ring_puck[i] = kr_i / 6.0

    # Build sparse graph Laplacian L
    rows_l, cols_l, vals_l = [], [], []
    for u in range(N):
        rows_l.append(u)
        cols_l.append(u)
        vals_l.append(4.0)
        for v in adj[u]:
            rows_l.append(u)
            cols_l.append(v)
            vals_l.append(-1.0)
    L = sparse.csr_matrix((vals_l, (rows_l, cols_l)), shape=(N, N))

    u_plan = exact_pinv_solve(L, kappa_planar)
    s_bih_inf = float(np.dot(u_plan, u_plan) / N)
    s_bih_xi4 = screened_biharmonic(L, kappa_planar, xi=4.0)

    # True graph-level per-ring puckered biharmonic curvature!
    u_ring = exact_pinv_solve(L, kappa_ring_puck)
    s_bih_ring_inf = float(np.dot(u_ring, u_ring) / N)
    s_bih_ring_xi4 = screened_biharmonic(L, kappa_ring_puck, xi=4.0)

    # Also compute B_eff using per-q mean puckering (exact Phase 1A definition for comparison)
    b_eff_qmean = 0.0
    puck_qmean = {q: float(np.mean(vs)) for q, vs in puck_by_q.items()}
    for q, vs in puck_by_q.items():
        frac = len(vs) / n_angles
        b_eff_qmean += frac * (eff_cos_strain(q, puck_qmean[q], R0_MW) ** 2)

    return {
        "ok_4coord": True,
        "nw_rep": N,
        "b_eff_per_ring": b_eff_per_ring_sum / n_angles,
        "b_eff_qmean": b_eff_qmean,
        "b_planar": b_planar_sum / n_angles,
        "z_rms": z_all_sum / n_angles,
        "s_bih_inf": s_bih_inf,
        "s_bih_xi4": s_bih_xi4,
        "s_bih_ring_inf": s_bih_ring_inf,
        "s_bih_ring_xi4": s_bih_ring_xi4,
        "f_ang": {str(k): v / n_angles for k, v in sorted(ring_counts_ang.items())},
        "puck_by_q": {str(q): round(v, 5) for q, v in sorted(puck_qmean.items())},
    }


def find_ranked_www_chains(H3: np.ndarray, X: np.ndarray) -> list[tuple[int, int, int, int]]:
    """Find shortest-switch-distance WWW candidate chains (a, b, c, d), deduplicated by geometry."""
    G = build_periodic_graph(H3, X, rcut=3.35)
    H3_inv = np.linalg.inv(H3)

    def min_img(p1: np.ndarray, p2: np.ndarray) -> np.ndarray:
        ds = H3_inv @ (p2 - p1)
        ds -= np.round(ds)
        return H3 @ ds

    adj = {u: list(G.neighbors(u)) for u in G.nodes()}
    by_key: dict[tuple, tuple[float, tuple[int, int, int, int]]] = {}
    for b, c in sorted(G.edges()):
        nb_b = [u for u in adj[b] if u != c]
        nb_c = [v for v in adj[c] if v != b]
        for a in nb_b:
            for d in nb_c:
                if a == d or G.has_edge(a, c) or G.has_edge(b, d) or G.has_edge(a, d):
                    continue
                dac = float(np.linalg.norm(min_img(X[a], X[c])))
                dbd = float(np.linalg.norm(min_img(X[b], X[d])))
                dad = float(np.linalg.norm(min_img(X[a], X[d])))
                key = (tuple(sorted([round(dac, 2), round(dbd, 2)])), round(dad, 1))
                score = dac + dbd
                if key not in by_key or score < by_key[key][0]:
                    by_key[key] = (score, (a, b, c, d))
    return [v[1] for _, v in sorted(by_key.items(), key=lambda kv: kv[1][0])]


def apply_www_switch(
    H3: np.ndarray, X: np.ndarray, chain: tuple[int, int, int, int], alpha_blend: float = 0.65
) -> tuple[np.ndarray, np.ndarray] | None:
    """Exact M2026F WWW 4-atom bond-switch pre-placement (a-b-c-d -> a-c, b-d)."""
    a, b, c, d = chain
    G = build_periodic_graph(H3, X, rcut=3.35)
    H3_inv = np.linalg.inv(H3)

    def min_img(p1: np.ndarray, p2: np.ndarray) -> np.ndarray:
        ds = H3_inv @ (p2 - p1)
        ds -= np.round(ds)
        return H3 @ ds

    X_new = X.copy()
    pb = X[b]
    pa = pb + min_img(pb, X[a])
    pc = pb + min_img(pb, X[c])
    pd = pc + min_img(pc, X[d])
    mid = 0.5 * (pb + pc)
    dir_ac = pa - pd
    nrm = float(np.linalg.norm(dir_ac))
    if nrm < 1e-6:
        return None
    u = dir_ac / nrm
    pb_new = mid - 1.38 * u
    pc_new = mid + 1.38 * u
    nb_b_new = [u_n for u_n in G.neighbors(b) if u_n not in (a, c)] + [d]
    nb_c_new = [u_n for u_n in G.neighbors(c) if u_n not in (b, d)] + [a]
    cent_b = np.mean([pb + min_img(pb, X[u_n]) for u_n in nb_b_new], axis=0)
    cent_c = np.mean([pc + min_img(pc, X[u_n]) for u_n in nb_c_new], axis=0)
    pb_final = alpha_blend * pb_new + (1.0 - alpha_blend) * cent_b
    pc_final = alpha_blend * pc_new + (1.0 - alpha_blend) * cent_c
    X_new[b] = H3 @ ((H3_inv @ pb_final) % 1.0)
    X_new[c] = H3 @ ((H3_inv @ pc_final) % 1.0)
    return H3.copy(), X_new


def main() -> None:
    OUT_DATA.mkdir(parents=True, exist_ok=True)
    OUT_FIGS.mkdir(parents=True, exist_ok=True)

    p1a = json.loads(PHASE1A_JSON.read_text(encoding="utf-8"))
    k_bih_p0 = p1a["models"]["P0_GeomZc_AnalyticBend_BihInf_1p"]["w_full_kj"][0]
    k_bih_p0b = p1a["models"]["P0b_GeomZc_AnalyticBend_BihXi4_1p"]["w_full_kj"][0]
    print(f"Locked Phase 1A coefficients (ZERO refitting):")
    print(f"  P0  (S_bih_inf): E_Ih={E_IH_MW:.4f}, K_3b={K_3B_MW:.2f}, k_bih={k_bih_p0:.2f}, z_c={ZC_CHAIR:.4f} A")
    print(f"  P0b (S_bih_xi4): E_Ih={E_IH_MW:.4f}, K_3b={K_3B_MW:.2f}, k_bih={k_bih_p0b:.2f}, z_c={ZC_CHAIR:.4f} A")

    # =========================================================================
    # Experiment 1B-1 & 1B-3: Brand-New External Non-FK Validation Set (GenIce3)
    # =========================================================================
    # Carefully chosen diverse unseen non-FK frameworks across zeolites, clathrasils,
    # porous clathrates, PCOD silica frameworks, and ice polymorphs (NONE in Phase 1A!)
    # Strictly deduplicated brand-new unseen GenIce3 frameworks (excluding aliases of
    # M2026F structures: sH/DOH==HS3, MTN/ice16==CS2, MEP==CS1, sIII==TS1, sIV==HS1, CS4/sVII==SOD!)
    new_candidates = [
        # Brand-new non-FK Clathrates & Zeolites
        ("sV", "Clathrate_nonFK"),
        ("dtc", "Zeolite_nonFK"),
        ("IWV", "Zeolite_nonFK"),
        ("MAR", "Zeolite_nonFK"),
        ("LTA", "Zeolite_nonFK"),
        ("ACO", "Zeolite_nonFK"),
        ("FAU", "Zeolite_nonFK"),
        ("EMT", "Zeolite_nonFK"),
        ("RHO", "Zeolite_nonFK"),
        ("BSV", "Zeolite_nonFK"),
        # Brand-new PCOD porous frameworks
        ("PCOD8007225", "PCOD_nonFK"),
        ("PCOD8204698", "PCOD_nonFK"),
        ("PCOD8301974", "PCOD_nonFK"),
        ("PCOD8321499", "PCOD_nonFK"),
        ("PCOD8324623", "PCOD_nonFK"),
        # Brand-new dense/porous ice polymorphs (tests 2nd-neighbor intrusion boundary!)
        ("ice2", "Ice_dense"),
        ("ice12", "Ice_dense"),
        # Additional non-FK/clathrasil GenIce3 lattices
        ("aeroice", "Aeroice_nonFK"),
        ("xFAU", "Aeroice_nonFK"),
        ("xdtc", "Aeroice_nonFK"),
        ("c0te", "Porous_nonFK"),
        ("c1te", "Porous_nonFK"),
        ("c2te", "Porous_nonFK"),
    ]

    print(f"\n=== Experiment 1B-1 & 1B-3: External Validation on {len(new_candidates)} Brand-New GenIce3 Frameworks ===")
    print(
        f"{'Name':<12} {'Category':<16} {'N':>4} {'t_s':>5} {'E0_mW':>8} {'E_2b':>8} {'E_3b':>6} "
        f"{'P0_pred':>8} {'P0_err':>7} {'P0b_err':>7} {'Ring_err':>8} {'Raw_P0':>8}"
    )

    ext_intact = []
    ext_collapsed = []

    for name, cat in new_candidates:
        t0 = time.perf_counter()
        try:
            H_raw, X_raw = genice3_oxygen_cell(name, min_height_A=10.0)
        except Exception as exc:
            ext_collapsed.append({"name": name, "category": cat, "reason": f"genice3_err: {exc}"})
            continue

        # Skip gigantic cells (>600 atoms) to keep Phase 1B crisp and fast (<2 min)
        if len(X_raw) > 600:
            ext_collapsed.append({"name": name, "category": cat, "reason": f"skipped_large_cell(N={len(X_raw)})"})
            continue

        # Pre-relaxation descriptors (for 1B-3 screening gate!)
        # Scale raw cell to r_OO ~ 2.70 A before measuring unrelaxed graph/puckering
        S_raw = np.ascontiguousarray((X_raw @ np.linalg.inv(H_raw).T) % 1.0)
        nn_raw = [d for _, _, d in pl.pairs_iter(S_raw, 4.2, np.ascontiguousarray(H_raw.T))]
        if nn_raw:
            rmed = float(np.percentile(nn_raw, 10))
            if rmed > 2.85 or rmed < 2.45:
                sc = 2.70 / rmed
                H_raw_s, X_raw_s = H_raw * sc, X_raw * sc
            else:
                H_raw_s, X_raw_s = H_raw, X_raw
        else:
            H_raw_s, X_raw_s = H_raw, X_raw
        desc_raw = extract_graph_and_puckered_descriptors(H_raw_s, X_raw_s, rcut=3.35, min_rep_height=11.0)

        # Exact mW 0 K triclinic relaxation
        rel = relax_mw_structure(H_raw, X_raw, relax_cell="triclinic", maxiter=600)
        elapsed = time.perf_counter() - t0
        desc_rel = extract_graph_and_puckered_descriptors(rel["H3"], rel["X"], rcut=3.35, min_rep_height=11.0)

        if not desc_rel["ok_4coord"]:
            ext_collapsed.append({
                "name": name,
                "category": cat,
                "nat": rel["nat"],
                "mw_e0": rel["mw_e0_kj_mol"],
                "reason": f"not_4coord(min={desc_rel['min_deg']},max={desc_rel['max_deg']})",
            })
            continue

        # Evaluate ZERO-REFIT Phase 1A P0, P0b, and per-ring puckered graph curvature P0_ring!
        e_true = rel["mw_e0_kj_mol"]
        psi = 1.0 / (1.0 + (desc_rel["z_rms"] / ZC_CHAIR) ** 2)
        pred_p0 = E_IH_MW + K_3B_MW * desc_rel["b_eff_qmean"] + k_bih_p0 * psi * desc_rel["s_bih_inf"]
        pred_p0b = E_IH_MW + K_3B_MW * desc_rel["b_eff_qmean"] + k_bih_p0b * psi * desc_rel["s_bih_xi4"]
        # Per-ring puckered graph curvature (NO scalar softening needed when ring curvature itself relaxes!)
        pred_ring = E_IH_MW + K_3B_MW * desc_rel["b_eff_per_ring"] + k_bih_p0 * desc_rel["s_bih_ring_inf"]
        # M2026F baseline (planar 1p FK-fitted: E = -51.3438 + 65.157 * S_bih_inf)
        pred_m2026f = -51.343804 + 65.157 * desc_rel["s_bih_inf"]

        # Pre-relaxation raw proxy (for Phase 2 screening gate!)
        if desc_raw["ok_4coord"]:
            psi_r = 1.0 / (1.0 + (desc_raw["z_rms"] / ZC_CHAIR) ** 2)
            pred_raw_p0 = E_IH_MW + K_3B_MW * desc_raw["b_eff_qmean"] + k_bih_p0 * psi_r * desc_raw["s_bih_inf"]
        else:
            pred_raw_p0 = float("nan")

        # Also check mean coordination inside mW cutoff (4.3065 A) to detect 2nd-neighbor intrusion!
        G_mw = build_periodic_graph(rel["H3"], rel["X"], rcut=4.3065)
        mean_z_mw = float(np.mean([d for _, d in G_mw.degree()]))

        row = {
            "name": name,
            "category": cat,
            "nat": rel["nat"],
            "elapsed_s": round(elapsed, 2),
            "mw_e0": e_true,
            "mw_e2b": rel["mw_e2b_kj_mol"],
            "mw_e3b": rel["mw_e3b_kj_mol"],
            "mw_vw": rel["mw_vw_cm3_mol"],
            "mean_z_mw_cut": round(mean_z_mw, 3),
            "pred_m2026f": pred_m2026f,
            "pred_p0": pred_p0,
            "pred_p0b": pred_p0b,
            "pred_ring": pred_ring,
            "pred_raw_p0": pred_raw_p0 if math.isfinite(pred_raw_p0) else None,
            "desc_rel": desc_rel,
        }
        ext_intact.append(row)
        raw_str = f"{pred_raw_p0:8.3f}" if math.isfinite(pred_raw_p0) else "     N/A"
        print(
            f"{name:<12} {cat:<16} {rel['nat']:>4} {elapsed:>5.1f} {e_true:>8.3f} {rel['mw_e2b_kj_mol']:>8.3f} "
            f"{rel['mw_e3b_kj_mol']:>6.3f} {pred_p0:>8.3f} {pred_p0-e_true:>+7.3f} {pred_p0b-e_true:>+7.3f} "
            f"{pred_ring-e_true:>+8.3f} {raw_str}"
        )

    print(f"\nExternal GenIce3 Summary: {len(ext_intact)} intact 4-coord frameworks, {len(ext_collapsed)} collapsed/skipped.")
    if ext_collapsed:
        print("  Collapsed/skipped:", [(x["name"], x["reason"]) for x in ext_collapsed])

    y_ext = np.array([r["mw_e0"] for r in ext_intact])
    p_m2 = np.array([r["pred_m2026f"] for r in ext_intact])
    p_p0 = np.array([r["pred_p0"] for r in ext_intact])
    p_p0b = np.array([r["pred_p0b"] for r in ext_intact])
    p_ring = np.array([r["pred_ring"] for r in ext_intact])

    def metrics(y, p):
        err = p - y
        rmse = float(np.sqrt(np.mean(err ** 2)))
        mae = float(np.mean(np.abs(err)))
        r2 = float(1.0 - np.sum(err ** 2) / np.sum((y - y.mean()) ** 2))
        rho = float(spearmanr(y, p).statistic)
        return {"rmse_kj": rmse, "mae_kj": mae, "r2": r2, "spearman_rho": rho}

    m_m2 = metrics(y_ext, p_m2)
    m_p0 = metrics(y_ext, p_p0)
    m_p0b = metrics(y_ext, p_p0b)
    m_ring = metrics(y_ext, p_ring)

    # Pre-relaxation screening metrics (1B-3)
    raw_valid = [r for r in ext_intact if r["pred_raw_p0"] is not None]
    y_rv = np.array([r["mw_e0"] for r in raw_valid])
    p_rv = np.array([r["pred_raw_p0"] for r in raw_valid])
    m_raw = metrics(y_rv, p_rv) if len(raw_valid) >= 3 else {}

    # Top-5 recall for Phase 2 screening gate!
    top5_true = set(np.argsort(y_rv)[:5].tolist())
    top5_raw = set(np.argsort(p_rv)[:5].tolist())
    top5_rel = set(np.argsort(np.array([r["pred_p0"] for r in raw_valid]))[:5].tolist())

    print("\n=== ZERO-REFIT External Validation Metrics (Brand-New Unseen GenIce3 Non-FK Set) ===")
    print(f"  M2026F planar 1p : RMSE={m_m2['rmse_kj']:.3f} kJ | MAE={m_m2['mae_kj']:.3f} | R2={m_m2['r2']:+.3f} | rho={m_m2['spearman_rho']:.3f}")
    print(f"  Phase1A P0  (1p) : RMSE={m_p0['rmse_kj']:.3f} kJ | MAE={m_p0['mae_kj']:.3f} | R2={m_p0['r2']:+.3f} | rho={m_p0['spearman_rho']:.3f}")
    print(f"  Phase1A P0b (1p) : RMSE={m_p0b['rmse_kj']:.3f} kJ | MAE={m_p0b['mae_kj']:.3f} | R2={m_p0b['r2']:+.3f} | rho={m_p0b['spearman_rho']:.3f}")
    print(f"  Phase1B Per-Ring : RMSE={m_ring['rmse_kj']:.3f} kJ | MAE={m_ring['mae_kj']:.3f} | R2={m_ring['r2']:+.3f} | rho={m_ring['spearman_rho']:.3f}")
    print(f"  Pre-Relax Raw P0 : RMSE={m_raw['rmse_kj']:.3f} kJ | MAE={m_raw['mae_kj']:.3f} | R2={m_raw['r2']:+.3f} | rho={m_raw['spearman_rho']:.3f} (n={len(raw_valid)}, Top-5 overlap: raw={len(top5_true&top5_raw)}/5, rel={len(top5_true&top5_rel)}/5)")

    # Also report regime-separated metrics: clean 4-neighbor shell (mean_z_mw_cut == 4.0) vs 2nd-neighbor intrusion
    open_4shell = [r for r in ext_intact if r["mean_z_mw_cut"] <= 4.01]
    m_open_m2 = metrics(np.array([r["mw_e0"] for r in open_4shell]), np.array([r["pred_m2026f"] for r in open_4shell]))
    m_open_p0 = metrics(np.array([r["mw_e0"] for r in open_4shell]), np.array([r["pred_p0"] for r in open_4shell]))
    m_open_ring = metrics(np.array([r["mw_e0"] for r in open_4shell]), np.array([r["pred_ring"] for r in open_4shell]))
    print(f"\n=== Regime Split: Strictly Open 4-Neighbor Shell (N_mW(r<4.31A)=4.0, n={len(open_4shell)}) ===")
    print(f"  M2026F planar 1p : RMSE={m_open_m2['rmse_kj']:.3f} kJ | R2={m_open_m2['r2']:+.3f} | rho={m_open_m2['spearman_rho']:.3f}")
    print(f"  Phase1A P0  (1p) : RMSE={m_open_p0['rmse_kj']:.3f} kJ | R2={m_open_p0['r2']:+.3f} | rho={m_open_p0['spearman_rho']:.3f}")
    print(f"  Phase1B Per-Ring : RMSE={m_open_ring['rmse_kj']:.3f} kJ | R2={m_open_ring['r2']:+.3f} | rho={m_open_ring['spearman_rho']:.3f}")

    # =========================================================================
    # Experiment 1B-2: Direct WWW 4/7-Ring Defects with Per-Ring Puckered Graph Curvature!
    # =========================================================================
    print("\n=== Experiment 1B-2: Direct WWW 4/7-Ring Defects (CS2 2x2x2 N=1088 & CS1 2x2x2 N=368) ===")
    www_results = []
    for host_name, min_h in [("CS2", 18.0), ("CS1", 18.0)]:
        H_h, X_h = genice3_oxygen_cell(host_name, min_height_A=min_h)
        rel_h = relax_mw_structure(H_h, X_h, relax_cell="triclinic", maxiter=500)
        desc_h = extract_graph_and_puckered_descriptors(rel_h["H3"], rel_h["X"], rcut=3.35, min_rep_height=10.0)
        nw_h = rel_h["nat"]
        chains = find_ranked_www_chains(rel_h["H3"], rel_h["X"])

        found = 0
        for cid, chain in enumerate(chains[:8]):
            if found >= 3:
                break
            sw = apply_www_switch(rel_h["H3"], rel_h["X"], chain, alpha_blend=0.65)
            if sw is None:
                continue
            H_d0, X_d0 = sw
            rel_d = relax_mw_structure(H_d0, X_d0, relax_cell="fixed", maxiter=600)
            desc_d = extract_graph_and_puckered_descriptors(rel_d["H3"], rel_d["X"], rcut=3.35, min_rep_height=10.0)
            if not desc_d["ok_4coord"]:
                continue
            e_def = nw_h * (rel_d["mw_e0_kj_mol"] - rel_h["mw_e0_kj_mol"])
            if e_def < 15.0:
                continue
            if desc_d["f_ang"].get("4", 0.0) <= 0.0 or desc_d["f_ang"].get("7", 0.0) <= 0.0:
                continue

            pred_m2_def = 65.157 * nw_h * (desc_d["s_bih_inf"] - desc_h["s_bih_inf"])
            z7 = desc_d["puck_by_q"].get("7", 0.55)
            psi7 = 1.0 / (1.0 + (z7 / ZC_CHAIR) ** 2)
            pred_p0_scalar = (
                K_3B_MW * nw_h * (desc_d["b_eff_per_ring"] - desc_h["b_eff_per_ring"])
                + k_bih_p0 * psi7 * nw_h * (desc_d["s_bih_inf"] - desc_h["s_bih_inf"])
            )
            e_bend_def = K_3B_MW * nw_h * (desc_d["b_eff_per_ring"] - desc_h["b_eff_per_ring"])
            e_bih_ring_def = k_bih_p0 * nw_h * (desc_d["s_bih_ring_inf"] - desc_h["s_bih_ring_inf"])
            pred_ring_def = e_bend_def + e_bih_ring_def

            found += 1
            rec = {
                "host": host_name,
                "chain_rank": cid,
                "nw": nw_h,
                "e_def_true_kj": e_def,
                "e_2b_def_kj": nw_h * (rel_d["mw_e2b_kj_mol"] - rel_h["mw_e2b_kj_mol"]),
                "e_3b_def_kj": nw_h * (rel_d["mw_e3b_kj_mol"] - rel_h["mw_e3b_kj_mol"]),
                "pred_m2_planar_kj": pred_m2_def,
                "pred_p0_scalar_kj": pred_p0_scalar,
                "pred_ring_total_kj": pred_ring_def,
                "pred_ring_bend_kj": e_bend_def,
                "pred_ring_bih_kj": e_bih_ring_def,
                "puck_4_A": desc_d["puck_by_q"].get("4", 0.0),
                "puck_7_A": z7,
            }
            www_results.append(rec)
            print(
                f"  {host_name} (N={nw_h}, cid={cid}): True={e_def:5.1f} (2b={rec['e_2b_def_kj']:+5.1f}, 3b={rec['e_3b_def_kj']:5.1f}) | "
                f"M2_planar={pred_m2_def:5.1f} ({pred_m2_def/e_def:.2f}x) | "
                f"P0_scalar={pred_p0_scalar:5.1f} ({pred_p0_scalar/e_def:.2f}x) | "
                f"PerRing={pred_ring_def:5.1f} [bend={e_bend_def:4.1f}+bih={e_bih_ring_def:4.1f}] ({pred_ring_def/e_def:.2f}x)"
            )

    # =========================================================================
    # Diagnostic Figure (2-Panel Phase 1B Figure)
    # =========================================================================
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8), dpi=220)

    # Panel (a): Zero-refit external validation on brand-new GenIce3 non-FK frameworks
    ax = axes[0]
    ax.scatter(y_ext, p_m2, s=36, marker="x", color="#d62728", alpha=0.8, label=f"M2026F planar (RMSE={m_m2['rmse_kj']:.2f} kJ)")
    ax.scatter(y_ext, p_p0, s=44, marker="o", color="#1f77b4", alpha=0.85, edgecolor="black", lw=0.4, label=f"Phase1A P0 zero-refit (RMSE={m_p0['rmse_kj']:.2f} kJ)")
    ax.scatter(y_ext, p_ring, s=44, marker="D", color="#2ca02c", alpha=0.85, edgecolor="black", lw=0.4, label=f"Phase1B Per-Ring (RMSE={m_ring['rmse_kj']:.2f} kJ)")
    lo = min(y_ext.min(), p_p0.min(), p_ring.min()) - 0.5
    hi = max(y_ext.max(), p_p0.max(), p_ring.max()) + 0.5
    ax.plot([lo, hi], [lo, hi], "k--", lw=1.0, alpha=0.6)
    for r in ext_intact:
        if r["name"] in ("sH", "LTA", "FAU", "RHO", "ice2", "ice16", "DOH", "ACO", "MTN"):
            ax.annotate(r["name"], (r["mw_e0"], r["pred_ring"]), xytext=(4, -3), textcoords="offset points", fontsize=7.5)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel(r"True mW $E^0$ (kJ/mol)")
    ax.set_ylabel(r"Zero-Refit Predicted $E^0$ (kJ/mol)")
    ax.set_title(f"(a) Zero-Refit External Validation ({len(ext_intact)} New GenIce3 Non-FK)")
    ax.legend(fontsize=7.5, loc="upper left")
    ax.grid(alpha=0.25)

    # Panel (b): Pre-relaxation screening vs True energy (Phase 2 gate)
    ax = axes[1]
    ax.scatter(y_rv, p_rv, s=48, marker="s", color="#ff7f0e", edgecolor="black", lw=0.5, label=f"Unrelaxed Raw P0 ($\\rho={m_raw.get('spearman_rho', 0):.3f}$)")
    ax.scatter(y_ext, p_ring, s=34, marker="D", color="#2ca02c", alpha=0.75, label=f"Relaxed Per-Ring ($\\rho={m_ring['spearman_rho']:.3f}$)")
    ax.plot([lo, hi], [lo, hi], "k--", lw=1.0, alpha=0.6)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel(r"True Relaxed mW $E^0$ (kJ/mol)")
    ax.set_ylabel(r"Predicted $E^0$ (kJ/mol)")
    ax.set_title("(b) Phase 2 Screening Gate: Raw Unrelaxed vs Relaxed")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(alpha=0.25)

    plt.tight_layout()
    fig_path = OUT_FIGS / "fig2_phase1b_external_and_www.png"
    fig.savefig(fig_path, bbox_inches="tight")
    plt.close(fig)

    out = {
        "phase1a_locked_params": {
            "e_ih_mw": E_IH_MW,
            "k_3b_mw": K_3B_MW,
            "zc_chair_A": ZC_CHAIR,
            "k_bih_p0": k_bih_p0,
            "k_bih_p0b": k_bih_p0b,
        },
        "external_genice3_count": len(ext_intact),
        "external_collapsed": ext_collapsed,
        "external_metrics": {
            "M2026F_planar_1p": m_m2,
            "Phase1A_P0_zero_refit": m_p0,
            "Phase1A_P0b_zero_refit": m_p0b,
            "Phase1B_PerRing_zero_refit": m_ring,
            "PreRelax_Raw_P0": m_raw,
            "top5_overlap_raw": len(top5_true & top5_raw),
            "top5_overlap_relaxed": len(top5_true & top5_rel),
        },
        "external_rows": ext_intact,
        "www_direct_per_ring": www_results,
    }
    out_path = OUT_DATA / "phase1b_expanded_nonfk.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Phase 1B JSON   -> {out_path}")
    print(f"Saved Phase 1B figure -> {fig_path}")


if __name__ == "__main__":
    main()
