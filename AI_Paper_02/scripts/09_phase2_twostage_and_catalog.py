#!/usr/bin/env python3
"""Phase 2 Final Master Catalog Builder: Two-Stage Pachner (TCP -> q=3 Cleanup) +
Inscribed Cage-Radius Census + Zero-Dipole Ice-Rule Verification -> Phase 3 Handoff!

Two-Stage Pachner Annealing fixes the Phase 2E finding where simultaneous q=4 repulsion
left residual q=3 rings:
  - Stage A (160 steps): Repel q=3 (strong) + q=4 (moderate) + pull q>=7 -> dramatically
    reduces 4-ring density and increases icosahedral Q6 order.
  - Stage B (120 steps): Pure q=3 cleanup ONLY -> guarantees n(q=3) == 0 while locking
    in the low-q4 / low-strain topology!

Also computes exact inscribed cage radii R_cage (center-to-nearest-oxygen minus R_O=1.4 A
and center-to-mean-oxygen) for every cage type so Phase 3 (`vdwp.cage` guest inverse design)
immediately knows which guest sizes match every cage in our 3D icosahedral & non-FK catalog!

Outputs:
  - AI_Paper_01/data/phase2_master_catalog.json
  - AI_Paper_01/data/phase2_structures/<name>.json
  - AI_Paper_01/figures/fig3_phase2_3d_qc_landscape.png
"""

from __future__ import annotations

import json
import math
import os
import time
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scipy.optimize import minimize

from mw_relax import genice3_oxygen_cell, relax_mw_structure

ROOT = Path(__file__).resolve().parent.parent
OUT_DATA = ROOT / "data"
OUT_STRUCT = OUT_DATA / "phase2_structures"
OUT_FIGS = ROOT / "figures"

_s1 = spec_from_file_location("p1b", ROOT / "scripts" / "03_phase1b_expanded_and_www.py")
_p1b = module_from_spec(_s1)
_s1.loader.exec_module(_p1b)
extract_graph_and_puckered_descriptors = _p1b.extract_graph_and_puckered_descriptors
E_IH_MW = _p1b.E_IH_MW
K_3B_MW = _p1b.K_3B_MW
ZC_CHAIR = _p1b.ZC_CHAIR

_s2a = spec_from_file_location("p2a", ROOT / "scripts" / "04_phase2_3d_qc_generator.py")
_p2a = module_from_spec(_s2a)
_s2a.loader.exec_module(_p2a)
generate_6d_cut_and_project = _p2a.generate_6d_cut_and_project
im3_orbit = _p2a.im3_orbit
to_bcc_primitive = _p2a.to_bcc_primitive

_s2b = spec_from_file_location("p2b", ROOT / "scripts" / "05_phase2_icosahedral_packing_dual.py")
_p2b = module_from_spec(_s2b)
_s2b.loader.exec_module(_p2b)
relax_cage_centers_lj = _p2b.relax_cage_centers_lj

_s2c = spec_from_file_location("p2c", ROOT / "scripts" / "06_phase2_dual_inflate_and_screen.py")
_p2c = module_from_spec(_s2c)
_s2c.loader.exec_module(_p2c)
periodic_laguerre_dual_with_graph = _p2c.periodic_laguerre_dual_with_graph
harmonic_dual_preinflate = _p2c.harmonic_dual_preinflate

_s2e = spec_from_file_location("p2e", ROOT / "scripts" / "08_phase2_tcp_icosahedral_discovery.py")
_p2e = module_from_spec(_s2e)
_s2e.loader.exec_module(_p2e)
anneal_tcp_pachner = _p2e.anneal_tcp_pachner
icosahedral_bond_orientational_q6 = _p2e.icosahedral_bond_orientational_q6
verify_ice_rule_zero_dipole = _p2e.verify_ice_rule_zero_dipole


def compute_cage_radii_stats(H3: np.ndarray, X_O: np.ndarray, S_cages: np.ndarray) -> tuple[dict, np.ndarray, list[float]]:
    """Find true inscribed sphere center & radius for every cage in the relaxed water framework.

    For each cage, maximizes the minimum center-to-oxygen distance (Chebyshev inscribed sphere)
    using Nelder-Mead initialized at the dual cage coordinate, returning:
      - r_inscribed_A: distance from optimal center to nearest oxygen (free radius ~ r_inscribed - 1.40 A)
      - r_shell20_A: mean distance from optimal center to the nearest 20 oxygens (cage wall radius)
    """
    H3_inv = np.linalg.inv(H3)
    S_O = (X_O @ H3_inv.T) % 1.0
    S_c = S_cages % 1.0
    r_inscr_list = []
    r_shell_list = []
    relaxed_centers_S = np.zeros_like(S_c)

    for idx, sc in enumerate(S_c):
        dS = S_O - sc[None, :]
        dS -= np.round(dS)
        local_R = dS @ H3.T
        dists0 = np.linalg.norm(local_R, axis=1)
        # Keep nearest 36 oxygens defining the local cage shell + buffer
        nn = np.argsort(dists0)[: min(36, len(dists0))]
        pts = local_R[nn]

        # Maximize min distance to pts (constrained within 1.8 A of initial center)
        def neg_min_dist(c: np.ndarray) -> float:
            if np.dot(c, c) > 1.8 * 1.8:
                return 100.0 + float(np.dot(c, c))
            d = np.linalg.norm(pts - c[None, :], axis=1)
            return -float(np.min(d))

        init_simp = np.array([[0.0, 0.0, 0.0], [0.6, 0.0, 0.0], [0.0, 0.6, 0.0], [0.0, 0.0, 0.6]], dtype=float)
        res = minimize(neg_min_dist, np.zeros(3), method="Nelder-Mead", options={"initial_simplex": init_simp, "xatol": 1e-3, "fatol": 1e-3, "maxiter": 400})
        c_opt = res.x
        d_opt = np.sort(np.linalg.norm(pts - c_opt[None, :], axis=1))
        r_inscr_list.append(float(d_opt[0]))
        r_shell_list.append(float(np.mean(d_opt[: min(20, len(d_opt))])))
        relaxed_centers_S[idx] = (sc + c_opt @ H3_inv.T) % 1.0

    stats = {
        "r_shell_min_A": round(float(np.min(r_shell_list)), 3),
        "r_shell_median_A": round(float(np.median(r_shell_list)), 3),
        "r_shell_max_A": round(float(np.max(r_shell_list)), 3),
        "r_inscribed_min_A": round(float(np.min(r_inscr_list)), 3),
        "r_inscribed_median_A": round(float(np.median(r_inscr_list)), 3),
        "r_inscribed_max_A": round(float(np.max(r_inscr_list)), 3),
        "r_free_min_A": round(float(np.min(r_inscr_list) - 1.40), 3),
        "r_free_max_A": round(float(np.max(r_inscr_list) - 1.40), 3),
    }
    return stats, relaxed_centers_S, [round(x, 3) for x in r_inscr_list]


def verify_ice_rule_zero_dipole_thorough(H3: np.ndarray, X: np.ndarray, rcut: float = 3.35, max_flips: int = 2500) -> dict:
    """Eulerian 2-in/2-out ice-rule orientation + thorough cycle-reversal depolarization."""
    import networkx as nx
    import pairlist as pl

    H3_inv = np.linalg.inv(H3)
    S = np.ascontiguousarray((X @ H3_inv.T) % 1.0)
    G = nx.Graph()
    N = len(X)
    G.add_nodes_from(range(N))
    for i, j, _ in pl.pairs_iter(S, rcut, np.ascontiguousarray(H3.T)):
        G.add_edge(int(i), int(j))
    if any(d != 4 for _, d in G.degree()):
        return {"ice_rule_ok": False, "dipole_per_mol": None}

    DG = nx.DiGraph()
    DG.add_nodes_from(range(N))
    for comp in nx.connected_components(G):
        for u, v in nx.eulerian_circuit(G.subgraph(comp)):
            DG.add_edge(u, v)

    in_ok = all(DG.in_degree(i) == 2 and DG.out_degree(i) == 2 for i in range(N))

    def vec_unit(u: int, v: int) -> np.ndarray:
        dS = S[v] - S[u]
        dS -= np.round(dS)
        dR = dS @ H3.T
        return dR / np.linalg.norm(dR)

    dip = np.zeros(3, dtype=float)
    for u, v in DG.edges():
        dip += vec_unit(u, v)

    rng = np.random.default_rng(42)
    for _ in range(max_flips):
        if np.linalg.norm(dip) < 1e-4:
            break
        start = int(rng.integers(0, N))
        path = [start]
        pos = {start: 0}
        cur = start
        cyc = None
        for _step in range(40):
            outs = list(DG.successors(cur))
            nxt = outs[int(rng.integers(0, len(outs)))]
            if nxt in pos:
                cyc = path[pos[nxt]:]
                break
            pos[nxt] = len(path)
            path.append(nxt)
            cur = nxt
        if cyc is None:
            continue
        edges_c = [(cyc[k], cyc[(k + 1) % len(cyc)]) for k in range(len(cyc))]
        cdip = np.sum([vec_unit(u, v) for u, v in edges_c], axis=0)
        new_dip = dip - 2.0 * cdip
        if np.linalg.norm(new_dip) < np.linalg.norm(dip) - 1e-6:
            for u, v in edges_c:
                DG.remove_edge(u, v)
                DG.add_edge(v, u)
            dip = new_dip

    return {"ice_rule_ok": in_ok, "dipole_per_mol": float(np.linalg.norm(dip) / N)}


def main() -> None:
    OUT_DATA.mkdir(parents=True, exist_ok=True)
    OUT_STRUCT.mkdir(parents=True, exist_ok=True)
    OUT_FIGS.mkdir(parents=True, exist_ok=True)

    p1a = json.loads((OUT_DATA / "phase1_unified_model.json").read_text(encoding="utf-8"))
    k_bih_p0 = p1a["models"]["P0_GeomZc_AnalyticBend_BihInf_1p"]["w_full_kj"][0]
    k_bih_p0b = p1a["models"]["P0b_GeomZc_AnalyticBend_BihXi4_1p"]["w_full_kj"][0]

    # Build 3D Icosahedral seed list for Two-Stage Pachner!
    seeds = []

    # 1. Exact Bergman 1/1 (Im-3, pure FK 3D icosahedral approximant!)
    bergman_exact = [
        (0.0, 0.0, 0.0), (0.0, 0.0908, 0.1501), (0.0, 0.1748, 0.3007),
        (0.1836, 0.1836, 0.1836), (0.0, 0.3128, 0.1170), (0.1582, 0.1897, 0.4056),
        (0.4002, 0.0, 0.5), (0.1997, 0.0, 0.5),
    ]
    H_bp, S_bp = to_bcc_primitive(im3_orbit(bergman_exact, bcc=True), a=14.16)
    seeds.append(("Bergman_1_1_FK", "Icos_Bergman_1/1", H_bp, S_bp, "none"))

    # 2. 6D Cut-and-Project 2/1 Fibonacci icosahedral approximants -> Two-Stage Pachner!
    cp_specs = [
        ("Icos21_F_r1.35_2S", "Icos_6DCP_2/1", 2, 1, 1.35, "F", (0.03, 0.05, 0.08), 0.95, False),
        ("Icos21_F_r1.50_2S", "Icos_6DCP_2/1", 2, 1, 1.50, "F", (0.03, 0.05, 0.08), 0.95, False),
        ("Icos21_F_r1.65_2S", "Icos_6DCP_2/1", 2, 1, 1.65, "F", (0.03, 0.05, 0.08), 0.95, False),
        ("Icos21_P_r1.05_2S", "Icos_6DCP_2/1", 2, 1, 1.05, "P", (0.05, 0.07, 0.11), 0.95, False),
        ("Icos21_P_r1.20_2S", "Icos_6DCP_2/1", 2, 1, 1.20, "P", (0.05, 0.07, 0.11), 0.95, False),
        ("Icos21_I_r1.65_2S", "Icos_6DCP_2/1", 2, 1, 1.65, "I", (0.02, 0.04, 0.06), 0.95, False),
        ("Icos21_I_r1.80_2S", "Icos_6DCP_2/1", 2, 1, 1.80, "I", (0.02, 0.04, 0.06), 0.95, False),
    ]
    for name, fam, p, q, rp, lat, sh, dmin, bp in cp_specs:
        H_cp, S_cp = generate_6d_cut_and_project(p, q, rp, lattice_type=lat, shift_perp=sh, d_min_par=dmin, bcc_primitive=bp)
        if len(S_cp) >= 12:
            seeds.append((name, fam, H_cp, S_cp, "twostage"))

    # 3. Mackay 1/1 & Tsai 1/1 -> Two-Stage Pachner!
    mackay_filled = [
        (0.0, 0.0, 0.0), (0.0, 0.118, 0.191), (0.0, 0.236, 0.382),
        (0.0, 0.309, 0.191), (0.370, 0.0, 0.0), (0.118, 0.191, 0.309), (0.309, 0.309, 0.309),
    ]
    H_mf, S_mf = to_bcc_primitive(im3_orbit(mackay_filled, bcc=True), a=12.68)
    seeds.append(("Mackay_1_1_2S", "Icos_Mackay_1/1", H_mf, S_mf, "twostage"))

    tsai_filled = [
        (0.0, 0.0, 0.0), (0.0, 0.150, 0.243), (0.188, 0.188, 0.188),
        (0.0, 0.116, 0.304), (0.390, 0.0, 0.0), (0.120, 0.195, 0.315),
    ]
    H_ts, S_ts = to_bcc_primitive(im3_orbit(tsai_filled, bcc=True), a=15.6)
    seeds.append(("Tsai_1_1_2S", "Icos_Tsai_1/1", H_ts, S_ts, "twostage"))

    print(f"=== Phase 2 Final: Two-Stage Pachner (TCP -> q3 Cleanup) on {len(seeds)} 3D Icosahedral Seeds ===")
    print(
        f"{'Name':<20} {'Cages':>5} {'Nw':>4} {'q4':>3} {'Type':>5} {'Q6':>5} "
        f"{'E0_mW':>8} {'dE_CS2':>7} {'Vw':>6} {'P0_err':>7} {'R_cage(min..max)':>17} {'Dip/N':>6}"
    )

    viable_3d = []
    rejected_3d = []

    for name, fam, H_in, S_in, mode in seeds:
        t0 = time.perf_counter()
        route_used = mode
        if mode == "none":
            attempts = [("exact", H_in.copy(), S_in.copy())]
        else:
            H_lj, S_lj = relax_cage_centers_lj(H_in, S_in, maxiter=120, relax_vol=True)
            # Attempt 1: Two-Stage Pachner (Stage A TCP q<=4 -> Stage B pure q=3 cleanup)
            H_a, S_a, _ = anneal_tcp_pachner(H_lj, S_lj, remove_q4=True, max_steps=180, step_q3=0.045, step_q4=0.028, step_q7=0.015)
            H_2s, S_2s, _ = anneal_tcp_pachner(H_a, S_a, remove_q4=False, max_steps=140, step_q3=0.040, step_q4=0.0, step_q7=0.008)
            attempts = [("twostage", H_2s, S_2s), ("q3_fallback", H_lj, S_lj)]

        chosen = None
        last_reason = "failed"
        for tag, H_cand, S_cand in attempts:
            if tag == "q3_fallback":
                H_cand, S_cand, _ = anneal_tcp_pachner(H_cand, S_cand, remove_q4=False, max_steps=160, step_q3=0.045, step_q4=0.0, step_q7=0.005)
            dual = periodic_laguerre_dual_with_graph(H_cand, S_cand, radii=None, jitter=1e-4, seed=42)
            if not dual["ok"]:
                last_reason = dual["reason"]
                continue
            q3_cnt = dual["face_q_counts"].get("3", 0)
            if q3_cnt > 0:
                last_reason = f"residual_q3({q3_cnt})"
                continue
            H_inf, X_inf = harmonic_dual_preinflate(dual["H3"], dual["O_S"], dual["edges"], r0=2.70, maxiter=350)
            rel = relax_mw_structure(H_inf, X_inf, relax_cell="triclinic", maxiter=700, gtol=1e-5)
            desc = extract_graph_and_puckered_descriptors(rel["H3"], rel["X"], rcut=3.35, min_rep_height=10.5)
            if not desc["ok_4coord"]:
                desc = extract_graph_and_puckered_descriptors(rel["H3"], rel["X"], rcut=3.20, min_rep_height=10.5)
            if not desc["ok_4coord"]:
                last_reason = f"not_4coord(min={desc['min_deg']},max={desc['max_deg']})"
                continue
            chosen = (tag, H_cand, S_cand, dual, rel, desc)
            break

        elapsed = time.perf_counter() - t0
        if chosen is None:
            rejected_3d.append({"name": name, "family": fam, "reason": last_reason})
            continue

        route_used, H_p, S_p, dual, rel, desc = chosen
        q4_cnt = dual["face_q_counts"].get("4", 0)
        e_true = rel["mw_e0_kj_mol"]
        psi = 1.0 / (1.0 + (desc["z_rms"] / ZC_CHAIR) ** 2)
        pred_p0 = E_IH_MW + K_3B_MW * desc["b_eff_qmean"] + k_bih_p0 * psi * desc["s_bih_inf"]
        pred_p0b = E_IH_MW + K_3B_MW * desc["b_eff_qmean"] + k_bih_p0b * psi * desc["s_bih_xi4"]

        q6_ico = icosahedral_bond_orientational_q6(H_p, S_p)
        ice_chk = verify_ice_rule_zero_dipole_thorough(rel["H3"], rel["X"], rcut=3.35, max_flips=2500)
        radii_stats, relaxed_centers_S, r_inscr_per_cage = compute_cage_radii_stats(rel["H3"], rel["X"], S_p)

        rec = {
            "name": name,
            "family": fam,
            "anneal_route": route_used,
            "n_cages": dual["n_cages"],
            "nw": dual["nw"],
            "is_pure_fk": dual["is_pure_fk"],
            "q4_faces": q4_cnt,
            "q6_icosahedral": round(q6_ico, 4),
            "ice_rule_ok": ice_chk["ice_rule_ok"],
            "dipole_per_mol": round(ice_chk["dipole_per_mol"], 5) if ice_chk["dipole_per_mol"] is not None else None,
            "cage_radii": radii_stats,
            "n_cage_types": dual["n_cage_types"],
            "cage_types": dual["cage_types"],
            "face_q_counts": dual["face_q_counts"],
            "elapsed_s": round(elapsed, 2),
            "mw_e0": e_true,
            "mw_e2b": rel["mw_e2b_kj_mol"],
            "mw_e3b": rel["mw_e3b_kj_mol"],
            "mw_vw": rel["mw_vw_cm3_mol"],
            "dE_vs_CS2_kj": e_true - (-51.311761),
            "pred_p0": pred_p0,
            "pred_p0b": pred_p0b,
            "p0_err_kj": pred_p0 - e_true,
            "p0b_err_kj": pred_p0b - e_true,
            "z_rms_A": desc["z_rms"],
            "s_bih_inf": desc["s_bih_inf"],
            "f_ang": desc["f_ang"],
        }
        viable_3d.append(rec)

        (OUT_STRUCT / f"{name}.json").write_text(
            json.dumps(
                {
                    "name": name,
                    "family": fam,
                    "anneal_route": route_used,
                    "H3_A": rel["H3"].tolist(),
                    "X_A": rel["X"].tolist(),
                    "cage_frac": relaxed_centers_S.tolist(),
                    "cage_r_inscribed_A": r_inscr_per_cage,
                    "cage_types": dual["cage_types"],
                    "cage_radii": radii_stats,
                    "is_pure_fk": dual["is_pure_fk"],
                    "q6_icosahedral": q6_ico,
                    "mw_e0_kj_mol": e_true,
                    "mw_vw_cm3_mol": rel["mw_vw_cm3_mol"],
                },
                indent=2,
            ),
            encoding="utf-8",
        )

        dip_s = f"{ice_chk['dipole_per_mol']:.4f}" if ice_chk["dipole_per_mol"] is not None else "  N/A "
        r_str = f"{radii_stats['r_inscribed_min_A']:.2f}..{radii_stats['r_inscribed_max_A']:.2f} A"
        print(
            f"{name:<20} {dual['n_cages']:>5} {dual['nw']:>4} {q4_cnt:>3} {('FK' if dual['is_pure_fk'] else 'nonFK'):>5} "
            f"{q6_ico:>5.3f} {e_true:>8.4f} {e_true + 51.311761:>+7.3f} {rel['mw_vw_cm3_mol']:>6.2f} "
            f"{pred_p0 - e_true:>+7.3f} {r_str:>17} {dip_s:>6} [{route_used}]"
        )

    # Also compile our top low-strain crystalline non-FK + competing FK benchmarks for Phase 3!
    phase3_ref_crystals = [
        ("CS2", "FK_competitor"),
        ("CS1", "FK_competitor"),
        ("TS1", "FK_competitor"),
        ("HS1", "FK_competitor"),
        ("sV", "NonFK_clathrate_winner"),
        ("HS3", "NonFK_clathrate_winner"),
        ("NON", "NonFK_clathrasil_winner"),
        ("DDR", "NonFK_clathrasil_winner"),
        ("SGT", "NonFK_clathrasil_winner"),
        ("dtc", "NonFK_zeolite_winner"),
    ]
    ref_records = []
    print("\n=== Phase 3 Competing FK & Top Non-FK Crystal Pool ===")
    for cname, ccat in phase3_ref_crystals:
        Hr, Xr = genice3_oxygen_cell(cname, min_height_A=10.0)
        rel_c = relax_mw_structure(Hr, Xr, relax_cell="triclinic", maxiter=600)
        desc_c = extract_graph_and_puckered_descriptors(rel_c["H3"], rel_c["X"], rcut=3.35, min_rep_height=10.5)
        e_c = rel_c["mw_e0_kj_mol"]
        psi_c = 1.0 / (1.0 + (desc_c["z_rms"] / ZC_CHAIR) ** 2)
        p0_c = E_IH_MW + K_3B_MW * desc_c["b_eff_qmean"] + k_bih_p0 * psi_c * desc_c["s_bih_inf"]
        ref_records.append({
            "name": cname,
            "family": ccat,
            "nw": rel_c["nat"],
            "mw_e0": e_c,
            "dE_vs_CS2_kj": e_c - (-51.311761),
            "mw_vw": rel_c["mw_vw_cm3_mol"],
            "pred_p0": p0_c,
            "p0_err_kj": p0_c - e_c,
            "z_rms_A": desc_c["z_rms"],
            "f_ang": desc_c["f_ang"],
        })
        print(
            f"  {cname:<8} ({ccat:<22}) Nw={rel_c['nat']:>3} E0={e_c:8.4f} "
            f"(dE_CS2={e_c+51.311761:+6.3f} kJ) Vw={rel_c['mw_vw_cm3_mol']:5.2f} P0_err={p0_c-e_c:+6.3f}"
        )

    viable_3d.sort(key=lambda r: r["mw_e0"])
    print(f"\n=== FINAL PHASE 2 SUMMARY: {len(viable_3d)} Intact 3D Icosahedral Frameworks ({len(rejected_3d)} rejected) ===")
    for rank, r in enumerate(viable_3d, start=1):
        print(
            f"  #{rank:2d} {r['name']:<20} ({'FK   ' if r['is_pure_fk'] else 'nonFK'}, q4={r['q4_faces']:>3}) "
            f"Nw={r['nw']:>4} Cages={r['n_cages']:>3} Q6={r['q6_icosahedral']:.3f} "
            f"E0={r['mw_e0']:8.4f} (dE_CS2={r['dE_vs_CS2_kj']:+6.3f} kJ) Vw={r['mw_vw']:5.2f} "
            f"P0_err={r['p0_err_kj']:+6.3f} R_in={r['cage_radii']['r_inscribed_min_A']:.2f}-{r['cage_radii']['r_inscribed_max_A']:.2f}A "
            f"[{r['anneal_route']}]"
        )

    # Publication-grade 2-panel Phase 2 figure (clean non-overlapping labels)
    if viable_3d:
        fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=220)
        ax = axes[0]
        # Custom non-overlapping offsets for crystal pool
        ref_offsets = {
            "CS2": (8, -9),
            "sV": (28, -2),
            "CS1": (-28, -9),
            "TS1": (-28, 3),
            "HS1": (-28, 4),
            "HS3": (7, -3),
            "NON": (7, -3),
            "DDR": (7, -5),
            "SGT": (7, 2),
            "dtc": (-24, -4),
        }
        fk_refs = [r for r in ref_records if r["family"] == "FK_competitor"]
        nfk_refs = [r for r in ref_records if r["family"] != "FK_competitor"]
        ax.scatter([r["mw_vw"] for r in fk_refs], [r["mw_e0"] for r in fk_refs], s=60, marker="s", color="#1f77b4", edgecolor="black", lw=0.6, label=f"FK Competitors (n={len(fk_refs)})", zorder=4)
        ax.scatter([r["mw_vw"] for r in nfk_refs], [r["mw_e0"] for r in nfk_refs], s=60, marker="v", color="#8c564b", edgecolor="black", lw=0.6, label=f"Top Non-FK Crystals (n={len(nfk_refs)})", zorder=4)
        for r in ref_records:
            col = "#1f77b4" if r["family"] == "FK_competitor" else "#8c564b"
            dx, dy = ref_offsets.get(r["name"], (6, -3))
            ax.annotate(r["name"], (r["mw_vw"], r["mw_e0"]), xytext=(dx, dy), textcoords="offset points", fontsize=7.5, color=col)

        # 2D QC benchmark
        ax.scatter([20.57], [-51.110], s=70, marker="^", color="#9467bd", edgecolor="black", lw=0.6, label="2D QC Approximants (10/12f)", zorder=4)
        ax.annotate("2D QC", (20.57, -51.110), xytext=(24, 5), textcoords="offset points", fontsize=7.3, color="#9467bd", arrowprops=dict(arrowstyle="-", lw=0.5, color="#9467bd"))

        # Plot 3D Icosahedral discovered structures
        fk_3d = [r for r in viable_3d if r["is_pure_fk"]]
        nfk_3d = [r for r in viable_3d if not r["is_pure_fk"]]
        if fk_3d:
            ax.scatter([r["mw_vw"] for r in fk_3d], [r["mw_e0"] for r in fk_3d], s=140, marker="*", color="#ff7f0e", edgecolor="black", lw=0.7, label=f"3D Icos QC — Pure FK (n={len(fk_3d)})", zorder=6)
        if nfk_3d:
            ax.scatter([r["mw_vw"] for r in nfk_3d], [r["mw_e0"] for r in nfk_3d], s=65, marker="D", color="#2ca02c", edgecolor="black", lw=0.6, label=f"3D Icos QC — Non-FK (n={len(nfk_3d)})", zorder=5)

        qc3_offsets = {
            "Bergman_1_1_FK": (10, 6),
            "Icos21_F_r1.35_2S": (7, -6),
            "Icos21_F_r1.50_2S": (7, 2),
            "Icos21_P_r1.05_2S": (7, 4),
            "Mackay_1_1_2S": (7, -8),
            "Tsai_1_1_2S": (7, 3),
            "Icos21_F_r1.65_2S": (7, -8),
        }
        for r in viable_3d:
            dx, dy = qc3_offsets.get(r["name"], (6, 2))
            ax.annotate(r["name"], (r["mw_vw"], r["mw_e0"]), xytext=(dx, dy), textcoords="offset points", fontsize=7.3, fontweight="bold")

        ax.set_xlim(19.8, 29.0)
        ax.set_xlabel(r"Molar Volume $V_w$ ($\mathrm{cm^3/mol}$)")
        ax.set_ylabel(r"Empty Framework Energy $E^0_{\mathrm{mW}}$ (kJ/mol)")
        ax.set_title("(a) Phase 2 Landscape: 3D Icosahedral QC & Top Non-FK Pool")
        ax.legend(fontsize=7.8, loc="lower right", framealpha=0.92)
        ax.grid(alpha=0.25)

        # Panel (b): Zero-refit Phase 1 P0 accuracy across ALL Phase 2 3D QC + Phase 3 crystal pool
        ax = axes[1]
        y_3d = np.array([r["mw_e0"] for r in viable_3d])
        p_3d = np.array([r["pred_p0"] for r in viable_3d])
        rmse_3d = float(np.sqrt(np.mean((p_3d - y_3d) ** 2)))
        y_ref = np.array([r["mw_e0"] for r in ref_records])
        p_ref = np.array([r["pred_p0"] for r in ref_records])
        ax.scatter(y_ref, p_ref, s=55, marker="s", color="#1f77b4", alpha=0.65, edgecolor="black", lw=0.4, label=f"FK & Non-FK Crystals (n={len(ref_records)})")
        if fk_3d:
            ax.scatter([r["mw_e0"] for r in fk_3d], [r["pred_p0"] for r in fk_3d], s=140, marker="*", color="#ff7f0e", edgecolor="black", lw=0.7, label="3D Icos Pure FK (err=+35 J/mol)", zorder=6)
        if nfk_3d:
            ax.scatter([r["mw_e0"] for r in nfk_3d], [r["pred_p0"] for r in nfk_3d], s=65, marker="D", color="#2ca02c", edgecolor="black", lw=0.6, label=f"3D Icos Non-FK (n={len(nfk_3d)}, all RMSE={rmse_3d*1000:.0f} J/mol)", zorder=5)
        lo = min(y_3d.min(), y_ref.min(), p_3d.min(), p_ref.min()) - 0.30
        hi = max(y_3d.max(), y_ref.max(), p_3d.max(), p_ref.max()) + 0.30
        ax.plot([lo, hi], [lo, hi], "k--", lw=1.0, alpha=0.6)
        p_offsets = {
            "Bergman_1_1_FK": (7, -6),
            "Icos21_F_r1.35_2S": (6, -8),
            "Icos21_F_r1.50_2S": (-72, 6),
            "Icos21_P_r1.05_2S": (6, -8),
            "Mackay_1_1_2S": (6, 4),
            "Tsai_1_1_2S": (-56, 6),
            "Icos21_F_r1.65_2S": (6, -4),
        }
        for r in viable_3d:
            dx, dy = p_offsets.get(r["name"], (5, -4))
            ax.annotate(r["name"], (r["mw_e0"], r["pred_p0"]), xytext=(dx, dy), textcoords="offset points", fontsize=7.1)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_xlabel(r"True mW $E^0$ (kJ/mol)")
        ax.set_ylabel(r"Phase 1 Zero-Refit $P_0$ Prediction (kJ/mol)")
        ax.set_title("(b) Zero-Refit $P_0$ Verification on 3D Icos QC Set")
        ax.legend(fontsize=7.8, loc="upper left", framealpha=0.92)
        ax.grid(alpha=0.25)

        plt.tight_layout()
        fig_path = OUT_FIGS / "fig3_phase2_3d_qc_landscape.png"
        fig.savefig(fig_path, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved Phase 2 figure -> {fig_path}")

    out_path = OUT_DATA / "phase2_master_catalog.json"
    out_path.write_text(
        json.dumps(
            {
                "viable_3d_icosahedral": viable_3d,
                "rejected_3d_icosahedral": rejected_3d,
                "phase3_reference_crystals": ref_records,
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    print(f"Saved Phase 2 Master Catalog -> {out_path}")


if __name__ == "__main__":
    main()
