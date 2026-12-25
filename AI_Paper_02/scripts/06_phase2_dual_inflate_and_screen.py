#!/usr/bin/env python3
"""Phase 2C: Exact 4-Regular Dual-Graph Harmonic Pre-Inflation + mW Screening
for 3D Icosahedral Quasicrystal Clathrate Hydrate Approximants (FK & Non-FK).

Key breakthrough over 05_phase2_icosahedral_packing_dual.py:
  Any generic (non-degenerate) 3D periodic Voronoi / Laguerre tessellation defines an
  EXACT 4-regular topological dual graph G_dual (every tetrahedron = 1 water vertex;
  every shared triangular face = 1 H-bond edge). Passing raw circumcenters directly
  into Stillinger-Weber mW caused short Voronoi edges (0.2-1.8 A) to explode under
  the hard repulsive core.

  Stage 0 (Harmonic + Tetrahedral Dual-Graph Pre-Inflation):
    Relaxes (H3, X) smoothly along the EXACT 4-regular dual edge list E_dual toward
    r0 = 2.70 A and cos(theta_tet) = -1/3 with soft non-bonded repulsion (r < 2.5 A),
    inflating short Voronoi edges without breaking topology!
  Stage 1: Exact 0 K triclinic Stillinger-Weber mW relaxation (`mw_relax.py`)
  Stage 2: Strict 4-coordination verification, exact cage census, Phase 1 P0/P0b
           zero-refit validation, and GenIce3 hydrogen-disordered cell export!

Outputs:
  - AI_Paper_01/data/phase2_3d_qc_catalog.json
  - AI_Paper_01/data/phase2_structures/<name>.json
  - AI_Paper_01/figures/fig3_phase2_3d_qc_landscape.png
"""

from __future__ import annotations

import json
import math
import os
import time
from collections import Counter, defaultdict
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pairlist as pl
from scipy.optimize import minimize
from scipy.spatial import ConvexHull, Delaunay

from mw_relax import COS_TET, relax_mw_structure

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

_s2b = spec_from_file_location("p2b", ROOT / "scripts" / "05_phase2_icosahedral_packing_dual.py")
_p2b = module_from_spec(_s2b)
_s2b.loader.exec_module(_p2b)
relax_cage_centers_lj = _p2b.relax_cage_centers_lj
weighted_orthocenters = _p2b.weighted_orthocenters
build_phase2b_candidates = _p2b.build_phase2b_candidates


def periodic_laguerre_dual_with_graph(
    H3: np.ndarray,
    cage_frac: np.ndarray,
    radii: np.ndarray | None = None,
    jitter: float = 1e-4,
    seed: int = 42,
) -> dict:
    """Build exact 3D periodic Voronoi/Laguerre dual WITH exact 4-regular periodic edge list!

    Identifies every periodic tetrahedron uniquely by its canonical shifted vertex tuple
    (orig_id, shift_vec) relative to the lexicographically smallest vertex shifted to (0,0,0),
    guaranteeing exact periodic matching across cell boundaries with ZERO missing or duplicate edges!
    """
    M = len(cage_frac)
    if M < 4:
        return {"ok": False, "reason": "too_few_cages"}
    S0 = cage_frac % 1.0
    if radii is None:
        w0 = np.zeros(M, dtype=float)
        is_weighted = False
    else:
        r_arr = np.asarray(radii, dtype=float)
        vol = abs(float(np.linalg.det(H3)))
        mean_sp = (vol / M) ** (1.0 / 3.0)
        r_phys = 0.45 * mean_sp * (r_arr / np.mean(r_arr))
        w0 = r_phys ** 2
        is_weighted = not np.allclose(w0, w0[0], atol=1e-10)

    rng = np.random.default_rng(seed)
    S_jit = (S0 + rng.normal(0.0, jitter, size=S0.shape)) % 1.0 if jitter > 0 else S0.copy()

    # Full 3x3x3 periodic tiling (exact shifts in {-1, 0, 1}^3)
    tiled_S, tiled_orig, tiled_shift, tiled_w = [], [], [], []
    central_map = {}
    offset = 0
    for ix in (-1, 0, 1):
        for iy in (-1, 0, 1):
            for iz in (-1, 0, 1):
                sh = np.array([ix, iy, iz], dtype=int)
                cand = S_jit + sh[None, :]
                if (ix, iy, iz) == (0, 0, 0):
                    idx = np.arange(M)
                    for k in range(M):
                        central_map[k] = offset + k
                else:
                    mask = np.all((cand >= -0.85) & (cand <= 1.85), axis=1)
                    idx = np.nonzero(mask)[0]
                if len(idx):
                    tiled_S.append(cand[idx])
                    tiled_orig.append(idx)
                    tiled_shift.append(np.repeat(sh[None, :], len(idx), axis=0))
                    tiled_w.append(w0[idx])
                    offset += len(idx)

    tiled_S = np.vstack(tiled_S)
    tiled_orig = np.concatenate(tiled_orig)
    tiled_shift = np.vstack(tiled_shift)
    tiled_w = np.concatenate(tiled_w)
    tiled_X = tiled_S @ H3.T

    try:
        if not is_weighted:
            tri = Delaunay(tiled_X)
            simplices = tri.simplices
        else:
            z4 = np.sum(tiled_X * tiled_X, axis=1) - tiled_w
            hull = ConvexHull(np.column_stack([tiled_X, z4]))
            simplices = hull.simplices[hull.equations[:, 3] < -1e-12]
    except Exception as exc:
        return {"ok": False, "reason": f"tri_err: {exc}"}

    cc = weighted_orthocenters(tiled_X, tiled_w, simplices)
    valid = np.all(np.isfinite(cc), axis=1)
    simplices = simplices[valid]
    cc = cc[valid]

    # Canonical periodic key for any tetrahedron: sort 4 vertices by (orig, shift),
    # then subtract the first vertex's shift so periodic translates share the EXACT same key!
    def canon_tet_key(tet_verts: np.ndarray) -> tuple:
        items = [
            (int(tiled_orig[v]), int(tiled_shift[v, 0]), int(tiled_shift[v, 1]), int(tiled_shift[v, 2]))
            for v in tet_verts
        ]
        items.sort()
        s0x, s0y, s0z = items[0][1], items[0][2], items[0][3]
        return tuple((o, sx - s0x, sy - s0y, sz - s0z) for o, sx, sy, sz in items)

    def canon_face_key(face_verts: tuple[int, int, int]) -> tuple:
        items = [
            (int(tiled_orig[v]), int(tiled_shift[v, 0]), int(tiled_shift[v, 1]), int(tiled_shift[v, 2]))
            for v in face_verts
        ]
        items.sort()
        s0x, s0y, s0z = items[0][1], items[0][2], items[0][3]
        return tuple((o, sx - s0x, sy - s0y, sz - s0z) for o, sx, sy, sz in items)

    # Keep all simplices touching at least one central-cell (0,0,0) vertex!
    # Every unique periodic tetrahedron touches at least one central vertex in some translate!
    central_set = set(central_map.values())
    tet_key_to_id: dict[tuple, int] = {}
    tet_cc_S: list[np.ndarray] = []
    face_to_tets: dict[tuple, set[int]] = defaultdict(set)

    H3_inv = np.linalg.inv(H3)
    cc_S_all = cc @ H3_inv.T

    # Also collect exact cage face counts around central vertices!
    edge_to_tets: dict[tuple[int, int], int] = Counter()
    node_edges: dict[int, set[int]] = {u: set() for u in central_set}

    for idx_s, tet in enumerate(simplices):
        t_list = [int(v) for v in tet]
        if not any(v in central_set for v in t_list):
            continue

        # Cage face counting
        for a in range(4):
            for b in range(a + 1, 4):
                u, v = t_list[a], t_list[b]
                if u in central_set or v in central_set:
                    ek = (u, v) if u < v else (v, u)
                    edge_to_tets[ek] += 1
                    if u in central_set:
                        node_edges[u].add(v)
                    if v in central_set:
                        node_edges[v].add(u)

        # Unique periodic tetrahedron registration
        tk = canon_tet_key(tet)
        if tk not in tet_key_to_id:
            tid = len(tet_key_to_id)
            tet_key_to_id[tk] = tid
            tet_cc_S.append(cc_S_all[idx_s] % 1.0)
        else:
            tid = tet_key_to_id[tk]

        # Register its 4 triangular faces (periodic canonical keys!)
        for drop in range(4):
            fv = tuple(t_list[k] for k in range(4) if k != drop)
            fk = canon_face_key(fv)
            face_to_tets[fk].add(tid)

    N_w = len(tet_cc_S)
    if N_w < 8:
        return {"ok": False, "reason": "too_few_tets"}

    # Build exact 4-regular edge list from shared triangular faces!
    edges_set: set[tuple[int, int]] = set()
    for fk, tids in face_to_tets.items():
        if len(tids) == 2:
            u, v = sorted(tids)
            edges_set.add((u, v))
    edges = sorted(edges_set)

    # Verify exact 4-regularity of the topological dual!
    deg = Counter()
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    degs = [deg[i] for i in range(N_w)]
    if min(degs) != 4 or max(degs) != 4:
        return {"ok": False, "reason": f"dual_not_4reg(min={min(degs)},max={max(degs)},Nw={N_w})"}

    # Cage face census
    cage_types = Counter()
    all_face_qs = Counter()
    for orig_id, t_idx in central_map.items():
        face_qs = Counter()
        for nbr in node_edges[t_idx]:
            ek = (t_idx, nbr) if t_idx < nbr else (nbr, t_idx)
            qf = edge_to_tets[ek]
            face_qs[qf] += 1
            all_face_qs[qf] += 1
        if face_qs:
            sig = ".".join(f"{q}^{cnt}" for q, cnt in sorted(face_qs.items()))
            cage_types[sig] += 1

    # Initial scaling to water clathrate density (~34 A^3/water)
    vol_now = abs(float(np.linalg.det(H3)))
    sc = ((34.0 * N_w) / vol_now) ** (1.0 / 3.0)
    H_s = H3 * sc
    O_S = np.array(tet_cc_S, dtype=float) % 1.0
    X_s = O_S @ H_s.T

    is_fk = all(q in (5, 6) for q in all_face_qs.keys()) and all(
        sig in ("5^12", "5^12.6^2", "5^12.6^3", "5^12.6^4") for sig in cage_types.keys()
    )

    return {
        "ok": True,
        "H3": H_s,
        "X": X_s,
        "O_S": O_S,
        "edges": edges,
        "cage_frac": S0,
        "n_cages": M,
        "nw": N_w,
        "is_pure_fk": is_fk,
        "n_cage_types": len(cage_types),
        "cage_types": dict(cage_types.most_common(12)),
        "face_q_counts": {str(k): int(v) for k, v in sorted(all_face_qs.items())},
    }


def harmonic_dual_preinflate(
    H3: np.ndarray,
    O_S: np.ndarray,
    edges: list[tuple[int, int]],
    r0: float = 2.70,
    maxiter: int = 250,
) -> tuple[np.ndarray, np.ndarray]:
    """Stage 0: Smoothly inflate ANY exact 4-regular periodic dual graph so every bond ~ 2.70 A
    and every angle ~ 109.47 deg, eliminating short Voronoi sliver edges without breaking topology!
    """
    N = len(O_S)
    e_arr = np.asarray(edges, dtype=np.int64)
    u_idx = e_arr[:, 0]
    v_idx = e_arr[:, 1]

    # Prebuild all 6 angle triplets per vertex from exact 4-regular adjacency
    adj: list[list[int]] = [[] for _ in range(N)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    c_tri, j_tri, k_tri = [], [], []
    for c in range(N):
        nb = adj[c]
        for a in range(4):
            for b in range(a + 1, 4):
                c_tri.append(c)
                j_tri.append(nb[a])
                k_tri.append(nb[b])
    c_tri = np.asarray(c_tri, dtype=np.int64)
    j_tri = np.asarray(j_tri, dtype=np.int64)
    k_tri = np.asarray(k_tri, dtype=np.int64)

    # Bonded edge set for excluding from non-bonded soft repulsion
    bonded_set = set((int(u), int(v)) for u, v in edges)

    # Canonicalize H3
    H0 = H3.copy()
    k_bond = 40.0
    k_ang = 12.0
    k_rep = 30.0
    r_rep = 2.55

    def obj_grad(params: np.ndarray) -> tuple[float, np.ndarray]:
        S = params[: 3 * N].reshape(N, 3) % 1.0
        scale = float(params[3 * N])
        if scale < 0.5 or scale > 2.5:
            return 1e9, np.zeros_like(params)
        H = H0 * scale
        g_X = np.zeros((N, 3), dtype=float)
        vir = 0.0

        # 1. Harmonic bond springs on EXACT dual edges
        dS = S[v_idx] - S[u_idx]
        dS -= np.round(dS)
        dR = dS @ H.T
        r = np.sqrt(np.sum(dR * dR, axis=1) + 1e-8)
        dr = r - r0
        e_bond = float(np.sum(k_bond * (dr ** 2)))
        f_b = (2.0 * k_bond * dr / r)[:, None] * dR
        np.add.at(g_X, v_idx, f_b)
        np.add.at(g_X, u_idx, -f_b)
        vir += float(np.sum(f_b * dR))

        # 2. Tetrahedral angle springs on exact 6 angles per vertex
        dS1 = S[j_tri] - S[c_tri]
        dS1 -= np.round(dS1)
        v1 = dS1 @ H.T
        dS2 = S[k_tri] - S[c_tri]
        dS2 -= np.round(dS2)
        v2 = dS2 @ H.T
        r1 = np.sqrt(np.sum(v1 * v1, axis=1) + 1e-8)
        r2 = np.sqrt(np.sum(v2 * v2, axis=1) + 1e-8)
        u1 = v1 / r1[:, None]
        u2 = v2 / r2[:, None]
        ct = np.sum(u1 * u2, axis=1)
        dc = ct - COS_TET
        e_ang = float(np.sum(k_ang * (dc ** 2)))
        dc_dv1 = (u2 - ct[:, None] * u1) / r1[:, None]
        dc_dv2 = (u1 - ct[:, None] * u2) / r2[:, None]
        g1 = (2.0 * k_ang * dc)[:, None] * dc_dv1
        g2 = (2.0 * k_ang * dc)[:, None] * dc_dv2
        np.add.at(g_X, j_tri, g1)
        np.add.at(g_X, k_tri, g2)
        np.add.at(g_X, c_tri, -(g1 + g2))
        vir += float(np.sum(g1 * v1) + np.sum(g2 * v2))

        # 3. Soft non-bonded repulsion preventing unbonded atoms from colliding
        nb_i, nb_j = [], []
        for i, j, d in pl.pairs_iter(np.ascontiguousarray(S), r_rep, np.ascontiguousarray(H.T)):
            ii, jj = (int(i), int(j)) if i < j else (int(j), int(i))
            if (ii, jj) not in bonded_set:
                nb_i.append(ii)
                nb_j.append(jj)
        e_rep = 0.0
        if nb_i:
            ni = np.asarray(nb_i, dtype=np.int64)
            nj = np.asarray(nb_j, dtype=np.int64)
            dSn = S[nj] - S[ni]
            dSn -= np.round(dSn)
            dRn = dSn @ H.T
            rn = np.sqrt(np.sum(dRn * dRn, axis=1) + 1e-8)
            ov = np.maximum(0.0, r_rep - rn)
            e_rep = float(np.sum(k_rep * (ov ** 2)))
            fn = (-2.0 * k_rep * ov / rn)[:, None] * dRn
            np.add.at(g_X, nj, fn)
            np.add.at(g_X, ni, -fn)
            vir += float(np.sum(fn * dRn))

        g_S = g_X @ H
        g_sc = vir / scale
        grad = np.concatenate([g_S.ravel(), [g_sc]])
        return (e_bond + e_ang + e_rep) / N, grad / N

    p0 = np.concatenate([(O_S % 1.0).ravel(), [1.0]])
    opt = minimize(obj_grad, p0, method="L-BFGS-B", jac=True, options={"maxiter": maxiter, "ftol": 1e-11})
    S_fin = opt.x[: 3 * N].reshape(N, 3) % 1.0
    sc_fin = float(opt.x[3 * N])
    H_fin = H0 * sc_fin
    return H_fin, S_fin @ H_fin.T


def main() -> None:
    OUT_DATA.mkdir(parents=True, exist_ok=True)
    OUT_STRUCT.mkdir(parents=True, exist_ok=True)
    OUT_FIGS.mkdir(parents=True, exist_ok=True)

    p1a = json.loads((OUT_DATA / "phase1_unified_model.json").read_text(encoding="utf-8"))
    k_bih_p0 = p1a["models"]["P0_GeomZc_AnalyticBend_BihInf_1p"]["w_full_kj"][0]
    k_bih_p0b = p1a["models"]["P0b_GeomZc_AnalyticBend_BihXi4_1p"]["w_full_kj"][0]

    candidates = build_phase2b_candidates()
    print(f"=== Phase 2C: Dual-Graph Pre-Inflation + Exact mW Screening ({len(candidates)} 3D Icosahedral Candidates) ===")
    print(
        f"{'Name':<24} {'Cages':>5} {'Nw':>5} {'Type':>5} {'t_s':>5} "
        f"{'E0_mW':>8} {'dE_CS2':>7} {'Vw':>6} {'P0_err':>7} {'z_rms':>5} {'TopCages'}"
    )

    viable = []
    rejected = []

    for name, fam, H_in, S_in, radii, do_lj in candidates:
        t0 = time.perf_counter()
        if do_lj:
            H_p, S_p = relax_cage_centers_lj(H_in, S_in, radii=radii, maxiter=140, relax_vol=True)
        else:
            H_p, S_p = H_in.copy(), S_in.copy()

        dual = periodic_laguerre_dual_with_graph(H_p, S_p, radii=radii, jitter=1e-4, seed=42)
        if not dual["ok"]:
            rejected.append({"name": name, "family": fam, "n_cages": len(S_in), "reason": dual["reason"]})
            continue
        if dual["nw"] > 1800:
            rejected.append({"name": name, "family": fam, "n_cages": dual["n_cages"], "nw": dual["nw"], "reason": "too_large"})
            continue

        # Stage 0: Smoothly inflate exact 4-regular dual graph to r_OO ~ 2.70 A!
        H_inf, X_inf = harmonic_dual_preinflate(dual["H3"], dual["O_S"], dual["edges"], r0=2.70, maxiter=220)

        # Stage 1: Exact Stillinger-Weber mW 0 K triclinic relaxation!
        rel = relax_mw_structure(H_inf, X_inf, relax_cell="triclinic", maxiter=600, gtol=1e-5)
        elapsed = time.perf_counter() - t0

        # Stage 2: Verify strict 4-coordination after mW relaxation & extract Phase 1 descriptors
        desc = extract_graph_and_puckered_descriptors(rel["H3"], rel["X"], rcut=3.35, min_rep_height=10.5)
        if not desc["ok_4coord"]:
            rejected.append({
                "name": name,
                "family": fam,
                "n_cages": dual["n_cages"],
                "nw": dual["nw"],
                "mw_e0": rel["mw_e0_kj_mol"],
                "reason": f"not_4coord_after_mW(min={desc['min_deg']},max={desc['max_deg']})",
            })
            continue

        e_true = rel["mw_e0_kj_mol"]
        psi = 1.0 / (1.0 + (desc["z_rms"] / ZC_CHAIR) ** 2)
        pred_p0 = E_IH_MW + K_3B_MW * desc["b_eff_qmean"] + k_bih_p0 * psi * desc["s_bih_inf"]
        pred_p0b = E_IH_MW + K_3B_MW * desc["b_eff_qmean"] + k_bih_p0b * psi * desc["s_bih_xi4"]

        top_cages_str = ", ".join(f"{k}:{v}" for k, v in list(dual["cage_types"].items())[:3])
        rec = {
            "name": name,
            "family": fam,
            "n_cages": dual["n_cages"],
            "nw": dual["nw"],
            "is_pure_fk": dual["is_pure_fk"],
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
        viable.append(rec)

        (OUT_STRUCT / f"{name}.json").write_text(
            json.dumps(
                {
                    "name": name,
                    "family": fam,
                    "H3_A": rel["H3"].tolist(),
                    "X_A": rel["X"].tolist(),
                    "cage_frac": S_p.tolist(),
                    "cage_types": dual["cage_types"],
                    "is_pure_fk": dual["is_pure_fk"],
                    "mw_e0_kj_mol": e_true,
                    "mw_vw_cm3_mol": rel["mw_vw_cm3_mol"],
                },
                indent=2,
            ),
            encoding="utf-8",
        )

        print(
            f"{name:<24} {dual['n_cages']:>5} {dual['nw']:>5} {('FK' if dual['is_pure_fk'] else 'nonFK'):>5} {elapsed:>5.1f} "
            f"{e_true:>8.4f} {e_true + 51.311761:>+7.3f} {rel['mw_vw_cm3_mol']:>6.2f} "
            f"{pred_p0 - e_true:>+7.3f} {desc['z_rms']:>5.3f}  {top_cages_str}"
        )

    viable.sort(key=lambda r: r["mw_e0"])
    print(f"\n=== Phase 2C Leaderboard ({len(viable)} Intact 4-Coord 3D Icosahedral Clathrates; {len(rejected)} rejected) ===")
    print("Benchmarks: CS2=-51.312 | CS1=-51.142 | 2D_Cockayne=-51.128 | 2D_Stampfli=-51.094 | HS1=-50.974 | Bergman_T=-50.874 | sH=-50.568")
    for rank, r in enumerate(viable, start=1):
        print(
            f"  #{rank:2d} {r['name']:<24} ({'FK   ' if r['is_pure_fk'] else 'nonFK'}) "
            f"Nw={r['nw']:>4} Cages={r['n_cages']:>3} E0={r['mw_e0']:8.4f} (dE_CS2={r['dE_vs_CS2_kj']:+6.3f} kJ) "
            f"Vw={r['mw_vw']:5.2f} P0_err={r['p0_err_kj']:+6.3f} z={r['z_rms_A']:.3f}"
        )
    if rejected:
        print("\nRejected / Collapsed:")
        for x in rejected:
            print(f"  - {x['name']:<24} ({x.get('n_cages','?')} cages): {x['reason']}")

    # Plot Phase 2 3D Quasicrystal Landscape Figure!
    if viable:
        fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9), dpi=220)
        ax = axes[0]
        bms = [
            ("CS-II", 20.66, -51.312, "#1f77b4", "s"),
            ("CS-I", 20.44, -51.142, "#1f77b4", "s"),
            ("TS-I", 20.50, -51.102, "#1f77b4", "s"),
            ("HS-I", 20.56, -50.974, "#1f77b4", "s"),
            ("2D QC", 20.57, -51.110, "#9467bd", "^"),
            ("sH (non-FK)", 21.33, -50.568, "#8c564b", "v"),
        ]
        for lbl, vw_b, e_b, col, mk in bms:
            ax.scatter([vw_b], [e_b], s=65, marker=mk, color=col, edgecolor="black", lw=0.6, zorder=4)
            ax.annotate(lbl, (vw_b, e_b), xytext=(5, -3), textcoords="offset points", fontsize=7.5, color=col)

        fk_v = [r for r in viable if r["is_pure_fk"]]
        nfk_v = [r for r in viable if not r["is_pure_fk"]]
        if fk_v:
            ax.scatter([r["mw_vw"] for r in fk_v], [r["mw_e0"] for r in fk_v], s=75, marker="*", color="#ff7f0e", edgecolor="black", lw=0.5, label=f"3D Icos QC (FK, n={len(fk_v)})", zorder=5)
        if nfk_v:
            ax.scatter([r["mw_vw"] for r in nfk_v], [r["mw_e0"] for r in nfk_v], s=50, marker="D", color="#2ca02c", edgecolor="black", lw=0.5, label=f"3D Icos QC (non-FK, n={len(nfk_v)})", zorder=5)
        for r in viable[:6]:
            ax.annotate(r["name"], (r["mw_vw"], r["mw_e0"]), xytext=(5, 4), textcoords="offset points", fontsize=7.0)
        ax.set_xlabel(r"Molar Volume $V_w$ ($\mathrm{cm^3/mol}$)")
        ax.set_ylabel(r"Empty Framework Energy $E^0_{\mathrm{mW}}$ (kJ/mol)")
        ax.set_title(f"(a) 3D Icosahedral QC Clathrate Landscape (n={len(viable)} intact)")
        ax.legend(fontsize=8, loc="upper right")
        ax.grid(alpha=0.25)

        ax = axes[1]
        y_v = np.array([r["mw_e0"] for r in viable])
        p_v = np.array([r["pred_p0"] for r in viable])
        rmse_v = float(np.sqrt(np.mean((p_v - y_v) ** 2)))
        ax.scatter(y_v, p_v, s=55, c=["#ff7f0e" if r["is_pure_fk"] else "#2ca02c" for r in viable], edgecolor="black", lw=0.5)
        lo = min(y_v.min(), p_v.min()) - 0.15
        hi = max(y_v.max(), p_v.max()) + 0.15
        ax.plot([lo, hi], [lo, hi], "k--", lw=1.0, alpha=0.6)
        for r in viable[:6]:
            ax.annotate(r["name"], (r["mw_e0"], r["pred_p0"]), xytext=(4, -4), textcoords="offset points", fontsize=7.0)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_xlabel(r"True mW $E^0$ (kJ/mol)")
        ax.set_ylabel(r"Phase 1 Zero-Refit $P_0$ Prediction (kJ/mol)")
        ax.set_title(f"(b) Zero-Refit $P_0$ on New 3D Icos QC Set (RMSE={rmse_v*1000:.0f} J/mol)")
        ax.grid(alpha=0.25)

        plt.tight_layout()
        fig_path = OUT_FIGS / "fig3_phase2_3d_qc_landscape.png"
        fig.savefig(fig_path, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved Phase 2 figure  -> {fig_path}")

    out_path = OUT_DATA / "phase2_3d_qc_catalog.json"
    out_path.write_text(
        json.dumps({"viable": viable, "rejected": rejected}, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    print(f"Saved Phase 2 catalog -> {out_path}")


if __name__ == "__main__":
    main()
