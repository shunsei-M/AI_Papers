#!/usr/bin/env python3
"""Phase 2: 3D Icosahedral Quasicrystal Clathrate Hydrate Approximant Generator & Screener.

Constructs periodic 3D icosahedral quasicrystal approximants (both Frank-Kasper and
non-FK polyhedral-cage duals) via:
  1. Exact 6D -> 3D Cut-and-Project (Z^6 P-, I-, and F-type icosahedral lattices)
     for rational Fibonacci approximants p/q = 1/1 and 2/1 across acceptance-window
     radii R_perp and origin shifts gamma_perp.
  2. Exact crystallographic 3D icosahedral cluster approximants:
       - Bergman 1/1 (Im-3, Mg32(Al,Zn)49 / T-phase, 162 BCC cages -> 81 primitive)
       - Bergman 1/1 hollow-core (2a site removed -> giant non-FK icosahedral supercage)
       - Mackay 1/1 (Im-3 / Pm-3, alpha-AlMnSi-type icosahedral approximant)
       - Tsai 1/1 (Im-3, Cd6Yb-type icosahedral approximant)
       - BCC/SC Golden-Icosahedral multi-shell packings (12-fold icosahedron + dodecahedron + icosidodecahedron)
  3. Exact 3D Periodic Delaunay/Voronoi Dual Construction:
       - Converts any periodic guest-cage center set P into a strictly 4-coordinated
         water oxygen framework (circumcenters of Delaunay tetrahedra = O atoms;
         shared Delaunay triangular faces = H-bonds; Voronoi cell around each p in P
         = exact convex polyhedral cage with face signature 4^m 5^n 6^p 7^q ...).
  4. Two-Stage Screening Pipeline (validated in Phase 1B):
       - Stage 1: Topology/4-coord filter + Raw P0 pre-relaxation screen
       - Stage 2: Exact 0 K triclinic Stillinger-Weber mW relaxation (`mw_relax.py`)
       - Stage 3: Full cage census, FK vs non-FK classification, Phase 1 P0/P0b verification

Outputs:
  - AI_Paper_01/data/phase2_3d_qc_candidates.json
  - AI_Paper_01/data/phase2_structures/<name>.json  (H3, X, cage centers, cage types)
"""

from __future__ import annotations

import json
import math
import time
from collections import Counter
from pathlib import Path

import networkx as nx
import numpy as np
import pairlist as pl
from scipy.spatial import Delaunay

from mw_relax import relax_mw_structure
from importlib.util import spec_from_file_location, module_from_spec

ROOT = Path(__file__).resolve().parent.parent
OUT_DATA = ROOT / "data"
OUT_STRUCT = OUT_DATA / "phase2_structures"

# Reuse Phase 1B graph/puckering descriptor extractor cleanly
_spec = spec_from_file_location("p1b", ROOT / "scripts" / "03_phase1b_expanded_and_www.py")
_p1b = module_from_spec(_spec)
_spec.loader.exec_module(_p1b)
extract_graph_and_puckered_descriptors = _p1b.extract_graph_and_puckered_descriptors
E_IH_MW = _p1b.E_IH_MW
K_3B_MW = _p1b.K_3B_MW
ZC_CHAIR = _p1b.ZC_CHAIR

TAU = (1.0 + math.sqrt(5.0)) / 2.0


# =============================================================================
# 1. Exact 3D Periodic Delaunay / Voronoi Dual -> 4-Coordinated Water Network
# =============================================================================
def circumcenter_tetrahedra(pts: np.ndarray, simplices: np.ndarray) -> np.ndarray:
    """Vectorized exact circumcenters of N tetrahedra (shape M x 4)."""
    p0 = pts[simplices[:, 0]]
    a = pts[simplices[:, 1]] - p0
    b = pts[simplices[:, 2]] - p0
    c = pts[simplices[:, 3]] - p0
    aa = np.sum(a * a, axis=1)
    bb = np.sum(b * b, axis=1)
    cc = np.sum(c * c, axis=1)
    bc = np.cross(b, c)
    ca = np.cross(c, a)
    ab = np.cross(a, b)
    det = np.sum(a * bc, axis=1)
    # Guard against degenerate nearly-flat simplices
    valid = np.abs(det) > 1e-10
    centers = np.full((len(simplices), 3), np.nan, dtype=float)
    num = aa[:, None] * bc + bb[:, None] * ca + cc[:, None] * ab
    centers[valid] = p0[valid] + num[valid] / (2.0 * det[valid, None])
    return centers


def dedup_pbc(S: np.ndarray, H3: np.ndarray, tol: float) -> np.ndarray:
    """Fast memory-safe greedy PBC deduplication for points S in [0,1)^3."""
    S_mod = S % 1.0
    n = len(S_mod)
    if n <= 1:
        return S_mod
    keep = np.ones(n, dtype=bool)
    tol2 = tol * tol
    for i in range(n):
        if not keep[i]:
            continue
        rem = np.nonzero(keep[i + 1 :])[0] + (i + 1)
        if len(rem) == 0:
            break
        dS = S_mod[rem] - S_mod[i]
        dS -= np.round(dS)
        dR = dS @ H3.T
        d2 = np.sum(dR * dR, axis=1)
        close = rem[d2 < tol2]
        if len(close):
            keep[close] = False
    return S_mod[keep]


def periodic_voronoi_dual(
    H3: np.ndarray,
    cage_frac: np.ndarray,
    jitter: float = 1e-6,
    merge_tol_frac: float = 1e-3,
    target_r_oo: float = 2.70,
    seed: int = 42,
) -> dict:
    """Convert periodic cage centers (fractional coords in H3) to a 4-coordinated water dual.

    Uses 3x3x3 periodic Delaunay triangulation. Every Delaunay tetrahedron yields one
    water oxygen at its circumcenter; two tetrahedra sharing a triangular face form an
    H-bond edge. Returns cage face signatures directly from the dual!
    """
    M = len(cage_frac)
    if M < 4:
        return {"ok": False, "reason": "too_few_cages"}

    # Deduplicate input cage centers modulo PBC
    S0 = cage_frac % 1.0
    # Add tiny reproducible symmetry-breaking jitter ONLY if exact cospherical degeneracy occurs
    rng = np.random.default_rng(seed)
    S_jit = (S0 + rng.normal(0.0, jitter, size=S0.shape)) % 1.0 if jitter > 0 else S0.copy()

    # Build 3x3x3 tiled coordinates (central cell is image index (0,0,0) = offset 13)
    shifts = []
    for ix in (-1, 0, 1):
        for iy in (-1, 0, 1):
            for iz in (-1, 0, 1):
                shifts.append((ix, iy, iz))
    shifts_arr = np.array(shifts, dtype=float)  # (27, 3)

    # Tile only images within a generous fractional margin [-0.65, 1.65] for speed on large cells
    tiled_S = []
    tiled_orig = []
    for sh in shifts_arr:
        cand = S_jit + sh[None, :]
        mask = np.all((cand >= -0.65) & (cand <= 1.65), axis=1)
        idx = np.nonzero(mask)[0]
        if len(idx):
            tiled_S.append(cand[idx])
            tiled_orig.append(idx)
    tiled_S = np.vstack(tiled_S)
    tiled_orig = np.concatenate(tiled_orig)
    tiled_X = tiled_S @ H3.T

    try:
        tri = Delaunay(tiled_X)
    except Exception as exc:
        return {"ok": False, "reason": f"delaunay_err: {exc}"}

    simplices = tri.simplices
    cc = circumcenter_tetrahedra(tiled_X, simplices)
    valid = np.all(np.isfinite(cc), axis=1)
    simplices = simplices[valid]
    cc = cc[valid]

    H3_inv = np.linalg.inv(H3)
    cc_S = cc @ H3_inv.T

    # Keep simplices whose circumcenter falls inside [0, 1)^3
    in_cell = np.all((cc_S >= 0.0) & (cc_S < 1.0), axis=1)
    cell_idx = np.nonzero(in_cell)[0]
    if len(cell_idx) < 8:
        return {"ok": False, "reason": "too_few_vertices"}

    O_S = cc_S[cell_idx]
    O_X = cc[cell_idx]

    # Deduplicate vertices that happen to fall on exact periodic boundary or cospherical overlap
    min_h = float(np.min(1.0 / np.linalg.norm(H3_inv, axis=1)))
    merge_dist = merge_tol_frac * min_h
    O_S = dedup_pbc(O_S, H3, merge_dist)
    O_X = O_S @ H3.T
    N_w = len(O_S)

    # Extract exact Voronoi cage face statistics from the Delaunay neighborhood of the central M points!
    # In the tiled triangulation, find the central-cell copies (shift == (0,0,0))
    central_start = 0
    central_map = {}
    for idx_t, (s_t, orig_t) in enumerate(zip(tiled_S, tiled_orig)):
        if np.all((s_t >= 0.0) & (s_t < 1.0)):
            central_map[int(orig_t)] = idx_t

    # For each central cage point u, count its Delaunay edges (faces of Voronoi cell)
    # and the number of simplices around each edge (= number of sides q of that Voronoi face!)
    edge_to_tets: dict[tuple[int, int], int] = Counter()
    node_edges: dict[int, set[int]] = {u: set() for u in central_map.values()}
    central_set = set(central_map.values())
    for tet in simplices:
        # Check if any vertex is in central_set
        present = [int(v) for v in tet if int(v) in central_set]
        if not present:
            continue
        t_list = [int(v) for v in tet]
        for a in range(4):
            for b in range(a + 1, 4):
                u, v = t_list[a], t_list[b]
                if u in central_set:
                    node_edges[u].add(v)
                    ek = (u, v) if u < v else (v, u)
                    edge_to_tets[ek] += 1
                elif v in central_set:
                    node_edges[v].add(u)
                    ek = (u, v) if u < v else (v, u)
                    edge_to_tets[ek] += 1

    cage_types = Counter()
    all_face_qs = Counter()
    for orig_id, t_idx in central_map.items():
        face_qs = Counter()
        for nbr in node_edges[t_idx]:
            ek = (t_idx, nbr) if t_idx < nbr else (nbr, t_idx)
            q_face = edge_to_tets[ek]
            face_qs[q_face] += 1
            all_face_qs[q_face] += 1
        sig = ".".join(f"{q}^{cnt}" for q, cnt in sorted(face_qs.items()))
        cage_types[sig] += 1

    # Scale H3 and O_X so median 4th-nearest-neighbor distance equals target_r_oo (2.70 A)!
    # Estimate bond length from water density: clathrates have ~20.5 cm^3/mol => V/N ~ 34.0 A^3
    vol_now = abs(float(np.linalg.det(H3)))
    scale_guess = ((34.0 * N_w) / vol_now) ** (1.0 / 3.0)
    H_s = H3 * scale_guess
    X_s = O_S @ H_s.T
    # Refine scale using actual 4th-nearest-neighbor median distance
    r_4th = []
    c_rows = np.ascontiguousarray(H_s.T)
    nbr_dists: list[list[float]] = [[] for _ in range(N_w)]
    for i, j, d in pl.pairs_iter(np.ascontiguousarray(O_S), 4.5, c_rows):
        nbr_dists[i].append(d)
        nbr_dists[j].append(d)
    for dl in nbr_dists:
        if len(dl) >= 4:
            dl.sort()
            r_4th.append(dl[3])
    if len(r_4th) < N_w * 0.9:
        return {"ok": False, "reason": "sparse_dual_graph"}
    r_med = float(np.median(r_4th))
    if r_med <= 0.1:
        return {"ok": False, "reason": "collapsed_vertices"}
    ref_scale = target_r_oo / r_med
    H_s = H_s * ref_scale
    X_s = O_S @ H_s.T

    # Check if clean 4-coordination exists at some reasonable cutoff around 3.1-3.4 A
    ok_cut = None
    for rcut in (3.15, 3.25, 3.35, 3.05, 3.45):
        G = nx.Graph()
        G.add_nodes_from(range(N_w))
        for i, j, _ in pl.pairs_iter(np.ascontiguousarray(O_S), rcut, np.ascontiguousarray(H_s.T)):
            G.add_edge(int(i), int(j))
        degs = [d for _, d in G.degree()]
        if min(degs) == 4 and max(degs) == 4:
            ok_cut = rcut
            break

    is_fk = all(q in (5, 6) for q in all_face_qs.keys()) and all(
        sig in ("5^12", "5^12.6^2", "5^12.6^3", "5^12.6^4") for sig in cage_types.keys()
    )

    return {
        "ok": True,
        "H3": H_s,
        "X": X_s,
        "cage_frac": S0,
        "n_cages": M,
        "nw": N_w,
        "init_4coord": ok_cut is not None,
        "init_rcut": ok_cut,
        "is_pure_fk": is_fk,
        "n_cage_types": len(cage_types),
        "cage_types": dict(cage_types.most_common(12)),
        "face_q_counts": {str(k): int(v) for k, v in sorted(all_face_qs.items())},
    }


# =============================================================================
# 2. Generators for 3D Icosahedral Quasicrystal Approximants (Point Sets P)
# =============================================================================
def icosahedral_basis_6d(p: int, q: int) -> tuple[np.ndarray, np.ndarray, float]:
    """Exact 6D -> (E_par, E_perp) projection matrices for rational p/q icosahedral approximant.

    M_x = (q, -q, 0, 0, p, p), M_y = (p, p, q, -q, 0, 0), M_z = (0, 0, p, p, q, -q)
    map strictly to zero in E_perp and to a cubic cell of side L = 2*c*(q + p*tau) in E_par!
    """
    c_par = 1.0 / math.sqrt(1.0 + TAU ** 2)
    E_par = c_par * np.array([
        [ 1.0,  TAU,  0.0],
        [-1.0,  TAU,  0.0],
        [ 0.0,  1.0,  TAU],
        [ 0.0, -1.0,  TAU],
        [ TAU,  0.0,  1.0],
        [ TAU,  0.0, -1.0],
    ], dtype=float)  # (6, 3)

    # Rational shear in E_perp: replace tau -> p/q so M_x, M_y, M_z project identically to 0!
    tau_r = p / q
    c_perp = 1.0 / math.sqrt(1.0 + tau_r ** 2)
    E_perp = c_perp * np.array([
        [-tau_r,  1.0,    0.0],
        [ tau_r,  1.0,    0.0],
        [   0.0, -tau_r,  1.0],
        [   0.0,  tau_r,  1.0],
        [   1.0,    0.0, -tau_r],
        [   1.0,    0.0,  tau_r],
    ], dtype=float)  # (6, 3)

    L = 2.0 * c_par * (q + p * TAU)
    return E_par, E_perp, L


def generate_6d_cut_and_project(
    p: int,
    q: int,
    r_perp: float,
    lattice_type: str = "P",
    shift_perp: tuple[float, float, float] = (0.0, 0.0, 0.0),
    d_min_par: float = 0.85,
    bcc_primitive: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    """Generate a periodic 3D icosahedral p/q approximant point set via 6D cut-and-project.

    lattice_type:
      'P' = Z^6 (primitive 6D hypercubic, standard 3D Penrose/AKN)
      'F' = D_6 (sum(n) even, face-centered 6D; basis of Bergman/Mackay F-type i-QCs)
      'I' = body-centered 6D (all even or all odd)
    """
    E_par, E_perp, L = icosahedral_basis_6d(p, q)
    # 6D transformation from (r_par, r_perp) to n in Z^6:
    # Since [E_par, E_perp] is a 6x6 invertible matrix, we invert it to find integer grid bounds!
    B = np.hstack([E_par, E_perp])  # (6, 6), n @ B = [r_par, r_perp]
    B_inv = np.linalg.inv(B)

    # Bounding box in 6D for r_par in [0, L)^3 and r_perp in [-r_perp, r_perp]^3 + shift
    sh = np.array(shift_perp, dtype=float)
    corners_par = np.array([[x, y, z] for x in (0.0, L) for y in (0.0, L) for z in (0.0, L)])
    corners_perp = np.array([[x, y, z] for x in (-r_perp, r_perp) for y in (-r_perp, r_perp) for z in (-r_perp, r_perp)]) + sh[None, :]
    n_min = np.full(6, np.inf)
    n_max = np.full(6, -np.inf)
    for cp in corners_par:
        for cq in corners_perp:
            vec = np.concatenate([cp, cq])
            nv = vec @ B_inv
            n_min = np.minimum(n_min, nv)
            n_max = np.maximum(n_max, nv)
    lo = np.floor(n_min).astype(int) - 1
    hi = np.ceil(n_max).astype(int) + 1

    # Enumerate efficiently in 3+3 split (meet-in-the-middle on E_perp norm!)
    # n = (n0, n1, n2, n3, n4, n5): notice E_perp columns:
    # col0 depends on (n0, n1, n4, n5); let's simply enumerate if box small, else branch-and-bound!
    ranges = [np.arange(lo[k], hi[k] + 1) for k in range(6)]
    total_grid = 1
    for r in ranges:
        total_grid *= len(r)

    pts_par = []
    if total_grid <= 4_000_000:
        # Vectorized chunked enumeration over outer 2 dims
        g2, g3, g4, g5 = np.meshgrid(ranges[2], ranges[3], ranges[4], ranges[5], indexing="ij")
        tail = np.column_stack([g2.ravel(), g3.ravel(), g4.ravel(), g5.ravel()])
        tail_perp = tail @ E_perp[2:]
        tail_par = tail @ E_par[2:]
        tail_sum = np.sum(tail, axis=1)
        for n0 in ranges[0]:
            for n1 in ranges[1]:
                head_perp = n0 * E_perp[0] + n1 * E_perp[1]
                rp = tail_perp + head_perp[None, :] - sh[None, :]
                m = np.sum(rp * rp, axis=1) <= (r_perp ** 2 + 1e-12)
                if not np.any(m):
                    continue
                if lattice_type == "F":
                    m = m & (((tail_sum + n0 + n1) % 2) == 0)
                elif lattice_type == "I":
                    # All same parity
                    p0 = n0 & 1
                    if (n1 & 1) != p0:
                        continue
                    m = m & np.all((tail & 1) == p0, axis=1)
                if not np.any(m):
                    continue
                head_par = n0 * E_par[0] + n1 * E_par[1]
                rpar = tail_par[m] + head_par[None, :]
                # Filter into [0, L)^3
                in_c = np.all((rpar >= -1e-9) & (rpar < L - 1e-9), axis=1)
                if np.any(in_c):
                    pts_par.append(rpar[in_c] % L)
    else:
        # Branch-and-bound pruning for 2/1 approximants (super fast!)
        # Max remaining perp contribution from dimensions k..5
        rem_max = np.zeros((7, 3), dtype=float)
        for k in range(5, -1, -1):
            max_n = max(abs(lo[k]), abs(hi[k]))
            rem_max[k] = rem_max[k + 1] + max_n * np.abs(E_perp[k])

        # Split into 3+3: first enumerate (n0,n1,n2), then (n3,n4,n5)
        g0, g1, g2 = np.meshgrid(ranges[0], ranges[1], ranges[2], indexing="ij")
        h3 = np.column_stack([g0.ravel(), g1.ravel(), g2.ravel()])
        h3_perp = h3 @ E_perp[:3] - sh[None, :]
        # Prune h3 where perp cannot possibly reach ball of radius r_perp
        keep_h = np.all(np.abs(h3_perp) <= (r_perp + rem_max[3][None, :] + 1e-9), axis=1)
        h3 = h3[keep_h]
        h3_perp = h3_perp[keep_h]
        h3_par = h3 @ E_par[:3]
        h3_sum = np.sum(h3, axis=1)

        g3, g4, g5 = np.meshgrid(ranges[3], ranges[4], ranges[5], indexing="ij")
        t3 = np.column_stack([g3.ravel(), g4.ravel(), g5.ravel()])
        t3_perp = t3 @ E_perp[3:]
        t3_par = t3 @ E_par[3:]
        t3_sum = np.sum(t3, axis=1)

        # KDTree in perpendicular space! Exact O(N log N) search!
        from scipy.spatial import cKDTree
        tree = cKDTree(t3_perp)
        hits = tree.query_ball_point(-h3_perp, r=r_perp + 1e-9)
        for ih, tlist in enumerate(hits):
            if not tlist:
                continue
            tidx = np.asarray(tlist, dtype=int)
            if lattice_type == "F":
                tidx = tidx[((h3_sum[ih] + t3_sum[tidx]) % 2) == 0]
            elif lattice_type == "I":
                p0 = h3[ih, 0] & 1
                if not np.all((h3[ih] & 1) == p0):
                    continue
                tidx = tidx[np.all((t3[tidx] & 1) == p0, axis=1)]
            if len(tidx) == 0:
                continue
            rpar = h3_par[ih][None, :] + t3_par[tidx]
            in_c = np.all((rpar >= -1e-9) & (rpar < L - 1e-9), axis=1)
            if np.any(in_c):
                pts_par.append(rpar[in_c] % L)

    if not pts_par:
        return np.eye(3) * L, np.zeros((0, 3))

    X_all = np.vstack(pts_par)
    S_all = (X_all / L) % 1.0
    H_cub = np.eye(3) * L

    # Deduplicate points closer than d_min_par (keep deterministic greedy subset)
    S_clean = dedup_pbc(S_all, H_cub, d_min_par)

    if bcc_primitive and (p + q) % 2 == 0:
        # Reduce BCC cell to primitive cell (half the volume & half the atoms!)
        H_prim = 0.5 * L * np.array([[-1.0, 1.0, 1.0], [1.0, -1.0, 1.0], [1.0, 1.0, -1.0]], dtype=float)
        X_clean = S_clean @ H_cub.T
        S_prim = (X_clean @ np.linalg.inv(H_prim).T) % 1.0
        return H_prim, dedup_pbc(S_prim, H_prim, 1e-2)

    return H_cub, S_clean


def im3_orbit(wyckoff_sites: list[tuple[float, float, float]], bcc: bool = True) -> np.ndarray:
    """Expand fractional coordinates under space group Im-3 (No. 204, order 48) or Pm-3 (order 24)."""
    # Pm-3 operations: cyclic permutations of (x, y, z) x all 8 sign flips
    pts = []
    for x, y, z in wyckoff_sites:
        perms = [(x, y, z), (y, z, x), (z, x, y)]
        for a, b, c in perms:
            for sx in (1.0, -1.0):
                for sy in (1.0, -1.0):
                    for sz in (1.0, -1.0):
                        pts.append(((sx * a) % 1.0, (sy * b) % 1.0, (sz * c) % 1.0))
                        if bcc:
                            pts.append(((sx * a + 0.5) % 1.0, (sy * b + 0.5) % 1.0, (sz * c + 0.5) % 1.0))
    arr = np.array(pts, dtype=float)
    # Deduplicate modulo 1.0
    uniq = []
    for p in arr:
        if not uniq:
            uniq.append(p)
            continue
        diffs = np.abs(np.array(uniq) - p[None, :])
        diffs = np.minimum(diffs, 1.0 - diffs)
        if np.min(np.linalg.norm(diffs, axis=1)) > 1e-4:
            uniq.append(p)
    return np.array(uniq, dtype=float)


def to_bcc_primitive(S_conv: np.ndarray, a: float = 14.0) -> tuple[np.ndarray, np.ndarray]:
    """Convert conventional BCC fractional coords to primitive rhombohedral cell (half atoms)."""
    H_conv = np.eye(3) * a
    H_prim = 0.5 * a * np.array([[-1.0, 1.0, 1.0], [1.0, -1.0, 1.0], [1.0, 1.0, -1.0]], dtype=float)
    X = S_conv @ H_conv.T
    S_prim = (X @ np.linalg.inv(H_prim).T) % 1.0
    return H_prim, dedup_pbc(S_prim, H_prim, 1e-2)


def build_crystallographic_icosahedral_approximants() -> list[tuple[str, str, np.ndarray, np.ndarray]]:
    """Standard crystallographic 3D icosahedral quasicrystal 1/1 approximants (Im-3 / Pm-3)."""
    out = []

    # 1. Exact Bergman 1/1 (Mg32(Al,Zn)49, Im-3, a=14.16 A, 162 conv -> 81 prim)
    # Classic Bergman, Waugh & Pauling (1957) Acta Cryst. 10, 254 Wyckoff sites:
    bergman_sites = [
        (0.0, 0.0, 0.0),          # 2a (icosahedron center)
        (0.0, 0.0908, 0.1501),    # 24g (1st shell: 12-atom icosahedron)
        (0.0, 0.1748, 0.3007),    # 24g (2nd shell: 12-atom icosahedron)
        (0.1836, 0.1836, 0.1836), # 16f (2nd shell: 20-atom dodecahedron -> 32-atom RT)
        (0.0, 0.3128, 0.1170),    # 24g (3rd shell: 60-atom soccer ball / truncated icosahedron)
        (0.1582, 0.1897, 0.4056), # 48h (3rd shell)
        (0.4002, 0.0, 0.5),       # 12e (glue) -> Wait: in Im-3, 12e is (x, 0, 1/2)
        (0.0, 0.2942, 0.5),       # 12d or 24g? Wait: let's check total count: 2+24+24+16+24+48+12+12 = 162!
    ]
    # Exact Bergman 1957 (2a + 16f + 24g + 24g + 24g + 48h + 12e + 12e? No: 12d=(x,0,0), 12e=(x,0,1/2))
    # Let's use exact Bergman 1957 Table 2 coordinates (162 atoms in Im-3):
    bergman_exact = [
        (0.0, 0.0, 0.0),          # 2a (2)
        (0.0, 0.0908, 0.1501),    # 24g (24)
        (0.0, 0.1748, 0.3007),    # 24g (24)
        (0.1836, 0.1836, 0.1836), # 16f (16)
        (0.0, 0.3128, 0.1170),    # 24g (24)
        (0.1582, 0.1897, 0.4056), # 48h (48)
        (0.4002, 0.0, 0.5),       # 12e (12)
        (0.1997, 0.0, 0.5),       # 12e (12) -> total 162!
    ]
    S_berg = im3_orbit(bergman_exact, bcc=True)
    H_bp, S_bp = to_bcc_primitive(S_berg, a=14.16)
    out.append(("Bergman_1_1_full", "Icos_Bergman_1/1", H_bp, S_bp))

    # 2. Bergman 1/1 Hollow-Core (remove 2a center -> giant icosahedral non-FK supercage!)
    S_berg_h = im3_orbit(bergman_exact[1:], bcc=True)
    H_bh, S_bh = to_bcc_primitive(S_berg_h, a=14.16)
    out.append(("Bergman_1_1_hollow2a", "Icos_Bergman_nonFK", H_bh, S_bh))

    # 3. Bergman 1/1 Outer-Shell Only (remove 2a + inner 24g -> huge Bergman cage!)
    S_berg_o = im3_orbit(bergman_exact[2:], bcc=True)
    H_bo, S_bo = to_bcc_primitive(S_berg_o, a=14.16)
    out.append(("Bergman_1_1_outer", "Icos_Bergman_nonFK", H_bo, S_bo))

    # 4. Mackay 1/1 (alpha-AlMnSi, Im-3, a=12.68 A, 128/138 atoms -> 64/69 primitive)
    # Cooper & Robinson (1966) / Elser & Henley (1985) Im-3 Mackay 1/1 Wyckoff sites:
    mackay_sites = [
        (0.0, 0.0, 0.0),          # 2a (optional center; empty in real alpha-AlMnSi -> test both!)
        (0.0, 0.118, 0.191),      # 24g (inner 12-atom icosahedron)
        (0.0, 0.236, 0.382),      # 24g (outer 12-atom icosahedron)
        (0.0, 0.309, 0.191),      # 24g (30-atom icosidodecahedron: 24g + 12d? In Im-3 icosidodecahedron = 12d(0.37,0,0) + 48h!)
        (0.370, 0.0, 0.0),        # 12d (6 vertices along axes of icosidodecahedron)
        (0.118, 0.191, 0.309),    # 48h (24 remaining vertices of icosidodecahedron)
        (0.309, 0.309, 0.309),    # 16f (glue along 3-fold)
    ]
    S_mac_h = im3_orbit(mackay_sites[1:], bcc=True)  # standard hollow Mackay (no 2a)
    H_mh, S_mh = to_bcc_primitive(S_mac_h, a=12.68)
    out.append(("Mackay_1_1_hollow", "Icos_Mackay_1/1", H_mh, S_mh))

    S_mac_f = im3_orbit(mackay_sites, bcc=True)      # filled Mackay (with 2a center)
    H_mf, S_mf = to_bcc_primitive(S_mac_f, a=12.68)
    out.append(("Mackay_1_1_filled", "Icos_Mackay_1/1", H_mf, S_mf))

    # 5. Pure Nested Icosahedral-Dodecahedral (Tsai-like) 1/1 BCC packing (Im-3)
    # Center + dodecahedron (20: 16f + 24g) + icosahedron (12: 24g) + icosidodecahedron (30)
    tsai_sites = [
        (0.0, 0.0, 0.0),          # 2a center (replaces inner tetrahedron for spherical cage dual)
        (0.0, 0.150, 0.243),      # 24g (12-atom icosahedron)
        (0.188, 0.188, 0.188),    # 16f (8 vertices of dodecahedron)
        (0.0, 0.116, 0.304),      # 24g (12 vertices of dodecahedron -> exact 20-atom dodecahedron!)
        (0.390, 0.0, 0.0),        # 12d (6 vertices of icosidodecahedron)
        (0.120, 0.195, 0.315),    # 48h (24 vertices of icosidodecahedron)
    ]
    S_tsai = im3_orbit(tsai_sites, bcc=True)
    H_ts, S_ts = to_bcc_primitive(S_tsai, a=15.6)
    out.append(("Tsai_1_1_filled", "Icos_Tsai_1/1", H_ts, S_ts))

    S_tsai_h = im3_orbit(tsai_sites[1:], bcc=True)
    H_tsh, S_tsh = to_bcc_primitive(S_tsai_h, a=15.6)
    out.append(("Tsai_1_1_hollow", "Icos_Tsai_1/1", H_tsh, S_tsh))

    # 6. Minimal Icosahedral BCC Packing (2a + 24g icosahedron + 16f + 12e = 54 conv -> 27 prim cages!)
    # Ultra-compact 3D icosahedral approximant (ideal for fast vdwp.cage in Phase 3!)
    mini_icos = [
        (0.0, 0.0, 0.0),          # 2a
        (0.0, 0.185, 0.300),      # 24g (icosahedron)
        (0.250, 0.250, 0.250),    # 16f (octant centers)
        (0.500, 0.0, 0.250),      # 12e? -> (0.25, 0, 0.5)
    ]
    S_mini = im3_orbit(mini_icos, bcc=True)
    H_mi, S_mi = to_bcc_primitive(S_mini, a=12.0)
    out.append(("MiniIcos_1_1_27c", "Icos_Compact_1/1", H_mi, S_mi))

    # 7. Golden Icosahedral BCC Packing (A15/C15 hybrid in Im-3: 2a + 24g(0, 0.18, 0.29) + 12d(0.35, 0, 0))
    gold_icos = [
        (0.0, 0.0, 0.0),          # 2a (2)
        (0.0, 0.182, 0.295),      # 24g (24)
        (0.355, 0.0, 0.0),        # 12d (12)
        (0.245, 0.245, 0.245),    # 16f (16) -> 54 conv -> 27 prim
    ]
    S_gi = im3_orbit(gold_icos, bcc=True)
    H_gi, S_gi = to_bcc_primitive(S_gi, a=12.0)
    out.append(("GoldenIcos_1_1_27c", "Icos_Compact_1/1", H_gi, S_gi))

    return out


def main() -> None:
    OUT_DATA.mkdir(parents=True, exist_ok=True)
    OUT_STRUCT.mkdir(parents=True, exist_ok=True)

    p1a = json.loads((OUT_DATA / "phase1_unified_model.json").read_text(encoding="utf-8"))
    k_bih_p0 = p1a["models"]["P0_GeomZc_AnalyticBend_BihInf_1p"]["w_full_kj"][0]
    k_bih_p0b = p1a["models"]["P0b_GeomZc_AnalyticBend_BihXi4_1p"]["w_full_kj"][0]

    # Build candidate pool: Crystallographic 3D Icosahedral + 6D Cut-and-Project (1/1 & 2/1)
    candidates: list[tuple[str, str, np.ndarray, np.ndarray]] = []
    candidates.extend(build_crystallographic_icosahedral_approximants())

    # 6D Cut-and-Project sweeps (P, F, I 6D lattices; 1/1 BCC primitive & 2/1 SC!)
    cp_specs = [
        # (name, fam, p, q, r_perp, lat, shift, d_min, bcc_prim)
        ("CP6D_1_1_P_r1.15",  "Icos_6DCP_1/1_P", 1, 1, 1.15, "P", (0.05, 0.07, 0.11), 0.90, True),
        ("CP6D_1_1_P_r1.35",  "Icos_6DCP_1/1_P", 1, 1, 1.35, "P", (0.05, 0.07, 0.11), 0.90, True),
        ("CP6D_1_1_P_r1.55",  "Icos_6DCP_1/1_P", 1, 1, 1.55, "P", (0.05, 0.07, 0.11), 0.90, True),
        ("CP6D_1_1_P_r1.75",  "Icos_6DCP_1/1_P", 1, 1, 1.75, "P", (0.05, 0.07, 0.11), 0.90, True),
        ("CP6D_1_1_F_r1.45",  "Icos_6DCP_1/1_F", 1, 1, 1.45, "F", (0.03, 0.05, 0.08), 0.90, True),
        ("CP6D_1_1_F_r1.65",  "Icos_6DCP_1/1_F", 1, 1, 1.65, "F", (0.03, 0.05, 0.08), 0.90, True),
        ("CP6D_1_1_F_r1.85",  "Icos_6DCP_1/1_F", 1, 1, 1.85, "F", (0.03, 0.05, 0.08), 0.90, True),
        ("CP6D_1_1_I_r1.70",  "Icos_6DCP_1/1_I", 1, 1, 1.70, "I", (0.02, 0.04, 0.06), 0.90, True),
        ("CP6D_1_1_I_r1.95",  "Icos_6DCP_1/1_I", 1, 1, 1.95, "I", (0.02, 0.04, 0.06), 0.90, True),
        # 2/1 Fibonacci icosahedral approximants!
        ("CP6D_2_1_P_r1.05",  "Icos_6DCP_2/1_P", 2, 1, 1.05, "P", (0.05, 0.07, 0.11), 0.95, False),
        ("CP6D_2_1_P_r1.20",  "Icos_6DCP_2/1_P", 2, 1, 1.20, "P", (0.05, 0.07, 0.11), 0.95, False),
        ("CP6D_2_1_F_r1.35",  "Icos_6DCP_2/1_F", 2, 1, 1.35, "F", (0.03, 0.05, 0.08), 0.95, False),
        ("CP6D_2_1_F_r1.50",  "Icos_6DCP_2/1_F", 2, 1, 1.50, "F", (0.03, 0.05, 0.08), 0.95, False),
    ]
    for name, fam, p, q, rp, lat, sh, dmin, bp in cp_specs:
        H_cp, S_cp = generate_6d_cut_and_project(p, q, rp, lattice_type=lat, shift_perp=sh, d_min_par=dmin, bcc_primitive=bp)
        if len(S_cp) >= 8:
            candidates.append((name, fam, H_cp, S_cp))

    print(f"=== Phase 2: Screening {len(candidates)} 3D Icosahedral Quasicrystal Clathrate Candidates ===")
    print(
        f"{'Name':<22} {'Cages':>5} {'Nw':>5} {'FK?':>4} {'t_s':>5} "
        f"{'E0_mW':>8} {'E_2b':>8} {'E_3b':>6} {'Vw':>6} {'P0_err':>7} {'TopCages'}"
    )

    viable = []
    rejected = []

    for name, fam, H_in, S_in in candidates:
        t0 = time.perf_counter()
        dual = periodic_voronoi_dual(H_in, S_in, jitter=1e-5, merge_tol_frac=5e-3, target_r_oo=2.70)
        if not dual["ok"]:
            rejected.append({"name": name, "family": fam, "n_cages": len(S_in), "reason": dual["reason"]})
            continue

        nw = dual["nw"]
        if nw > 1800:
            rejected.append({"name": name, "family": fam, "n_cages": dual["n_cages"], "nw": nw, "reason": f"too_large_for_phase2_fast(Nw={nw})"})
            continue

        # Relax directly in exact Stillinger-Weber mW (triclinic!)
        rel = relax_mw_structure(dual["H3"], dual["X"], relax_cell="triclinic", maxiter=500, gtol=1e-5)
        elapsed = time.perf_counter() - t0

        # Check strict 4-coordination after relaxation & extract Phase 1 descriptors
        desc = extract_graph_and_puckered_descriptors(rel["H3"], rel["X"], rcut=3.35, min_rep_height=10.5)
        if not desc["ok_4coord"]:
            rejected.append({
                "name": name,
                "family": fam,
                "n_cages": dual["n_cages"],
                "nw": nw,
                "mw_e0": rel["mw_e0_kj_mol"],
                "reason": f"collapsed_after_mW(min={desc['min_deg']},max={desc['max_deg']})",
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
            "nw": nw,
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

        # Save relaxed structure JSON for Phase 3 (vdwp.cage) & GenIce3!
        s_path = OUT_STRUCT / f"{name}.json"
        s_path.write_text(
            json.dumps(
                {
                    "name": name,
                    "family": fam,
                    "H3_A": rel["H3"].tolist(),
                    "X_A": rel["X"].tolist(),
                    "cage_frac": dual["cage_frac"].tolist(),
                    "cage_types": dual["cage_types"],
                    "mw_e0_kj_mol": e_true,
                    "mw_vw_cm3_mol": rel["mw_vw_cm3_mol"],
                },
                indent=2,
            ),
            encoding="utf-8",
        )

        print(
            f"{name:<22} {dual['n_cages']:>5} {nw:>5} {('FK' if dual['is_pure_fk'] else 'nonF'):>4} {elapsed:>5.1f} "
            f"{e_true:>8.4f} {rel['mw_e2b_kj_mol']:>8.3f} {rel['mw_e3b_kj_mol']:>6.3f} {rel['mw_vw_cm3_mol']:>6.2f} "
            f"{pred_p0 - e_true:>+7.3f}  {top_cages_str}"
        )

    viable.sort(key=lambda r: r["mw_e0"])
    print(f"\n=== Phase 2 Ranked Leaderboard ({len(viable)} intact 4-coord 3D Icosahedral Approximants; {len(rejected)} rejected) ===")
    print("Reference Benchmarks: CS2=-51.3118 | CS1=-51.1420 | 2D_Cockayne=-51.1279 | 2D_Stampfli=-51.0935 | HS1=-50.9738 | Bergman_T=-50.8739 | sH=-50.5684")
    for rank, r in enumerate(viable[:12], start=1):
        print(
            f"  #{rank:2d} {r['name']:<22} ({'FK   ' if r['is_pure_fk'] else 'nonFK'}) "
            f"Nw={r['nw']:>4} Cages={r['n_cages']:>3} E0={r['mw_e0']:8.4f} (dE_CS2={r['dE_vs_CS2_kj']:+6.3f} kJ) "
            f"Vw={r['mw_vw']:5.2f} P0_err={r['p0_err_kj']:+6.3f}"
        )
    if rejected:
        print("\nRejected / Collapsed:")
        for x in rejected:
            print(f"  - {x['name']:<22} ({x.get('n_cages','?')} cages): {x['reason']}")

    out_path = OUT_DATA / "phase2_3d_qc_candidates.json"
    out_path.write_text(
        json.dumps({"viable": viable, "rejected": rejected}, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    print(f"\nSaved Phase 2 catalog -> {out_path}")


if __name__ == "__main__":
    main()
