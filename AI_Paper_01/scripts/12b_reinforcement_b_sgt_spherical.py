#!/usr/bin/env python3
"""Reinforcement B (Round 2): Compact Quasi-Spherical 273 K Liquid Screening for SGT!

Round 1 revealed that SGT's ultra-giant 20-hedron (4^3.5^6.6^11-type, R_inscr=5.28 A)
is nearly perfectly spherical (R_shell / R_inscr = 5.374 / 5.280 = 1.018), whereas HS3
(1.079) and DDR (1.089) are oblate/prolate. Round 2 targets 8 compact, quasi-spherical
real 273 K liquids (T_m <= 265 K) matched to SGT's spherical cavity:
  1. JP10     : exo-tetrahydrodicyclopentadiene (C10H16, Tm=194 K, Tc=698 K) — liquid adamantane isomer!
  2. 2233TMP  : 2,2,3,3-tetramethylpentane (C9H20, Tm=263.4 K, Tc=606.8 K)
  3. 2244TMP  : 2,2,4,4-tetramethylpentane (C9H20, Tm=206.1 K, Tc=570.6 K)
  4. 33DEP    : 3,3-diethylpentane (C9H20, Tm=232.0 K, Tc=610.9 K)
  5. 113TMCH  : 1,1,3-trimethylcyclohexane (C9H18, Tm=181.8 K, Tc=629.3 K)
  6. cC7H14   : cycloheptane (C7H14, Tm=265.1 K, Tc=604.2 K)
  7. PF22DMB  : perfluoro-2,2-dimethylbutane (C6F14, Tm=160 K, Tc=450.0 K) — perfluorinated 22DMB!
  8. PF2MP    : perfluoro-2-methylpentane (C6F14, Tm=154.2 K, Tc=455.8 K)

Evaluates full 6D `vdwp.cage` + PR-EOS/VLE across all 9 crystals (with corrected 4-cage
38-vertex NON) under BOTH mW-anchored and direct TIP4P/Ice empty-lattice energies!

Outputs:
  - AI_Paper_01/data/reinforcement_b_sgt_spherical.json
"""

from __future__ import annotations

import importlib.util
import json
import logging
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

logging.disable(logging.INFO)

ROOT = Path(__file__).resolve().parent.parent
EXT = ROOT / "references" / "_external"
sys.path.insert(0, str(EXT / "vdwp"))
sys.path.insert(0, str(EXT / "M2026D" / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import numpy as np
from scipy.optimize import minimize

from vdwp import chempot, eos, physconst as pc, reference
from vdwp.cage import RigidMolecule, build_cage_potential_field, build_rigid_molecule, integrate_cage
from vdwp.models import GuestParams, SI_PP72
from brch.halocarbons import ATOM_OPLS, BOND_C_SP3
from mw_relax import genice3_oxygen_cell, relax_mw_structure

_spec10 = importlib.util.spec_from_file_location("p3_cage", str(ROOT / "scripts" / "10_phase3_cage_library_6d.py"))
assert _spec10 is not None and _spec10.loader is not None
p3_cage = importlib.util.module_from_spec(_spec10)
_spec10.loader.exec_module(p3_cage)

_spec12 = importlib.util.spec_from_file_location("rb1", str(ROOT / "scripts" / "12_reinforcement_b_sgt_liquids.py"))
assert _spec12 is not None and _spec12.loader is not None
rb1 = importlib.util.module_from_spec(_spec12)
_spec12.loader.exec_module(rb1)

OUT_DATA = ROOT / "data"
TEMPERATURES_K = [250.0, 260.0, 273.15, 285.0]
CRYSTAL_COMPETITORS = ["CS2", "CS1", "TS1", "HS1", "sV", "HS3", "NON", "DDR", "SGT"]
HELPER_GASES = ["CH4", "Ar", "N2", "CO2", "Xe", "C2H6"]

# Direct TIP4P/Ice 0 K empty-lattice shifts (dU0_T4 - dE_mW) from Part A1 GROMACS:
DIRECT_T4_SHIFTS = {
    "CS2": 0.0,
    "CS1": 0.0,
    "TS1": 0.0,
    "HS1": 0.0,
    "sV":  0.0,
    "HS3": +0.7561 - 0.7434,
    "NON": +0.9470 - 1.7326,
    "DDR": 0.0,
    "SGT": +1.8301 - 2.3336,
}


# ---------------------------------------------------------------------------
# 1. Exact Molecular Builders for 8 Compact Spherical 273 K Liquids
# ---------------------------------------------------------------------------

def _relax_carbon_skeleton(x0: np.ndarray, edges: list[tuple[int, int]], r0: float = 1.540) -> list[np.ndarray]:
    """Optimize a strained polycyclic carbon skeleton to exact C-C bond lengths & tetrahedral angles."""
    n = len(x0)
    adj: list[list[int]] = [[] for _ in range(n)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    angles = []
    for j in range(n):
        nb = adj[j]
        for a in range(len(nb)):
            for b in range(a + 1, len(nb)):
                angles.append((nb[a], j, nb[b]))
    bonded = {tuple(sorted(e)) for e in edges}

    def energy(flat: np.ndarray) -> float:
        X = flat.reshape(n, 3)
        E = 0.0
        for i, j in edges:
            d = float(np.linalg.norm(X[j] - X[i]))
            E += 500.0 * (d - r0) ** 2
        for i, j, k in angles:
            v1 = X[i] - X[j]
            v2 = X[k] - X[j]
            c = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12))
            E += 30.0 * (c + 1.0 / 3.0) ** 2
        for i in range(n):
            for j in range(i + 1, n):
                if (i, j) not in bonded:
                    d = float(np.linalg.norm(X[j] - X[i]))
                    if d < 2.25:
                        E += 200.0 * (2.25 - d) ** 2
        return E

    res = minimize(energy, x0.ravel(), method="BFGS", options={"maxiter": 400})
    X_opt = res.x.reshape(n, 3)
    X_opt -= np.mean(X_opt, axis=0)
    # Sanity check bond lengths
    for i, j in edges:
        d = float(np.linalg.norm(X_opt[j] - X_opt[i]))
        assert 1.48 <= d <= 1.60, f"Strained C-C bond ({i},{j}) = {d:.3f} A"
    return [X_opt[i] for i in range(n)]


def _build_jp10() -> RigidMolecule:
    """exo-tetrahydrodicyclopentadiene (JP-10, exo-tricyclo[5.2.1.0^2,6]decane, C10H16, Tm=194 K)."""
    # 0..6: norbornane (0=C1, 1=C2, 2=C3, 3=C4, 4=C5, 5=C6, 6=C7-bridge)
    # 7..9: exo-fused cyclopentane ring attached to C2(1) and C3(2): C2-C8-C9-C10-C3
    x0 = np.array([
        [-1.15,  0.00,  0.00],  # 0: C1 (bridgehead)
        [-0.77, +1.25, -0.45],  # 1: C2 (exo fusion)
        [+0.77, +1.25, -0.45],  # 2: C3 (exo fusion)
        [+1.15,  0.00,  0.00],  # 3: C4 (bridgehead)
        [+0.77, -1.25, -0.45],  # 4: C5
        [-0.77, -1.25, -0.45],  # 5: C6
        [ 0.00,  0.00, +1.05],  # 6: C7 (methano bridge)
        [-1.25, +2.60, +0.05],  # 7: C8 (exo)
        [ 0.00, +3.45, +0.35],  # 8: C9 (exo tip)
        [+1.25, +2.60, +0.05],  # 9: C10 (exo)
    ], dtype=float)
    edges = [
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0),
        (0, 6), (3, 6),
        (1, 7), (7, 8), (8, 9), (9, 2),
    ]
    carbons = _relax_carbon_skeleton(x0, edges, r0=1.540)
    return rb1._build_from_carbon_graph("JP10", carbons, edges, el="H", symm=1)


def _build_cc7h14() -> RigidMolecule:
    """Twist-chair cycloheptane (C7H14, Tm=265.1 K)."""
    pts = []
    for k in range(7):
        phi = 2.0 * math.pi * k / 7.0
        z = 0.45 * math.cos(2.0 * phi)
        pts.append([1.75 * math.cos(phi), 1.75 * math.sin(phi), z])
    edges = [(i, (i + 1) % 7) for i in range(7)]
    carbons = _relax_carbon_skeleton(np.array(pts, dtype=float), edges, r0=1.535)
    return rb1._build_from_carbon_graph("cC7H14", carbons, edges, el="H", symm=2)


def _build_2233tmp() -> RigidMolecule:
    """2,2,3,3-tetramethylpentane (C9H20, Tm=263.4 K)."""
    r = 1.529
    u1, u2, u3, u4 = rb1._tet_basis()
    # C2=0, C3=r*u3; C2 has 3 methyls (u1,u2,u4); C3 has 2 methyls (-u1,-u2) + ethyl (-u4 -> C4, C4+u3 -> C5)
    c2 = np.zeros(3)
    c3 = r * u3
    c4 = c3 - r * u4
    c5 = c4 + r * u1
    carbons = [c2, c3, r * u1, r * u2, r * u4, c3 - r * u1, c3 - r * u2, c4, c5]
    edges = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5), (1, 6), (1, 7), (7, 8)]
    return rb1._build_from_carbon_graph("2233TMP", carbons, edges, el="H", symm=1)


def _build_2244tmp() -> RigidMolecule:
    """2,2,4,4-tetramethylpentane (C9H20, Tm=206.1 K)."""
    r = 1.529
    u1, u2, u3, u4 = rb1._tet_basis()
    # Central CH2 C3 at 0; C2 at r*u1 (t-Bu: -u2,-u3,-u4); C4 at r*u2 (t-Bu: -u1,-u3,-u4)
    c3 = np.zeros(3)
    c2 = r * u1
    c4 = r * u2
    carbons = [
        c3, c2, c4,
        c2 - r * u2, c2 - r * u3, c2 - r * u4,
        c4 - r * u1, c4 - r * u3, c4 - r * u4,
    ]
    edges = [(0, 1), (0, 2), (1, 3), (1, 4), (1, 5), (2, 6), (2, 7), (2, 8)]
    return rb1._build_from_carbon_graph("2244TMP", carbons, edges, el="H", symm=2)


def _build_33dep() -> RigidMolecule:
    """3,3-diethylpentane (tetraethylmethane, C9H20, Tm=232.0 K)."""
    r = 1.529
    u1, u2, u3, u4 = rb1._tet_basis()
    c0 = np.zeros(3)
    # 4 CH2 along u1,u2,u3,u4; each terminal CH3 staggered outward along -u_next (D2d compact sphere!)
    c1, c2, c3, c4 = r * u1, r * u2, r * u3, r * u4
    carbons = [
        c0, c1, c2, c3, c4,
        c1 - r * u2, c2 - r * u1, c3 - r * u4, c4 - r * u3,
    ]
    edges = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5), (2, 6), (3, 7), (4, 8)]
    return rb1._build_from_carbon_graph("33DEP", carbons, edges, el="H", symm=4)


def _build_113tmch() -> RigidMolecule:
    """1,1,3-trimethylcyclohexane (C9H18, Tm=181.8 K)."""
    carbons, edges, (u1, u2, u3, u4) = rb1._chair_c6_skeleton(1.529)
    # C1 (idx 0): axial u3 + equatorial u4; C3 (idx 2): equatorial u1
    return rb1._build_from_carbon_graph("113TMCH", carbons, edges, el="H", symm=1, extra_cx3=[(0, u3), (0, u4), (2, u1)])


def _build_pf22dmb() -> RigidMolecule:
    """Perfluoro-2,2-dimethylbutane (C6F14, Tm~160 K, Tc~450 K) — perfluorinated 22DMB!"""
    r = 1.535
    u1, u2, u3, u4 = rb1._tet_basis()
    c2 = np.zeros(3)
    c3 = r * u3
    c4 = c3 - r * u1
    carbons = [c2, r * u1, r * u2, r * u4, c3, c4]
    edges = [(0, 1), (0, 2), (0, 3), (0, 4), (4, 5)]
    return rb1._build_from_carbon_graph("PF22DMB", carbons, edges, el="F", symm=1)


def _build_pf2mp() -> RigidMolecule:
    """Perfluoro-2-methylpentane (C6F14, Tm=154.2 K, Tc=455.8 K)."""
    r = 1.535
    u1, u2, u3, u4 = rb1._tet_basis()
    c2 = np.zeros(3)
    c1 = r * u1
    c6 = r * u2
    c3 = r * u3
    c4 = c3 - r * u1
    c5 = c4 + r * u3
    carbons = [c2, c1, c6, c3, c4, c5]
    edges = [(0, 1), (0, 2), (0, 3), (3, 4), (4, 5)]
    return rb1._build_from_carbon_graph("PF2MP", carbons, edges, el="F", symm=1)


def build_spherical_library() -> tuple[dict[str, RigidMolecule], dict[str, dict]]:
    specs = [
        ("JP10",    _build_jp10(),    194.0, 698.00, 3.600, 0.350, "tricyclic_adamantane_isomer"),
        ("2233TMP", _build_2233tmp(), 263.4, 606.79, 2.752, 0.312, "globular_alkane"),
        ("2244TMP", _build_2244tmp(), 206.1, 570.60, 2.410, 0.326, "globular_alkane"),
        ("33DEP",   _build_33dep(),   232.0, 610.90, 2.690, 0.334, "globular_alkane"),
        ("113TMCH", _build_113tmch(), 181.8, 629.30, 4.060, 0.293, "cycloalkane"),
        ("cC7H14",  _build_cc7h14(),  265.1, 604.20, 3.820, 0.243, "cycloalkane"),
        ("PF22DMB", _build_pf22dmb(), 160.0, 450.00, 1.920, 0.415, "globular_perfluoroalkane"),
        ("PF2MP",   _build_pf2mp(),   154.2, 455.80, 1.920, 0.441, "globular_perfluoroalkane"),
    ]
    mols, meta = {}, {}
    for code, mol, tm, tc, pc_mpa, om, fam in specs:
        assert abs(float(np.sum(mol.charge_e))) < 1e-10
        pos = mol.coords_aa
        dmat = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=2)
        np.fill_diagonal(dmat, 99.0)
        d_min = float(np.min(dmat))
        assert d_min > 1.05, f"{code}: clash d_min={d_min:.3f}"
        mols[code] = mol
        meta[code] = {
            "kind": "real_liquid_spherical", "family": fam,
            "tm_k": tm, "tc_k": tc, "pc_mpa": pc_mpa, "omega": om,
            "n_sites": int(mol.n_sites), "max_site_radius_aa": round(float(mol.max_site_radius_aa), 3),
            "min_atom_dist_aa": round(d_min, 3),
        }
    return mols, meta


def worker_framework(task: dict) -> dict:
    t0 = time.perf_counter()
    name = task["name"]
    H3_mw = np.array(task["H3_mw"], dtype=float)
    X_mw = np.array(task["X_mw"], dtype=float)
    orbits = task["orbits"]
    mols, _ = build_spherical_library()

    rep_fracs = np.array([o["rep_frac"] for o in orbits], dtype=float)
    rep_labels = [o["orbit_id"] for o in orbits]
    lattices = [
        p3_cage.build_depolarized_tip4pice_lattice(name, H3_mw, X_mw, rep_fracs, rep_labels, seed=100 + s)
        for s in range(2)
    ]

    orbit_results = []
    for oi, orb in enumerate(orbits):
        fields = []
        for lat in lattices:
            env = p3_cage.extract_general_cage_environment(lat, oi, z_wall=orb["z_wall"])
            hw = min(max(env.min_wall_radius_aa - 0.30, env.wall_bbox_max_aa - 0.40, 2.5), 6.00)
            sp = 0.16 if hw <= 4.6 else 0.18
            fields.append(build_cage_potential_field(env, spacing_aa=sp, half_width_aa=hw, lj_cutoff_aa=14.0))

        guest_f_by_T = {f"{T:.2f}": {} for T in TEMPERATURES_K}
        for gcode, mol in mols.items():
            if mol.max_site_radius_aa >= fields[0].half_width_aa - 0.08 or (mol.max_site_radius_aa + 1.25 > fields[0].wall_radius_aa + 0.75):
                for T in TEMPERATURES_K:
                    guest_f_by_T[f"{T:.2f}"][gcode] = 1e6
                continue
            f_seeds = {T: [] for T in TEMPERATURES_K}
            for s_idx, fld in enumerate(fields):
                hist = integrate_cage(fld, mol, n_voxels_per_axis=6, stage1_pow2=5, target_stage2_samples=16384, n_replicates=4, seed=2026 + 17 * s_idx)
                for T in TEMPERATURES_K:
                    fv, _ = hist.free_energy(T)
                    f_seeds[T].append(fv if math.isfinite(fv) else 1e6)
            for T in TEMPERATURES_K:
                vals = np.array(f_seeds[T], dtype=float)
                if np.all(vals >= 1e5):
                    f_ens = 1e6
                else:
                    beta = 1.0 / (0.00831446261815324 * T)
                    vmin = float(np.min(vals))
                    f_ens = vmin - (1.0 / beta) * math.log(float(np.mean(np.exp(-beta * (vals - vmin)))))
                guest_f_by_T[f"{T:.2f}"][gcode] = round(f_ens, 4)

        orbit_results.append({
            "orbit_id": orb["orbit_id"], "count": orb["count"],
            "alpha_per_water": orb["count"] / task["nw"],
            "r_inscr_mean_A": orb["r_inscr_mean_A"], "r_shell_mean_A": orb["r_shell_mean_A"],
            "z_wall": orb["z_wall"], "f_by_T": guest_f_by_T,
        })
    return {"name": name, "elapsed_s": round(time.perf_counter() - t0, 2), "orbits": orbit_results}


def main() -> None:
    t0 = time.perf_counter()
    mols, new_meta = build_spherical_library()
    print("=== Reinforcement B (Round 2): 8 Compact Quasi-Spherical 273 K Liquids ===")
    for code, m in new_meta.items():
        print(f"  {code:<8} ({m['family']:<27}): Tm={m['tm_k']:5.1f}K, Tc={m['tc_k']:6.2f}K, R_max={m['max_site_radius_aa']:.3f}A, d_min={m['min_atom_dist_aa']:.2f}A")

    base = json.loads((OUT_DATA / "phase3_cage_free_energies_6d.json").read_text())
    non_true = json.loads(Path("/tmp/non_true_38v.json").read_text())
    base_fws = {fw["name"]: fw for fw in base["frameworks"] if fw["name"] in CRYSTAL_COMPETITORS}

    tasks = []
    for cname in CRYSTAL_COMPETITORS:
        H0, X0 = genice3_oxygen_cell(cname, min_height_A=10.5)
        rel = relax_mw_structure(H0, X0, relax_cell="triclinic", maxiter=500)
        if cname == "NON":
            orbits = [{
                "orbit_id": "O1_R4.44_38v", "count": 4, "r_inscr_mean_A": 4.439,
                "r_shell_mean_A": 5.437, "z_wall": 38, "rep_frac": [0.0, 0.0, 0.5],
            }]
        else:
            cages = p3_cage.find_voronoi_cages(rel["H3"], rel["X"], r_min_A=3.15, merge_tol=1.80)
            orbits = p3_cage.cluster_cages_into_orbits(cages, max_orbits=8, tol_r=0.02 if cname == "TS1" else 0.08)
        tasks.append({"name": cname, "nw": rel["nat"], "H3_mw": rel["H3"].tolist(), "X_mw": rel["X"].tolist(), "orbits": orbits})

    tasks.sort(key=lambda t: -len(t["orbits"]))
    new_res = {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(worker_framework, t): t["name"] for t in tasks}
        for fut in as_completed(futs):
            r = fut.result()
            new_res[r["name"]] = r
            f273 = r["orbits"][-1]["f_by_T"]["273.15"]
            print(f"  DONE {r['name']:<5} ({r['elapsed_s']:5.1f}s) | JP10={f273['JP10']:6.1f} PF22DMB={f273['PF22DMB']:6.1f} 2233TMP={f273['2233TMP']:6.1f} 33DEP={f273['33DEP']:6.1f}", flush=True)

    # Merge into competition frameworks (with corrected NON)
    fws = {}
    for cname in CRYSTAL_COMPETITORS:
        c = json.loads(json.dumps(base_fws[cname]))
        if cname == "NON":
            c["n_cages"] = 4
            c["orbits"] = [json.loads(json.dumps(non_true))]
        for od, os in zip(c["orbits"], new_res[cname]["orbits"]):
            for tk in os["f_by_T"]:
                od["f_by_T"][tk].update(os["f_by_T"][tk])
        fws[cname] = c

    print("\n=== Giant-Cage 6D Free Energies f_cage(273.15 K) [kJ/mol] ===")
    print(f"  {'Guest':<8} {'Tm':>5} {'Tc':>6} {'Rmax':>5} | {'HS3(4.97)':>9} {'NON(38v)':>9} {'DDR(5.00)':>9} {'SGT(5.28)':>9}")
    cage_tbl = {}
    for g in new_meta:
        vals = {fw: fws[fw]["orbits"][-1]["f_by_T"]["273.15"][g] for fw in ("HS3", "NON", "DDR", "SGT")}
        cage_tbl[g] = vals
        print(f"  {g:<8} {new_meta[g]['tm_k']:5.1f} {new_meta[g]['tc_k']:6.1f} {new_meta[g]['max_site_radius_aa']:5.2f} | {vals['HS3']:9.2f} {vals['NON']:9.2f} {vals['DDR']:9.2f} {vals['SGT']:9.2f}")

    all_meta = {**base["guests"], **new_meta}
    eos_objs = {c: GuestParams(name=c, a=0.0, sigma=3.5, eps_k=150.0, Tc=float(all_meta[c]["tc_k"]), Pc=float(all_meta[c]["pc_mpa"])*1e6, omega=float(all_meta[c]["omega"])) for c in HELPER_GASES + list(new_meta.keys())}
    cs1 = fws["CS1"]

    def mu_e(fw, P_pa, mode):
        sh = DIRECT_T4_SHIFTS[fw["name"]] if mode == "direct_t4" else 0.0
        return fw["mu_e_273_5mpa"] + sh + fw["t4_vw_cm3"] * (P_pa - 5e6) * 1e-9

    def mu_w(T, P_pa):
        return mu_e(cs1, P_pa, "mw") - reference.delta_mu_beta_water(T, P_pa, SI_PP72, water_phase="auto")

    def dmu_occ(fw, T_key, T, gcodes, mu_arr):
        rt = pc.NkB * T; beta = 1.0 / rt
        tot = np.zeros(mu_arr.shape[0])
        for orb in fw["orbits"]:
            fvec = np.array([orb["f_by_T"][T_key][g] for g in gcodes])
            exps = np.clip(beta * (mu_arr - fvec[None, :]), -200.0, 200.0)
            mm = np.maximum(0.0, np.max(exps, axis=1))
            tot += orb["alpha_per_water"] * (mm + np.log(np.exp(-mm) + np.sum(np.exp(exps - mm[:, None]), axis=1)))
        return -rt * tot

    results_out = {}
    for mode in ("mw", "direct_t4"):
        results_out[mode] = {}
        print(f"\n================ COMPETITION ({mode.upper()}) ================")
        for T in (273.15, 250.0):
            T_key = f"{T:.2f}"
            pure_sgt = []
            bin_sgt = []
            bin_hs3 = []
            for g in new_meta:
                best_p = (999.0, 0.0, "")
                for pb in (5.0, 50.0, 200.0, 500.0, 1000.0, 1500.0, 2000.0):
                    P_pa = pb * 1e5; mw = mu_w(T, P_pa)
                    fug, _, _ = eos.pr_eos_pure(T, P_pa, eos_objs[g])
                    mg = np.array([[chempot.ideal_gas_chemical_potential(T, max(float(fug), 1e-30))]])
                    phis = {s: float(mu_e(fws[s], P_pa, mode) + dmu_occ(fws[s], T_key, T, [g], mg)[0] - mw) for s in CRYSTAL_COMPETITORS}
                    bo = min(0.0, *(phis[s] for s in CRYSTAL_COMPETITORS if s != "SGT"))
                    gap = phis["SGT"] - bo
                    if gap < best_p[0]:
                        comp = "W" if bo == 0.0 else min((s for s in CRYSTAL_COMPETITORS if s != "SGT"), key=lambda s: phis[s])
                        best_p = (gap, pb, comp)
                pure_sgt.append({"guest": g, "tm_k": new_meta[g]["tm_k"], "gap_kj": round(best_p[0], 4), "P_bar": best_p[1], "vs": best_p[2]})

                for h in HELPER_GASES:
                    bs, bh = (999.0, 0.0, ""), (999.0, 0.0, "")
                    for pb in (10.0, 100.0, 500.0, 1500.0, 2000.0):
                        P_pa = pb * 1e5; mw = mu_w(T, P_pa)
                        try:
                            fc = eos.compute_binary_fluid_curve(T, P_pa, [eos_objs[h], eos_objs[g]], use_eos=True, n_pts=45)
                        except Exception:
                            continue
                        m1 = np.array([chempot.ideal_gas_chemical_potential(T, max(float(x), 1e-30)) for x in fc.f1])
                        m2 = np.array([chempot.ideal_gas_chemical_potential(T, max(float(x), 1e-30)) for x in fc.f2])
                        mm = np.column_stack([m1, m2])
                        phis = {s: mu_e(fws[s], P_pa, mode) + dmu_occ(fws[s], T_key, T, [h, g], mm) - mw for s in CRYSTAL_COMPETITORS}
                        for tgt, cur in (("SGT", bs), ("HS3", bh)):
                            oth = np.minimum.reduce([np.zeros_like(m1)] + [phis[s] for s in CRYSTAL_COMPETITORS if s != tgt])
                            gaps = phis[tgt] - oth
                            i = int(np.argmin(gaps))
                            if float(gaps[i]) < cur[0]:
                                comp = "W" if oth[i] == 0.0 else min((s for s in CRYSTAL_COMPETITORS if s != tgt), key=lambda s: float(phis[s][i]))
                                if tgt == "SGT": bs = (float(gaps[i]), pb, comp)
                                else: bh = (float(gaps[i]), pb, comp)
                    bin_sgt.append({"pair": f"{h}+{g}", "tm_k": new_meta[g]["tm_k"], "gap_kj": round(bs[0], 4), "P_bar": bs[1], "vs": bs[2]})
                    bin_hs3.append({"pair": f"{h}+{g}", "tm_k": new_meta[g]["tm_k"], "gap_kj": round(bh[0], 4), "P_bar": bh[1], "vs": bh[2]})

            pure_sgt.sort(key=lambda r: r["gap_kj"])
            bin_sgt.sort(key=lambda r: r["gap_kj"])
            bin_hs3.sort(key=lambda r: r["gap_kj"])
            print(f"  T={T:.2f}K SGT PURE TOP 5:")
            for r in pure_sgt[:5]:
                print(f"    {r['guest']:<8} (Tm={r['tm_k']:5.1f}K): gap={r['gap_kj']:+7.4f} kJ/mol @ {r['P_bar']:5.0f} bar (vs {r['vs']})")
            print(f"  T={T:.2f}K SGT BIN  TOP 3:", ", ".join(f"{r['pair']}:{r['gap_kj']:+.3f}@{int(r['P_bar'])}b(vs {r['vs']})" for r in bin_sgt[:3]))
            print(f"  T={T:.2f}K HS3 BIN  TOP 3:", ", ".join(f"{r['pair']}:{r['gap_kj']:+.3f}@{int(r['P_bar'])}b(vs {r['vs']})" for r in bin_hs3[:3]))
            results_out[mode][T_key] = {"sgt_pure": pure_sgt, "sgt_bin_top10": bin_sgt[:10], "hs3_bin_top10": bin_hs3[:10]}

    out = {
        "guests_meta": new_meta,
        "giant_cage_f_273K": cage_tbl,
        "frameworks_6d": {k: new_res[k]["orbits"] for k in CRYSTAL_COMPETITORS},
        "competition": results_out,
        "elapsed_s": round(time.perf_counter() - t0, 1),
    }
    p = OUT_DATA / "reinforcement_b_sgt_spherical.json"
    p.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Round-2 spherical liquid results ({out['elapsed_s']:.1f}s) -> {p}")


if __name__ == "__main__":
    main()
