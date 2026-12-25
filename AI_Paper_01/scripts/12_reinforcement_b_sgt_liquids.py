#!/usr/bin/env python3
"""Reinforcement B (AI_Paper_01 v2.0): True 273 K Liquid Ultra-Large Guest Screening for SGT!

Resolves NC2 of AI_Paper_01 by evaluating 10 verified 273.15 K liquid ultra-large
hydrocarbon and perfluorocarbon guests (T_m <= 248 K, sigma ~ 6.0-7.2 A) across all
9 crystalline clathrate frameworks (CS2, CS1, TS1, HS1, sV, HS3, NON, DDR, SGT)
using exact 6D `vdwp.cage` Sobol QMC integration + Peng-Robinson EOS + exact lower
convex-hull binary VLE (pure + 6 helper gases: CH4, Ar, N2, CO2, Xe, C2H6) at
T = 273.15 K and T = 250.0 K, plus +-0.20 kJ/mol empty-lattice sensitivity audits.

Outputs:
  - AI_Paper_01/data/reinforcement_b_sgt_liquids.json
"""

from __future__ import annotations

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

from vdwp import chempot, crystals as vdwp_crystals, eos, physconst as pc, reference
from vdwp.cage import (
    RigidMolecule,
    build_cage_potential_field,
    build_rigid_molecule,
    integrate_cage,
)
from vdwp.models import GuestParams, SI_PP72
from brch.halocarbons import ATOM_OPLS, BOND_C_SP3
from mw_relax import genice3_oxygen_cell, relax_mw_structure

# Reuse exact host builder and cage extraction from 10_phase3_cage_library_6d.py
import importlib.util

_spec10 = importlib.util.spec_from_file_location("p3_cage", str(ROOT / "scripts" / "10_phase3_cage_library_6d.py"))
assert _spec10 is not None and _spec10.loader is not None
p3_cage = importlib.util.module_from_spec(_spec10)
_spec10.loader.exec_module(p3_cage)

OUT_DATA = ROOT / "data"
TEMPERATURES_K = [250.0, 260.0, 273.15, 285.0]
P0_TIP4PICE_PA = 5.0e6
CRYSTAL_COMPETITORS = ["CS2", "CS1", "TS1", "HS1", "sV", "HS3", "NON", "DDR", "SGT"]
HELPER_GASES = ["CH4", "Ar", "N2", "CO2", "Xe", "C2H6"]


# ---------------------------------------------------------------------------
# 1. Exact Tetrahedral Geometry Builders (OPLS-AA All-Atom HC & Perfluorocarbons)
# ---------------------------------------------------------------------------

def _tet_basis() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Four exact unit tetrahedral vectors summing to zero."""
    u1 = np.array([math.sqrt(8.0 / 9.0), 0.0, -1.0 / 3.0])
    u2 = np.array([-math.sqrt(2.0 / 9.0), math.sqrt(2.0 / 3.0), -1.0 / 3.0])
    u3 = np.array([0.0, 0.0, 1.0])
    u4 = np.array([-math.sqrt(2.0 / 9.0), -math.sqrt(2.0 / 3.0), -1.0 / 3.0])
    return u1, u2, u3, u4


def _attach_cx3(
    sites: list,
    prefix: str,
    c_pos: np.ndarray,
    bond_dir: np.ndarray,
    el: str = "H",
    phi0: float = 0.0,
) -> None:
    """Attach a tetrahedral -CH3 or -CF3 group centered at c_pos along bond_dir."""
    u = bond_dir / np.linalg.norm(bond_dir)
    ref = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(u, ref)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    cm, cs, ce = ATOM_OPLS["C_sp3"]
    key = "H_sp3" if el == "H" else "F"
    xm, xs, xe = ATOM_OPLS[key]
    r_cx = BOND_C_SP3[el]
    q_x = +0.06 if el == "H" else -0.12
    sites.append((f"C_{prefix}", tuple(float(x) for x in c_pos), cm, cs, ce, -3.0 * q_x))
    cos_a = 1.0 / 3.0
    sin_a = math.sqrt(8.0 / 9.0)
    for k in range(3):
        phi = phi0 + 2.0 * math.pi * k / 3.0
        d = cos_a * u + sin_a * (math.cos(phi) * e1 + math.sin(phi) * e2)
        p = c_pos + r_cx * d
        sites.append((f"{el}_{prefix}{k+1}", tuple(float(x) for x in p), xm, xs, xe, q_x))


def _build_from_carbon_graph(
    name: str,
    carbons: list[np.ndarray],
    edges: list[tuple[int, int]],
    el: str = "H",
    symm: int = 1,
    extra_cx3: list[tuple[int, np.ndarray]] | None = None,
) -> RigidMolecule:
    """Given exact tetrahedral carbon skeleton + optional -CX3 attachments, saturate all valences with el in {H, F}."""
    r_cc = 1.535
    r_cx = BOND_C_SP3[el]
    cm, cs, ce = ATOM_OPLS["C_sp3"]
    key = "H_sp3" if el == "H" else "F"
    xm, xs, xe = ATOM_OPLS[key]
    q_x = +0.06 if el == "H" else -0.12

    adj: list[list[np.ndarray]] = [[] for _ in carbons]
    for i, j in edges:
        v = carbons[j] - carbons[i]
        v /= np.linalg.norm(v)
        adj[i].append(v)
        adj[j].append(-v)

    extra_map: dict[int, list[np.ndarray]] = {}
    if extra_cx3:
        for idx, d in extra_cx3:
            u = d / np.linalg.norm(d)
            adj[idx].append(u)
            extra_map.setdefault(idx, []).append(u)

    sites: list = []
    for i, c in enumerate(carbons):
        dirs = adj[i]
        n_b = len(dirs)
        assert n_b in (1, 2, 3, 4), f"{name}: carbon {i} has degree {n_b}"
        x_dirs: list[np.ndarray] = []
        if n_b == 3:
            v = -(dirs[0] + dirs[1] + dirs[2])
            v /= np.linalg.norm(v)
            x_dirs.append(v)
        elif n_b == 2:
            bis = -(dirs[0] + dirs[1])
            bis /= np.linalg.norm(bis)
            perp = np.cross(dirs[0], dirs[1])
            perp /= np.linalg.norm(perp)
            cos_h = math.sqrt(1.0 / 3.0)
            sin_h = math.sqrt(2.0 / 3.0)
            x_dirs.append(cos_h * bis + sin_h * perp)
            x_dirs.append(cos_h * bis - sin_h * perp)
        elif n_b == 1:
            u = -dirs[0]
            ref = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
            e1 = np.cross(u, ref)
            e1 /= np.linalg.norm(e1)
            e2 = np.cross(u, e1)
            for k in range(3):
                phi = 2.0 * math.pi * k / 3.0
                x_dirs.append((1.0 / 3.0) * u + math.sqrt(8.0 / 9.0) * (math.cos(phi) * e1 + math.sin(phi) * e2))

        q_c = -len(x_dirs) * q_x
        sites.append((f"C{i+1}", tuple(float(v) for v in c), cm, cs, ce, q_c))
        for k, xd in enumerate(x_dirs):
            p = c + r_cx * xd
            sites.append((f"{el}{i+1}_{k+1}", tuple(float(v) for v in p), xm, xs, xe, q_x))

        for m, u in enumerate(extra_map.get(i, [])):
            _attach_cx3(sites, f"sub{i+1}_{m+1}", c + r_cc * u, u, el=el, phi0=math.pi / 3.0)

    return build_rigid_molecule(name, sites, symmetry_number=symm)


def _build_223tmb() -> RigidMolecule:
    """2,2,3-trimethylbutane (triptane, C7H16, T_m = 247.9 K)."""
    r_cc = 1.529
    u1, u2, u3, u4 = _tet_basis()
    # C2 at 0, C3 at r_cc * u3; three methyls on C2 along u1, u2, u4; two methyls on C3 along -u1, -u2
    carbons = [
        np.zeros(3),
        r_cc * u3,
        r_cc * u1,
        r_cc * u2,
        r_cc * u4,
        r_cc * (u3 - u1),
        r_cc * (u3 - u2),
    ]
    edges = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5), (1, 6)]
    return _build_from_carbon_graph("223TMB", carbons, edges, el="H", symm=1)


def _chair_c6_skeleton(r_cc: float = 1.535) -> tuple[list[np.ndarray], list[tuple[int, int]], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
    u1, u2, u3, u4 = _tet_basis()
    c1 = np.zeros(3)
    c2 = r_cc * u1
    c3 = r_cc * (u1 - u4)
    c4 = r_cc * (u1 - u4 + u2)
    c5 = r_cc * (-u4 + u2)
    c6 = r_cc * u2
    carbons = [c1, c2, c3, c4, c5, c6]
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)]
    return carbons, edges, (u1, u2, u3, u4)


def _build_11dmch() -> RigidMolecule:
    """1,1-dimethylcyclohexane (C8H16, T_m = 209.2 K)."""
    carbons, edges, (u1, u2, u3, u4) = _chair_c6_skeleton(1.529)
    # On C1 (idx 0), free tetrahedral directions are u3 (axial) and u4 (equatorial)
    return _build_from_carbon_graph("11DMCH", carbons, edges, el="H", symm=1, extra_cx3=[(0, u3), (0, u4)])


def _build_tbuch() -> RigidMolecule:
    """Equatorial tert-butylcyclohexane (C10H20, T_m = 232.0 K)."""
    r_cc = 1.529
    carbons, edges, (u1, u2, u3, u4) = _chair_c6_skeleton(r_cc)
    # C7 (tert-butyl central carbon) attached along equatorial u4 on C1 (idx 0)
    c7 = r_cc * u4
    # Free tetrahedral directions from C7 (inverted parity -> -u1, -u2, -u3)
    c8 = c7 - r_cc * u1
    c9 = c7 - r_cc * u2
    c10 = c7 - r_cc * u3
    carbons.extend([c7, c8, c9, c10])
    edges.extend([(0, 6), (6, 7), (6, 8), (6, 9)])
    return _build_from_carbon_graph("tBuCH", carbons, edges, el="H", symm=1)


def _build_cis_decalin(el: str = "H", name: str = "cisDec") -> RigidMolecule:
    """Exact folded C2 chair-chair cis-decalin (C10H18) or cis-perfluorodecalin (C10F18)."""
    r_cc = 1.535
    carbons, edges, (u1, u2, u3, u4) = _chair_c6_skeleton(r_cc)
    # Ring B fused cis at C1 (idx 0, axial u3 -> C7) and C2 (idx 1, equatorial -u2 -> C10)
    c7 = r_cc * u3
    c8 = r_cc * (-u2 + u3)
    c9 = r_cc * (u1 - u2 + u3)
    c10 = r_cc * (u1 - u2)
    carbons.extend([c7, c8, c9, c10])
    edges.extend([(0, 6), (6, 7), (7, 8), (8, 9), (9, 1)])
    return _build_from_carbon_graph(name, carbons, edges, el=el, symm=2)


def _adamantane_skeleton(r_cc: float = 1.540) -> tuple[list[np.ndarray], list[tuple[int, int]]]:
    a = r_cc / math.sqrt(3.0)
    # 0..3: bridgehead CH; 4..9: CH2
    carbons = [
        np.array([+a, +a, +a]),
        np.array([+a, -a, -a]),
        np.array([-a, +a, -a]),
        np.array([-a, -a, +a]),
        np.array([+2 * a, 0.0, 0.0]),
        np.array([-2 * a, 0.0, 0.0]),
        np.array([0.0, +2 * a, 0.0]),
        np.array([0.0, -2 * a, 0.0]),
        np.array([0.0, 0.0, +2 * a]),
        np.array([0.0, 0.0, -2 * a]),
    ]
    edges = []
    for i in range(len(carbons)):
        for j in range(i + 1, len(carbons)):
            if abs(float(np.linalg.norm(carbons[i] - carbons[j])) - r_cc) < 0.05:
                edges.append((i, j))
    assert len(edges) == 12
    return carbons, edges


def _build_13dma() -> RigidMolecule:
    """1,3-dimethyladamantane (C12H20, T_m = 243 K)."""
    carbons, edges = _adamantane_skeleton(1.540)
    u0 = carbons[0] / np.linalg.norm(carbons[0])
    u1 = carbons[1] / np.linalg.norm(carbons[1])
    return _build_from_carbon_graph("13DMA", carbons, edges, el="H", symm=2, extra_cx3=[(0, u0), (1, u1)])


def _build_1ea() -> RigidMolecule:
    """1-ethyladamantane (C12H20, T_m = 215.5 K)."""
    r_cc = 1.540
    carbons, edges = _adamantane_skeleton(r_cc)
    u0 = carbons[0] / np.linalg.norm(carbons[0])  # (+1,+1,+1)/sqrt(3)
    c11 = carbons[0] + r_cc * u0
    # Staggered tetrahedral direction from c11 -> (+1,+1,-1)/sqrt(3)
    d_et = np.array([1.0, 1.0, -1.0]) / math.sqrt(3.0)
    c12 = c11 + r_cc * d_et
    carbons.extend([c11, c12])
    edges.extend([(0, 10), (10, 11)])
    return _build_from_carbon_graph("1EA", carbons, edges, el="H", symm=1)


def _build_c6f12() -> RigidMolecule:
    """Perfluoromethylcyclopentane (C6F12, T_m = 223 K, T_c = 455 K)."""
    r_cc, r_cf = 1.535, BOND_C_SP3["F"]
    r_ring = r_cc / (2.0 * math.sin(math.pi / 5.0))
    half_fcf = math.radians(54.5)
    cm, cs, ce = ATOM_OPLS["C_sp3"]
    fm, fs, fe = ATOM_OPLS["F"]
    q_f = -0.12
    sites: list = []
    for k in range(5):
        phi = 2.0 * math.pi * k / 5.0
        ux, uy = math.cos(phi), math.sin(phi)
        c_pos = np.array([r_ring * ux, r_ring * uy, 0.0])
        d_up = np.array([math.cos(half_fcf) * ux, math.cos(half_fcf) * uy, +math.sin(half_fcf)])
        d_dn = np.array([math.cos(half_fcf) * ux, math.cos(half_fcf) * uy, -math.sin(half_fcf)])
        if k == 0:
            sites.append(("C1", tuple(float(v) for v in c_pos), cm, cs, ce, -q_f))
            sites.append(("F1_dn", tuple(float(v) for v in (c_pos + r_cf * d_dn)), fm, fs, fe, q_f))
            _attach_cx3(sites, "CF3", c_pos + r_cc * d_up, d_up, el="F", phi0=math.pi / 3.0)
        else:
            sites.append((f"C{k+1}", tuple(float(v) for v in c_pos), cm, cs, ce, -2.0 * q_f))
            sites.append((f"F{k+1}_1", tuple(float(v) for v in (c_pos + r_cf * d_up)), fm, fs, fe, q_f))
            sites.append((f"F{k+1}_2", tuple(float(v) for v in (c_pos + r_cf * d_dn)), fm, fs, fe, q_f))
    return build_rigid_molecule("C6F12", sites, symmetry_number=1)


def _build_c7f14() -> RigidMolecule:
    """Perfluoromethylcyclohexane (PP2, C7F14, T_m = 236 K, T_c = 486.0 K)."""
    carbons, edges, (u1, u2, u3, u4) = _chair_c6_skeleton(1.535)
    # Equatorial -CF3 at C1 (idx 0) along u4
    return _build_from_carbon_graph("C7F14", carbons, edges, el="F", symm=1, extra_cx3=[(0, u4)])


def _build_c8f16() -> RigidMolecule:
    """cis-1,3-Perfluorodimethylcyclohexane (PP3, C8F16, T_m = 203 K, T_c = 514.6 K)."""
    carbons, edges, (u1, u2, u3, u4) = _chair_c6_skeleton(1.535)
    # C1 (idx 0): equatorial free dir is u4; C3 (idx 2, same parity as C1!): neighbors are C2 (-u4) and C4 (+u2), wait:
    # Let's check C3 = r*(u1 - u4), neighbors C2 = r*u1 (dir +u4), C4 = r*(u1 - u4 + u2) (dir +u2).
    # So C3 has SAME tetrahedral parity (+u1,+u2,+u3,+u4); free dirs on C3 are +u1 (equatorial!) and +u3 (axial!).
    return _build_from_carbon_graph("C8F16", carbons, edges, el="F", symm=1, extra_cx3=[(0, u4), (2, u1)])


def build_sgt_liquid_library() -> tuple[dict[str, RigidMolecule], dict[str, dict]]:
    """Build 10 verified 273.15 K liquid ultra-large guests with NIST/DIPPR PR-EOS constants."""
    specs = [
        ("223TMB", _build_223tmb(), 247.9, 534.07, 3.023, 0.227, "branched_alkane"),
        ("11DMCH", _build_11dmch(), 209.2, 591.15, 2.938, 0.233, "cycloalkane"),
        ("tBuCH", _build_tbuch(), 232.0, 650.0, 2.710, 0.323, "cycloalkane"),
        ("cisDec", _build_cis_decalin("H", "cisDec"), 230.0, 693.0, 3.150, 0.320, "bicyclic_alkane"),
        ("13DMA", _build_13dma(), 243.0, 710.0, 2.940, 0.279, "liquid_adamantane"),
        ("1EA", _build_1ea(), 215.5, 732.6, 2.680, 0.343, "liquid_adamantane"),
        ("C6F12", _build_c6f12(), 223.0, 455.0, 2.170, 0.375, "perfluorocarbon"),
        ("C7F14", _build_c7f14(), 236.0, 486.0, 2.020, 0.420, "perfluorocarbon"),
        ("C8F16", _build_c8f16(), 203.0, 514.6, 1.880, 0.460, "perfluorocarbon"),
        ("C10F18", _build_cis_decalin("F", "C10F18"), 247.0, 566.0, 1.680, 0.490, "perfluorocarbon"),
    ]
    mols: dict[str, RigidMolecule] = {}
    meta: dict[str, dict] = {}
    for code, mol, tm, tc, pc_mpa, om, fam in specs:
        # Strict geometry & charge-neutrality sanity checks
        q_sum = float(np.sum(mol.charge_e))
        assert abs(q_sum) < 1e-10, f"{code}: non-neutral charge {q_sum}"
        # Check minimum pairwise distance between distinct atoms (> 1.05 A)
        pos = mol.coords_aa
        dmat = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=2)
        np.fill_diagonal(dmat, 99.0)
        d_min = float(np.min(dmat))
        assert d_min > 1.05, f"{code}: atomic clash d_min={d_min:.3f} A"
        mols[code] = mol
        meta[code] = {
            "kind": "real_liquid_ultralarge",
            "family": fam,
            "tm_k": tm,
            "tc_k": tc,
            "pc_mpa": pc_mpa,
            "omega": om,
            "n_sites": int(mol.n_sites),
            "max_site_radius_aa": round(float(mol.max_site_radius_aa), 3),
            "min_atom_dist_aa": round(d_min, 3),
        }
    return mols, meta


# ---------------------------------------------------------------------------
# 2. Worker: 6D vdwp.cage Integration for the 10 New Liquid Guests on 1 Framework
# ---------------------------------------------------------------------------

def worker_integrate_framework(task: dict) -> dict:
    t0 = time.perf_counter()
    name = task["name"]
    H3_mw = np.array(task["H3_mw"], dtype=float)
    X_mw = np.array(task["X_mw"], dtype=float)
    orbits = task["orbits"]
    n_seeds = task["n_seeds"]

    mols, _ = build_sgt_liquid_library()
    rep_fracs = np.array([o["rep_frac"] for o in orbits], dtype=float)
    rep_labels = [o["orbit_id"] for o in orbits]
    lattices = [
        p3_cage.build_depolarized_tip4pice_lattice(name, H3_mw, X_mw, rep_fracs, rep_labels, seed=100 + s)
        for s in range(n_seeds)
    ]

    orbit_results = []
    for oi, orb in enumerate(orbits):
        fields = []
        for lat in lattices:
            env = p3_cage.extract_general_cage_environment(lat, oi, z_wall=orb["z_wall"])
            hw_target = max(env.min_wall_radius_aa - 0.30, env.wall_bbox_max_aa - 0.40, 2.5)
            hw_target = min(hw_target, 6.00)
            spacing = 0.16 if hw_target <= 4.6 else 0.18
            fld = build_cage_potential_field(env, spacing_aa=spacing, half_width_aa=hw_target, lj_cutoff_aa=14.0)
            fields.append(fld)

        guest_f_by_T: dict[str, dict[str, float]] = {f"{T:.2f}": {} for T in TEMPERATURES_K}
        guest_se_273: dict[str, float] = {}

        for gcode, mol in mols.items():
            # Conservative steric pre-filter (only skip physically impossible small cages)
            if (
                mol.max_site_radius_aa >= fields[0].half_width_aa - 0.08
                or (mol.max_site_radius_aa + 1.25 > fields[0].wall_radius_aa + 0.75)
            ):
                for T in TEMPERATURES_K:
                    guest_f_by_T[f"{T:.2f}"][gcode] = 1e6
                guest_se_273[gcode] = 0.0
                continue

            f_seeds_T: dict[float, list[float]] = {T: [] for T in TEMPERATURES_K}
            se_273_list = []
            for s_idx, fld in enumerate(fields):
                hist = integrate_cage(
                    fld,
                    mol,
                    n_voxels_per_axis=6,
                    stage1_pow2=5,
                    target_stage2_samples=16384,
                    n_replicates=4,
                    seed=2026 + 17 * s_idx,
                )
                for T in TEMPERATURES_K:
                    fv, sev = hist.free_energy(T)
                    f_seeds_T[T].append(fv if math.isfinite(fv) else 1e6)
                    if T == 273.15:
                        se_273_list.append(sev if math.isfinite(sev) else 0.0)

            for T in TEMPERATURES_K:
                vals = np.array(f_seeds_T[T], dtype=float)
                if np.all(vals >= 1e5):
                    f_ens = 1e6
                else:
                    beta = 1.0 / (0.00831446261815324 * T)
                    vmin = float(np.min(vals))
                    f_ens = vmin - (1.0 / beta) * math.log(float(np.mean(np.exp(-beta * (vals - vmin)))))
                guest_f_by_T[f"{T:.2f}"][gcode] = round(f_ens, 4)
            guest_se_273[gcode] = round(float(np.mean(se_273_list)), 4)

        orbit_results.append({
            "orbit_id": orb["orbit_id"],
            "count": orb["count"],
            "alpha_per_water": orb["count"] / task["nw"],
            "r_inscr_mean_A": orb["r_inscr_mean_A"],
            "r_shell_mean_A": orb["r_shell_mean_A"],
            "z_wall": orb["z_wall"],
            "f_by_T": guest_f_by_T,
            "se_273": guest_se_273,
        })

    return {
        "name": name,
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "orbits": orbit_results,
    }


# ---------------------------------------------------------------------------
# 3. Multicomponent vdWP + PR-EOS + Lower Convex-Hull VLE Competition
# ---------------------------------------------------------------------------

def mu_empty_p(fw: dict, P_Pa: float, shift_kj: float = 0.0) -> float:
    return float(fw["mu_e_273_5mpa"] + shift_kj + fw["t4_vw_cm3"] * (P_Pa - P0_TIP4PICE_PA) * 1e-9)


def mu_water_ref(cs1_fw: dict, T: float, P_Pa: float) -> float:
    return float(mu_empty_p(cs1_fw, P_Pa) - reference.delta_mu_beta_water(T, P_Pa, SI_PP72, water_phase="auto"))


def dmu_occ_vec(fw: dict, T_key: str, T: float, guest_codes: list[str], mu_g_array: np.ndarray) -> np.ndarray:
    rt = pc.NkB * T
    beta = 1.0 / rt
    total = np.zeros(mu_g_array.shape[0], dtype=np.float64)
    for orb in fw["orbits"]:
        alpha_i = orb["alpha_per_water"]
        f_map = orb["f_by_T"][T_key]
        f_vec = np.array([f_map[g] for g in guest_codes], dtype=np.float64)
        exps = np.clip(beta * (mu_g_array - f_vec[None, :]), -200.0, 200.0)
        m_max = np.maximum(0.0, np.max(exps, axis=1))
        sum_exp = np.exp(-m_max) + np.sum(np.exp(exps - m_max[:, None]), axis=1)
        total += alpha_i * (m_max + np.log(sum_exp))
    return -rt * total


def make_eos(code: str, meta: dict) -> GuestParams:
    return GuestParams(
        name=code, a=0.0, sigma=3.5, eps_k=150.0,
        Tc=float(meta["tc_k"]), Pc=float(meta["pc_mpa"]) * 1e6, omega=float(meta["omega"]),
    )


def main() -> None:
    t0 = time.perf_counter()
    mols, new_meta = build_sgt_liquid_library()
    print("=== Reinforcement B: 10 Verified 273 K Liquid Ultra-Large Guests ===")
    for code, m in new_meta.items():
        print(
            f"  {code:<8} ({m['family']:<18}): Tm={m['tm_k']:5.1f} K, Tc={m['tc_k']:6.2f} K, "
            f"Pc={m['pc_mpa']:.2f} MPa, w={m['omega']:.3f} | n_sites={m['n_sites']:>2}, R_max={m['max_site_radius_aa']:.3f} A, d_min={m['min_atom_dist_aa']:.2f} A"
        )

    # Load existing 6D cage library (helpers + metadata + exact orbit definitions)
    base_data = json.loads((OUT_DATA / "phase3_cage_free_energies_6d.json").read_text(encoding="utf-8"))
    base_fws = {fw["name"]: fw for fw in base_data["frameworks"]}
    base_guests = base_data["guests"]

    # Build fresh framework tasks matching 10_phase3_cage_library_6d.py exactly
    tasks = []
    for cname in CRYSTAL_COMPETITORS:
        H0, X0 = genice3_oxygen_cell(cname, min_height_A=10.5)
        rel = relax_mw_structure(H0, X0, relax_cell="triclinic", maxiter=500)
        cages = p3_cage.find_voronoi_cages(rel["H3"], rel["X"], r_min_A=3.15, merge_tol=1.80)
        tol_r = 0.02 if cname == "TS1" else 0.08
        orbits = p3_cage.cluster_cages_into_orbits(cages, max_orbits=8, tol_r=tol_r)
        assert len(orbits) == len(base_fws[cname]["orbits"]), f"Orbit count mismatch on {cname}"
        tasks.append({
            "name": cname,
            "nw": rel["nat"],
            "H3_mw": rel["H3"].tolist(),
            "X_mw": rel["X"].tolist(),
            "n_seeds": 2,
            "orbits": orbits,
        })

    print(f"\n=== Running 6D vdwp.cage for 10 Ultra-Large Liquids x 9 Crystalline Frameworks ===")
    tasks.sort(key=lambda t: -len(t["orbits"]))
    new_results: dict[str, dict] = {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(worker_integrate_framework, t): t["name"] for t in tasks}
        for fut in as_completed(futs):
            res = fut.result()
            new_results[res["name"]] = res
            o_big = res["orbits"][-1]
            f273 = o_big["f_by_T"]["273.15"]
            print(
                f"  DONE {res['name']:<6} ({res['elapsed_s']:5.1f}s) big R={o_big['r_inscr_mean_A']:.2f}A | "
                f"C7F14={f273['C7F14']:7.1f}, C8F16={f273['C8F16']:7.1f}, 13DMA={f273['13DMA']:7.1f}, tBuCH={f273['tBuCH']:7.1f}",
                flush=True,
            )

    # Merge new guest free energies into a copy of base_fws for crystal competitors
    merged_fws: dict[str, dict] = {}
    for cname in CRYSTAL_COMPETITORS:
        fw_copy = json.loads(json.dumps(base_fws[cname]))
        nr = new_results[cname]
        for orb_dst, orb_src in zip(fw_copy["orbits"], nr["orbits"]):
            for T_key in orb_src["f_by_T"]:
                orb_dst["f_by_T"][T_key].update(orb_src["f_by_T"][T_key])
            orb_dst["se_273"].update(orb_src["se_273"])
        merged_fws[cname] = fw_copy

    all_meta = {**base_guests, **new_meta}
    eos_objs = {c: make_eos(c, all_meta[c]) for c in HELPER_GASES + list(new_meta.keys())}
    cs1_fw = merged_fws["CS1"]

    # Print SGT vs DDR vs NON vs HS3 giant-cage 6D free energies at 273.15 K
    print("\n=== Giant-Cage 6D Free Energies f_cage(273.15 K) [kJ/mol] ===")
    print(f"  {'Guest':<8} {'Tm(K)':>5} {'Tc(K)':>6} | {'HS3(4.84A)':>10} {'NON(4.56A)':>10} {'DDR(5.00A)':>10} {'SGT(5.28A)':>10}")
    cage_table = {}
    for g in new_meta:
        vals = {fw: merged_fws[fw]["orbits"][-1]["f_by_T"]["273.15"][g] for fw in ("HS3", "NON", "DDR", "SGT")}
        cage_table[g] = vals
        fmt = lambda v: "   excl   " if v >= 1e5 else f"{v:10.2f}"
        print(f"  {g:<8} {new_meta[g]['tm_k']:5.1f} {new_meta[g]['tc_k']:6.1f} | {fmt(vals['HS3'])} {fmt(vals['NON'])} {fmt(vals['DDR'])} {fmt(vals['SGT'])}")

    # Full PR-EOS + Exact Lower Convex-Hull VLE Screening at T=273.15 K and T=250.0 K!
    p_bars_pure = [1.0, 5.0, 25.0, 100.0, 500.0, 1000.0, 1500.0, 2000.0]
    p_bars_bin = [2.0, 10.0, 50.0, 150.0, 500.0, 1000.0, 1500.0, 2000.0]

    summary_by_T = {}
    for T in (273.15, 250.0):
        T_key = f"{T:.2f}"
        print(f"\n=== PR-EOS + Exact VLE Competition at T = {T:.2f} K (10 True Liquids: Pure + 6 Helpers) ===")
        pure_records = []
        bin_records = []

        # Pure screening
        for g in new_meta:
            best_by_fw = {fw: {"gap_kj": 999.0} for fw in ("SGT", "NON", "HS3", "DDR")}
            for pb in p_bars_pure:
                P_pa = pb * 1e5
                mu_w = mu_water_ref(cs1_fw, T, P_pa)
                fug, _, _ = eos.pr_eos_pure(T, P_pa, eos_objs[g])
                mu_g = np.array([[chempot.ideal_gas_chemical_potential(T, max(float(fug), 1e-30))]])
                phis = {s: float(mu_empty_p(merged_fws[s], P_pa) + dmu_occ_vec(merged_fws[s], T_key, T, [g], mu_g)[0] - mu_w) for s in CRYSTAL_COMPETITORS}
                for tgt in best_by_fw:
                    best_other = min(0.0, *(phis[s] for s in CRYSTAL_COMPETITORS if s != tgt))
                    gap = phis[tgt] - best_other
                    if gap < best_by_fw[tgt]["gap_kj"]:
                        comp = "Water/Ice" if best_other == 0.0 else min((s for s in CRYSTAL_COMPETITORS if s != tgt), key=lambda s: phis[s])
                        best_by_fw[tgt] = {
                            "guest": g, "target": tgt, "P_bar": pb, "gap_kj": round(gap, 4),
                            "phi_kj": round(phis[tgt], 4), "nearest_comp": comp,
                        }
            pure_records.append(best_by_fw)

        # Binary (helper + liquid) screening
        for g in new_meta:
            for h in HELPER_GASES:
                best_by_fw = {fw: {"gap_kj": 999.0} for fw in ("SGT", "NON", "HS3", "DDR")}
                for pb in p_bars_bin:
                    P_pa = pb * 1e5
                    mu_w = mu_water_ref(cs1_fw, T, P_pa)
                    try:
                        fc = eos.compute_binary_fluid_curve(T, P_pa, [eos_objs[h], eos_objs[g]], use_eos=True, n_pts=55)
                    except Exception:
                        continue
                    mu1 = np.array([chempot.ideal_gas_chemical_potential(T, max(float(x), 1e-30)) for x in fc.f1])
                    mu2 = np.array([chempot.ideal_gas_chemical_potential(T, max(float(x), 1e-30)) for x in fc.f2])
                    mu_mat = np.column_stack([mu1, mu2])
                    phis = {s: mu_empty_p(merged_fws[s], P_pa) + dmu_occ_vec(merged_fws[s], T_key, T, [h, g], mu_mat) - mu_w for s in CRYSTAL_COMPETITORS}
                    for tgt in best_by_fw:
                        others = np.minimum.reduce([np.zeros_like(mu1)] + [phis[s] for s in CRYSTAL_COMPETITORS if s != tgt])
                        gaps = phis[tgt] - others
                        idx = int(np.argmin(gaps))
                        gval = float(gaps[idx])
                        if gval < best_by_fw[tgt]["gap_kj"]:
                            comp = "Water/Ice" if others[idx] == 0.0 else min((s for s in CRYSTAL_COMPETITORS if s != tgt), key=lambda s: float(phis[s][idx]))
                            best_by_fw[tgt] = {
                                "pair": f"{h}+{g}", "helper": h, "guest": g, "target": tgt,
                                "P_bar": pb, "y2": round(float(fc.y2[idx]), 4),
                                "gap_kj": round(gval, 4), "phi_kj": round(float(phis[tgt][idx]), 4),
                                "nearest_comp": comp,
                                "gap_minus_020_kj": round(gval - 0.20, 4),
                                "gap_plus_020_kj": round(gval + 0.20, 4),
                            }
                bin_records.append(best_by_fw)

        sgt_pure = sorted([r["SGT"] for r in pure_records], key=lambda x: x["gap_kj"])
        sgt_bin = sorted([r["SGT"] for r in bin_records], key=lambda x: x["gap_kj"])
        non_pure = sorted([r["NON"] for r in pure_records], key=lambda x: x["gap_kj"])
        hs3_bin = sorted([r["HS3"] for r in bin_records], key=lambda x: x["gap_kj"])

        print("  Top 6 Pure Liquids for SGT:")
        for r in sgt_pure[:6]:
            tag = "STABLE!" if r["gap_kj"] < 0 else "meta"
            print(f"    {r['guest']:<8} (Tm={new_meta[r['guest']]['tm_k']:5.1f}K): gap={r['gap_kj']:+7.4f} kJ/mol @ {r['P_bar']:6.0f} bar (vs {r['nearest_comp']}) [{tag}]")

        print("  Top 10 Binary (Helper + Liquid) for SGT:")
        for r in sgt_bin[:10]:
            tag = "STABLE!" if r["gap_kj"] < 0 else "meta"
            print(
                f"    {r['pair']:<14} (Tm={new_meta[r['guest']]['tm_k']:5.1f}K): gap={r['gap_kj']:+7.4f} "
                f"[+0.20: {r['gap_plus_020_kj']:+7.4f}] @ {r['P_bar']:6.0f} bar, y2={r['y2']:.3f} (vs {r['nearest_comp']}) [{tag}]"
            )

        print("  Top 3 Pure Liquids for NON:")
        for r in non_pure[:3]:
            print(f"    {r['guest']:<8}: gap={r['gap_kj']:+7.4f} kJ/mol @ {r['P_bar']:6.0f} bar (vs {r['nearest_comp']})")

        print("  Top 3 Binary for HS3:")
        for r in hs3_bin[:3]:
            print(f"    {r['pair']:<14}: gap={r['gap_kj']:+7.4f} kJ/mol @ {r['P_bar']:6.0f} bar (vs {r['nearest_comp']})")

        summary_by_T[T_key] = {
            "sgt_pure_top10": sgt_pure,
            "sgt_binary_top15": sgt_bin[:15],
            "sgt_binary_stable_count": sum(1 for r in sgt_bin if r["gap_kj"] < 0.0),
            "sgt_pure_stable_count": sum(1 for r in sgt_pure if r["gap_kj"] < 0.0),
            "non_pure_top5": non_pure[:5],
            "hs3_binary_top5": hs3_bin[:5],
        }

    out = {
        "guests_meta": new_meta,
        "giant_cage_f_273K": cage_table,
        "frameworks_6d": {k: new_results[k]["orbits"] for k in CRYSTAL_COMPETITORS},
        "screening_by_T": summary_by_T,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path = OUT_DATA / "reinforcement_b_sgt_liquids.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Reinforcement B results ({out['elapsed_s']:.1f}s) -> {out_path}")


if __name__ == "__main__":
    main()
