#!/usr/bin/env python3
"""Phase 3A: Atomistic 6D `vdwp.cage` Free-Energy Matrix across 12 Clathrate Frameworks
(4 FK Competitors + 1 Hexagonal FK + 4 Top Non-FK Crystals + 3 3D Icosahedral QC Approximants)
and 50 Guests (24 Continuous Virtual Spherical/Prolate Guests + 26 Real Molecules with PR-EOS).

Key design features:
  1. Universal Depolarized TIP4P/Ice Host Builder:
     Scales every 0 K mW relaxed framework to the exact 273 K TIP4P/Ice molar volume scale
     (s = (V_CS2^TIP4P / V_CS2^mW)^(1/3) = 1.037062) and places exact zero-dipole
     Bernal-Fowler 2-in/2-out TIP4P/Ice water orientations (Eulerian circuit + cycle-reversal
     depolarization, Dip/N < 1e-4).
  2. Exact Polyhedral Cage Extraction (Small + Giant + Wyckoff Orbits):
     - Resolves TS-I Wyckoff 14i vs 14j, Bergman_1_1_FK Im-3 orbits, HS3 giant 5^12.6^8,
       NON giant 20-hedron, DDR giant 19-hedron, SGT ultra-giant 20-hedron (R_inscr = 5.3 A),
       and radius-stratified cage bins for non-FK 3D icosahedral QC approximants.
     - Uses true polyhedral wall oxygen shells (z_wall = 14..38) instead of fixed FK defaults.
  3. Full 6D Sobol QMC + 3D Periodic Ewald + Tricubic B-Spline Interpolation via `vdwp.cage`,
     reweighted across T in {250.0, 260.0, 273.15, 285.0} K!

Outputs:
  - AI_Paper_01/data/phase3_cage_free_energies_6d.json
"""

from __future__ import annotations

import json
import logging
import math
import os
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

logging.disable(logging.INFO)

ROOT = Path(__file__).resolve().parent.parent
EXT = ROOT / "references" / "_external"
sys.path.insert(0, str(EXT / "vdwp"))
sys.path.insert(0, str(EXT / "M2026D" / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import networkx as nx
import numpy as np
import pairlist as pl
from scipy.optimize import minimize
from scipy.spatial import ConvexHull, Voronoi

from vdwp import crystals as vdwp_crystals
from vdwp.cage import (
    CH4_TRAPPE,
    CageEnvironment,
    HydrateLattice,
    RigidMolecule,
    TIP4PICE_D_OM,
    TIP4PICE_Q_H,
    TIP4PICE_Q_M,
    build_cage_potential_field,
    build_rigid_molecule,
    integrate_cage,
    make_co2_epm2,
    make_monatomic_lj,
)
from brch.halocarbons import ATOM_OPLS, BOND_C_SP3, build_halocarbon_library
from brch.low_tc_library import build_low_tc_library
from mw_relax import genice3_oxygen_cell, relax_mw_structure

OUT_DATA = ROOT / "data"

# TIP4P/Ice geometry & exact universal mW -> 273 K TIP4P/Ice linear scaling factor
R_OH = 0.9572
HALF_HOH = math.radians(104.52 / 2.0)
COS_HALF = math.cos(HALF_HOH)
SIN_HALF = math.sin(HALF_HOH)
SCALE_MW_TO_T4 = (23.039907104034 / 20.65553286693339) ** (1.0 / 3.0)

TEMPERATURES_K = [250.0, 260.0, 273.15, 285.0]


# ---------------------------------------------------------------------------
# 1. Guest Library: 24 Virtual Guests + 26 Real Molecules (with NIST PR-EOS)
# ---------------------------------------------------------------------------

def _build_methyl_group(sites: list, prefix: str, c_pos: np.ndarray, bond_dir: np.ndarray, q_h: float = 0.06, phi0: float = 0.0) -> None:
    """Attach a tetrahedral -CH3 group centered at c_pos extending along unit vector bond_dir."""
    u = bond_dir / np.linalg.norm(bond_dir)
    ref = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(u, ref)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    cm, cs, ce = ATOM_OPLS["C_sp3"]
    hm, hs, he = ATOM_OPLS["H_sp3"]
    r_ch = BOND_C_SP3["H"]
    sites.append((f"C_{prefix}", tuple(float(x) for x in c_pos), cm, cs, ce, -3.0 * q_h))
    cos_a = 1.0 / 3.0
    sin_a = math.sqrt(8.0 / 9.0)
    for k in range(3):
        phi = phi0 + 2.0 * math.pi * k / 3.0
        d = cos_a * u + sin_a * (math.cos(phi) * e1 + math.sin(phi) * e2)
        p = c_pos + r_ch * d
        sites.append((f"H_{prefix}{k+1}", tuple(float(x) for x in p), hm, hs, he, q_h))


def _build_ethane() -> RigidMolecule:
    r_cc = 1.529
    sites = []
    _build_methyl_group(sites, "1", np.array([-0.5 * r_cc, 0.0, 0.0]), np.array([-1.0, 0.0, 0.0]), phi0=0.0)
    _build_methyl_group(sites, "2", np.array([+0.5 * r_cc, 0.0, 0.0]), np.array([+1.0, 0.0, 0.0]), phi0=math.pi / 3.0)
    return build_rigid_molecule("C2H6", sites, symmetry_number=6)


def _build_isobutane() -> RigidMolecule:
    """All-atom OPLS-AA isobutane CH(CH3)3 (C3v)."""
    r_cc, r_ch = 1.529, BOND_C_SP3["H"]
    cm, cs, ce = ATOM_OPLS["C_sp3"]
    hm, hs, he = ATOM_OPLS["H_sp3"]
    sites = [
        ("C0", (0.0, 0.0, 0.0), cm, cs, ce, -0.06),
        ("H0", (0.0, 0.0, r_ch), hm, hs, he, +0.06),
    ]
    sin_t = math.sqrt(8.0 / 9.0)
    cos_t = -1.0 / 3.0
    for k in range(3):
        phi = 2.0 * math.pi * k / 3.0
        d = np.array([sin_t * math.cos(phi), sin_t * math.sin(phi), cos_t])
        _build_methyl_group(sites, f"m{k+1}", r_cc * d, d, q_h=0.06, phi0=math.pi / 3.0)
    return build_rigid_molecule("iC4H10", sites, symmetry_number=3)


def _build_neopentane() -> RigidMolecule:
    """All-atom OPLS-AA neopentane C(CH3)4 (Td, spherical large guest)."""
    r_cc = 1.529
    cm, cs, ce = ATOM_OPLS["C_sp3"]
    sites = [("C0", (0.0, 0.0, 0.0), cm, cs, ce, 0.0)]
    tet_dirs = [
        np.array([+1, +1, +1], float),
        np.array([+1, -1, -1], float),
        np.array([-1, +1, -1], float),
        np.array([-1, -1, +1], float),
    ]
    for k, d in enumerate(tet_dirs):
        u = d / np.linalg.norm(d)
        _build_methyl_group(sites, f"m{k+1}", r_cc * u, u, q_h=0.06)
    return build_rigid_molecule("neoC5H12", sites, symmetry_number=12)


def _build_22dmb() -> RigidMolecule:
    """All-atom OPLS-AA 2,2-dimethylbutane (neohexane, canonical sH hydrate former)."""
    r_cc, r_ch = 1.529, BOND_C_SP3["H"]
    cm, cs, ce = ATOM_OPLS["C_sp3"]
    hm, hs, he = ATOM_OPLS["H_sp3"]
    sites = [("C2", (0.0, 0.0, 0.0), cm, cs, ce, 0.0)]
    # Three methyls on C2 along three tetrahedral directions, ethyl on fourth (+z)
    sin_t = math.sqrt(8.0 / 9.0)
    cos_t = -1.0 / 3.0
    for k in range(3):
        phi = 2.0 * math.pi * k / 3.0
        d = np.array([sin_t * math.cos(phi), sin_t * math.sin(phi), cos_t])
        _build_methyl_group(sites, f"m{k+1}", r_cc * d, d, q_h=0.06)
    # C3 at (0, 0, r_cc), C4 at tetrahedral angle from C3
    c3 = np.array([0.0, 0.0, r_cc])
    sites.append(("C3", tuple(float(x) for x in c3), cm, cs, ce, -0.12))
    # Two hydrogens + one methyl on C3
    d_c4 = np.array([sin_t, 0.0, 1.0 / 3.0])
    d_h1 = np.array([sin_t * math.cos(2.0 * math.pi / 3.0), sin_t * math.sin(2.0 * math.pi / 3.0), 1.0 / 3.0])
    d_h2 = np.array([sin_t * math.cos(4.0 * math.pi / 3.0), sin_t * math.sin(4.0 * math.pi / 3.0), 1.0 / 3.0])
    sites.append(("H3_1", tuple(float(x) for x in (c3 + r_ch * d_h1)), hm, hs, he, +0.06))
    sites.append(("H3_2", tuple(float(x) for x in (c3 + r_ch * d_h2)), hm, hs, he, +0.06))
    _build_methyl_group(sites, "4", c3 + r_cc * d_c4, d_c4, q_h=0.06)
    return build_rigid_molecule("22DMB", sites, symmetry_number=1)


def _build_cyclopentane() -> RigidMolecule:
    """All-atom OPLS-AA cyclopentane (planar-averaged D5h approximation, classic CS2 large guest)."""
    r_cc, r_ch = 1.535, BOND_C_SP3["H"]
    r_ring = r_cc / (2.0 * math.sin(math.pi / 5.0))
    half_hch = math.radians(54.5)
    cm, cs, ce = ATOM_OPLS["C_sp3"]
    hm, hs, he = ATOM_OPLS["H_sp3"]
    sites = []
    for k in range(5):
        phi = 2.0 * math.pi * k / 5.0
        ux, uy = math.cos(phi), math.sin(phi)
        cx, cy = r_ring * ux, r_ring * uy
        sites.append((f"C{k+1}", (cx, cy, 0.0), cm, cs, ce, -0.12))
        for j, sgn in enumerate((+1.0, -1.0)):
            hx = cx + r_ch * math.cos(half_hch) * ux
            hy = cy + r_ch * math.cos(half_hch) * uy
            hz = sgn * r_ch * math.sin(half_hch)
            sites.append((f"H{k+1}_{j+1}", (hx, hy, hz), hm, hs, he, +0.06))
    return build_rigid_molecule("cC5H10", sites, symmetry_number=10)


def _build_cyclohexane(add_methyl: bool = False) -> RigidMolecule:
    """All-atom OPLS-AA chair cyclohexane (D3d) or equatorial methylcyclohexane (MCH, canonical sH guest)."""
    r_cc, r_ch = 1.529, BOND_C_SP3["H"]
    # Exact ideal tetrahedral chair 6-ring: radius in xy = r_cc * sqrt(8/9), z = +- r_cc / 6
    r_xy = r_cc * math.sqrt(8.0 / 9.0)
    z_p = r_cc / 6.0
    cm, cs, ce = ATOM_OPLS["C_sp3"]
    hm, hs, he = ATOM_OPLS["H_sp3"]
    sites = []
    for k in range(6):
        phi = 2.0 * math.pi * k / 6.0
        sgn = +1.0 if (k % 2 == 0) else -1.0
        ux, uy = math.cos(phi), math.sin(phi)
        c_pos = np.array([r_xy * ux, r_xy * uy, sgn * z_p])
        # Axial H along (0, 0, sgn), equatorial H along (sqrt(8/9)*u, -sgn/3)
        d_ax = np.array([0.0, 0.0, sgn])
        d_eq = np.array([math.sqrt(8.0 / 9.0) * ux, math.sqrt(8.0 / 9.0) * uy, -sgn / 3.0])
        if add_methyl and k == 0:
            sites.append(("C1", tuple(float(x) for x in c_pos), cm, cs, ce, -0.06))
            sites.append(("H1_ax", tuple(float(x) for x in (c_pos + r_ch * d_ax)), hm, hs, he, +0.06))
            _build_methyl_group(sites, "Me", c_pos + r_cc * d_eq, d_eq, q_h=0.06)
        else:
            sites.append((f"C{k+1}", tuple(float(x) for x in c_pos), cm, cs, ce, -0.12))
            sites.append((f"H{k+1}_ax", tuple(float(x) for x in (c_pos + r_ch * d_ax)), hm, hs, he, +0.06))
            sites.append((f"H{k+1}_eq", tuple(float(x) for x in (c_pos + r_ch * d_eq)), hm, hs, he, +0.06))
    return build_rigid_molecule("MCH" if add_methyl else "cC6H12", sites, symmetry_number=1 if add_methyl else 6)


def _build_adamantane() -> RigidMolecule:
    """All-atom OPLS-AA adamantane C10H16 (Td, canonical giant clathrasil / SGT / NON / DDR guest)."""
    # Exact diamond-lattice fragment with C-C = 1.54 A:
    # 4 methine (CH) at (+-a, +-a, +-a) with even product +1; 6 methylene (CH2) at (+-2a, 0, 0) permutations
    r_cc, r_ch = 1.540, BOND_C_SP3["H"]
    a = r_cc / math.sqrt(3.0)
    cm, cs, ce = ATOM_OPLS["C_sp3"]
    hm, hs, he = ATOM_OPLS["H_sp3"]
    sites = []
    ch_coords = [
        np.array([+a, +a, +a]),
        np.array([+a, -a, -a]),
        np.array([-a, +a, -a]),
        np.array([-a, -a, +a]),
    ]
    for k, c in enumerate(ch_coords):
        u = c / np.linalg.norm(c)
        sites.append((f"CH_{k+1}", tuple(float(x) for x in c), cm, cs, ce, -0.06))
        sites.append((f"Hch_{k+1}", tuple(float(x) for x in (c + r_ch * u)), hm, hs, he, +0.06))

    # 6 CH2 at (+-2a, 0, 0), (0, +-2a, 0), (0, 0, +-2a)
    ch2_specs = [
        (np.array([+2*a, 0, 0]), np.array([1, +1, +1]), np.array([1, -1, -1])),
        (np.array([-2*a, 0, 0]), np.array([-1, +1, -1]), np.array([-1, -1, +1])),
        (np.array([0, +2*a, 0]), np.array([+1, 1, +1]), np.array([-1, 1, -1])),
        (np.array([0, -2*a, 0]), np.array([+1, -1, -1]), np.array([-1, -1, +1])),
        (np.array([0, 0, +2*a]), np.array([+1, +1, 1]), np.array([-1, -1, 1])),
        (np.array([0, 0, -2*a]), np.array([+1, -1, -1]), np.array([-1, +1, -1])),
    ]
    for k, (c, b1, b2) in enumerate(ch2_specs):
        sites.append((f"CH2_{k+1}", tuple(float(x) for x in c), cm, cs, ce, -0.12))
        # Outward tetrahedral H directions perpendicular to the two C-C bonds (b1, b2)
        u_out = c / np.linalg.norm(c)
        v_perp = np.cross(u_out, b1 - b2)
        v_perp /= np.linalg.norm(v_perp)
        cos_t = math.sqrt(1.0 / 3.0)
        sin_t = math.sqrt(2.0 / 3.0)
        for j, sgn in enumerate((+1.0, -1.0)):
            d = cos_t * u_out + sgn * sin_t * v_perp
            sites.append((f"H2_{k+1}_{j+1}", tuple(float(x) for x in (c + r_ch * d)), hm, hs, he, +0.06))
    return build_rigid_molecule("adamantane", sites, symmetry_number=12)


def _build_prolate_dimer(name: str, length_aa: float, sigma_aa: float = 3.6, eps_k: float = 200.0) -> RigidMolecule:
    """Symmetric 2-site LJ linear dimer (prolate anisotropic virtual guest)."""
    eps_kj = eps_k * 0.00831446261815324
    sites = [
        ("A1", (0.0, 0.0, -0.5 * length_aa), 20.0, sigma_aa, eps_kj, 0.0),
        ("A2", (0.0, 0.0, +0.5 * length_aa), 20.0, sigma_aa, eps_kj, 0.0),
    ]
    return build_rigid_molecule(name, sites, symmetry_number=2)


def build_phase3_guest_library() -> tuple[dict[str, RigidMolecule], dict[str, dict]]:
    """Return (molecules_dict, metadata_dict) for 24 virtual + 26 real guests."""
    mols: dict[str, RigidMolecule] = {}
    meta: dict[str, dict] = {}

    # --- A. 20 Virtual Spherical LJ Guests ---
    for sig in (3.2, 3.6, 4.0, 4.4, 4.8, 5.2, 5.6, 6.0, 6.4, 6.8):
        for eps_k in (150.0, 350.0):
            code = f"VLJ_s{sig:.1f}_e{int(eps_k)}"
            mols[code] = make_monatomic_lj(code, sigma_aa=sig, eps_k=eps_k, mass=40.0)
            meta[code] = {"kind": "virtual_sphere", "sigma_aa": sig, "eps_k": eps_k}

    # --- B. 4 Virtual Prolate Dimers ---
    for L in (1.8, 2.6, 3.4, 4.2):
        code = f"VDIM_L{L:.1f}"
        mols[code] = _build_prolate_dimer(code, length_aa=L, sigma_aa=3.6, eps_k=200.0)
        meta[code] = {"kind": "virtual_dimer", "length_aa": L, "sigma_aa": 3.6, "eps_k": 200.0}

    # --- C. 26 Real Molecules with NIST Critical Constants (Tc [K], Pc [MPa], omega) ---
    # Small helper gases (6)
    helpers = [
        ("CH4", CH4_TRAPPE, 190.56, 4.599, 0.0115, "helper"),
        ("CO2", make_co2_epm2(), 304.13, 7.377, 0.2239, "helper"),
        ("Xe", make_monatomic_lj("Xe", sigma_aa=3.975, eps_k=224.5, mass=131.29), 289.73, 5.842, 0.0036, "helper"),
        ("N2", make_monatomic_lj("N2", sigma_aa=3.698, eps_k=95.05, mass=28.013), 126.19, 3.396, 0.0372, "helper"),
        ("Ar", make_monatomic_lj("Ar", sigma_aa=3.405, eps_k=119.8, mass=39.948), 150.69, 4.863, 0.0000, "helper"),
        ("C2H6", _build_ethane(), 305.32, 4.872, 0.0995, "helper"),
    ]
    for code, mol, tc, pc_mpa, om, fam in helpers:
        mols[code] = mol
        meta[code] = {"kind": "real", "family": fam, "tc_k": tc, "pc_mpa": pc_mpa, "omega": om}

    # Medium M2026D library (13 key guests covering CS1, CS2, TS-I formers)
    ltc = {e.code: e for e in build_low_tc_library()}
    pick_m26d = [
        "C3H8", "cC3H6", "CH3OCH3", "CH3CF3", "CH2FCF3", "CHF2CF3",
        "CF3Cl", "CF3Br", "C2F6", "SF6", "CHF2Cl", "SO2F2", "HFO1234yf",
    ]
    for code in pick_m26d:
        e = ltc[code]
        mols[code] = e.molecule
        meta[code] = {"kind": "real", "family": e.family, "tc_k": e.tc_k, "pc_mpa": e.pc_mpa, "omega": e.omega}

    # Large & Giant sH / clathrasil guests (7)
    # NIST / DIPPR critical constants
    giants = [
        ("iC4H10", _build_isobutane(), 407.81, 3.629, 0.184, "large_HC"),
        ("neoC5H12", _build_neopentane(), 433.74, 3.196, 0.196, "large_sH"),
        ("cC5H10", _build_cyclopentane(), 511.72, 4.571, 0.196, "large_CS2"),
        ("22DMB", _build_22dmb(), 489.0, 3.100, 0.234, "giant_sH"),
        ("cC6H12", _build_cyclohexane(False), 553.6, 4.075, 0.209, "giant_sH"),
        ("MCH", _build_cyclohexane(True), 572.2, 3.471, 0.235, "giant_sH"),
        ("adamantane", _build_adamantane(), 703.0, 3.100, 0.240, "giant_clathrasil"),
    ]
    for code, mol, tc, pc_mpa, om, fam in giants:
        mols[code] = mol
        meta[code] = {"kind": "real", "family": fam, "tc_k": tc, "pc_mpa": pc_mpa, "omega": om}

    return mols, meta


# ---------------------------------------------------------------------------
# 2. Universal Depolarized TIP4P/Ice Host Builder & General Cage Extractor
# ---------------------------------------------------------------------------

def build_depolarized_tip4pice_lattice(
    name: str,
    H3_mw: np.ndarray,
    X_mw: np.ndarray,
    cage_frac: np.ndarray,
    cage_labels: list[str],
    seed: int = 1,
) -> HydrateLattice:
    """Scale 0 K mW oxygen cell to 273 K TIP4P/Ice and assign zero-dipole 2-in/2-out H-bonds."""
    H3 = H3_mw * SCALE_MW_TO_T4
    X = X_mw * SCALE_MW_TO_T4
    cell = H3.T.copy()  # row vectors for HydrateLattice
    inv_cell = np.linalg.inv(cell)
    S = np.ascontiguousarray((X @ inv_cell) % 1.0)
    N = len(X)

    # Periodic bond graph (check rcut=3.45 A; fallback to 3.35 A if tight)
    G = nx.Graph()
    G.add_nodes_from(range(N))
    for rcut in (3.45, 3.35, 3.55):
        G.clear_edges()
        for i, j, _ in pl.pairs_iter(S, rcut, np.ascontiguousarray(cell)):
            G.add_edge(int(i), int(j))
        if all(d == 4 for _, d in G.degree()):
            break
    assert all(d == 4 for _, d in G.degree()), f"{name}: bond graph not 4-regular!"

    rng = np.random.default_rng(seed)
    DG = nx.DiGraph()
    DG.add_nodes_from(range(N))
    for comp in nx.connected_components(G):
        nodes = list(comp)
        start = nodes[int(rng.integers(0, len(nodes)))]
        for u, v in nx.eulerian_circuit(G.subgraph(comp), source=start):
            DG.add_edge(u, v)

    def vec_unit(u: int, v: int) -> np.ndarray:
        dS = S[v] - S[u]
        dS -= np.round(dS)
        dR = dS @ cell
        return dR / np.linalg.norm(dR)

    dip = np.sum([vec_unit(u, v) for u, v in DG.edges()], axis=0)
    for _ in range(3000):
        if np.linalg.norm(dip) < 1e-4:
            break
        st = int(rng.integers(0, N))
        path = [st]
        pos = {st: 0}
        cur = st
        cyc = None
        for _s in range(40):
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
        ec = [(cyc[k], cyc[(k + 1) % len(cyc)]) for k in range(len(cyc))]
        cdip = np.sum([vec_unit(u, v) for u, v in ec], axis=0)
        nd = dip - 2.0 * cdip
        if np.linalg.norm(nd) < np.linalg.norm(dip) - 1e-6:
            for u, v in ec:
                DG.remove_edge(u, v)
                DG.add_edge(v, u)
            dip = nd

    o_pos = S @ cell
    q_pos = np.empty((3 * N, 3), dtype=np.float64)
    q_val = np.tile(np.array([TIP4PICE_Q_H, TIP4PICE_Q_H, TIP4PICE_Q_M], dtype=np.float64), N)
    for i in range(N):
        outs = list(DG.successors(i))
        u1 = vec_unit(i, outs[0])
        u2 = vec_unit(i, outs[1])
        bis = u1 + u2
        bis /= np.linalg.norm(bis)
        perp = u1 - u2
        perp -= np.dot(perp, bis) * bis
        perp /= np.linalg.norm(perp)
        oi = o_pos[i]
        q_pos[3 * i + 0] = oi + R_OH * (COS_HALF * bis + SIN_HALF * perp)
        q_pos[3 * i + 1] = oi + R_OH * (COS_HALF * bis - SIN_HALF * perp)
        q_pos[3 * i + 2] = oi + TIP4PICE_D_OM * bis

    cage_centers = (cage_frac % 1.0) @ cell
    cage_types = [0 for _ in cage_labels]
    return HydrateLattice(
        structure=name,  # type: ignore[arg-type]
        cell=cell,
        oxygen_pos=o_pos,
        charge_pos=q_pos,
        charge_val=q_val,
        cage_types=cage_types,
        cage_centers=cage_centers,
        seed=seed,
        cage_labels=cage_labels,
    )


def extract_general_cage_environment(lattice: HydrateLattice, cage_index: int, z_wall: int) -> CageEnvironment:
    """Shift periodic TIP4P/Ice lattice so cage_index sits at origin, with exact wall shell count z_wall."""
    center = lattice.cage_centers[cage_index]
    inv_cell = np.linalg.inv(lattice.cell)
    o_raw = lattice.oxygen_pos - center
    frac = o_raw @ inv_cell
    frac -= np.round(frac)
    o_shifted = frac @ lattice.cell
    mol_shift = o_shifted - o_raw
    q_shifted = (lattice.charge_pos.reshape(lattice.n_waters, 3, 3) - center + mol_shift[:, None, :]).reshape(-1, 3)

    # Collect periodic images within 10 A to guarantee complete cage wall even in small cells
    n_rep = np.ceil(10.0 * np.linalg.norm(np.linalg.inv(lattice.cell).T, axis=1)).astype(int)
    pts_list = []
    for ix in range(-n_rep[0], n_rep[0] + 1):
        for iy in range(-n_rep[1], n_rep[1] + 1):
            for iz in range(-n_rep[2], n_rep[2] + 1):
                sh = ix * lattice.cell[0] + iy * lattice.cell[1] + iz * lattice.cell[2]
                img = o_shifted + sh
                d2 = np.sum(img * img, axis=1)
                m = d2 <= 9.5 * 9.5
                if np.any(m):
                    pts_list.append(img[m])
    near_pts = np.vstack(pts_list)
    dists = np.linalg.norm(near_pts, axis=1)
    order = np.argsort(dists)
    wall_pts = near_pts[order[:z_wall]]
    wall_dists = dists[order[:z_wall]]
    hull_eqs = np.asarray(ConvexHull(wall_pts).equations, dtype=np.float64)
    bbox_max = float(np.max(np.abs(wall_pts)))

    return CageEnvironment(
        structure=lattice.structure,
        cage_type=z_wall,
        cage_index=cage_index,
        seed=lattice.seed,
        cell=lattice.cell.copy(),
        oxygen_pos=o_shifted,
        charge_pos=q_shifted,
        charge_val=lattice.charge_val.copy(),
        wall_radius_aa=float(np.mean(wall_dists)),
        min_wall_radius_aa=float(wall_dists[0]),
        cage_label=lattice.cage_labels[cage_index],
        max_wall_radius_aa=float(wall_dists[-1]),
        wall_bbox_max_aa=bbox_max,
        wall_hull_equations=hull_eqs,
    )


def find_voronoi_cages(H3_mw: np.ndarray, X_mw: np.ndarray, r_min_A: float = 3.15, merge_tol: float = 1.80) -> list[dict]:
    """Find all cages (small + giant) in a periodic crystal via Voronoi vertices + Chebyshev center."""
    cell = (H3_mw * SCALE_MW_TO_T4).T
    inv = np.linalg.inv(cell)
    S = ((X_mw * SCALE_MW_TO_T4) @ inv) % 1.0
    pts = []
    for ix in (-1, 0, 1):
        for iy in (-1, 0, 1):
            for iz in (-1, 0, 1):
                cand = S + np.array([ix, iy, iz], float)
                m = np.all((cand >= -0.5) & (cand <= 1.5), axis=1)
                if np.any(m):
                    pts.append(cand[m] @ cell)
    all_X = np.vstack(pts)
    vor = Voronoi(all_X)
    v_S = vor.vertices @ inv
    in_c = np.all((v_S >= -1e-6) & (v_S < 1.0 - 1e-6), axis=1)
    cand_X = vor.vertices[in_c]
    d_min = np.array([float(np.sqrt(np.min(np.sum((all_X - v[None, :]) ** 2, axis=1)))) for v in cand_X])
    keep = np.nonzero(d_min >= r_min_A)[0]
    order = keep[np.argsort(-d_min[keep])]

    centers_S, radii = [], []
    for idx in order:
        sc = (cand_X[idx] @ inv) % 1.0
        if any(np.linalg.norm(((sc - c0) - np.round(sc - c0)) @ cell) < max(merge_tol, 0.55 * r0) for c0, r0 in zip(centers_S, radii)):
            continue
        centers_S.append(sc)
        radii.append(float(d_min[idx]))

    init_s = np.array([[0, 0, 0], [0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]], float)
    out = []
    for sc in centers_S:
        dS = S - sc[None, :]
        dS -= np.round(dS)
        loc = dS @ cell
        # Also include periodic images for small cells
        near = []
        for ix in (-1, 0, 1):
            for iy in (-1, 0, 1):
                for iz in (-1, 0, 1):
                    img = loc + (ix * cell[0] + iy * cell[1] + iz * cell[2])
                    mm = np.sum(img * img, axis=1) <= 9.0 * 9.0
                    if np.any(mm):
                        near.append(img[mm])
        near_pts = np.vstack(near)
        nn = np.argsort(np.linalg.norm(near_pts, axis=1))[:48]
        wpts = near_pts[nn]

        def obj(c: np.ndarray) -> float:
            if np.dot(c, c) > 2.5**2:
                return 100.0 + float(np.dot(c, c))
            return -float(np.min(np.linalg.norm(wpts - c[None, :], axis=1)))

        res = minimize(obj, np.zeros(3), method="Nelder-Mead", options={"initial_simplex": init_s, "maxiter": 300})
        c_opt = res.x
        ds = np.sort(np.linalg.norm(wpts - c_opt[None, :], axis=1))
        r_in = float(ds[0])
        # Estimate wall oxygen count via largest gap between index 14 and 40
        gaps = np.diff(ds[13:40])
        z_est = int(14 + np.argmax(gaps))
        out.append({
            "frac": ((sc + c_opt @ inv) % 1.0).tolist(),
            "r_inscr": round(r_in, 3),
            "r_shell": round(float(np.mean(ds[:z_est])), 3),
            "z_wall": z_est,
        })

    # Post-Chebyshev deduplication: merge any split-pole vertices inside an elongated
    # super-cage (e.g. NON's 38-vertex [5^8.6^12] cavity whose two poles sit 2.11 A apart)
    # into their exact symmetry midpoint and re-evaluate the wall shell.
    merged: list[dict] = []
    used = [False] * len(out)
    for i in range(len(out)):
        if used[i]:
            continue
        grp = [i]
        used[i] = True
        fi = np.array(out[i]["frac"], dtype=float)
        for j in range(i + 1, len(out)):
            if used[j]:
                continue
            fj = np.array(out[j]["frac"], dtype=float)
            dS = fj - fi
            dS -= np.round(dS)
            if float(np.linalg.norm(dS @ cell)) < 3.0:
                grp.append(j)
                used[j] = True
        if len(grp) == 1:
            merged.append(out[i])
        else:
            # Periodic centroid of merged poles
            f0 = np.array(out[grp[0]]["frac"], dtype=float)
            shifts = [np.zeros(3)]
            for idx in grp[1:]:
                ds = np.array(out[idx]["frac"], dtype=float) - f0
                ds -= np.round(ds)
                shifts.append(ds)
            mid_f = (f0 + np.mean(shifts, axis=0)) % 1.0
            dS = S - mid_f[None, :]
            dS -= np.round(dS)
            loc = dS @ cell
            ds_all = np.sort(np.linalg.norm(loc, axis=1))
            gaps = np.diff(ds_all[20:45])
            z_est = int(21 + np.argmax(gaps))
            merged.append({
                "frac": mid_f.tolist(),
                "r_inscr": round(float(ds_all[0]), 3),
                "r_shell": round(float(np.mean(ds_all[:z_est])), 3),
                "z_wall": z_est,
            })
    return merged


def cluster_cages_into_orbits(cages: list[dict], max_orbits: int = 8, tol_r: float = 0.08) -> list[dict]:
    """Cluster cages by (r_inscr, r_shell) into exact symmetry orbits or quantile bins."""
    # First try exact clustering within tol_r on (r_inscr, r_shell)
    clusters: list[list[dict]] = []
    for c in sorted(cages, key=lambda x: (x["r_inscr"], x["r_shell"])):
        placed = False
        for cl in clusters:
            r0 = np.mean([x["r_inscr"] for x in cl])
            s0 = np.mean([x["r_shell"] for x in cl])
            if abs(c["r_inscr"] - r0) <= tol_r and abs(c["r_shell"] - s0) <= tol_r + 0.04:
                cl.append(c)
                placed = True
                break
        if not placed:
            clusters.append([c])

    # If disordered (too many clusters), merge into max_orbits quantile bins by r_inscr
    if len(clusters) > max_orbits:
        sorted_c = sorted(cages, key=lambda x: x["r_inscr"])
        bins = np.array_split(sorted_c, max_orbits)
        clusters = [list(b) for b in bins if len(b) > 0]

    orbits = []
    for idx, cl in enumerate(clusters):
        # Pick the median-r_inscr cage as representative
        cl_sorted = sorted(cl, key=lambda x: x["r_inscr"])
        rep = cl_sorted[len(cl_sorted) // 2]
        r_in_mean = float(np.mean([x["r_inscr"] for x in cl]))
        r_sh_mean = float(np.mean([x["r_shell"] for x in cl]))
        z_med = int(round(float(np.median([x["z_wall"] for x in cl]))))
        orbits.append({
            "orbit_id": f"O{idx+1}_R{r_in_mean:.2f}",
            "count": len(cl),
            "r_inscr_mean_A": round(r_in_mean, 3),
            "r_shell_mean_A": round(r_sh_mean, 3),
            "z_wall": max(14, min(38, z_med)),
            "rep_frac": rep["frac"],
            "all_fracs": [x["frac"] for x in cl],
        })
    return orbits


# ---------------------------------------------------------------------------
# 3. Worker Function: Compute All 50 Guests for One Framework's Cage Orbits
# ---------------------------------------------------------------------------

def compute_framework_cages_worker(task: dict) -> dict:
    """Worker computing exact 6D vdwp.cage free energies across all orbits of one framework."""
    t0 = time.perf_counter()
    name = task["name"]
    H3_mw = np.array(task["H3_mw"], dtype=float)
    X_mw = np.array(task["X_mw"], dtype=float)
    orbits = task["orbits"]
    n_seeds = task["n_seeds"]

    mols, meta = build_phase3_guest_library()

    # Build n_seeds independent depolarized TIP4P/Ice proton-disordered realizations!
    rep_fracs = np.array([o["rep_frac"] for o in orbits], dtype=float)
    rep_labels = [o["orbit_id"] for o in orbits]
    lattices = [
        build_depolarized_tip4pice_lattice(name, H3_mw, X_mw, rep_fracs, rep_labels, seed=100 + s)
        for s in range(n_seeds)
    ]

    orbit_results = []
    for oi, orb in enumerate(orbits):
        # Precompute 3D fields across seeds
        fields = []
        for lat in lattices:
            env = extract_general_cage_environment(lat, oi, z_wall=orb["z_wall"])
            # Ensure half_width covers cavity generously for giant guests like adamantane/MCH
            hw_target = max(env.min_wall_radius_aa - 0.35, env.wall_bbox_max_aa - 0.45, 2.5)
            hw_target = min(hw_target, 5.60)
            spacing = 0.16 if hw_target <= 4.6 else 0.18
            fld = build_cage_potential_field(env, spacing_aa=spacing, half_width_aa=hw_target, lj_cutoff_aa=14.0)
            fields.append(fld)

        guest_f_by_T: dict[str, dict[str, float]] = {f"{T:.2f}": {} for T in TEMPERATURES_K}
        guest_se_273: dict[str, float] = {}

        for gcode, mol in mols.items():
            # Fast steric pre-filter: skip severe core-overlap impossible pairs (e.g. adamantane in 5^12 where f > 400 kJ/mol)
            if (
                mol.max_site_radius_aa >= fields[0].half_width_aa - 0.12
                or (mol.max_site_radius_aa + 1.10 > fields[0].wall_radius_aa + 0.35 and mol.n_sites >= 12)
            ):
                for T in TEMPERATURES_K:
                    guest_f_by_T[f"{T:.2f}"][gcode] = 1e6  # sterically excluded
                guest_se_273[gcode] = 0.0
                continue

            is_mono = (mol.shape == "monatomic")
            n_targ = 16384 if is_mono else 16384
            # Average exp(-beta f) across proton-disordered seeds via log-mean-exp!
            f_seeds_T: dict[float, list[float]] = {T: [] for T in TEMPERATURES_K}
            se_273_list = []
            for s_idx, fld in enumerate(fields):
                hist = integrate_cage(
                    fld,
                    mol,
                    n_voxels_per_axis=6,
                    stage1_pow2=5,
                    target_stage2_samples=n_targ,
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
            "half_width_A": round(fields[0].half_width_aa, 3),
            "f_by_T": guest_f_by_T,
            "se_273": guest_se_273,
        })

    elapsed = time.perf_counter() - t0
    return {
        "name": name,
        "family": task["family"],
        "nw": task["nw"],
        "n_cages": sum(o["count"] for o in orbits),
        "mw_e0": task["mw_e0"],
        "mw_vw": task["mw_vw"],
        "t4_vw_cm3": task["t4_vw_cm3"],
        "mu_e_273_5mpa": task["mu_e_273_5mpa"],
        "n_seeds": n_seeds,
        "elapsed_s": round(elapsed, 2),
        "orbits": orbit_results,
    }


def main() -> None:
    t_start = time.perf_counter()
    cat = json.loads((OUT_DATA / "phase2_master_catalog.json").read_text(encoding="utf-8"))
    _, guest_meta = build_phase3_guest_library()

    # Exact TIP4P/Ice empty-lattice chemical potentials for FK reference crystals
    # and mW-anchored chemical potentials for new 3D QC + non-FK crystals:
    # mu_e(alpha) = mu_e(CS2) + (E0_mW(alpha) - E0_mW(CS2))   [with exact vdwp.crystals values for CS1/CS2/TS1/HS1]
    e0_cs2_mw = -51.311761
    mu_cs2_t4 = vdwp_crystals.mu_e["CS2"]
    vw_ratio = 23.039907104034 / 20.65553286693339

    tasks = []

    # 1. Nine Crystalline Frameworks (4 FK + 1 Hex FK + 4 Top Non-FK)
    crystal_specs = [
        ("CS2", "FK_competitor", 2),
        ("CS1", "FK_competitor", 2),
        ("TS1", "FK_competitor", 2),
        ("HS1", "FK_competitor", 2),
        ("sV", "FK_hex_C14", 2),
        ("HS3", "NonFK_sH", 2),
        ("NON", "NonFK_clathrasil", 2),
        ("DDR", "NonFK_clathrasil", 2),
        ("SGT", "NonFK_clathrasil", 2),
    ]
    print("=== Preparing 12 Clathrate Frameworks & Cage Orbits for 6D vdwp.cage ===")
    for cname, fam, n_seeds in crystal_specs:
        # Use primitive/unit cell with height >= 10 A (SGT has 64 waters in 9.5x9.5x31.7 -> 1x1x1 or 2x2x1)
        H0, X0 = genice3_oxygen_cell(cname, min_height_A=10.5)
        rel = relax_mw_structure(H0, X0, relax_cell="triclinic", maxiter=500)
        cages = find_voronoi_cages(rel["H3"], rel["X"], r_min_A=3.15, merge_tol=1.80)
        # For TS1, resolve 14i vs 14j explicitly (use finer tol_r = 0.02!)
        tol_r = 0.02 if cname == "TS1" else 0.08
        orbits = cluster_cages_into_orbits(cages, max_orbits=8, tol_r=tol_r)
        if cname in vdwp_crystals.mu_e:
            mu_e = float(vdwp_crystals.mu_e[cname])
            t4_vw = float(vdwp_crystals.tip4pice_data[cname].split()[2])
        else:
            mu_e = float(mu_cs2_t4 + (rel["mw_e0_kj_mol"] - e0_cs2_mw))
            t4_vw = float(rel["mw_vw_cm3_mol"] * vw_ratio)
        tasks.append({
            "name": cname,
            "family": fam,
            "nw": rel["nat"],
            "H3_mw": rel["H3"].tolist(),
            "X_mw": rel["X"].tolist(),
            "mw_e0": rel["mw_e0_kj_mol"],
            "mw_vw": rel["mw_vw_cm3_mol"],
            "t4_vw_cm3": round(t4_vw, 4),
            "mu_e_273_5mpa": round(mu_e, 5),
            "n_seeds": n_seeds,
            "orbits": orbits,
        })
        print(f"  {cname:<18} Nw={rel['nat']:>3} Cages={len(cages):>2} Orbits={len(orbits):>2} mu_e={mu_e:8.4f} Vw_T4={t4_vw:6.3f}")

    # 2. Three Flagship 3D Icosahedral Quasicrystal Approximants
    qc3_specs = [
        ("Bergman_1_1_FK", "Icos3D_PureFK", 2, 8, 0.07),
        ("Icos21_F_r1.35_2S", "Icos3D_NonFK", 1, 6, 0.12),
        ("Mackay_1_1_2S", "Icos3D_NonFK", 1, 6, 0.12),
    ]
    for qname, fam, n_seeds, max_orb, tol_r in qc3_specs:
        d = json.loads((OUT_DATA / "phase2_structures" / f"{qname}.json").read_text(encoding="utf-8"))
        H3_mw = np.array(d["H3_A"], float)
        X_mw = np.array(d["X_A"], float)
        cell = (H3_mw * SCALE_MW_TO_T4).T
        inv = np.linalg.inv(cell)
        S_O = ((X_mw * SCALE_MW_TO_T4) @ inv) % 1.0
        S_c = np.array(d["cage_frac"], float) % 1.0
        cages = []
        for sc in S_c:
            dS = S_O - sc[None, :]
            dS -= np.round(dS)
            ds = np.sort(np.linalg.norm(dS @ cell, axis=1))
            gaps = np.diff(ds[13:38])
            z_est = int(14 + np.argmax(gaps))
            cages.append({
                "frac": sc.tolist(),
                "r_inscr": round(float(ds[0]), 3),
                "r_shell": round(float(np.mean(ds[:z_est])), 3),
                "z_wall": z_est,
            })
        orbits = cluster_cages_into_orbits(cages, max_orbits=max_orb, tol_r=tol_r)
        mu_e = float(mu_cs2_t4 + (d["mw_e0_kj_mol"] - e0_cs2_mw))
        t4_vw = float(d["mw_vw_cm3_mol"] * vw_ratio)
        tasks.append({
            "name": qname,
            "family": fam,
            "nw": len(X_mw),
            "H3_mw": H3_mw.tolist(),
            "X_mw": X_mw.tolist(),
            "mw_e0": d["mw_e0_kj_mol"],
            "mw_vw": d["mw_vw_cm3_mol"],
            "t4_vw_cm3": round(t4_vw, 4),
            "mu_e_273_5mpa": round(mu_e, 5),
            "n_seeds": n_seeds,
            "orbits": orbits,
        })
        print(f"  {qname:<18} Nw={len(X_mw):>3} Cages={len(cages):>2} Orbits={len(orbits):>2} mu_e={mu_e:8.4f} Vw_T4={t4_vw:6.3f}")

    total_orbits = sum(len(t["orbits"]) for t in tasks)
    print(f"\n=== Launching 6D vdwp.cage Integration: {len(tasks)} frameworks, {total_orbits} orbits, {len(guest_meta)} guests ===")

    # Order heaviest frameworks first so all 6 workers finish balanced!
    tasks.sort(key=lambda t: -(len(t["orbits"]) * t["n_seeds"]))
    results_map: dict[str, dict] = {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(compute_framework_cages_worker, t): t["name"] for t in tasks}
        for fut in as_completed(futs):
            res = fut.result()
            results_map[res["name"]] = res
            o_big = res["orbits"][-1]
            f_ch4 = o_big["f_by_T"]["273.15"]["CH4"]
            f_mch = o_big["f_by_T"]["273.15"]["MCH"]
            f_ada = o_big["f_by_T"]["273.15"]["adamantane"]
            print(
                f"  DONE {res['name']:<18} ({res['elapsed_s']:5.1f}s) orbits={len(res['orbits']):>2} "
                f"| big_cage R={o_big['r_inscr_mean_A']:.2f}A: CH4={f_ch4:6.2f}, MCH={f_mch:6.1f}, Ada={f_ada:6.1f}",
                flush=True,
            )

    ordered = [results_map[t["name"]] for t in tasks]
    payload = {
        "temperatures_K": TEMPERATURES_K,
        "scale_mw_to_t4": SCALE_MW_TO_T4,
        "guests": guest_meta,
        "frameworks": ordered,
        "total_elapsed_s": round(time.perf_counter() - t_start, 2),
    }
    out_path = OUT_DATA / "phase3_cage_free_energies_6d.json"
    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Phase 3A 6D cage free-energy library ({payload['total_elapsed_s']:.1f}s) -> {out_path}")


if __name__ == "__main__":
    main()
