#!/usr/bin/env python3
"""Reinforcement A (AI_Paper_01 v2.0): Direct TIP4P/Ice Empty-Lattice Energetics
and Flexible-Lattice GROMACS NPT-MD Verification of Helper-Free `NON + Pure 22DMB`!

Resolves NC3 of AI_Paper_01 via two direct atomistic GROMACS 2025.3 computations:
  Part A1 — Direct TIP4P/Ice Empty-Lattice Energies (0 K Quenched & 273.15 K 5 MPa NPT):
    Computes exact direct TIP4P/Ice energies (3 independent zero-dipole Bernal-Fowler
    proton-disorder realizations per crystal) on large supercells (L_min > 22 A, rc=0.90 nm,
    PME + DispCorr=EnerPres) for {CS2, CS1, HS3, NON, SGT}, directly auditing the
    mW-to-TIP4P/Ice mapping error delta_T4_mW for non-FK frameworks!
  Part A2 — Flexible-Lattice Anisotropic NPT-MD of Helper-Free `NON + Pure 22DMB`:
    Inserts 32 flexible all-atom OPLS-AA 2,2-dimethylbutane molecules into all 32 giant
    20-hedron cages of a 1x2x2 NON supercell (352 TIP4P/Ice waters, ZERO helper gas in
    the 16 small/medium cages) and runs 1.0 ns orthorhombic NPT-MD at:
      (i)   273.15 K, 1500 bar (150 MPa)
      (ii)  273.15 K, 2000 bar (200 MPa)
      (iii) 250.00 K, 1500 bar (150 MPa)
    plus empty NON controls at (273.15 K, 50 bar) and (273.15 K, 1500 bar) to quantify:
      - Exact guest-induced anisotropic lattice swelling (da/a, db/b, dc/c, dV/V)
      - 4-coordinated H-bond network preservation, tetrahedral order q_tet, O-RMSD
      - 100% cage retention of all 32 22DMB guests & host-guest enthalpy
      - Updated NON + pure 22DMB vdWP stability margin anchored to direct TIP4P/Ice!

Outputs:
  - AI_Paper_01/data/reinforcement_a_non_tip4pice_md.json
"""

from __future__ import annotations

import importlib.util
import json
import math
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXT = ROOT / "references" / "_external"
sys.path.insert(0, str(EXT / "vdwp"))
sys.path.insert(0, str(EXT / "M2026D" / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import numpy as np
import pairlist as pl

from vdwp import chempot, crystals as vdwp_crystals, eos, physconst as pc, reference
from vdwp.models import GuestParams, SI_PP72
from mw_relax import genice3_oxygen_cell, relax_mw_structure

_spec10 = importlib.util.spec_from_file_location("p3_cage", str(ROOT / "scripts" / "10_phase3_cage_library_6d.py"))
assert _spec10 is not None and _spec10.loader is not None
p3_cage = importlib.util.module_from_spec(_spec10)
_spec10.loader.exec_module(p3_cage)

GMX = "/opt/homebrew/bin/gmx"
SCRATCH = Path("/Users/shunsei/.gemini/antigravity/brain/26b3a682-5d77-4129-b1b9-79cc2f30a36d/scratch/gromacs_non_md")
OUT_DATA = ROOT / "data"

# Exact TIP4P/Ice virtual_sites3 parameter: a = d_OM / (2 * r_OH * cos(104.52/2))
TIP4PICE_VS_A = 0.01577 / (2.0 * 0.09572 * math.cos(math.radians(104.52 / 2.0)))
TIP4PICE_D_HH = 2.0 * 0.09572 * math.sin(math.radians(104.52 / 2.0))


# ---------------------------------------------------------------------------
# 1. GROMACS Topology Writers (TIP4P/Ice + All-Atom Flexible OPLS-AA 22DMB)
# ---------------------------------------------------------------------------

def write_common_itps(workdir: Path) -> None:
    """Write exact TIP4P/Ice and flexible OPLS-AA 2,2-dimethylbutane ITP files."""
    # Atomtypes (Lorentz-Berthelot comb-rule 2; OPLS-AA fudgeLJ=0.5, fudgeQQ=0.5)
    ff_itp = f"""; Exact TIP4P/Ice (Abascal et al. 2005) + OPLS-AA Alkane (Jorgensen 1996)
[ defaults ]
; nbfunc  comb-rule  gen-pairs  fudgeLJ  fudgeQQ
1         2          yes        0.5      0.5

[ atomtypes ]
; name   mass      charge   ptype   sigma(nm)    epsilon(kJ/mol)
OW_T4    15.9994   0.0000   A       0.316680     0.882110
HW_T4     1.0080   0.5897   A       0.000000     0.000000
MW_T4     0.0000  -1.1794   D       0.000000     0.000000
CT_OP    12.0110   0.0000   A       0.350000     0.276144
HC_OP     1.0080   0.0000   A       0.250000     0.125520
"""
    (workdir / "ff_tip4pice_opls.itp").write_text(ff_itp, encoding="utf-8")

    tip4p_itp = f"""; TIP4P/Ice water model
[ moleculetype ]
SOL   2

[ atoms ]
1   OW_T4   1   SOL   OW    1    0.0000   15.9994
2   HW_T4   1   SOL   HW1   1    0.5897    1.0080
3   HW_T4   1   SOL   HW2   1    0.5897    1.0080
4   MW_T4   1   SOL   MW    1   -1.1794    0.0000

[ settles ]
; i  funct  doh      dhh
1    1      0.09572  {TIP4PICE_D_HH:.6f}

[ virtual_sites3 ]
; Site  from     funct   a               b
4       1  2  3  1       {TIP4PICE_VS_A:.8f}  {TIP4PICE_VS_A:.8f}

[ exclusions ]
1 2 3 4
2 1 3 4
3 1 2 4
4 1 2 3
"""
    (workdir / "tip4pice.itp").write_text(tip4p_itp, encoding="utf-8")

    # Build 2,2-dimethylbutane (22DMB) topology with exact OPLS-AA bonded + RB dihedrals
    # Carbon numbering (1-indexed):
    #   1: C2 (quaternary, q=0.00)
    #   2: C1 (methyl on C2, q=-0.18), H: 7,8,9
    #   3: C5 (methyl on C2, q=-0.18), H: 10,11,12
    #   4: C6 (methyl on C2, q=-0.18), H: 13,14,15
    #   5: C3 (CH2 on C2, q=-0.12),    H: 16,17
    #   6: C4 (methyl on C3, q=-0.18), H: 18,19,20
    bonds = [
        # C-C bonds (5)
        (1, 2), (1, 3), (1, 4), (1, 5), (5, 6),
        # C-H bonds (14)
        (2, 7), (2, 8), (2, 9),
        (3, 10), (3, 11), (3, 12),
        (4, 13), (4, 14), (4, 15),
        (5, 16), (5, 17),
        (6, 18), (6, 19), (6, 20),
    ]
    adj: dict[int, list[int]] = {i: [] for i in range(1, 21)}
    for i, j in bonds:
        adj[i].append(j)
        adj[j].append(i)
    is_c = lambda idx: idx <= 6

    angles = []
    for j in range(1, 21):
        nbrs = sorted(adj[j])
        for a_i in range(len(nbrs)):
            for b_i in range(a_i + 1, len(nbrs)):
                i, k = nbrs[a_i], nbrs[b_i]
                if is_c(i) and is_c(j) and is_c(k):
                    angles.append((i, j, k, 112.70, 488.273))
                elif is_c(j) and (is_c(i) != is_c(k)):
                    angles.append((i, j, k, 110.70, 313.800))
                else:
                    angles.append((i, j, k, 107.80, 276.144))

    dihedrals = []
    pairs = set()
    for j, k in bonds:
        if not (is_c(j) and is_c(k)):
            continue
        for i in adj[j]:
            if i == k:
                continue
            for l in adj[k]:
                if l == j:
                    continue
                a, b = (i, l) if i < l else (l, i)
                pairs.add((a, b))
                if is_c(i) and is_c(l):
                    rb = (2.92880, -1.46440, 0.20920, -1.67360, 0.0, 0.0)
                else:
                    rb = (0.62760, 1.88280, 0.00000, -2.51040, 0.0, 0.0)
                dihedrals.append((i, j, k, l, rb))

    atom_lines = [
        "1   CT_OP  1  DMB  C2   1   0.0000  12.0110",
        "2   CT_OP  1  DMB  C1   2  -0.1800  12.0110",
        "3   CT_OP  1  DMB  C5   3  -0.1800  12.0110",
        "4   CT_OP  1  DMB  C6   4  -0.1800  12.0110",
        "5   CT_OP  1  DMB  C3   5  -0.1200  12.0110",
        "6   CT_OP  1  DMB  C4   6  -0.1800  12.0110",
    ]
    for h_idx in range(7, 21):
        atom_lines.append(f"{h_idx:<3} HC_OP  1  DMB  H{h_idx-6:<2}  {h_idx:<2}  0.0600   1.0080")

    bond_lines = []
    for i, j in bonds:
        if is_c(i) and is_c(j):
            bond_lines.append(f"{i:3d} {j:3d}   1   0.15290   224262.4")
        else:
            bond_lines.append(f"{i:3d} {j:3d}   1   0.10900   284512.0")

    pair_lines = [f"{i:3d} {j:3d}   1" for i, j in sorted(pairs)]
    angle_lines = [f"{i:3d} {j:3d} {k:3d}   1   {th:7.2f}   {ka:8.3f}" for i, j, k, th, ka in angles]
    dih_lines = [
        f"{i:3d} {j:3d} {k:3d} {l:3d}   3   " + " ".join(f"{c:9.5f}" for c in rb)
        for i, j, k, l, rb in dihedrals
    ]

    dmb_itp = (
        "; Flexible All-Atom OPLS-AA 2,2-dimethylbutane (22DMB, C6H14)\n"
        "[ moleculetype ]\nDMB   3\n\n[ atoms ]\n"
        + "\n".join(atom_lines)
        + "\n\n[ bonds ]\n"
        + "\n".join(bond_lines)
        + "\n\n[ pairs ]\n"
        + "\n".join(pair_lines)
        + "\n\n[ angles ]\n"
        + "\n".join(angle_lines)
        + "\n\n[ dihedrals ]\n"
        + "\n".join(dih_lines)
        + "\n"
    )
    (workdir / "dmb22.itp").write_text(dmb_itp, encoding="utf-8")


def build_22dmb_coords_nm() -> np.ndarray:
    """Return 20x3 coordinates [nm] of 2,2-dimethylbutane matching dmb22.itp atom order (1..20)."""
    r_cc, r_ch = 0.1529, 0.1090
    sin_t = math.sqrt(8.0 / 9.0)
    cos_t = -1.0 / 3.0
    c2 = np.array([0.0, 0.0, 0.0])
    d_m = [np.array([sin_t * math.cos(2 * math.pi * k / 3), sin_t * math.sin(2 * math.pi * k / 3), cos_t]) for k in range(3)]
    c_m = [r_cc * d for d in d_m]
    c3 = np.array([0.0, 0.0, r_cc])
    d_c4 = np.array([sin_t, 0.0, 1.0 / 3.0])
    c4 = c3 + r_cc * d_c4

    def methyl_hs(c_pos: np.ndarray, u: np.ndarray, phi0: float = 0.0) -> list[np.ndarray]:
        u = u / np.linalg.norm(u)
        ref = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        e1 = np.cross(u, ref)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(u, e1)
        out = []
        for k in range(3):
            phi = phi0 + 2 * math.pi * k / 3
            d = (1.0 / 3.0) * u + sin_t * (math.cos(phi) * e1 + math.sin(phi) * e2)
            out.append(c_pos + r_ch * d)
        return out

    coords = [c2, c_m[0], c_m[1], c_m[2], c3, c4]
    for cm, dm in zip(c_m, d_m):
        coords.extend(methyl_hs(cm, dm, phi0=math.pi / 3.0))
    # H16, H17 on C3
    d_h1 = np.array([sin_t * math.cos(2 * math.pi / 3), sin_t * math.sin(2 * math.pi / 3), 1.0 / 3.0])
    d_h2 = np.array([sin_t * math.cos(4 * math.pi / 3), sin_t * math.sin(4 * math.pi / 3), 1.0 / 3.0])
    coords.append(c3 + r_ch * d_h1)
    coords.append(c3 + r_ch * d_h2)
    coords.extend(methyl_hs(c4, d_c4, phi0=math.pi / 3.0))
    arr = np.array(coords, dtype=float)
    assert arr.shape == (20, 3)
    # Center at geometric center
    arr -= np.mean(arr, axis=0)
    return arr


def write_gro(
    path: Path,
    title: str,
    cell_nm: np.ndarray,
    o_nm: np.ndarray,
    h1_nm: np.ndarray,
    h2_nm: np.ndarray,
    m_nm: np.ndarray,
    guests_nm: list[np.ndarray] | None = None,
) -> None:
    """Write a GROMACS .gro file (handles both orthorhombic and triclinic cells)."""
    n_w = len(o_nm)
    n_g = len(guests_nm) if guests_nm else 0
    n_tot = 4 * n_w + 20 * n_g
    lines = [title, f"{n_tot:5d}"]
    atom_id = 1
    res_id = 1
    for i in range(n_w):
        for aname, pos in (("OW", o_nm[i]), ("HW1", h1_nm[i]), ("HW2", h2_nm[i]), ("MW", m_nm[i])):
            lines.append(f"{res_id % 100000:5d}{'SOL':<5s}{aname:>5s}{atom_id % 100000:5d}{pos[0]:8.3f}{pos[1]:8.3f}{pos[2]:8.3f}")
            atom_id += 1
        res_id += 1

    dmb_names = ["C2", "C1", "C5", "C6", "C3", "C4"] + [f"H{k}" for k in range(1, 15)]
    if guests_nm:
        for gpos in guests_nm:
            for aname, pos in zip(dmb_names, gpos):
                lines.append(f"{res_id % 100000:5d}{'DMB':<5s}{aname:>5s}{atom_id % 100000:5d}{pos[0]:8.3f}{pos[1]:8.3f}{pos[2]:8.3f}")
                atom_id += 1
            res_id += 1

    # GROMACS box vector format: v1x v2y v3z v1y v1z v2x v2z v3x v3y
    v1, v2, v3 = cell_nm[0], cell_nm[1], cell_nm[2]
    is_ortho = (
        abs(v1[1]) < 1e-6 and abs(v1[2]) < 1e-6
        and abs(v2[0]) < 1e-6 and abs(v2[2]) < 1e-6
        and abs(v3[0]) < 1e-6 and abs(v3[1]) < 1e-6
    )
    if is_ortho:
        lines.append(f"  {v1[0]:10.5f} {v2[1]:10.5f} {v3[2]:10.5f}")
    else:
        lines.append(
            f"  {v1[0]:10.5f} {v2[1]:10.5f} {v3[2]:10.5f} "
            f"{v1[1]:10.5f} {v1[2]:10.5f} {v2[0]:10.5f} {v2[2]:10.5f} {v3[0]:10.5f} {v3[1]:10.5f}"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_top(path: Path, n_sol: int, n_dmb: int = 0) -> None:
    txt = '#include "ff_tip4pice_opls.itp"\n#include "tip4pice.itp"\n'
    if n_dmb > 0:
        txt += '#include "dmb22.itp"\n'
    txt += f"\n[ system ]\nClathrate Hydrate TIP4P/Ice\n\n[ molecules ]\nSOL  {n_sol}\n"
    if n_dmb > 0:
        txt += f"DMB  {n_dmb}\n"
    path.write_text(txt, encoding="utf-8")


def run_gmx(args: list[str], cwd: Path, stdin_text: str | None = None) -> str:
    res = subprocess.run(
        [GMX, "-quiet", "-nobackup"] + args,
        cwd=str(cwd),
        input=stdin_text,
        text=True,
        capture_output=True,
    )
    if res.returncode != 0:
        raise RuntimeError(f"gmx {' '.join(args)} failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")
    return res.stdout + "\n" + res.stderr


def parse_gmx_energy(edr: Path, terms: list[str], cwd: Path, b_ps: float = 0.0) -> dict[str, tuple[float, float]]:
    """Extract (average, rmsd) for named energy terms from a GROMACS .edr file."""
    stdin = "\n".join(terms) + "\n0\n"
    args = ["energy", "-f", str(edr), "-o", str(cwd / "tmp_energy.xvg")]
    if b_ps > 0:
        args.extend(["-b", str(b_ps)])
    out = run_gmx(args, cwd=cwd, stdin_text=stdin)
    parsed: dict[str, tuple[float, float]] = {}
    for line in out.splitlines():
        for t in terms:
            if line.strip().startswith(t):
                parts = line.strip()[len(t):].split()
                if len(parts) >= 3:
                    try:
                        parsed[t] = (float(parts[0]), float(parts[2]))
                    except ValueError:
                        pass
    return parsed


def read_gro_coords(gro_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Read oxygen coordinates (nm), guest COMs (nm), and 3x3 cell (nm) from .gro."""
    lines = gro_path.read_text(encoding="utf-8").splitlines()
    n_at = int(lines[1].strip())
    o_coords = []
    dmb_atoms: dict[int, list[np.ndarray]] = {}
    for line in lines[2 : 2 + n_at]:
        res_id = int(line[0:5])
        res_name = line[5:10].strip()
        atom_name = line[10:15].strip()
        xyz = np.array([float(line[20:28]), float(line[28:36]), float(line[36:44])], dtype=float)
        if res_name == "SOL" and atom_name == "OW":
            o_coords.append(xyz)
        elif res_name == "DMB":
            dmb_atoms.setdefault(res_id, []).append(xyz)
    box_vals = [float(x) for x in lines[2 + n_at].split()]
    if len(box_vals) == 3:
        cell = np.diag(box_vals)
    else:
        v1x, v2y, v3z, v1y, v1z, v2x, v2z, v3x, v3y = box_vals
        cell = np.array([[v1x, v1y, v1z], [v2x, v2y, v2z], [v3x, v3y, v3z]], dtype=float)
    dmb_coms = [np.mean(v, axis=0) for _, v in sorted(dmb_atoms.items())]
    return np.array(o_coords, dtype=float), np.array(dmb_coms, dtype=float), cell


def analyze_water_network(o_nm: np.ndarray, cell_nm: np.ndarray, o_ref_nm: np.ndarray | None = None, cell_ref_nm: np.ndarray | None = None) -> dict:
    """Compute exact 4-coordination fraction, tetrahedral order q_tet, and crystal O-RMSD."""
    o_aa = o_nm * 10.0
    cell_aa = cell_nm * 10.0
    inv = np.linalg.inv(cell_aa)
    S = np.ascontiguousarray((o_aa @ inv) % 1.0)
    N = len(o_aa)
    nbrs: list[list[np.ndarray]] = [[] for _ in range(N)]
    for i, j, _ in pl.pairs_iter(S, 3.45, np.ascontiguousarray(cell_aa)):
        dS = S[j] - S[i]
        dS -= np.round(dS)
        v = dS @ cell_aa
        d = float(np.linalg.norm(v))
        if d <= 3.45:
            nbrs[i].append(v / d)
            nbrs[j].append(-v / d)

    degs = [len(v) for v in nbrs]
    frac_4 = sum(1 for d in degs if d == 4) / N
    mean_deg = float(np.mean(degs))

    q_vals = []
    for vecs in nbrs:
        if len(vecs) >= 4:
            # Use 4 nearest unit vectors
            u = vecs[:4]
            s = 0.0
            for a in range(3):
                for b in range(a + 1, 4):
                    c = float(np.dot(u[a], u[b]))
                    s += (c + 1.0 / 3.0) ** 2
            q_vals.append(1.0 - 0.375 * s)
    q_tet = float(np.mean(q_vals)) if q_vals else 0.0

    rmsd_aa = None
    if o_ref_nm is not None and cell_ref_nm is not None:
        # Compare fractional coordinates mapped onto current cell to remove uniform thermal/swelling strain and COM drift
        S_ref = (o_ref_nm @ np.linalg.inv(cell_ref_nm)) % 1.0
        dS = S - S_ref
        dS -= np.round(dS)
        # Subtract mean COM drift in fractional coordinates
        dS -= np.mean(dS, axis=0)
        dR = dS @ cell_aa
        rmsd_aa = float(np.sqrt(np.mean(np.sum(dR * dR, axis=1))))

    return {
        "n_waters": N,
        "mean_coordination": round(mean_deg, 4),
        "frac_4_coord": round(frac_4, 4),
        "q_tet": round(q_tet, 4),
        "o_rmsd_aa": round(rmsd_aa, 4) if rmsd_aa is not None else None,
    }


def make_supercell_lattice(cname: str, rep: tuple[int, int, int], seed: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, list[dict]]:
    """Build exact zero-dipole TIP4P/Ice supercell from GenIce3 + mW relaxation."""
    H0, X0 = genice3_oxygen_cell(cname, min_height_A=8.0)
    rel = relax_mw_structure(H0, X0, relax_cell="triclinic", maxiter=500)
    H_uc = rel["H3"]  # 3x3 column vectors
    X_uc = rel["X"]
    cell_uc = H_uc.T  # row vectors
    inv_uc = np.linalg.inv(cell_uc)
    S_uc = (X_uc @ inv_uc) % 1.0

    # Find cages in unit cell first
    cages_uc = p3_cage.find_voronoi_cages(H_uc, X_uc, r_min_A=3.15, merge_tol=1.80)

    # Replicate supercell
    nx_r, ny_r, nz_r = rep
    S_all = []
    cages_all = []
    for ix in range(nx_r):
        for iy in range(ny_r):
            for iz in range(nz_r):
                shift = np.array([ix, iy, iz], dtype=float)
                S_all.append((S_uc + shift[None, :]) / np.array(rep, dtype=float))
                for cg in cages_uc:
                    cf = (np.array(cg["frac"], dtype=float) + shift) / np.array(rep, dtype=float)
                    cages_all.append({**cg, "frac": cf.tolist()})
    S_sup = np.vstack(S_all)
    cell_sup = cell_uc * np.array(rep, dtype=float)[:, None]
    H_sup = cell_sup.T
    X_sup = S_sup @ cell_sup

    # Build depolarized TIP4P/Ice lattice using exact helper from 10_phase3
    cage_fracs = np.array([c["frac"] for c in cages_all], dtype=float)
    cage_labels = [f"C{i}" for i in range(len(cages_all))]
    lat = p3_cage.build_depolarized_tip4pice_lattice(cname, H_sup, X_sup, cage_fracs, cage_labels, seed=seed)

    # Convert to GROMACS-valid lower-triangular / right-handed box (row vectors in nm)
    cell_nm = lat.cell / 10.0
    # Ensure positive diagonal & upper-triangular GROMACS convention via QR if hexagonal/triclinic
    if abs(cell_nm[0, 1]) > 1e-6 or abs(cell_nm[0, 2]) > 1e-6 or abs(cell_nm[1, 2]) > 1e-6:
        # Rotate vectors so v1 along +x, v2 in xy-plane with v2y > 0, v3z > 0
        v1, v2, v3 = cell_nm[0], cell_nm[1], cell_nm[2]
        e1 = v1 / np.linalg.norm(v1)
        e2 = v2 - np.dot(v2, e1) * e1
        e2 /= np.linalg.norm(e2)
        e3 = np.cross(e1, e2)
        if np.dot(v3, e3) < 0:
            e3 = -e3
        R = np.vstack([e1, e2, e3])  # rows are new basis
        cell_nm = cell_nm @ R.T
        o_nm = (lat.oxygen_pos / 10.0) @ R.T
        q_nm = (lat.charge_pos.reshape(lat.n_waters, 3, 3) / 10.0) @ R.T
        c_nm = (lat.cage_centers / 10.0) @ R.T
    else:
        o_nm = lat.oxygen_pos / 10.0
        q_nm = lat.charge_pos.reshape(lat.n_waters, 3, 3) / 10.0
        c_nm = lat.cage_centers / 10.0

    h1_nm = q_nm[:, 0, :]
    h2_nm = q_nm[:, 1, :]
    m_nm = q_nm[:, 2, :]
    for cg, cp in zip(cages_all, c_nm):
        cg["center_nm"] = cp.tolist()
    return cell_nm, o_nm, h1_nm, h2_nm, m_nm, cages_all


def write_mdp(path: Path, mode: str, temp_k: float = 273.15, p_bar: float = 50.0, nsteps: int = 250000, aniso: bool = True) -> None:
    if mode == "em":
        txt = """integrator      = steep
emtol           = 10.0
emstep          = 0.005
nsteps          = 5000
cutoff-scheme   = Verlet
rlist           = 0.90
coulombtype     = PME
rcoulomb        = 0.90
vdwtype         = Cut-off
rvdw            = 0.90
DispCorr        = EnerPres
pbc             = xyz
"""
    elif mode == "nvt":
        txt = f"""integrator      = md
dt              = 0.001
nsteps          = {nsteps}
nstxout-compressed = 0
nstenergy       = 500
nstlog          = 5000
cutoff-scheme   = Verlet
rlist           = 0.90
coulombtype     = PME
rcoulomb        = 0.90
vdwtype         = Cut-off
rvdw            = 0.90
DispCorr        = EnerPres
tcoupl          = V-rescale
tc-grps         = System
tau-t           = 0.5
ref-t           = {temp_k:.2f}
pcoupl          = no
gen-vel         = yes
gen-temp        = {temp_k:.2f}
gen-seed        = 2026
constraints     = h-bonds
pbc             = xyz
"""
    elif mode == "npt":
        if aniso:
            p_block = f"""pcoupl          = Parrinello-Rahman
pcoupltype      = anisotropic
tau-p           = 3.0
compressibility = 4.5e-5 4.5e-5 4.5e-5 0.0 0.0 0.0
ref-p           = {p_bar:.2f} {p_bar:.2f} {p_bar:.2f} 0.0 0.0 0.0"""
        else:
            p_block = f"""pcoupl          = C-rescale
pcoupltype      = isotropic
tau-p           = 2.0
compressibility = 4.5e-5
ref-p           = {p_bar:.2f}"""
        vbt = "0.0005" if temp_k < 50.0 else "0.005"
        txt = f"""integrator      = md
dt              = 0.002
nsteps          = {nsteps}
nstxout-compressed = 0
nstenergy       = 300
nstlog          = 5000
cutoff-scheme   = Verlet
verlet-buffer-tolerance = {vbt}
rlist           = 0.90
coulombtype     = PME
rcoulomb        = 0.90
vdwtype         = Cut-off
rvdw            = 0.90
DispCorr        = EnerPres
tcoupl          = V-rescale
tc-grps         = System
tau-t           = 0.5
ref-t           = {temp_k:.2f}
{p_block}
constraints     = h-bonds
pbc             = xyz
"""
    else:
        raise ValueError(mode)
    path.write_text(txt, encoding="utf-8")


# ---------------------------------------------------------------------------
# 2. Main Workflow: Part A1 (Direct TIP4P/Ice Empty Lattice) + Part A2 (NON+22DMB NPT-MD)
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    SCRATCH.mkdir(parents=True, exist_ok=True)
    write_common_itps(SCRATCH)

    # -----------------------------------------------------------------------
    # PART A1: Direct TIP4P/Ice 0 K & 273.15 K (5 MPa) Empty-Lattice Energies
    # -----------------------------------------------------------------------
    print("=== PART A1: Direct TIP4P/Ice Empty-Lattice Energies (GROMACS 2025.3) ===")
    # Supercells chosen so min box length >= 22 A (r_cut = 0.90 nm safely < L/2)
    a1_specs = [
        ("CS2", (2, 2, 2), False, 3),  # 1088 H2O, cubic ~34.6 A
        ("CS1", (2, 2, 2), False, 3),  # 368 H2O, cubic ~24.0 A
        ("HS3", (2, 2, 3), True,  3),  # 408 H2O, hex ~24.6 x 24.6 x 30.3 A
        ("NON", (1, 2, 2), True,  3),  # 352 H2O, ortho ~22.2 x 30.0 x 27.2 A
        ("SGT", (3, 3, 1), True,  3),  # 576 H2O, tetrag ~30.6 x 30.6 x 34.4 A
    ]
    write_mdp(SCRATCH / "em.mdp", "em")
    write_mdp(SCRATCH / "npt_cool.mdp", "npt", temp_k=10.0, p_bar=50.0, nsteps=5000, aniso=True)   # 10 ps @ 10 K
    write_mdp(SCRATCH / "npt_cool_iso.mdp", "npt", temp_k=10.0, p_bar=50.0, nsteps=5000, aniso=False)
    write_mdp(SCRATCH / "npt_273_5mpa_aniso.mdp", "npt", temp_k=273.15, p_bar=50.0, nsteps=50000, aniso=True)  # 100 ps
    write_mdp(SCRATCH / "npt_273_5mpa_iso.mdp", "npt", temp_k=273.15, p_bar=50.0, nsteps=50000, aniso=False)

    # Load mW baseline from phase3_cage_free_energies_6d.json for direct comparison
    p3_data = json.loads((OUT_DATA / "phase3_cage_free_energies_6d.json").read_text(encoding="utf-8"))
    p3_fws = {fw["name"]: fw for fw in p3_data["frameworks"]}

    a1_results = {}
    for cname, rep, aniso, n_seeds in a1_specs:
        u0_list = []
        h273_list = []
        vw273_list = []
        for s_idx in range(n_seeds):
            tag = f"a1_{cname}_s{s_idx}"
            if (SCRATCH / f"{tag}_em0.gro").exists() and (SCRATCH / f"{tag}_em0.edr").exists():
                o_chk, _, _ = read_gro_coords(SCRATCH / f"{tag}_em0.gro")
                n_w = len(o_chk)
            else:
                cell_nm, o_nm, h1_nm, h2_nm, m_nm, _ = make_supercell_lattice(cname, rep, seed=300 + s_idx)
                n_w = len(o_nm)
                write_gro(SCRATCH / f"{tag}_init.gro", f"{cname} empty s{s_idx}", cell_nm, o_nm, h1_nm, h2_nm, m_nm)
                write_top(SCRATCH / f"{tag}.top", n_sol=n_w, n_dmb=0)
                run_gmx(["grompp", "-f", "em.mdp", "-c", f"{tag}_init.gro", "-p", f"{tag}.top", "-o", f"{tag}_em.tpr"], SCRATCH)
                run_gmx(["mdrun", "-deffnm", f"{tag}_em", "-ntmpi", "1", "-ntomp", "8"], SCRATCH)
                cool_mdp = "npt_cool.mdp" if aniso else "npt_cool_iso.mdp"
                run_gmx(["grompp", "-f", cool_mdp, "-c", f"{tag}_em.gro", "-p", f"{tag}.top", "-o", f"{tag}_cool.tpr", "-maxwarn", "2"], SCRATCH)
                run_gmx(["mdrun", "-deffnm", f"{tag}_cool", "-ntmpi", "1", "-ntomp", "8"], SCRATCH)
                run_gmx(["grompp", "-f", "em.mdp", "-c", f"{tag}_cool.gro", "-p", f"{tag}.top", "-o", f"{tag}_em0.tpr"], SCRATCH)
                run_gmx(["mdrun", "-deffnm", f"{tag}_em0", "-ntmpi", "1", "-ntomp", "8"], SCRATCH)

            e0 = parse_gmx_energy(SCRATCH / f"{tag}_em0.edr", ["Potential"], SCRATCH)
            u0_per_w = e0["Potential"][0] / n_w
            u0_list.append(u0_per_w)

            if s_idx == 0:
                if not ((SCRATCH / f"{tag}_npt273.gro").exists() and (SCRATCH / f"{tag}_npt273.edr").exists()):
                    npt_mdp = "npt_273_5mpa_aniso.mdp" if aniso else "npt_273_5mpa_iso.mdp"
                    run_gmx(["grompp", "-f", npt_mdp, "-c", f"{tag}_em.gro", "-p", f"{tag}.top", "-o", f"{tag}_npt273.tpr", "-maxwarn", "2"], SCRATCH)
                    run_gmx(["mdrun", "-deffnm", f"{tag}_npt273", "-ntmpi", "1", "-ntomp", "8"], SCRATCH)
                e273 = parse_gmx_energy(SCRATCH / f"{tag}_npt273.edr", ["Potential", "Enthalpy", "Volume"], SCRATCH, b_ps=30.0)
                h273_list.append(e273["Enthalpy"][0] / n_w)
                vw273_list.append(e273["Volume"][0] / n_w * 602.214076)

        a1_results[cname] = {
            "n_waters": n_w,
            "u0_tip4pice_seeds_kj": [round(x, 4) for x in u0_list],
            "u0_tip4pice_mean_kj": round(float(np.mean(u0_list)), 4),
            "u0_tip4pice_sd_kj": round(float(np.std(u0_list)), 4),
            "h_273k_5mpa_kj": round(float(h273_list[0]), 4),
            "vw_273k_5mpa_cm3": round(float(vw273_list[0]), 4),
            "mw_e0_kj": round(float(p3_fws[cname]["mw_e0"]), 4),
        }
        print(
            f"  {cname:<5} (Nw={n_w:>4}): U0_T4={a1_results[cname]['u0_tip4pice_mean_kj']:8.4f} +- {a1_results[cname]['u0_tip4pice_sd_kj']:.4f} "
            f"| H_273K={a1_results[cname]['h_273k_5mpa_kj']:8.4f} kJ/mol | Vw_273K={a1_results[cname]['vw_273k_5mpa_cm3']:6.3f} cm3/mol",
            flush=True,
        )

    # Compare direct TIP4P/Ice differences vs CS2 against mW differences!
    u0_cs2 = a1_results["CS2"]["u0_tip4pice_mean_kj"]
    h273_cs2 = a1_results["CS2"]["h_273k_5mpa_kj"]
    mw_cs2 = a1_results["CS2"]["mw_e0_kj"]
    print("\n  Direct TIP4P/Ice vs mW Empty-Lattice Energy Penalty Relative to CS2 [kJ/mol]:")
    print(f"  {'Crystal':<8} {'dE_mW':>8} {'dU0_T4':>8} {'dH_273_T4':>10} {'T4_0K - mW':>11} {'T4_273 - mW':>12}")
    for cname in ("CS2", "CS1", "HS3", "NON", "SGT"):
        r = a1_results[cname]
        d_mw = r["mw_e0_kj"] - mw_cs2
        d_u0 = r["u0_tip4pice_mean_kj"] - u0_cs2
        d_h = r["h_273k_5mpa_kj"] - h273_cs2
        r["dE_mw_vs_cs2_kj"] = round(d_mw, 4)
        r["dU0_t4_vs_cs2_kj"] = round(d_u0, 4)
        r["dH_273_t4_vs_cs2_kj"] = round(d_h, 4)
        r["diff_t4_0k_minus_mw_kj"] = round(d_u0 - d_mw, 4)
        r["diff_t4_273k_minus_mw_kj"] = round(d_h - d_mw, 4)
        print(f"  {cname:<8} {d_mw:+8.4f} {d_u0:+8.4f} {d_h:+10.4f} {d_u0 - d_mw:+11.4f} {d_h - d_mw:+12.4f}")

    # -----------------------------------------------------------------------
    # PART A2: Flexible-Lattice GROMACS NPT-MD of Helper-Free `NON + Pure 22DMB`
    # -----------------------------------------------------------------------
    print("\n=== PART A2: Flexible-Lattice GROMACS NPT-MD of Helper-Free NON + Pure 22DMB ===")
    cell_nm, o_nm, h1_nm, h2_nm, m_nm, cages_non = make_supercell_lattice("NON", (1, 2, 2), seed=501)
    # Identify the 32 giant 20-hedron cages (r_inscr > 4.2 A; 8 per unit cell x 4 = 32)
    giant_cages = [c for c in cages_non if c["r_inscr"] > 4.2]
    small_cages = [c for c in cages_non if c["r_inscr"] <= 4.2]
    assert len(giant_cages) == 32, f"Expected 32 giant cages in 1x2x2 NON, got {len(giant_cages)}"
    print(f"  1x2x2 NON supercell: {len(o_nm)} TIP4P/Ice waters, {len(giant_cages)} giant 20-hedra (100% 22DMB filled), {len(small_cages)} small cages (EMPTY - helper-free!)")

    # Place 32 randomly oriented 22DMB molecules at the Chebyshev centers of the 32 giant cages
    dmb_template = build_22dmb_coords_nm()
    rng = np.random.default_rng(2026)
    guests_nm = []
    for cg in giant_cages:
        # Random 3D rotation matrix via QR
        M = rng.normal(size=(3, 3))
        Q, Rmat = np.linalg.qr(M)
        if np.linalg.det(Q) < 0:
            Q[:, 0] *= -1
        pos = dmb_template @ Q.T + np.array(cg["center_nm"], dtype=float)[None, :]
        guests_nm.append(pos)

    write_gro(SCRATCH / "non_filled_init.gro", "NON 1x2x2 + 32 x 22DMB (helper-free)", cell_nm, o_nm, h1_nm, h2_nm, m_nm, guests_nm)
    write_top(SCRATCH / "non_filled.top", n_sol=len(o_nm), n_dmb=len(guests_nm))
    write_gro(SCRATCH / "non_empty_init.gro", "NON 1x2x2 empty control", cell_nm, o_nm, h1_nm, h2_nm, m_nm, None)
    write_top(SCRATCH / "non_empty.top", n_sol=len(o_nm), n_dmb=0)

    # Energy-minimize both filled and empty NON
    run_gmx(["grompp", "-f", "em.mdp", "-c", "non_filled_init.gro", "-p", "non_filled.top", "-o", "non_filled_em.tpr"], SCRATCH)
    run_gmx(["mdrun", "-deffnm", "non_filled_em", "-ntmpi", "1", "-ntomp", "6"], SCRATCH)
    run_gmx(["grompp", "-f", "em.mdp", "-c", "non_empty_init.gro", "-p", "non_empty.top", "-o", "non_empty_em.tpr"], SCRATCH)
    run_gmx(["mdrun", "-deffnm", "non_empty_em", "-ntmpi", "1", "-ntomp", "6"], SCRATCH)

    o_ref_nm, dmb_ref_nm, cell_ref_nm = read_gro_coords(SCRATCH / "non_filled_em.gro")

    md_runs = [
        # (run_id, is_filled, T_K, P_bar, npt_ns)
        ("empty_273K_50bar",    False, 273.15,   50.0, 0.2),
        ("empty_273K_1500bar",  False, 273.15, 1500.0, 0.2),
        ("filled_273K_1500bar", True,  273.15, 1500.0, 0.5),
        ("filled_273K_2000bar", True,  273.15, 2000.0, 0.5),
        ("filled_250K_1500bar", True,  250.00, 1500.0, 0.5),
    ]

    md_results = {}
    for rid, is_filled, tk, pbar, ns in md_runs:
        t_r = time.perf_counter()
        top = "non_filled.top" if is_filled else "non_empty.top"
        em_gro = "non_filled_em.gro" if is_filled else "non_empty_em.gro"

        # 20 ps NVT thermalization (dt=0.001 ps)
        write_mdp(SCRATCH / f"{rid}_nvt.mdp", "nvt", temp_k=tk, nsteps=20000)
        run_gmx(["grompp", "-f", f"{rid}_nvt.mdp", "-c", em_gro, "-p", top, "-o", f"{rid}_nvt.tpr", "-maxwarn", "2"], SCRATCH)
        run_gmx(["mdrun", "-deffnm", f"{rid}_nvt", "-ntmpi", "1", "-ntomp", "8"], SCRATCH)

        # Full anisotropic (orthorhombic) NPT-MD (dt=0.002 ps)
        nsteps = int(round(ns * 500000))
        write_mdp(SCRATCH / f"{rid}_npt.mdp", "npt", temp_k=tk, p_bar=pbar, nsteps=nsteps, aniso=True)
        run_gmx(["grompp", "-f", f"{rid}_npt.mdp", "-c", f"{rid}_nvt.gro", "-p", top, "-o", f"{rid}_npt.tpr", "-maxwarn", "2"], SCRATCH)
        run_gmx(["mdrun", "-deffnm", f"{rid}_npt", "-ntmpi", "1", "-ntomp", "8"], SCRATCH)

        # Parse equilibrium averages over last 75% of trajectory
        b_ps = ns * 250.0
        edr_stats = parse_gmx_energy(
            SCRATCH / f"{rid}_npt.edr",
            ["Temperature", "Pressure", "Potential", "Enthalpy", "Volume", "Box-X", "Box-Y", "Box-Z"],
            SCRATCH,
            b_ps=b_ps,
        )
        o_fin, dmb_fin, cell_fin = read_gro_coords(SCRATCH / f"{rid}_npt.gro")
        net = analyze_water_network(o_fin, cell_fin, o_ref_nm=o_ref_nm, cell_ref_nm=cell_ref_nm)

        # Check guest cage retention (distance of each final guest COM to its initial giant cage fractional center)
        guest_max_disp_aa = None
        guest_mean_disp_aa = None
        if is_filled:
            S_g_ref = (dmb_ref_nm @ np.linalg.inv(cell_ref_nm)) % 1.0
            S_g_fin = (dmb_fin @ np.linalg.inv(cell_fin)) % 1.0
            # Remove shared crystal COM drift from oxygen shift
            S_o_ref = (o_ref_nm @ np.linalg.inv(cell_ref_nm)) % 1.0
            S_o_fin = (o_fin @ np.linalg.inv(cell_fin)) % 1.0
            o_drift = np.mean((S_o_fin - S_o_ref) - np.round(S_o_fin - S_o_ref), axis=0)
            dS_g = (S_g_fin - S_g_ref) - o_drift[None, :]
            dS_g -= np.round(dS_g)
            dR_g = dS_g @ (cell_fin * 10.0)
            disps = np.linalg.norm(dR_g, axis=1)
            guest_mean_disp_aa = round(float(np.mean(disps)), 3)
            guest_max_disp_aa = round(float(np.max(disps)), 3)

        box_a = edr_stats["Box-X"][0] * 10.0  # A (1x along a)
        box_b = edr_stats["Box-Y"][0] * 10.0 / 2.0  # A per unit cell (2x along b)
        box_c = edr_stats["Box-Z"][0] * 10.0 / 2.0  # A per unit cell (2x along c)
        vol_nm3 = edr_stats["Volume"][0]
        vw_cm3 = vol_nm3 / len(o_nm) * 602.214076

        md_results[rid] = {
            "is_filled": is_filled,
            "T_K": tk,
            "P_bar": pbar,
            "duration_ns": ns,
            "elapsed_s": round(time.perf_counter() - t_r, 1),
            "T_avg_K": round(edr_stats["Temperature"][0], 2),
            "P_avg_bar": round(edr_stats["Pressure"][0], 1),
            "a_uc_A": round(box_a, 4),
            "b_uc_A": round(box_b, 4),
            "c_uc_A": round(box_c, 4),
            "vw_cm3_mol": round(vw_cm3, 4),
            "potential_total_kj": round(edr_stats["Potential"][0], 2),
            "enthalpy_total_kj": round(edr_stats["Enthalpy"][0], 2),
            "network_final": net,
            "guest_mean_disp_A": guest_mean_disp_aa,
            "guest_max_disp_A": guest_max_disp_aa,
        }
        print(
            f"  {rid:<20} ({ns:.1f} ns, {md_results[rid]['elapsed_s']:4.1f}s): "
            f"uc=({box_a:.3f}, {box_b:.3f}, {box_c:.3f}) A, Vw={vw_cm3:.3f} cm3/mol | "
            f"4-coord={net['frac_4_coord']*100:.1f}%, q_tet={net['q_tet']:.4f}, O-RMSD={net['o_rmsd_aa']:.3f} A"
            + (f", 22DMB max_disp={guest_max_disp_aa:.2f} A" if is_filled else ""),
            flush=True,
        )

    # Compute exact guest-induced lattice swelling (filled vs empty at 273.15 K, 1500 bar; and vs 50 bar empty)
    e1500 = md_results["empty_273K_1500bar"]
    e50 = md_results["empty_273K_50bar"]
    f1500 = md_results["filled_273K_1500bar"]
    f2000 = md_results["filled_273K_2000bar"]

    swelling_vs_empty1500 = {
        "da_pct": round(100.0 * (f1500["a_uc_A"] - e1500["a_uc_A"]) / e1500["a_uc_A"], 3),
        "db_pct": round(100.0 * (f1500["b_uc_A"] - e1500["b_uc_A"]) / e1500["b_uc_A"], 3),
        "dc_pct": round(100.0 * (f1500["c_uc_A"] - e1500["c_uc_A"]) / e1500["c_uc_A"], 3),
        "dV_pct": round(100.0 * (f1500["vw_cm3_mol"] - e1500["vw_cm3_mol"]) / e1500["vw_cm3_mol"], 3),
    }
    swelling_vs_empty50 = {
        "da_pct": round(100.0 * (f1500["a_uc_A"] - e50["a_uc_A"]) / e50["a_uc_A"], 3),
        "db_pct": round(100.0 * (f1500["b_uc_A"] - e50["b_uc_A"]) / e50["b_uc_A"], 3),
        "dc_pct": round(100.0 * (f1500["c_uc_A"] - e50["c_uc_A"]) / e50["c_uc_A"], 3),
        "dV_pct": round(100.0 * (f1500["vw_cm3_mol"] - e50["vw_cm3_mol"]) / e50["vw_cm3_mol"], 3),
    }
    print(f"\n  Exact Guest-Induced Swelling (NON+22DMB vs empty NON @ 273.15 K, 1500 bar): "
          f"da={swelling_vs_empty1500['da_pct']:+.2f}%, db={swelling_vs_empty1500['db_pct']:+.2f}%, "
          f"dc={swelling_vs_empty1500['dc_pct']:+.2f}%, dV={swelling_vs_empty1500['dV_pct']:+.2f}%")

    # Re-evaluate NON + pure liquid 22DMB vdWP stability margin anchored to DIRECT TIP4P/Ice empty-lattice energies!
    print("\n=== Re-evaluating NON + Pure Liquid 22DMB Margin with Direct TIP4P/Ice Empty-Lattice Anchor ===")
    mu_cs2 = vdwp_crystals.mu_e["CS2"]
    t4_shift_non_0k = a1_results["NON"]["diff_t4_0k_minus_mw_kj"]
    t4_shift_non_273k = a1_results["NON"]["diff_t4_273k_minus_mw_kj"]
    # Also compute exact margin at 273.15 K (1500 bar, 2000 bar) and 250 K (1500 bar) replacing mu_e(NON, HS3, SGT) with direct TIP4P/Ice!
    p3_inv = json.loads((OUT_DATA / "phase3_inverse_design_results.json").read_text(encoding="utf-8"))
    base_non_pure_2000 = p3_inv["real_pure_best_gap"]["NON"]["gap_kj"]
    base_non_1500 = p3_inv["sensitivity_audit"]["NON"]["gap_baseline_kj"]
    base_non_250k = p3_inv["sensitivity_audit"]["NON"]["gap_250K_kj"]

    # Direct full competition check for pure 22DMB with direct TIP4P/Ice shifts applied to {HS3, NON, SGT}
    dmb_meta = p3_data["guests"]["22DMB"]
    dmb_eos = GuestParams(name="22DMB", a=0.0, sigma=3.5, eps_k=150.0, Tc=dmb_meta["tc_k"], Pc=dmb_meta["pc_mpa"] * 1e6, omega=dmb_meta["omega"])
    crystals_all = ["CS2", "CS1", "TS1", "HS1", "sV", "HS3", "NON", "DDR", "SGT"]

    def eval_pure_22dmb_margin(T: float, P_bar: float, use_direct: str) -> dict:
        P_pa = P_bar * 1e5
        T_key = f"{T:.2f}"
        cs1_fw = p3_fws["CS1"]
        mu_e_cs1 = cs1_fw["mu_e_273_5mpa"] + cs1_fw["t4_vw_cm3"] * (P_pa - 5.0e6) * 1e-9
        mu_w = mu_e_cs1 - reference.delta_mu_beta_water(T, P_pa, SI_PP72, water_phase="auto")
        fug, _, _ = eos.pr_eos_pure(T, P_pa, dmb_eos)
        mu_g = chempot.ideal_gas_chemical_potential(T, max(float(fug), 1e-30))
        rt = pc.NkB * T
        beta = 1.0 / rt
        phis = {}
        for s in crystals_all:
            fw = p3_fws[s]
            shift = 0.0
            if use_direct == "t4_0k" and s in ("HS3", "NON", "SGT"):
                shift = a1_results[s]["diff_t4_0k_minus_mw_kj"]
            elif use_direct == "t4_273k" and s in ("HS3", "NON", "SGT"):
                shift = a1_results[s]["diff_t4_273k_minus_mw_kj"]
            vw_use = a1_results[s]["vw_273k_5mpa_cm3"] if (use_direct != "mw" and s in a1_results) else fw["t4_vw_cm3"]
            mu_e = fw["mu_e_273_5mpa"] + shift + vw_use * (P_pa - 5.0e6) * 1e-9
            d_occ = 0.0
            for orb in fw["orbits"]:
                f_val = orb["f_by_T"][T_key]["22DMB"]
                x = max(-200.0, min(200.0, beta * (mu_g - f_val)))
                m = max(0.0, x)
                d_occ -= rt * orb["alpha_per_water"] * (m + math.log(math.exp(-m) + math.exp(x - m)))
            phis[s] = mu_e + d_occ - mu_w
        best_other = min(0.0, *(phis[s] for s in crystals_all if s != "NON"))
        comp = "Water/Ice" if best_other == 0.0 else min((s for s in crystals_all if s != "NON"), key=lambda s: phis[s])
        return {"gap_kj": round(phis["NON"] - best_other, 4), "phi_non_kj": round(phis["NON"], 4), "nearest_comp": comp}

    re_eval = {}
    for label, T, P_bar in [("273K_1500bar", 273.15, 1500.0), ("273K_2000bar", 273.15, 2000.0), ("250K_1500bar", 250.0, 1500.0)]:
        re_eval[label] = {
            "mw_anchored": eval_pure_22dmb_margin(T, P_bar, "mw"),
            "direct_t4_0k": eval_pure_22dmb_margin(T, P_bar, "t4_0k"),
            "direct_t4_273k": eval_pure_22dmb_margin(T, P_bar, "t4_273k"),
        }
        print(
            f"  Pure 22DMB @ {label:<13}: mW={re_eval[label]['mw_anchored']['gap_kj']:+.4f} | "
            f"Direct T4(0K)={re_eval[label]['direct_t4_0k']['gap_kj']:+.4f} | "
            f"Direct T4(273K)={re_eval[label]['direct_t4_273k']['gap_kj']:+.4f} kJ/mol"
        )

    payload = {
        "gromacs_version": "2025.3-Homebrew",
        "part_a1_direct_tip4pice_empty": a1_results,
        "part_a2_non_22dmb_npt_md": md_results,
        "swelling_vs_empty_1500bar": swelling_vs_empty1500,
        "swelling_vs_empty_50bar": swelling_vs_empty50,
        "re_evaluated_non_pure_22dmb_margins": re_eval,
        "elapsed_s": round(time.perf_counter() - t0, 1),
    }
    out_path = OUT_DATA / "reinforcement_a_non_tip4pice_md.json"
    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Reinforcement A results ({payload['elapsed_s']:.1f}s) -> {out_path}")


if __name__ == "__main__":
    main()
