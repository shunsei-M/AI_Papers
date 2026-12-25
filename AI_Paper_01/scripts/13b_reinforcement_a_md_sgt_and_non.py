#!/usr/bin/env python3
"""Reinforcement A (Part A2): Flexible-Lattice Anisotropic GROMACS 2025.3 NPT-MD
for Helper-Free `SGT + Pure Liquid 2233TMP` AND Corrected 4-Cage/uc `NON + Pure 22DMB`!

Reads the completed Part A1 direct TIP4P/Ice empty-lattice energies (CS2, CS1, HS3, NON, SGT)
already cached in SCRATCH, and runs full anisotropic Parrinello-Rahman NPT-MD on:
  1. `SGT` (2x2x1, 256 TIP4P/Ice waters, 16 ultra-giant 20-hedra, 32 empty small cages):
     - Empty SGT control @ 273.15 K, 50 bar (200 ps) & 2000 bar (200 ps)
     - Helper-free `SGT + 16 x 2233TMP` (flexible all-atom OPLS-AA) @ 273.15 K, 2000 bar (500 ps)
     - Helper-free `SGT + 16 x 2233TMP` @ 250.00 K, 2000 bar (500 ps)
  2. `NON` (1x2x2, 352 TIP4P/Ice waters, EXACT 16 giant 38-vertex [5^8.6^12] cages at Wyckoff 4b):
     - Empty NON controls @ 273.15 K, 50 bar & 1500 bar (already cached in SCRATCH!)
     - Helper-free `NON + 16 x 22DMB` (flexible all-atom OPLS-AA) @ 273.15 K, 1500 bar (500 ps)
     - Helper-free `NON + 16 x 22DMB` @ 250.00 K, 1500 bar (500 ps)

Saves complete Part A1 + Part A2 JSON report to:
  - AI_Paper_01/data/reinforcement_a_tip4pice_md.json
"""

from __future__ import annotations

import importlib.util
import json
import math
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXT = ROOT / "references" / "_external"
sys.path.insert(0, str(EXT / "vdwp"))
sys.path.insert(0, str(EXT / "M2026D" / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import numpy as np

from mw_relax import genice3_oxygen_cell, relax_mw_structure

_spec13 = importlib.util.spec_from_file_location("ra13", str(ROOT / "scripts" / "13_reinforcement_a_non_tip4pice_md.py"))
assert _spec13 is not None and _spec13.loader is not None
ra = importlib.util.module_from_spec(_spec13)
_spec13.loader.exec_module(ra)

_spec12b = importlib.util.spec_from_file_location("rb12b", str(ROOT / "scripts" / "12b_reinforcement_b_sgt_spherical.py"))
assert _spec12b is not None and _spec12b.loader is not None
rb2 = importlib.util.module_from_spec(_spec12b)
_spec12b.loader.exec_module(rb2)

SCRATCH = ra.SCRATCH
OUT_DATA = ROOT / "data"


# ---------------------------------------------------------------------------
# 1. Generic OPLS-AA Alkane Flexible ITP + Coordinates Generator
# ---------------------------------------------------------------------------

def write_alkane_itp(path: Path, resname: str, mol_obj) -> None:
    """Auto-generate exact flexible all-atom OPLS-AA .itp from RigidMolecule coordinates."""
    coords = mol_obj.coords_aa  # (N, 3) in A
    names = mol_obj.site_names
    qs = mol_obj.charge_e
    masses = mol_obj.mass_gmol
    n = len(names)
    is_c = [m > 5.0 for m in masses]

    # Detect exact covalent bonds from geometry (C-C < 1.70 A, C-H < 1.25 A)
    bonds = []
    adj: dict[int, list[int]] = {i: [] for i in range(1, n + 1)}
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(coords[j] - coords[i]))
            if (is_c[i] and is_c[j] and d < 1.70) or ((is_c[i] != is_c[j]) and d < 1.25):
                bonds.append((i + 1, j + 1))
                adj[i + 1].append(j + 1)
                adj[j + 1].append(i + 1)

    angles = []
    for j in range(1, n + 1):
        nb = sorted(adj[j])
        for a in range(len(nb)):
            for b in range(a + 1, len(nb)):
                i, k = nb[a], nb[b]
                if is_c[i - 1] and is_c[j - 1] and is_c[k - 1]:
                    angles.append((i, j, k, 112.70, 488.273))
                elif is_c[j - 1] and (is_c[i - 1] != is_c[k - 1]):
                    angles.append((i, j, k, 110.70, 313.800))
                else:
                    angles.append((i, j, k, 107.80, 276.144))

    dihedrals = []
    pairs = set()
    for j, k in bonds:
        if not (is_c[j - 1] and is_c[k - 1]):
            continue
        for i in adj[j]:
            if i == k:
                continue
            for l in adj[k]:
                if l == j:
                    continue
                a, b = (i, l) if i < l else (l, i)
                pairs.add((a, b))
                if is_c[i - 1] and is_c[l - 1]:
                    rb = (2.92880, -1.46440, 0.20920, -1.67360, 0.0, 0.0)
                else:
                    rb = (0.62760, 1.88280, 0.00000, -2.51040, 0.0, 0.0)
                dihedrals.append((i, j, k, l, rb))

    atom_lines = []
    for idx in range(n):
        atype = "CT_OP" if is_c[idx] else "HC_OP"
        aname = f"C{idx+1}" if is_c[idx] else f"H{idx+1}"
        atom_lines.append(f"{idx+1:3d}  {atype:<6s} 1  {resname:<4s} {aname:<4s} {idx+1:3d} {qs[idx]:8.4f} {masses[idx]:8.4f}")
    bond_lines = [
        f"{i:3d} {j:3d}   1   {'0.15290   224262.4' if (is_c[i-1] and is_c[j-1]) else '0.10900   284512.0'}"
        for i, j in bonds
    ]
    pair_lines = [f"{i:3d} {j:3d}   1" for i, j in sorted(pairs)]
    angle_lines = [f"{i:3d} {j:3d} {k:3d}   1   {th:7.2f}   {ka:8.3f}" for i, j, k, th, ka in angles]
    dih_lines = [
        f"{i:3d} {j:3d} {k:3d} {l:3d}   3   " + " ".join(f"{c:9.5f}" for c in rb)
        for i, j, k, l, rb in dihedrals
    ]
    txt = (
        f"; Flexible All-Atom OPLS-AA {resname}\n"
        f"[ moleculetype ]\n{resname}   3\n\n[ atoms ]\n"
        + "\n".join(atom_lines)
        + "\n\n[ bonds ]\n" + "\n".join(bond_lines)
        + "\n\n[ pairs ]\n" + "\n".join(pair_lines)
        + "\n\n[ angles ]\n" + "\n".join(angle_lines)
        + "\n\n[ dihedrals ]\n" + "\n".join(dih_lines) + "\n"
    )
    path.write_text(txt, encoding="utf-8")


def write_generic_gro(
    path: Path, title: str, cell_nm: np.ndarray,
    o_nm: np.ndarray, h1_nm: np.ndarray, h2_nm: np.ndarray, m_nm: np.ndarray,
    resname: str | None = None, guest_atom_names: list[str] | None = None,
    guests_nm: list[np.ndarray] | None = None,
) -> None:
    n_w = len(o_nm)
    n_g = len(guests_nm) if guests_nm else 0
    n_per_g = len(guest_atom_names) if guest_atom_names else 0
    lines = [title, f"{4*n_w + n_g*n_per_g:5d}"]
    aid, rid = 1, 1
    for i in range(n_w):
        for aname, pos in (("OW", o_nm[i]), ("HW1", h1_nm[i]), ("HW2", h2_nm[i]), ("MW", m_nm[i])):
            lines.append(f"{rid % 100000:5d}{'SOL':<5s}{aname:>5s}{aid % 100000:5d}{pos[0]:8.3f}{pos[1]:8.3f}{pos[2]:8.3f}")
            aid += 1
        rid += 1
    if guests_nm and guest_atom_names and resname:
        for gpos in guests_nm:
            for aname, pos in zip(guest_atom_names, gpos):
                lines.append(f"{rid % 100000:5d}{resname:<5s}{aname:>5s}{aid % 100000:5d}{pos[0]:8.3f}{pos[1]:8.3f}{pos[2]:8.3f}")
                aid += 1
            rid += 1
    v1, v2, v3 = cell_nm[0], cell_nm[1], cell_nm[2]
    lines.append(f"  {v1[0]:10.5f} {v2[1]:10.5f} {v3[2]:10.5f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_generic_top(path: Path, n_sol: int, guest_itp: str | None = None, resname: str | None = None, n_guest: int = 0) -> None:
    txt = '#include "ff_tip4pice_opls.itp"\n#include "tip4pice.itp"\n'
    if guest_itp and n_guest > 0:
        txt += f'#include "{guest_itp}"\n'
    txt += f"\n[ system ]\nClathrate Hydrate TIP4P/Ice\n\n[ molecules ]\nSOL  {n_sol}\n"
    if resname and n_guest > 0:
        txt += f"{resname}  {n_guest}\n"
    path.write_text(txt, encoding="utf-8")


def read_gro_generic(gro_path: Path, guest_resname: str | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lines = gro_path.read_text(encoding="utf-8").splitlines()
    n_at = int(lines[1].strip())
    o_coords = []
    g_atoms: dict[int, list[np.ndarray]] = {}
    for line in lines[2 : 2 + n_at]:
        res_id = int(line[0:5])
        res_name = line[5:10].strip()
        atom_name = line[10:15].strip()
        xyz = np.array([float(line[20:28]), float(line[28:36]), float(line[36:44])], dtype=float)
        if res_name == "SOL" and atom_name == "OW":
            o_coords.append(xyz)
        elif guest_resname and res_name == guest_resname:
            g_atoms.setdefault(res_id, []).append(xyz)
    box_vals = [float(x) for x in lines[2 + n_at].split()]
    cell = np.diag(box_vals[:3])
    g_coms = [np.mean(v, axis=0) for _, v in sorted(g_atoms.items())]
    return np.array(o_coords, dtype=float), np.array(g_coms, dtype=float), cell


def place_guests_no_clash(o_nm: np.ndarray, cell_nm: np.ndarray, centers_nm: list[np.ndarray], template_nm: np.ndarray, seed: int = 2026) -> list[np.ndarray]:
    """Place guests at cage centers choosing best random orientation maximizing min guest-O distance."""
    rng = np.random.default_rng(seed)
    box = np.diag(cell_nm)
    placed = []
    min_all_d = 99.0
    for c_nm in centers_nm:
        best_pos, best_d = None, -1.0
        for _ in range(30):
            M = rng.normal(size=(3, 3))
            Q, _ = np.linalg.qr(M)
            if np.linalg.det(Q) < 0:
                Q[:, 0] *= -1
            pos = template_nm @ Q.T + c_nm[None, :]
            # Compute min distance to all water oxygens (PBC)
            d = pos[:, None, :] - o_nm[None, :, :]
            d -= np.round(d / box[None, None, :]) * box[None, None, :]
            d_min = float(np.min(np.linalg.norm(d, axis=2)))
            if d_min > best_d:
                best_d = d_min
                best_pos = pos
        assert best_pos is not None and best_d > 0.16, f"Guest clash in cage: d_min={best_d:.3f} nm"
        min_all_d = min(min_all_d, best_d)
        placed.append(best_pos)
    # Also verify no guest-guest overlap!
    for i in range(len(placed)):
        for j in range(i + 1, len(placed)):
            d = placed[i][:, None, :] - placed[j][None, :, :]
            d -= np.round(d / box[None, None, :]) * box[None, None, :]
            d_gg = float(np.min(np.linalg.norm(d, axis=2)))
            assert d_gg > 0.25, f"Guest-guest overlap ({i},{j}): {d_gg:.3f} nm!"
    print(f"    Placed {len(placed)} guests cleanly (min guest-O = {min_all_d*10:.2f} A, zero overlaps!)")
    return placed


def run_npt_suite(
    prefix: str, rep: tuple[int, int, int], uc_div: tuple[int, int, int],
    cell_nm: np.ndarray, o_nm: np.ndarray, h1_nm: np.ndarray, h2_nm: np.ndarray, m_nm: np.ndarray,
    resname: str, guest_itp: str, guest_atom_names: list[str], guests_nm: list[np.ndarray],
    runs: list[tuple[str, bool, float, float, float]],
) -> dict:
    """Run EM + NVT + anisotropic NPT-MD for empty controls and filled helper-free hydrate."""
    write_generic_gro(SCRATCH / f"{prefix}_filled_init.gro", f"{prefix} filled", cell_nm, o_nm, h1_nm, h2_nm, m_nm, resname, guest_atom_names, guests_nm)
    write_generic_top(SCRATCH / f"{prefix}_filled.top", len(o_nm), guest_itp, resname, len(guests_nm))
    write_generic_gro(SCRATCH / f"{prefix}_empty_init.gro", f"{prefix} empty", cell_nm, o_nm, h1_nm, h2_nm, m_nm)
    write_generic_top(SCRATCH / f"{prefix}_empty.top", len(o_nm))

    for mode in ("filled", "empty"):
        ra.run_gmx(["grompp", "-f", "em.mdp", "-c", f"{prefix}_{mode}_init.gro", "-p", f"{prefix}_{mode}.top", "-o", f"{prefix}_{mode}_em.tpr", "-maxwarn", "1"], SCRATCH)
        ra.run_gmx(["mdrun", "-deffnm", f"{prefix}_{mode}_em", "-ntmpi", "1", "-ntomp", "8"], SCRATCH)

    o_ref, g_ref, cell_ref = read_gro_generic(SCRATCH / f"{prefix}_filled_em.gro", resname)

    results = {}
    for rid, is_filled, tk, pbar, ns in runs:
        t_r = time.perf_counter()
        full_id = f"{prefix}_{rid}"
        top = f"{prefix}_filled.top" if is_filled else f"{prefix}_empty.top"
        em_gro = f"{prefix}_filled_em.gro" if is_filled else f"{prefix}_empty_em.gro"

        # 20 ps NVT thermalization
        ra.write_mdp(SCRATCH / f"{full_id}_nvt.mdp", "nvt", temp_k=tk, nsteps=20000)
        ra.run_gmx(["grompp", "-f", f"{full_id}_nvt.mdp", "-c", em_gro, "-p", top, "-o", f"{full_id}_nvt.tpr", "-maxwarn", "2"], SCRATCH)
        ra.run_gmx(["mdrun", "-deffnm", f"{full_id}_nvt", "-ntmpi", "1", "-ntomp", "8"], SCRATCH)

        # Anisotropic Parrinello-Rahman NPT-MD
        nsteps = int(round(ns * 500000))
        ra.write_mdp(SCRATCH / f"{full_id}_npt.mdp", "npt", temp_k=tk, p_bar=pbar, nsteps=nsteps, aniso=True)
        ra.run_gmx(["grompp", "-f", f"{full_id}_npt.mdp", "-c", f"{full_id}_nvt.gro", "-p", top, "-o", f"{full_id}_npt.tpr", "-maxwarn", "2"], SCRATCH)
        ra.run_gmx(["mdrun", "-deffnm", f"{full_id}_npt", "-ntmpi", "1", "-ntomp", "8"], SCRATCH)

        b_ps = ns * 250.0
        st = ra.parse_gmx_energy(
            SCRATCH / f"{full_id}_npt.edr",
            ["Temperature", "Pressure", "Potential", "Enthalpy", "Volume", "Box-X", "Box-Y", "Box-Z"],
            SCRATCH, b_ps=b_ps,
        )
        o_fin, g_fin, cell_fin = read_gro_generic(SCRATCH / f"{full_id}_npt.gro", resname if is_filled else None)
        net = ra.analyze_water_network(o_fin, cell_fin, o_ref_nm=o_ref, cell_ref_nm=cell_ref)

        g_mean, g_max = None, None
        if is_filled:
            S_gr = (g_ref @ np.linalg.inv(cell_ref)) % 1.0
            S_gf = (g_fin @ np.linalg.inv(cell_fin)) % 1.0
            S_or = (o_ref @ np.linalg.inv(cell_ref)) % 1.0
            S_of = (o_fin @ np.linalg.inv(cell_fin)) % 1.0
            o_drift = np.mean((S_of - S_or) - np.round(S_of - S_or), axis=0)
            dS = (S_gf - S_gr) - o_drift[None, :]
            dS -= np.round(dS)
            disps = np.linalg.norm(dS @ (cell_fin * 10.0), axis=1)
            g_mean = round(float(np.mean(disps)), 3)
            g_max = round(float(np.max(disps)), 3)

        a_uc = st["Box-X"][0] * 10.0 / uc_div[0]
        b_uc = st["Box-Y"][0] * 10.0 / uc_div[1]
        c_uc = st["Box-Z"][0] * 10.0 / uc_div[2]
        vw = st["Volume"][0] / len(o_nm) * 602.214076

        results[rid] = {
            "is_filled": is_filled, "T_K": tk, "P_bar": pbar, "duration_ns": ns,
            "elapsed_s": round(time.perf_counter() - t_r, 1),
            "T_avg_K": round(st["Temperature"][0], 2), "P_avg_bar": round(st["Pressure"][0], 1),
            "a_uc_A": round(a_uc, 4), "b_uc_A": round(b_uc, 4), "c_uc_A": round(c_uc, 4),
            "vw_cm3_mol": round(vw, 4), "potential_total_kj": round(st["Potential"][0], 2),
            "network_final": net, "guest_mean_disp_A": g_mean, "guest_max_disp_A": g_max,
        }
        print(
            f"    {full_id:<28} ({ns:.1f}ns, {results[rid]['elapsed_s']:4.1f}s): "
            f"uc=({a_uc:.3f},{b_uc:.3f},{c_uc:.3f})A Vw={vw:.3f} | "
            f"4-coord={net['frac_4_coord']*100:5.1f}% q_tet={net['q_tet']:.4f} O-RMSD={net['o_rmsd_aa']:.3f}A"
            + (f" guest_max={g_max:.2f}A" if is_filled else ""),
            flush=True,
        )
    return results


def main() -> None:
    t0 = time.perf_counter()
    SCRATCH.mkdir(parents=True, exist_ok=True)
    ra.write_common_itps(SCRATCH)
    ra.write_mdp(SCRATCH / "em.mdp", "em")

    # 1. Read completed Part A1 direct TIP4P/Ice empty-lattice energies from SCRATCH!
    print("=== Collecting Completed Part A1 Direct TIP4P/Ice Empty-Lattice Energies ===")
    p3_data = json.loads((OUT_DATA / "phase3_cage_free_energies_6d.json").read_text())
    p3_fws = {fw["name"]: fw for fw in p3_data["frameworks"]}
    a1_results = {}
    for cname in ("CS2", "CS1", "HS3", "NON", "SGT"):
        u0_list = []
        for s in range(3):
            tag = f"a1_{cname}_s{s}"
            o_chk, _, cell_chk = ra.read_gro_coords(SCRATCH / f"{tag}_em0.gro")
            n_w = len(o_chk)
            net0 = ra.analyze_water_network(o_chk, cell_chk)
            assert net0["frac_4_coord"] == 1.0, f"{tag}_em0 not 100% 4-coord!"
            e0 = ra.parse_gmx_energy(SCRATCH / f"{tag}_em0.edr", ["Potential"], SCRATCH)
            u0_list.append(e0["Potential"][0] / n_w)
        e273 = ra.parse_gmx_energy(SCRATCH / f"a1_{cname}_s0_npt273.edr", ["Enthalpy", "Volume"], SCRATCH, b_ps=30.0)
        o273, _, cell273 = ra.read_gro_coords(SCRATCH / f"a1_{cname}_s0_npt273.gro")
        net273 = ra.analyze_water_network(o273, cell273)
        a1_results[cname] = {
            "n_waters": n_w,
            "u0_tip4pice_seeds_kj": [round(x, 4) for x in u0_list],
            "u0_tip4pice_mean_kj": round(float(np.mean(u0_list)), 4),
            "u0_tip4pice_sd_kj": round(float(np.std(u0_list)), 4),
            "h_273k_5mpa_kj": round(e273["Enthalpy"][0] / n_w, 4),
            "vw_273k_5mpa_cm3": round(e273["Volume"][0] / n_w * 602.214076, 4),
            "empty_273k_4coord": net273["frac_4_coord"],
            "empty_273k_qtet": net273["q_tet"],
            "mw_e0_kj": round(float(p3_fws[cname]["mw_e0"]), 4),
        }
    u0_cs2 = a1_results["CS2"]["u0_tip4pice_mean_kj"]
    mw_cs2 = a1_results["CS2"]["mw_e0_kj"]
    for cname, r in a1_results.items():
        r["dE_mw_vs_cs2_kj"] = round(r["mw_e0_kj"] - mw_cs2, 4)
        r["dU0_t4_vs_cs2_kj"] = round(r["u0_tip4pice_mean_kj"] - u0_cs2, 4)
        r["diff_t4_0k_minus_mw_kj"] = round(r["dU0_t4_vs_cs2_kj"] - r["dE_mw_vs_cs2_kj"], 4)
        print(f"  {cname:<4}: dE_mW={r['dE_mw_vs_cs2_kj']:+7.4f} | dU0_T4={r['dU0_t4_vs_cs2_kj']:+7.4f} (diff={r['diff_t4_0k_minus_mw_kj']:+7.4f}) | empty_273K 4-coord={r['empty_273k_4coord']*100:.1f}%")

    # 2. Helper-Free `SGT + 36 x 2233TMP` Flexible-Lattice NPT-MD (3x3x1 SGT, 576 waters, 36 giant cages, L_min=28.5 A)
    print("\n=== PART A2a: Flexible-Lattice NPT-MD of Helper-Free SGT + 36 x 2233TMP ===")
    mol_tmp = rb2._build_2233tmp()
    write_alkane_itp(SCRATCH / "tmp2233.itp", "TMP", mol_tmp)
    tmp_names = [f"C{i+1}" if m > 5 else f"H{i+1}" for i, m in enumerate(mol_tmp.mass_gmol)]
    tmp_coords_nm = (mol_tmp.coords_aa - np.mean(mol_tmp.coords_aa, axis=0)) / 10.0

    cell_sgt, o_sgt, h1_sgt, h2_sgt, m_sgt, cages_sgt = ra.make_supercell_lattice("SGT", (3, 3, 1), seed=601)
    giant_sgt = [c for c in cages_sgt if c["r_inscr"] > 4.5]
    assert len(o_sgt) == 576 and len(giant_sgt) == 36, f"SGT mismatch: Nw={len(o_sgt)}, giant={len(giant_sgt)}"
    print(f"  SGT 3x3x1: {len(o_sgt)} TIP4P/Ice waters, {len(giant_sgt)} giant 20-hedra (100% 2233TMP), {len(cages_sgt)-len(giant_sgt)} small cages (EMPTY)")
    guests_sgt = place_guests_no_clash(o_sgt, cell_sgt, [np.array(c["center_nm"]) for c in giant_sgt], tmp_coords_nm, seed=2026)

    sgt_md = run_npt_suite(
        "sgt", (3, 3, 1), (3, 3, 1), cell_sgt, o_sgt, h1_sgt, h2_sgt, m_sgt,
        "TMP", "tmp2233.itp", tmp_names, guests_sgt,
        runs=[
            ("empty_273K_50bar",    False, 273.15,   50.0, 0.15),
            ("empty_273K_2000bar",  False, 273.15, 2000.0, 0.15),
            ("filled_273K_2000bar", True,  273.15, 2000.0, 0.30),
            ("filled_250K_2000bar", True,  250.00, 2000.0, 0.30),
        ],
    )

    # 3. Corrected 4-Cage/uc `NON + 16 x 22DMB` Flexible-Lattice NPT-MD (1x2x2 NON, 352 waters, 16 true 38v cages!)
    print("\n=== PART A2b: Flexible-Lattice NPT-MD of Corrected 4-Cage/uc NON + 16 x 22DMB ===")
    cell_non, o_non, h1_non, h2_non, m_non, _ = ra.make_supercell_lattice("NON", (1, 2, 2), seed=501)
    # Exact 4b Wyckoff centers in unit cell, replicated 1x2x2 -> 16 true 38-vertex [5^8.6^12] cages!
    uc_4b = np.array([[0.0, 0.0, 0.5], [0.5, 0.5, 0.5], [0.0, 0.5, 0.0], [0.5, 0.0, 0.0]], float)
    non_centers_nm = []
    for iy in range(2):
        for iz in range(2):
            for f0 in uc_4b:
                fsup = (f0 + np.array([0.0, iy, iz])) / np.array([1.0, 2.0, 2.0])
                non_centers_nm.append(fsup @ cell_non)
    assert len(o_non) == 352 and len(non_centers_nm) == 16
    print(f"  NON 1x2x2: {len(o_non)} TIP4P/Ice waters, {len(non_centers_nm)} exact 38-vertex [5^8.6^12] cages (100% 22DMB)")
    dmb_coords_nm = ra.build_22dmb_coords_nm()
    dmb_names = ["C2", "C1", "C5", "C6", "C3", "C4"] + [f"H{k}" for k in range(1, 15)]
    guests_non = place_guests_no_clash(o_non, cell_non, non_centers_nm, dmb_coords_nm, seed=2027)

    non_md = run_npt_suite(
        "non16", (1, 2, 2), (1, 2, 2), cell_non, o_non, h1_non, h2_non, m_non,
        "DMB", "dmb22.itp", dmb_names, guests_non,
        runs=[
            ("empty_273K_50bar",    False, 273.15,   50.0, 0.15),
            ("empty_273K_1500bar",  False, 273.15, 1500.0, 0.15),
            ("filled_273K_1500bar", True,  273.15, 1500.0, 0.30),
            ("filled_250K_1500bar", True,  250.00, 1500.0, 0.30),
        ],
    )

    # Compute exact guest-induced swelling metrics for SGT (where empty SGT stays intact!)
    se50 = sgt_md["empty_273K_50bar"]
    se2000 = sgt_md["empty_273K_2000bar"]
    sf2000 = sgt_md["filled_273K_2000bar"]
    sgt_swelling_vs_2000 = {
        "da_pct": round(100.0 * (sf2000["a_uc_A"] - se2000["a_uc_A"]) / se2000["a_uc_A"], 3),
        "dc_pct": round(100.0 * (sf2000["c_uc_A"] - se2000["c_uc_A"]) / se2000["c_uc_A"], 3),
        "dV_pct": round(100.0 * (sf2000["vw_cm3_mol"] - se2000["vw_cm3_mol"]) / se2000["vw_cm3_mol"], 3),
    }
    sgt_swelling_vs_50 = {
        "da_pct": round(100.0 * (sf2000["a_uc_A"] - se50["a_uc_A"]) / se50["a_uc_A"], 3),
        "dc_pct": round(100.0 * (sf2000["c_uc_A"] - se50["c_uc_A"]) / se50["c_uc_A"], 3),
        "dV_pct": round(100.0 * (sf2000["vw_cm3_mol"] - se50["vw_cm3_mol"]) / se50["vw_cm3_mol"], 3),
    }
    print(f"\n  SGT+2233TMP Swelling vs Empty SGT @ 273.15 K, 2000 bar: da={sgt_swelling_vs_2000['da_pct']:+.2f}%, dc={sgt_swelling_vs_2000['dc_pct']:+.2f}%, dV={sgt_swelling_vs_2000['dV_pct']:+.2f}%")

    payload = {
        "gromacs_version": "2025.3-Homebrew",
        "part_a1_direct_tip4pice_empty": a1_results,
        "part_a2a_sgt_2233tmp_npt_md": sgt_md,
        "sgt_swelling_vs_empty_2000bar": sgt_swelling_vs_2000,
        "sgt_swelling_vs_empty_50bar": sgt_swelling_vs_50,
        "part_a2b_non16_22dmb_npt_md": non_md,
        "elapsed_s": round(time.perf_counter() - t0, 1),
    }
    out_path = OUT_DATA / "reinforcement_a_tip4pice_md.json"
    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved complete Reinforcement A report ({payload['elapsed_s']:.1f}s) -> {out_path}")


if __name__ == "__main__":
    main()
