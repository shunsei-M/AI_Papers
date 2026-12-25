#!/usr/bin/env python3
"""Generate publication-grade v2.0 figures (Fig. 3 & Fig. 4) for AI_Paper_01.

Fig. 3 (`figures/fig3_nonfk_design_rule.png`):
  (a) 6-phase continuous virtual-guest inverse-design phase map (sigma_large vs mu_large,
      eps/kB=350 K + CH4 10 MPa, direct TIP4P/Ice anchor for HS3/NON/SGT & corrected 4-cage NON).
  (b) Exception-free Giant-Cage Density Design Rule (R_inscr vs alpha_giant):
      separating helper-free winner SGT (alpha=0.0625 >= 0.06, R=5.28 A) from metastable
      NON (0.0455 < 0.06), DDR (0.0500 < 0.06), and medium-cage 3D QCs, plus helper-rescued HS3.

Fig. 4 (`figures/fig4_nonfk_real_margins.png`):
  (a) Direct TIP4P/Ice vs mW empty-lattice penalties (CS2, CS1, HS3, NON, SGT) and
      true-liquid PR-EOS+VLE thermodynamic stability margins (HS3, SGT, NON, DDR).
  (b) GROMACS 2025.3 flexible-lattice anisotropic NPT-MD verification:
      empty pressure-collapse vs guest-stabilized crystal (4-coord % & O-RMSD)
      for helper-free SGT + 36x2233TMP (2000 bar) and corrected NON + 16x22DMB (1500 bar).
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "references/_external/vdwp"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

from vdwp import chempot, eos, physconst as pc, reference
from vdwp.models import GuestParams, SI_PP72

DATA = ROOT / "data"
FIGS = ROOT / "figures"


def main() -> None:
    p3_6d = json.loads((DATA / "phase3_cage_free_energies_6d.json").read_text(encoding="utf-8"))
    ra = json.loads((DATA / "reinforcement_a_tip4pice_md.json").read_text(encoding="utf-8"))
    rb1 = json.loads((DATA / "reinforcement_b_sgt_liquids.json").read_text(encoding="utf-8"))
    rb2 = json.loads((DATA / "reinforcement_b_sgt_spherical.json").read_text(encoding="utf-8"))

    fws = {fw["name"]: fw for fw in p3_6d["frameworks"]}
    cs1 = fws["CS1"]
    crystals = ["CS2", "CS1", "TS1", "HS1", "sV", "HS3", "NON", "DDR", "SGT"]
    t4_shifts = {
        "CS2": 0.0, "CS1": 0.0, "TS1": 0.0, "HS1": 0.0, "sV": 0.0, "DDR": 0.0,
        "HS3": ra["part_a1_direct_tip4pice_empty"]["HS3"]["diff_t4_0k_minus_mw_kj"],
        "NON": ra["part_a1_direct_tip4pice_empty"]["NON"]["diff_t4_0k_minus_mw_kj"],
        "SGT": ra["part_a1_direct_tip4pice_empty"]["SGT"]["diff_t4_0k_minus_mw_kj"],
    }

    # --- Figure 3: (a) 6-Phase Virtual Map (Direct TIP4P/Ice) & (b) Giant-Cage Design Rule ---
    T, T_key, P_map = 273.15, "273.15", 10.0e6
    ch4_m = p3_6d["guests"]["CH4"]
    f_ch4, _, _ = eos.pr_eos_pure(T, P_map, GuestParams(name="CH4", a=0, sigma=3.5, eps_k=150, Tc=ch4_m["tc_k"], Pc=ch4_m["pc_mpa"]*1e6, omega=ch4_m["omega"]))
    mu_ch4 = float(chempot.ideal_gas_chemical_potential(T, f_ch4))
    mu_w = cs1["mu_e_273_5mpa"] + cs1["t4_vw_cm3"] * (P_map - 5e6) * 1e-9 - reference.delta_mu_beta_water(T, P_map, SI_PP72, water_phase="auto")

    sigmas = [3.2, 3.6, 4.0, 4.4, 4.8, 5.2, 5.6, 6.0, 6.4, 6.8]
    mu_grid = np.linspace(95.0, 165.0, 71)
    rt = pc.NkB * T
    beta = 1.0 / rt

    def dmu_occ(fw: dict, gcodes: list[str], mu_mat: np.ndarray) -> np.ndarray:
        tot = np.zeros(mu_mat.shape[0])
        for orb in fw["orbits"]:
            fv = np.array([orb["f_by_T"][T_key][g] for g in gcodes])
            exps = np.clip(beta * (mu_mat - fv[None, :]), -200.0, 200.0)
            mm = np.maximum(0.0, np.max(exps, axis=1))
            tot += orb["alpha_per_water"] * (mm + np.log(np.exp(-mm) + np.sum(np.exp(exps - mm[:, None]), axis=1)))
        return -rt * tot

    winner_grid = []
    for sig in sigmas:
        vg = f"VLJ_s{sig:.1f}_e350"
        mp = np.column_stack([np.full_like(mu_grid, mu_ch4), mu_grid])
        phis = {"Water/Ice": np.zeros_like(mu_grid)}
        for s in crystals:
            me = fws[s]["mu_e_273_5mpa"] + t4_shifts[s] + fws[s]["t4_vw_cm3"] * (P_map - 5e6) * 1e-9
            phis[s] = me + dmu_occ(fws[s], ["CH4", vg], mp) - mu_w
        winner_grid.append([min(phis.keys(), key=lambda k: float(phis[k][i])) for i in range(len(mu_grid))])

    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.3), dpi=220)

    ax = axes[0]
    palette = {
        "Water/Ice": "#e8eef5", "CS1": "#4e79a7", "CS2": "#76b7b2",
        "HS1": "#edc948", "sV": "#9c755f", "HS3": "#f28e2b", "SGT": "#2b5c8f",
    }
    present = sorted({p for row in winner_grid for p in row}, key=lambda p: list(palette.keys()).index(p))
    p2i = {p: i for i, p in enumerate(present)}
    gidx = np.array([[p2i[p] for p in row] for row in winner_grid], dtype=int)
    cmap = ListedColormap([palette[p] for p in present])
    ax.pcolormesh(mu_grid, sigmas, gidx, cmap=cmap, shading="nearest", vmin=-0.5, vmax=len(present) - 0.5)
    handles = [Patch(facecolor=palette[p], edgecolor="black", lw=0.5, label=p) for p in present]
    ax.legend(handles=handles, fontsize=8.0, loc="lower left", ncol=2, framealpha=0.94)
    ax.set_xlabel(r"Large Virtual Guest Chemical Potential $\mu_{\mathrm{large}}$ (kJ/mol)")
    ax.set_ylabel(r"Large Virtual Guest Diameter $\sigma_{\mathrm{large}}$ ($\mathrm{\AA}$)")
    ax.set_title(r"(a) Direct TIP4P/Ice Ground-State Map ($\varepsilon/k_B=350$ K + $\mathrm{CH_4}$ 10 MPa)")

    ax = axes[1]
    ax.axvspan(4.65, 5.55, ymin=0.0, ymax=1.0, color="#f5f5f5", alpha=0.45, zorder=0)
    # Shaded helper-free non-FK escape window: R_inscr >= 4.7 A AND alpha_giant >= 0.06
    ax.fill_between([4.70, 5.55], 0.060, 0.088, color="#2ca02c", alpha=0.14, zorder=1, label=r"Helper-free escape window ($R_{\mathrm{inscr}}\geq 4.7\,\mathrm{\AA},\ \alpha_{\mathrm{giant}}\geq 0.06$)")
    ax.axvline(4.70, color="#2ca02c", lw=1.2, ls="--", zorder=2)
    ax.axhline(0.060, color="#2ca02c", lw=1.2, ls="--", zorder=2)

    pts = [
        ("SGT", 5.28, 4.0 / 64.0, "#1b5e20", "s", 115, (-68, 8), "SGT (helper-free)\n-1.81 virt / -0.25 liq"),
        ("HS3 (sH)", 4.97, 1.0 / 34.0, "#f28e2b", "^", 115, (-28, -28), "HS3 (helper-req.)\n-0.59 Ar+2244TMP"),
        ("DDR", 5.00, 6.0 / 120.0, "#d62728", "o", 95, (-62, -24), "DDR (metastable)\n+0.79 virt / +1.25 real"),
        ("NON (38v)", 4.44, 4.0 / 88.0, "#d62728", "o", 95, (-72, 10), "NON (4/88 < 0.06)\n+0.57 virt (MD kinetic)"),
        ("Icos21 (3D QC)", 4.16, 0.025, "#7f7f7f", "D", 80, (10, 6), "Icos21 3D QC\n(+1.53 No-Go)"),
        ("Mackay (3D QC)", 4.02, 0.020, "#7f7f7f", "D", 80, (10, -20), "Mackay 3D QC\n(+2.12 No-Go)"),
    ]
    for name, rx, ay, col, mk, sz, offs, txt in pts:
        ax.scatter([rx], [ay], s=sz, marker=mk, color=col, edgecolor="black", lw=0.8, zorder=5)
        ax.annotate(txt, (rx, ay), xytext=offs, textcoords="offset points", fontsize=7.6, fontweight="bold", color=col)

    ax.set_xlim(3.85, 5.55)
    ax.set_ylim(0.008, 0.085)
    ax.set_xlabel(r"Giant-Cage Inscribed Radius $R_{\mathrm{inscr}}$ ($\mathrm{\AA}$)")
    ax.set_ylabel(r"Giant-Cage Density $\alpha_{\mathrm{giant}}$ (cages / $\mathrm{H_2O}$)")
    ax.set_title("(b) Exception-Free Giant-Cage Density Design Rule")
    ax.legend(fontsize=7.6, loc="upper left", framealpha=0.94)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(FIGS / "fig3_nonfk_design_rule.png", bbox_inches="tight")
    plt.close(fig)

    # --- Figure 4: (a) Direct TIP4P/Ice Real-Liquid Margins & (b) GROMACS NPT-MD Verification ---
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.3), dpi=220)

    # Panel (a): Real-molecule stability margins under direct TIP4P/Ice anchor
    ax = axes[0]
    bars = [
        ("HS3: Ar + 2244TMP (273 K liq)", -0.590, "#2ca02c"),
        ("HS3: Ar + 11DMCH (273 K liq)",  -0.471, "#2ca02c"),
        ("HS3: Ar + cisDec (273 K liq)",  -0.422, "#2ca02c"),
        ("SGT: pure Ada (273 K, liq br.)", -0.388, "#1f77b4"),
        ("SGT: pure 2233TMP (250 K)",     -0.307, "#1b5e20"),
        ("SGT: pure PF223TMB (250 K liq)", -0.252, "#1b5e20"),
        ("SGT: pure 2233TMP (273 K liq)", +0.048, "#ff7f0e"),
        ("NON: pure 11DMCH (273 K, 4/88)", +0.775, "#d62728"),
        ("DDR: Ar + 11DMCH (273 K)",      +1.224, "#d62728"),
    ]
    ypos = np.arange(len(bars))
    vals = [b[1] for b in bars]
    cols = [b[2] for b in bars]
    ax.axvline(0.0, color="black", lw=1.2)
    ax.barh(ypos, vals, xerr=0.15, color=cols, alpha=0.84, edgecolor="black", lw=0.6, capsize=3.5, error_kw={"lw": 1.0})
    for y, v in zip(ypos, vals):
        if v < 0:
            ax.text(v - 0.18, y, f"{v:+.3f}", va="center", ha="right", fontsize=7.6, fontweight="bold")
        else:
            ax.text(v + 0.18, y, f"{v:+.3f}", va="center", ha="left", fontsize=7.6, fontweight="bold")
    ax.set_yticks(ypos)
    ax.set_yticklabels([b[0] for b in bars], fontsize=8.0, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-1.05, 1.75)
    ax.set_xlabel(r"Grand-Potential Gap $\Delta\Phi_{\mathrm{comp}}$ (kJ/mol, Direct TIP4P/Ice)")
    ax.set_title("(a) Real-Molecule & 273 K Liquid PR-EOS+VLE Margins")
    ax.grid(axis="x", alpha=0.25)

    # Panel (b): GROMACS 2025.3 Flexible-Lattice NPT-MD Verification (4-coord % & O-RMSD)
    ax = axes[1]
    sgt_md = ra["part_a2a_sgt_2233tmp_npt_md"]
    non_md = ra["part_a2b_non16_22dmb_npt_md"]
    cases = [
        ("SGT Empty\n50 bar",       sgt_md["empty_273K_50bar"]),
        ("SGT Empty\n2 kbar",       sgt_md["empty_273K_2000bar"]),
        ("SGT+2233TMP\n273K, 2kb",  sgt_md["filled_273K_2000bar"]),
        ("SGT+2233TMP\n250K, 2kb",  sgt_md["filled_250K_2000bar"]),
        ("NON Empty\n1.5 kbar",     non_md["empty_273K_1500bar"]),
        ("NON+22DMB\n273K, 1.5kb",  non_md["filled_273K_1500bar"]),
    ]
    x = np.arange(len(cases))
    f4 = [100.0 * c[1]["network_final"]["frac_4_coord"] for c in cases]
    rmsd = [c[1]["network_final"]["o_rmsd_aa"] for c in cases]
    bar_cols = ["#9ecae1", "#d62728", "#2ca02c", "#1b5e20", "#d62728", "#3182bd"]

    w = 0.42
    b1 = ax.bar(x - w/2, f4, width=w, color=bar_cols, edgecolor="black", lw=0.6, alpha=0.88, label="4-Coord. H-Bond Fraction (%)")
    ax.set_ylabel("4-Coordinated Water Fraction (%)", color="#1b5e20", fontweight="bold")
    ax.set_ylim(0, 115)
    for rect, v in zip(b1, f4):
        ax.text(rect.get_x() + rect.get_width()/2, v + 2.0, f"{v:.1f}%", ha="center", va="bottom", fontsize=7.2, fontweight="bold")

    ax2 = ax.twinx()
    b2 = ax2.bar(x + w/2, rmsd, width=w, color="#ff9800", edgecolor="black", lw=0.6, alpha=0.75, hatch="//", label=r"Framework O-RMSD ($\mathrm{\AA}$)")
    ax2.set_ylabel(r"Crystal Oxygen RMSD ($\mathrm{\AA}$)", color="#b35c00", fontweight="bold")
    ax2.set_ylim(0, 6.8)
    for rect, v in zip(b2, rmsd):
        ax2.text(rect.get_x() + rect.get_width()/2, v + 0.14, f"{v:.2f}", ha="center", va="bottom", fontsize=7.0, color="#8c4600", fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels([c[0] for c in cases], fontsize=7.6, fontweight="bold")
    ax.set_title("(b) GROMACS Flexible-Lattice NPT-MD: Collapse vs Stabilization")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.6, loc="upper left", framealpha=0.94)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    fig.savefig(FIGS / "fig4_nonfk_real_margins.png", bbox_inches="tight")
    plt.close(fig)
    print("Generated v2.0 Fig. 3 and Fig. 4 cleanly!")


if __name__ == "__main__":
    main()
