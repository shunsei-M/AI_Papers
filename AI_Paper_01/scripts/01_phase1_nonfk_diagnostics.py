#!/usr/bin/env python3
"""Phase 1 Diagnostics & Generalized Graph-Elasticity Benchmark for AI_Paper_01.

Tests first-principles generalizations of M2026F (biharmonic graph elasticity of
six-ring disclinations) across ALL four structural regimes simultaneously:
  1. 74/75 Frank-Kasper (FK) clathrate topologies (mW & TIP4P/Ice)
  2. 7 held-out large-unit-cell FK quasicrystal approximants (N_w <= 9584)
  3. 12 non-FK diagnostic frameworks (HS3, NON, SGT, DDR, SOD, ice0, ice17, Ih, Ic, CRN1, CRN2)
     + 5 FK reference frameworks (CS1, CS2, TS1, HS1, zra-d)
  4. 16 symmetry-inequivalent WWW 4/7-ring defects across 4 matched large supercells

Key physical hypothesis tested (see Main/THEORY_CORE.md & Main/EXPLORATION.md):
  For a q-membered ring of bond length r0 with out-of-plane RMSD z_q,
  3D puckering modifies the effective internal bond angle according to
      cos(alpha_q(z_q)) = -cos(2*pi/q) + (4 * z_q^2 / r0^2) * (1 + cos(2*pi/q))
  - For q <= 5, planar angles are already <= theta_tet = arccos(-1/3), so puckering
    increases angular strain (4-rings cannot relax by puckering).
  - For q >= 6, planar angles are > theta_tet, so 3D puckering relaxes cos(alpha_q)
    toward -1/3 (exact zero strain for chair/boat 6-rings at z_6 = r0/6 = 0.4476 A in mW,
    and near-zero strain for puckered 7/8-rings at z_7 ~ 0.57 A, z_8 ~ 0.63 A).
  Combining:
    (a) Local puckering-relieved quadratic angular strain B_eff (resolves intra-vertex
        sign cancellation on SOD/HS3/SGT/DDR AND zero-strain chair 6-rings on Ih/Ic), and
    (b) Puckering-attenuated biharmonic elasticity S_bih_eff (preserves M2026F's
        exact Laves/FK/QC separation while suppressing 4x overestimation on CRN & WWW defects).
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist

ROOT = Path(__file__).resolve().parent.parent
M2026F_DATA = ROOT / "references" / "_external" / "M2026F" / "data"
OUT_DATA = ROOT / "data"
OUT_FIGS = ROOT / "figures"

COS_TET = -1.0 / 3.0
R0_MW = 2.6855  # Exact mW diamond-cubic (Ic) equilibrium O-O distance (A); r0/6 = 0.44758 A
R0_T4 = 2.7500  # TIP4P/Ice equilibrium O-O distance (A)

ALPHAS = (0.0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.5, 1.0, 5.0, 10.0)


def effective_ring_cos_strain(q: int, z_rms: float, r0: float = R0_MW, clamp_ge6: bool = True) -> float:
    """Return (cos(alpha_q(z_q)) - cos(theta_tet)) for a q-ring with puckering z_rms."""
    c2pi = math.cos(2.0 * math.pi / q)
    cos_a = -c2pi + (4.0 * (z_rms ** 2) / (r0 ** 2)) * (1.0 + c2pi)
    if clamp_ge6 and q >= 6:
        # Once a q>=6 ring reaches ideal tetrahedral folding (chair/boat/twist),
        # further puckering does not create overshoot beyond tetrahedral relaxation.
        cos_a = min(cos_a, COS_TET)
    cos_a = max(-1.0, min(1.0, cos_a))
    return cos_a - COS_TET


def effective_ring_attenuation(q: int, z_rms: float, r0: float = R0_MW) -> float:
    """Dimensionless attenuation factor phi_q(z_q) in [0, 1] for q>=6 puckering relief.

    Equals 1.0 for planar rings (z_q = 0) and decays to 0.0 as z_q reaches the
    ideal tetrahedral puckering amplitude z_ideal(q).
    For q <= 5, planar rings cannot relieve deficit by puckering -> returns 1.0.
    """
    if q < 6:
        return 1.0
    c2pi = math.cos(2.0 * math.pi / q)
    planar_excess = abs(-c2pi - COS_TET)
    if planar_excess < 1e-12:
        return 0.0
    eff_excess = abs(effective_ring_cos_strain(q, z_rms, r0=r0, clamp_ge6=True))
    return eff_excess / planar_excess


def compute_nonyk_features(row: dict, r0: float = R0_MW) -> dict:
    """Compute first-principles local bending B_eff and puckering-screened S_bih features."""
    puck_by_q = {int(k): float(v) for k, v in row["puck_by_q_A"].items()}

    # Angle-weighted ring fractions for q = 4, 5, 6, 7, >=8
    f_ang = {
        4: float(row.get("f_q4_ang", 0.0)),
        5: float(row.get("f_q5_ang", 0.0)),
        6: float(row.get("f_q6_ang", 0.0)),
        7: float(row.get("f_q7_ang", 0.0)),
        8: float(row.get("f_qge8_ang", 0.0)),
    }

    b_planar = 0.0
    b_eff = 0.0
    b_eff_unclamped = 0.0
    b_q4_only = 0.0
    b_q5_only = 0.0
    b_q6plus_eff = 0.0
    phi_ge6_num = 0.0
    phi_ge6_den = 0.0

    for q, frac in f_ang.items():
        if frac <= 0.0:
            continue
        z = puck_by_q.get(q, 0.0)
        if q == 8 and 8 not in puck_by_q:
            # Average available q>=8 puckering if present
            ge8 = [v for k, v in puck_by_q.items() if k >= 8]
            z = float(np.mean(ge8)) if ge8 else 0.0

        d_planar = effective_ring_cos_strain(q, 0.0, r0=r0, clamp_ge6=False)
        d_eff = effective_ring_cos_strain(q, z, r0=r0, clamp_ge6=True)
        d_uncl = effective_ring_cos_strain(q, z, r0=r0, clamp_ge6=False)

        b_planar += frac * (d_planar ** 2)
        b_eff += frac * (d_eff ** 2)
        b_eff_unclamped += frac * (d_uncl ** 2)

        if q == 4:
            b_q4_only += frac * (d_eff ** 2)
        elif q == 5:
            b_q5_only += frac * (d_eff ** 2)
        else:
            b_q6plus_eff += frac * (d_eff ** 2)
            phi_ge6_num += frac * effective_ring_attenuation(q, z, r0=r0)
            phi_ge6_den += frac

    phi_ge6 = (phi_ge6_num / phi_ge6_den) if phi_ge6_den > 0.0 else 1.0
    # Because S_bih is quadratic in curvature kappa_c, screening curvature by phi_ge6
    # scales S_bih by phi_ge6^2 (exact when 6+-ring disclinations drive kappa_c).
    s_bih_inf = float(row["s_bih_inf"])
    s_bih_xi4 = float(row["s_bih_xi4.0"])
    s_bih_eff_inf = (phi_ge6 ** 2) * s_bih_inf
    s_bih_eff_xi4 = (phi_ge6 ** 2) * s_bih_xi4

    # Angle-averaged intra-vertex cancellation variance: dq2_ang - (kappa_bar^2 + s_loc)
    # Since E[kappa_i^2] = kappa_bar^2 + Var(kappa_i) = kappa_bar^2 + s_loc.
    var_intra_planar = max(0.0, float(row["dq2_ang"]) - (float(row["kappa_bar"]) ** 2 + float(row["s_loc"])))

    return {
        "b_planar": b_planar,
        "b_eff": b_eff,
        "b_eff_unclamped": b_eff_unclamped,
        "b_q4_only": b_q4_only,
        "b_q5_only": b_q5_only,
        "b_q6plus_eff": b_q6plus_eff,
        "phi_ge6": phi_ge6,
        "s_bih_inf": s_bih_inf,
        "s_bih_xi4": s_bih_xi4,
        "s_bih_eff_inf": s_bih_eff_inf,
        "s_bih_eff_xi4": s_bih_eff_xi4,
        "var_intra_planar": var_intra_planar,
        "puck_mean_A": float(row["puck_mean_A"]),
    }


def compute_fk_catalog_features(row: dict, r0: float = R0_MW) -> dict:
    """Compute identical B_eff and S_bih_eff features for FK + QC catalog entries."""
    # In FK clathrates, all rings are 5- or 6-rings.
    # Let's recover f_q6_ang from q_bar_ang = 5 + f_q6_ang, using kappa_bar = (q0 - q_bar_ang)*theta_T.
    theta_t = math.acos(1.0 / 3.0)
    q0 = 2.0 * math.pi / theta_t
    q_bar_ang = q0 - float(row["kappa_bar"]) / theta_t
    f_q6_ang = max(0.0, min(1.0, q_bar_ang - 5.0))
    f_q5_ang = 1.0 - f_q6_ang

    z5 = float(row["puck_5_mean"])
    z6 = float(row["puck_6_mean"])

    d5 = effective_ring_cos_strain(5, z5, r0=r0, clamp_ge6=True)
    d6 = effective_ring_cos_strain(6, z6, r0=r0, clamp_ge6=True)
    b_eff = f_q5_ang * (d5 ** 2) + f_q6_ang * (d6 ** 2)

    d5_p = effective_ring_cos_strain(5, 0.0, r0=r0, clamp_ge6=False)
    d6_p = effective_ring_cos_strain(6, 0.0, r0=r0, clamp_ge6=False)
    b_planar = f_q5_ang * (d5_p ** 2) + f_q6_ang * (d6_p ** 2)

    phi6 = effective_ring_attenuation(6, z6, r0=r0)
    s_bih_inf = float(row["s_bih_inf"])
    s_bih_xi4 = float(row["s_bih_xi4.0"])
    s_bih_eff_inf = (phi6 ** 2) * s_bih_inf
    s_bih_eff_xi4 = (phi6 ** 2) * s_bih_xi4
    var_intra_planar = max(0.0, float(row["dq2_ang"]) - (float(row["kappa_bar"]) ** 2 + float(row["s_loc"])))

    return {
        "b_planar": b_planar,
        "b_eff": b_eff,
        "phi_ge6": phi6,
        "s_bih_inf": s_bih_inf,
        "s_bih_xi4": s_bih_xi4,
        "s_bih_eff_inf": s_bih_eff_inf,
        "s_bih_eff_xi4": s_bih_eff_xi4,
        "var_intra_planar": var_intra_planar,
        "puck_mean_A": float(row["puck_all_mean"]),
    }


def fit_ols(X: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, float, np.ndarray]:
    """Plain OLS (no regularization) to test physical interpretability cleanly."""
    A = np.column_stack([np.ones(len(y)), X])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    b = float(coef[0])
    w = coef[1:]
    return w, b, A @ coef


def loocv_ols(X: np.ndarray, y: np.ndarray) -> tuple[float, np.ndarray]:
    A = np.column_stack([np.ones(len(y)), X])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    resid = y - A @ coef
    H_diag = np.diag(A @ np.linalg.pinv(A.T @ A) @ A.T)
    loo_resid = resid / np.maximum(1.0 - H_diag, 1e-9)
    return float(np.sqrt(np.mean(loo_resid ** 2))), loo_resid


def logo_cv_ols(X: np.ndarray, y: np.ndarray, groups: np.ndarray) -> tuple[float, dict]:
    errs = np.zeros(len(y), dtype=float)
    per_group = {}
    for g in np.unique(groups):
        te = groups == g
        tr = ~te
        w, b, _ = fit_ols(X[tr], y[tr])
        pred = b + X[te] @ w
        errs[te] = pred - y[te]
        per_group[str(g)] = {
            "n": int(np.sum(te)),
            "rmse_kj": float(np.sqrt(np.mean((pred - y[te]) ** 2))),
            "mae_kj": float(np.mean(np.abs(pred - y[te]))),
        }
    return float(np.sqrt(np.mean(errs ** 2))), per_group


def make_fk_groups_14(rows: list[dict]) -> np.ndarray:
    """Reproduce exact 14-group VOP Ward clustering from M2026F."""
    keys = sorted({k for r in rows for k in r["vop_fracs"]})
    V = np.array([[r["vop_fracs"].get(k, 0.0) for k in keys] for r in rows], dtype=float)
    Z = linkage(pdist(V, metric="euclidean"), method="ward")
    return fcluster(Z, t=14, criterion="maxclust")


def main() -> None:
    OUT_DATA.mkdir(parents=True, exist_ok=True)
    OUT_FIGS.mkdir(parents=True, exist_ok=True)

    fk_qc = json.loads((M2026F_DATA / "fk_qc_full_catalog.json").read_text(encoding="utf-8"))
    nonyk = json.loads((M2026F_DATA / "nonyk_puckering_defects_full.json").read_text(encoding="utf-8"))

    # 1. Extract datasets
    fk_mw = [r for r in fk_qc if r["family"] == "FK_catalog" and r["mw_4coord"]]
    qc_mw = [r for r in fk_qc if r["family"] != "FK_catalog" and r["mw_4coord"]]
    nonyk_rows = nonyk["nonyk_rows"]
    nonfk_only = [r for r in nonyk_rows if r["category"] not in ("FK_ref", "SpaceFullerene")]

    # Compute features
    fk_feats = [compute_fk_catalog_features(r, r0=R0_MW) for r in fk_mw]
    qc_feats = [compute_fk_catalog_features(r, r0=R0_MW) for r in qc_mw]
    nonyk_feats = [compute_nonyk_features(r, r0=R0_MW) for r in nonyk_rows]

    # Build combined unique dataset (74 FK + 12 non-FK = 86 unique structures)
    # Note: nonyk_rows has 5 FK_ref/SpaceFullerene + 11 non-FK? Let's verify count!
    print(f"Loaded: FK_mW={len(fk_mw)}, QC_mW={len(qc_mw)}, nonyk_rows={len(nonyk_rows)}, nonfk_only={len(nonfk_only)}")
    print("\n=== Diagnostic Table: nonyk_rows (5 FK_ref + non-FK structures) ===")
    print(
        f"{'Name':<8} {'Category':<16} {'E0_mW':>8} {'dE_Ih':>7} "
        f"{'B_plan':>8} {'B_eff':>8} {'phi>=6':>7} {'S_bih':>8} {'S_b_eff':>8} {'z_rms':>6}"
    )
    e_ih = next(r["mw_e0"] for r in nonyk_rows if r["name"] == "Ih")
    for r, f in zip(nonyk_rows, nonyk_feats):
        print(
            f"{r['name']:<8} {r['category']:<16} {r['mw_e0']:>8.3f} {r['mw_e0']-e_ih:>7.3f} "
            f"{f['b_planar']:>8.4f} {f['b_eff']:>8.4f} {f['phi_ge6']:>7.3f} "
            f"{f['s_bih_inf']:>8.5f} {f['s_bih_eff_inf']:>8.5f} {f['puck_mean_A']:>6.3f}"
        )

    # 2. Combined 74 FK + non-FK dataset for universal model testing
    all_rows = []
    all_feats = []
    all_groups = []
    fk_groups_14 = make_fk_groups_14(fk_mw)

    for r, f, g in zip(fk_mw, fk_feats, fk_groups_14):
        all_rows.append({"name": r["name"], "regime": "FK", "category": f"FK_g{g}", "mw_e0": r["mw_e0"]})
        all_feats.append(f)
        all_groups.append(f"FK_g{g}")

    for r, f in zip(nonfk_only, [compute_nonyk_features(x, r0=R0_MW) for x in nonfk_only]):
        all_rows.append({"name": r["name"], "regime": "nonFK", "category": r["category"], "mw_e0": r["mw_e0"]})
        all_feats.append(f)
        all_groups.append(r["category"])

    y_all = np.array([r["mw_e0"] for r in all_rows], dtype=float)
    is_fk = np.array([r["regime"] == "FK" for r in all_rows], dtype=bool)
    is_nonfk = ~is_fk
    groups_all = np.array(all_groups)

    y_qc = np.array([r["mw_e0"] for r in qc_mw], dtype=float)

    # Candidate physical models (strictly low-parameter, 1p to 3p!)
    feature_sets = {
        "M2026F_Baseline_Sbih_1p": ["s_bih_inf"],
        "U1_Beff_only_1p": ["b_eff"],
        "U2_Beff_plus_SbihEff_2p": ["b_eff", "s_bih_eff_inf"],
        "U3_Beff_plus_SbihEffXi4_2p": ["b_eff", "s_bih_eff_xi4"],
        "U4_Beff_plus_SbihRaw_2p": ["b_eff", "s_bih_inf"],
        "U5_Bplanar_plus_SbihRaw_2p": ["b_planar", "s_bih_inf"],
        "U6_Beff_SbihEff_VarIntra_3p": ["b_eff", "s_bih_eff_inf", "var_intra_planar"],
        "U7_Beff_SbihEff_puck_3p": ["b_eff", "s_bih_eff_inf", "puck_mean_A"],
    }

    print("\n=== Unified Model Comparison across ALL 85 structures (74 FK + 11 non-FK) + 7 held-out QC ===")
    results = {}
    for mname, fkeys in feature_sets.items():
        X_all = np.array([[f[k] for k in fkeys] for f in all_feats], dtype=float)
        X_qc = np.array([[f[k] for k in fkeys] for f in qc_feats], dtype=float)

        w, b, yhat = fit_ols(X_all, y_all)
        resid = yhat - y_all
        rmse_all = float(np.sqrt(np.mean(resid ** 2)))
        rmse_fk = float(np.sqrt(np.mean(resid[is_fk] ** 2)))
        rmse_nonfk = float(np.sqrt(np.mean(resid[is_nonfk] ** 2)))
        r2_all = float(1.0 - np.sum(resid ** 2) / np.sum((y_all - y_all.mean()) ** 2))
        loo_rmse, _ = loocv_ols(X_all, y_all)
        logo_rmse, logo_by_grp = logo_cv_ols(X_all, y_all, groups_all)

        # Held-out QC extrapolation
        pred_qc = b + X_qc @ w
        qc_mae_j = float(np.mean(np.abs(pred_qc - y_qc))) * 1000.0

        # Non-FK LOGO-CV (only averaging over non-FK groups held out completely!)
        nonfk_grp_errs = []
        for g in np.unique(groups_all[is_nonfk]):
            te = groups_all == g
            tr = ~te
            wg, bg, _ = fit_ols(X_all[tr], y_all[tr])
            nonfk_grp_errs.extend((bg + X_all[te] @ wg - y_all[te]).tolist())
        nonfk_logo_rmse = float(np.sqrt(np.mean(np.array(nonfk_grp_errs) ** 2)))

        # Pure FK 14-group LOGO-CV when trained on FK only (to check zero degradation on FK!)
        fk_logo_rmse_only, _ = logo_cv_ols(X_all[is_fk], y_all[is_fk], groups_all[is_fk])

        # Specific key diagnostics: Ih, SOD, CRN1, HS3, SGT, DDR
        name_to_err = {r["name"]: float(yhat[i] - y_all[i]) for i, r in enumerate(all_rows)}

        results[mname] = {
            "features": fkeys,
            "intercept_kj": b,
            "weights_kj": {k: float(v) for k, v in zip(fkeys, w)},
            "r2_all": r2_all,
            "rmse_all_kj": rmse_all,
            "rmse_fk_j": rmse_fk * 1000.0,
            "rmse_nonfk_kj": rmse_nonfk,
            "loocv_all_kj": loo_rmse,
            "logo_all_kj": logo_rmse,
            "logo_nonfk_only_kj": nonfk_logo_rmse,
            "logo_fk_only_j": fk_logo_rmse_only * 1000.0,
            "qc_heldout_mae_j": qc_mae_j,
            "key_errors_kj": {
                k: name_to_err[k] for k in ("Ih", "Ic", "SOD", "HS3", "SGT", "DDR", "NON", "ice0", "ice17", "CRN1", "CRN2")
            },
        }
        print(
            f"{mname:<30} | R2={r2_all:6.4f} | All={rmse_all:5.3f} kJ | "
            f"FK={rmse_fk*1000:5.1f} J | nonFK={rmse_nonfk:5.3f} kJ | "
            f"LOGO_all={logo_rmse:5.3f} | LOGO_nonFK={nonfk_logo_rmse:5.3f} | QC_MAE={qc_mae_j:5.1f} J"
        )

    # 3. ZERO-FIT Extrapolation Test on ALL 16 Matched-Supercell WWW 4/7-Ring Defects!!
    # Look! Each WWW defect changes the ring fractions (adding 4-rings and 7-rings) and puckering,
    # plus changes S_bih. Let's test U2_Beff_plus_SbihEff_2p (fitted ONLY on crystal/CRN bulk,
    # ZERO WWW defect training data!) on the 16 WWW defects!!
    print("\n=== ZERO-SHOT Extrapolation to 16 Matched-Supercell WWW 4/7-Ring Defects ===")
    w_u2 = np.array([results["U2_Beff_plus_SbihEff_2p"]["weights_kj"][k] for k in ["b_eff", "s_bih_eff_inf"]])
    b_u2 = results["U2_Beff_plus_SbihEff_2p"]["intercept_kj"]
    k_bend = w_u2[0]
    k_bih = w_u2[1]
    print(f"U2 physical coefficients (fitted on 74 FK + 11 non-FK bulk, ZERO WWW data):")
    print(f"  E0 = {b_u2:.4f} + {k_bend:.4f} * B_eff + {k_bih:.4f} * S_bih_eff_inf  (kJ/mol)")
    print(f"  Compare pure Ih (B_eff=0, S_bih_eff=0): pred={b_u2:.3f} vs true={e_ih:.3f} kJ/mol")

    # For each WWW defect, compute delta(N_w * B_eff) and delta(N_w * S_bih_eff)!
    # Wait: in nonyk_puckering_defects_full.json, defects record f_q4_ang, f_q7_ang, puck_by_q_A,
    # host_puck_by_q_A, and n_ds_bih_inf. Let's inspect what delta(N_w * B_eff) alone predicts!
    host_lookup = {r["name"]: r for r in nonyk_rows}
    www_summary = []
    for host, hblock in nonyk["multisite_www"].items():
        hrow = host_lookup[host]
        h_f5 = float(hrow["f_q5_ang"])
        h_f6 = float(hrow["f_q6_ang"])
        for d in hblock["defects"]:
            nw = int(d["nw"])
            e_true = float(d["e_def_kj"])
            m2_pred = float(d["pred_e_def_kj"]["M2_Biharmonic_1p"])
            m3_pred = float(d["pred_e_def_kj"]["M3_Biharmonic_xi4_1p"])
            f4 = float(d["f_q4_ang"])
            f7 = float(d["f_q7_ang"])
            dp = {int(k): float(v) for k, v in d["puck_by_q_A"].items()}
            hp = {int(k): float(v) for k, v in d["host_puck_by_q_A"].items()}

            # Host B_eff
            b_host = (
                h_f5 * effective_ring_cos_strain(5, hp[5]) ** 2
                + h_f6 * effective_ring_cos_strain(6, hp[6]) ** 2
            )
            # Approximate defect f5, f6 conservation: f4 + f5' + f6' + f7 = 1
            # In a WWW bond switch in a 5/6 host, 4- and 7-rings replace mostly 5/6-rings.
            # Keep ratio of f5'/f6' ~ host ratio for delta(B_eff) estimate:
            rem = 1.0 - f4 - f7
            f5_d = rem * h_f5
            f6_d = rem * h_f6
            b_def = (
                f4 * effective_ring_cos_strain(4, dp[4]) ** 2
                + f5_d * effective_ring_cos_strain(5, dp[5]) ** 2
                + f6_d * effective_ring_cos_strain(6, dp[6]) ** 2
                + f7 * effective_ring_cos_strain(7, dp[7]) ** 2
            )
            n_db_eff = nw * (b_def - b_host)
            e_bend_only = k_bend * n_db_eff

            # Attenuation of the 7-ring defect disclination:
            # In a WWW 4/7 defect, the 4-rings stay unscreened (phi_4 = 1) while 7-rings
            # pucker strongly (phi_7 ~ 0..0.3). Wait: dipole is (q=4, q=7), so if q=7 relaxes
            # to ~0, what is the local vs long-range contribution? Report both e_bend_only and
            # phi_7-screened biharmonic term!
            phi7 = effective_ring_attenuation(7, dp[7])
            n_ds_bih = float(d["n_ds_bih_inf"])
            e_u2_screened = e_bend_only + k_bih * (phi7 ** 2) * n_ds_bih
            www_summary.append({
                "tag": d["tag"],
                "host": host,
                "e_true_kj": e_true,
                "M2_pred_kj": m2_pred,
                "M3_pred_kj": m3_pred,
                "e_bend_only_kj": e_bend_only,
                "e_u2_phi7sq_kj": e_u2_screened,
                "phi7": phi7,
                "n_db_eff": n_db_eff,
            })

    e_trues = np.array([x["e_true_kj"] for x in www_summary])
    e_m2 = np.array([x["M2_pred_kj"] for x in www_summary])
    e_m3 = np.array([x["M3_pred_kj"] for x in www_summary])
    e_bend = np.array([x["e_bend_only_kj"] for x in www_summary])
    e_u2s = np.array([x["e_u2_phi7sq_kj"] for x in www_summary])

    print(f"16 WWW defects (true mean = {e_trues.mean():.2f} +/- {e_trues.std():.2f} kJ/def):")
    print(f"  M2026F M2_Biharmonic_1p : mean={e_m2.mean():.1f} kJ/def | RMSE={np.sqrt(np.mean((e_m2-e_trues)**2)):.1f} kJ/def ({e_m2.mean()/e_trues.mean():.2f}x)")
    print(f"  M2026F M3_Biharmonic_xi4: mean={e_m3.mean():.1f} kJ/def | RMSE={np.sqrt(np.mean((e_m3-e_trues)**2)):.1f} kJ/def ({e_m3.mean()/e_trues.mean():.2f}x)")
    print(f"  Phase1 U2 (B_eff only)  : mean={e_bend.mean():.1f} kJ/def | RMSE={np.sqrt(np.mean((e_bend-e_trues)**2)):.1f} kJ/def ({e_bend.mean()/e_trues.mean():.2f}x)")
    print(f"  Phase1 U2 (B_eff+phi7^2): mean={e_u2s.mean():.1f} kJ/def | RMSE={np.sqrt(np.mean((e_u2s-e_trues)**2)):.1f} kJ/def ({e_u2s.mean()/e_trues.mean():.2f}x)")

    # Print individual non-FK predictions for U2!
    print("\n=== Per-Structure Breakdown for U2_Beff_plus_SbihEff_2p (ONLY 2 physical terms!) ===")
    X_u2 = np.array([[f["b_eff"], f["s_bih_eff_inf"]] for f in all_feats], dtype=float)
    yhat_u2 = b_u2 + X_u2 @ w_u2
    for i, r in enumerate(all_rows):
        if r["regime"] == "nonFK":
            orig_m2 = next(x["preds"]["M2_Biharmonic_1p"] for x in nonyk_rows if x["name"] == r["name"])
            print(
                f"  {r['name']:<8} ({r['category']:<16}): true={r['mw_e0']:7.3f} | "
                f"M2026F_M2={orig_m2:7.3f} (err={orig_m2-r['mw_e0']:+6.3f}) | "
                f"U2_2p={yhat_u2[i]:7.3f} (err={yhat_u2[i]-r['mw_e0']:+6.3f})"
            )

    # Save structured output
    out = {
        "r0_mw_A": R0_MW,
        "counts": {
            "fk_mw": len(fk_mw),
            "qc_mw": len(qc_mw),
            "nonfk_only": len(nonfk_only),
            "www_defects": len(www_summary),
        },
        "models": results,
        "www_zero_shot": {
            "true_mean_kj": float(e_trues.mean()),
            "m2_mean_kj": float(e_m2.mean()),
            "m2_rmse_kj": float(np.sqrt(np.mean((e_m2 - e_trues) ** 2))),
            "m3_mean_kj": float(e_m3.mean()),
            "m3_rmse_kj": float(np.sqrt(np.mean((e_m3 - e_trues) ** 2))),
            "u2_bend_only_mean_kj": float(e_bend.mean()),
            "u2_bend_only_rmse_kj": float(np.sqrt(np.mean((e_bend - e_trues) ** 2))),
            "u2_phi7sq_mean_kj": float(e_u2s.mean()),
            "u2_phi7sq_rmse_kj": float(np.sqrt(np.mean((e_u2s - e_trues) ** 2))),
            "defects": www_summary,
        },
    }
    out_path = OUT_DATA / "phase1_nonfk_analysis.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved Phase 1 analysis JSON -> {out_path}")


if __name__ == "__main__":
    main()
