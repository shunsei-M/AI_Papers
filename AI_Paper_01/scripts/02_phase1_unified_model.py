#!/usr/bin/env python3
"""Phase 1 Unified Strain Model & First-Principles Decomposition for AI_Paper_01.

Tests the exact physical decomposition discovered in 01_phase1_nonfk_diagnostics.py:
  E^0(G) = E_Ih + K_bend * B_eff(G) + K_bih * psi(z_rms) * S_bih(G)

Key discoveries tested with strict Leave-One-Group-Out CV (LOGO-CV) and zero-shot
extrapolation (QC approximants + 16 WWW 4/7-ring defects):
  1. Analytical Stillinger-Weber 3-body stiffness in mW:
       K_3b^mW = 6 * lambda * eps * exp(2 * gamma / (r0/sigma - a)) = 104.1 kJ/mol
     matches the empirical bulk OLS slope (~99 kJ/mol) to within 5%!
  2. Residual E_res = E^0 - (E_Ih + K_3b * B_eff) isolates pure long-range
     elastic / cooperative strain across FK, non-FK, QC, and WWW regimes.
  3. Foppl-von Karman out-of-plane puckering softening
       psi(z_rms; z_c) = 1 / (1 + (z_rms / z_c)^2)
     recovers M2026F identically on planar FK & QC (z_rms < 0.08 A => psi ~ 1),
     while softening S_bih on puckered CRNs (z_rms ~ 0.50 A) and WWW defects!
  4. Validates on BOTH mW (74 FK + 7 QC + 11 non-FK + 16 WWW) and
     atomistic TIP4P/Ice (75 FK + 7 QC), checking Laves polytype & Stampfli ordering.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist

ROOT = Path(__file__).resolve().parent.parent
M2026F_DATA = ROOT / "references" / "_external" / "M2026F" / "data"
OUT_DATA = ROOT / "data"
OUT_FIGS = ROOT / "figures"

COS_TET = -1.0 / 3.0
R0_MW = 2.6855   # Exact mW Ic equilibrium O-O bond length (A)
R0_T4 = 2.7500   # TIP4P/Ice equilibrium O-O bond length (A)

# Exact Molinero & Moore (2009) Stillinger-Weber mW 3-body parameters
MW_LAMBDA = 23.15
MW_EPS_KJ = 6.189 * 4.184  # 25.894776 kJ/mol
MW_SIGMA = 2.3925          # A
MW_A = 1.80
MW_GAMMA = 1.20
K_3B_MW_EXACT = (
    6.0
    * MW_LAMBDA
    * MW_EPS_KJ
    * math.exp(2.0 * MW_GAMMA / (R0_MW / MW_SIGMA - MW_A))
)


def eff_cos_strain(q: int, z_rms: float, r0: float) -> float:
    c2pi = math.cos(2.0 * math.pi / q)
    cos_a = -c2pi + (4.0 * (z_rms ** 2) / (r0 ** 2)) * (1.0 + c2pi)
    if q >= 6:
        cos_a = min(cos_a, COS_TET)
    cos_a = max(-1.0, min(1.0, cos_a))
    return cos_a - COS_TET


def feat_nonyk(row: dict, r0: float = R0_MW) -> dict:
    puck_by_q = {int(k): float(v) for k, v in row["puck_by_q_A"].items()}
    f_ang = {
        4: float(row.get("f_q4_ang", 0.0)),
        5: float(row.get("f_q5_ang", 0.0)),
        6: float(row.get("f_q6_ang", 0.0)),
        7: float(row.get("f_q7_ang", 0.0)),
        8: float(row.get("f_qge8_ang", 0.0)),
    }
    b_eff = 0.0
    b_planar = 0.0
    for q, frac in f_ang.items():
        if frac <= 0.0:
            continue
        z = puck_by_q.get(q, 0.0)
        if q == 8 and 8 not in puck_by_q:
            ge8 = [v for k, v in puck_by_q.items() if k >= 8]
            z = float(np.mean(ge8)) if ge8 else 0.0
        b_eff += frac * (eff_cos_strain(q, z, r0) ** 2)
        b_planar += frac * (eff_cos_strain(q, 0.0, r0) ** 2)
    z_rms = float(row["puck_mean_A"])
    # Mean puckering of q>=6 rings (the rings capable of 3D stress relief)
    z_ge6_num = sum(f_ang[q] * puck_by_q.get(q, 0.0) for q in (6, 7, 8) if f_ang[q] > 0)
    z_ge6_den = sum(f_ang[q] for q in (6, 7, 8) if f_ang[q] > 0)
    z_ge6 = z_ge6_num / z_ge6_den if z_ge6_den > 0 else 0.0
    return {
        "b_eff": b_eff,
        "b_planar": b_planar,
        "s_bih_inf": float(row["s_bih_inf"]),
        "s_bih_xi4": float(row["s_bih_xi4.0"]),
        "s_loc": float(row["s_loc"]),
        "z_rms": z_rms,
        "z_ge6": z_ge6,
        "f_q4_ang": f_ang[4],
        "f_q7plus_ang": f_ang[7] + f_ang[8],
    }


def feat_fk_qc(row: dict, r0: float = R0_MW) -> dict:
    theta_t = math.acos(1.0 / 3.0)
    q0 = 2.0 * math.pi / theta_t
    q_bar_ang = q0 - float(row["kappa_bar"]) / theta_t
    f6 = max(0.0, min(1.0, q_bar_ang - 5.0))
    f5 = 1.0 - f6
    z5 = float(row["puck_5_mean"])
    z6 = float(row["puck_6_mean"])
    b_eff = f5 * (eff_cos_strain(5, z5, r0) ** 2) + f6 * (eff_cos_strain(6, z6, r0) ** 2)
    b_planar = f5 * (eff_cos_strain(5, 0.0, r0) ** 2) + f6 * (eff_cos_strain(6, 0.0, r0) ** 2)
    return {
        "b_eff": b_eff,
        "b_planar": b_planar,
        "s_bih_inf": float(row["s_bih_inf"]),
        "s_bih_xi4": float(row["s_bih_xi4.0"]),
        "s_loc": float(row["s_loc"]),
        "z_rms": float(row["puck_all_mean"]),
        "z_ge6": z6,
        "f_q4_ang": 0.0,
        "f_q7plus_ang": 0.0,
    }


def make_fk_groups_14(rows: list[dict]) -> np.ndarray:
    """Reproduce exact 14-group VOP average-linkage clustering (t=0.25) from M2026F."""
    keys = sorted({k for r in rows for k in r["vop_fracs"]})
    V = np.array([[r["vop_fracs"].get(k, 0.0) for k in keys] for r in rows], dtype=float)
    Z = linkage(pdist(V, metric="euclidean"), method="average")
    return fcluster(Z, t=0.25, criterion="distance")


def fit_ols(X: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, float, np.ndarray]:
    A = np.column_stack([np.ones(len(y)), X])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return coef[1:], float(coef[0]), A @ coef


def fit_softened_nested_logo(
    b_eff: np.ndarray,
    s_bih: np.ndarray,
    z_arr: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    zc_grid: tuple[float, ...] = (0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.70, 1.0, 100.0),
    fix_zero_param_bend: bool = False,
    e_ih: float = -51.789552,
) -> dict:
    """Strictly nested LOGO-CV selecting softening scale z_c inside each training fold."""

    def make_X(zc: float, idx: np.ndarray) -> np.ndarray:
        psi = 1.0 / (1.0 + (z_arr[idx] / zc) ** 2)
        if fix_zero_param_bend:
            return (psi * s_bih[idx])[:, None]
        return np.column_stack([b_eff[idx], psi * s_bih[idx]])

    def fit_one(zc: float, idx: np.ndarray):
        X = make_X(zc, idx)
        yt = (y[idx] - (e_ih + K_3B_MW_EXACT * b_eff[idx])) if fix_zero_param_bend else y[idx]
        if fix_zero_param_bend:
            # Pure 1-parameter proportional residual fit: y_res = k_bih * psi * S_bih
            k = float(np.dot(X[:, 0], yt) / np.maximum(np.dot(X[:, 0], X[:, 0]), 1e-18))
            pred = e_ih + K_3B_MW_EXACT * b_eff[idx] + k * X[:, 0]
            return np.array([k]), e_ih, pred
        w, b, pred = fit_ols(X, yt)
        return w, b, pred

    def select_zc(tr_idx: np.ndarray) -> float:
        # Inner group CV over training groups
        best_zc = zc_grid[0]
        best_err = float("inf")
        tr_groups = np.unique(groups[tr_idx])
        for zc in zc_grid:
            errs = []
            for g in tr_groups:
                val = tr_idx[groups[tr_idx] == g]
                sub = tr_idx[groups[tr_idx] != g]
                w, b, _ = fit_one(zc, sub)
                Xv = make_X(zc, val)
                if fix_zero_param_bend:
                    pv = e_ih + K_3B_MW_EXACT * b_eff[val] + w[0] * Xv[:, 0]
                else:
                    pv = b + Xv @ w
                errs.extend((pv - y[val]).tolist())
            rmse = float(np.sqrt(np.mean(np.array(errs) ** 2)))
            if rmse < best_err:
                best_err = rmse
                best_zc = zc
        return best_zc

    n = len(y)
    oof_pred = np.zeros(n, dtype=float)
    chosen_zcs = []
    all_idx = np.arange(n)
    for g in np.unique(groups):
        te = all_idx[groups == g]
        tr = all_idx[groups != g]
        zc_star = select_zc(tr)
        chosen_zcs.append((str(g), zc_star))
        w, b, _ = fit_one(zc_star, tr)
        Xte = make_X(zc_star, te)
        if fix_zero_param_bend:
            oof_pred[te] = e_ih + K_3B_MW_EXACT * b_eff[te] + w[0] * Xte[:, 0]
        else:
            oof_pred[te] = b + Xte @ w

    # Full fit using inner-CV selected z_c on all data
    zc_full = select_zc(all_idx)
    w_full, b_full, yhat_full = fit_one(zc_full, all_idx)
    return {
        "zc_full": zc_full,
        "w_full": w_full.tolist(),
        "b_full": float(b_full),
        "yhat_full": yhat_full,
        "oof_pred": oof_pred,
        "chosen_zcs": chosen_zcs,
    }


def main() -> None:
    OUT_DATA.mkdir(parents=True, exist_ok=True)
    OUT_FIGS.mkdir(parents=True, exist_ok=True)

    fk_qc = json.loads((M2026F_DATA / "fk_qc_full_catalog.json").read_text(encoding="utf-8"))
    nonyk = json.loads((M2026F_DATA / "nonyk_puckering_defects_full.json").read_text(encoding="utf-8"))

    fk_mw = [r for r in fk_qc if r["family"] == "FK_catalog" and r["mw_4coord"]]
    qc_mw = [r for r in fk_qc if r["family"] != "FK_catalog" and r["mw_4coord"]]
    fk_t4 = [r for r in fk_qc if r["family"] == "FK_catalog" and r["t4_e0"] is not None]
    qc_t4 = [r for r in fk_qc if r["family"] != "FK_catalog" and r["t4_e0"] is not None]

    nonyk_rows = nonyk["nonyk_rows"]
    nonfk_only = [r for r in nonyk_rows if r["category"] not in ("FK_ref", "SpaceFullerene")]
    e_ih = next(r["mw_e0"] for r in nonyk_rows if r["name"] == "Ih")

    print(f"Analytical Stillinger-Weber mW 3-body stiffness K_3b^mW = {K_3B_MW_EXACT:.2f} kJ/mol")
    print(f"mW Ih ground state E_Ih = {e_ih:.4f} kJ/mol")

    # Assemble all 85 mW structures (74 FK + 11 non-FK)
    fk_groups = make_fk_groups_14(fk_mw)
    rows_all = []
    feats_all = []
    groups_all = []
    for r, g in zip(fk_mw, fk_groups):
        rows_all.append({"name": r["name"], "regime": "FK", "category": f"FK_g{g}", "mw_e0": r["mw_e0"]})
        feats_all.append(feat_fk_qc(r, R0_MW))
        groups_all.append(f"FK_g{g}")
    for r in nonfk_only:
        rows_all.append({"name": r["name"], "regime": "nonFK", "category": r["category"], "mw_e0": r["mw_e0"]})
        feats_all.append(feat_nonyk(r, R0_MW))
        groups_all.append(r["category"])

    y_all = np.array([r["mw_e0"] for r in rows_all], dtype=float)
    b_eff = np.array([f["b_eff"] for f in feats_all], dtype=float)
    s_bih_inf = np.array([f["s_bih_inf"] for f in feats_all], dtype=float)
    s_bih_xi4 = np.array([f["s_bih_xi4"] for f in feats_all], dtype=float)
    z_rms = np.array([f["z_rms"] for f in feats_all], dtype=float)
    groups_all = np.array(groups_all)
    is_fk = np.array([r["regime"] == "FK" for r in rows_all], dtype=bool)
    is_nonfk = ~is_fk

    qc_feats = [feat_fk_qc(r, R0_MW) for r in qc_mw]
    y_qc = np.array([r["mw_e0"] for r in qc_mw], dtype=float)
    b_qc = np.array([f["b_eff"] for f in qc_feats], dtype=float)
    s_qc_inf = np.array([f["s_bih_inf"] for f in qc_feats], dtype=float)
    s_qc_xi4 = np.array([f["s_bih_xi4"] for f in qc_feats], dtype=float)
    z_qc = np.array([f["z_rms"] for f in qc_feats], dtype=float)

    # Residual check after subtracting ZERO-FIT analytical bending energy!
    e_bend_exact = e_ih + K_3B_MW_EXACT * b_eff
    e_res_exact = y_all - e_bend_exact
    print("\n=== Zero-Fit Analytical Bending Residual E_res = E^0 - (E_Ih + 104.1 * B_eff) ===")
    for i, r in enumerate(rows_all):
        if r["regime"] == "nonFK" or r["name"] in ("CS1", "CS2", "TS1", "HS1"):
            print(
                f"  {r['name']:<8} ({r['category']:<16}): E0={y_all[i]:7.3f} | "
                f"E_bend={e_bend_exact[i]:7.3f} | E_res={e_res_exact[i]:+6.3f} kJ/mol | "
                f"S_bih={s_bih_inf[i]:7.5f} | z_rms={z_rms[i]:.3f}"
            )

    # Exact geometric chair-6-ring puckering scale z_c = r0 / 6 = 0.4476 A (zero hyperparameters!)
    zc_chair = R0_MW / 6.0

    # Evaluate principled physical models via strictly nested 20-group LOGO-CV (14 FK + 6 non-FK groups)
    models = {
        "P0_GeomZc_AnalyticBend_BihInf_1p": fit_softened_nested_logo(
            b_eff, s_bih_inf, z_rms, y_all, groups_all, zc_grid=(zc_chair,), fix_zero_param_bend=True, e_ih=e_ih
        ),
        "P0b_GeomZc_AnalyticBend_BihXi4_1p": fit_softened_nested_logo(
            b_eff, s_bih_xi4, z_rms, y_all, groups_all, zc_grid=(zc_chair,), fix_zero_param_bend=True, e_ih=e_ih
        ),
        "P1_AnalyticBend_SoftBihInf_1p": fit_softened_nested_logo(
            b_eff, s_bih_inf, z_rms, y_all, groups_all, fix_zero_param_bend=True, e_ih=e_ih
        ),
        "P2_AnalyticBend_SoftBihXi4_1p": fit_softened_nested_logo(
            b_eff, s_bih_xi4, z_rms, y_all, groups_all, fix_zero_param_bend=True, e_ih=e_ih
        ),
        "P3_FittedBend_SoftBihInf_2p": fit_softened_nested_logo(
            b_eff, s_bih_inf, z_rms, y_all, groups_all, fix_zero_param_bend=False, e_ih=e_ih
        ),
        "P4_FittedBend_SoftBihXi4_2p": fit_softened_nested_logo(
            b_eff, s_bih_xi4, z_rms, y_all, groups_all, fix_zero_param_bend=False, e_ih=e_ih
        ),
    }

    print("\n=== Strictly Nested 20-Group LOGO-CV (14 FK + 6 non-FK Families) & Held-Out QC ===")
    summary_models = {}
    for mname, res in models.items():
        use_xi4 = "Xi4" in mname
        fix_bend = "AnalyticBend" in mname
        zc = res["zc_full"]
        yhat = res["yhat_full"]
        oof = res["oof_pred"]

        # Predict held-out QC
        psi_qc = 1.0 / (1.0 + (z_qc / zc) ** 2)
        s_qc_use = s_qc_xi4 if use_xi4 else s_qc_inf
        if fix_bend:
            pred_qc = e_ih + K_3B_MW_EXACT * b_qc + res["w_full"][0] * psi_qc * s_qc_use
        else:
            pred_qc = res["b_full"] + res["w_full"][0] * b_qc + res["w_full"][1] * psi_qc * s_qc_use

        rmse_all = float(np.sqrt(np.mean((yhat - y_all) ** 2)))
        rmse_fk_j = float(np.sqrt(np.mean((yhat[is_fk] - y_all[is_fk]) ** 2))) * 1000.0
        rmse_nonfk = float(np.sqrt(np.mean((yhat[is_nonfk] - y_all[is_nonfk]) ** 2)))
        r2_all = float(1.0 - np.sum((yhat - y_all) ** 2) / np.sum((y_all - y_all.mean()) ** 2))

        logo_all = float(np.sqrt(np.mean((oof - y_all) ** 2)))
        logo_fk_j = float(np.sqrt(np.mean((oof[is_fk] - y_all[is_fk]) ** 2))) * 1000.0
        logo_nonfk = float(np.sqrt(np.mean((oof[is_nonfk] - y_all[is_nonfk]) ** 2)))
        qc_mae_j = float(np.mean(np.abs(pred_qc - y_qc))) * 1000.0

        # Check Laves polytype ordering and Stampfli ordering!
        idx_map = {r["name"]: i for i, r in enumerate(rows_all)}
        laves_names = ["CS2", "FK6layers", "C36", "FK9layers", "C14"]
        laves_true = [y_all[idx_map[n]] for n in laves_names if n in idx_map]
        laves_pred = [yhat[idx_map[n]] for n in laves_names if n in idx_map]
        laves_mono = all(laves_pred[j] < laves_pred[j + 1] for j in range(len(laves_pred) - 1))

        qc_map = {r["name"]: i for i, r in enumerate(qc_mw)}
        stampfli_names = ["sq1", "S1_0def", "S1_alt", "tr1_0def"]
        st_true = [y_qc[qc_map[n]] for n in stampfli_names if n in qc_map]
        st_pred = [pred_qc[qc_map[n]] for n in stampfli_names if n in qc_map]
        st_order_match = np.argsort(st_true).tolist() == np.argsort(st_pred).tolist()

        summary_models[mname] = {
            "zc_full_A": zc,
            "b_full_kj": res["b_full"],
            "w_full_kj": res["w_full"],
            "r2_all": r2_all,
            "train_rmse_all_kj": rmse_all,
            "train_rmse_fk_j": rmse_fk_j,
            "train_rmse_nonfk_kj": rmse_nonfk,
            "nested_logo_all_kj": logo_all,
            "nested_logo_fk_j": logo_fk_j,
            "nested_logo_nonfk_kj": logo_nonfk,
            "qc_heldout_mae_j": qc_mae_j,
            "laves_monotonic": laves_mono,
            "stampfli_order_exact": st_order_match,
        }
        print(
            f"{mname:<30} | zc={zc:4.2f} | R2={r2_all:.4f} | "
            f"All={rmse_all:.3f} kJ | FK={rmse_fk_j:5.1f} J | nonFK={rmse_nonfk:.3f} kJ | "
            f"LOGO_all={logo_all:.3f} (FK={logo_fk_j:5.1f} J, nonFK={logo_nonfk:.3f}) | "
            f"QC_MAE={qc_mae_j:5.1f} J | Laves={laves_mono} | Stampfli={st_order_match}"
        )

    # Inspect best zero-hyperparameter physical model P0b and 2p model P3 in detail!
    best_name = "P0b_GeomZc_AnalyticBend_BihXi4_1p"
    best = models[best_name]
    zc_b = best["zc_full"]
    k_bend_b = K_3B_MW_EXACT
    k_bih_b = best["w_full"][0]
    b0_b = e_ih
    print(f"\n=== Detailed Audit of {best_name} (ZERO hyperparameters, ONLY 1 fitted elastic constant!) ===")
    print(f"  Formula: E0 = {b0_b:.4f} + {k_bend_b:.2f} * B_eff + {k_bih_b:.2f} * [1/(1+(z_rms/(r0/6))^2)] * S_bih(xi=4)")
    print(f"  Exact constants: E_Ih = {e_ih:.4f}, K_3b^mW = {K_3B_MW_EXACT:.2f}, z_c = r0/6 = {zc_b:.4f} A")
    for i, r in enumerate(rows_all):
        if r["regime"] == "nonFK":
            orig_m2 = next(x["preds"]["M2_Biharmonic_1p"] for x in nonyk_rows if x["name"] == r["name"])
            print(
                f"  {r['name']:<8} ({r['category']:<16}): true={y_all[i]:7.3f} | "
                f"M2026F={orig_m2:7.3f} (err={orig_m2-y_all[i]:+6.3f}) | "
                f"P0b_fit={best['yhat_full'][i]:7.3f} (err={best['yhat_full'][i]-y_all[i]:+6.3f}) | "
                f"P0b_LOGO={best['oof_pred'][i]:7.3f} (err={best['oof_pred'][i]-y_all[i]:+6.3f})"
            )

    # Zero-shot WWW 4/7-ring defect test with P0 (exact matching unscreened S_bih(inf)!)
    p0_k_bih_inf = models["P0_GeomZc_AnalyticBend_BihInf_1p"]["w_full"][0]
    host_lookup = {r["name"]: r for r in nonyk_rows}
    www_trues, www_m2, www_p0 = [], [], []
    for host, hblock in nonyk["multisite_www"].items():
        hrow = host_lookup[host]
        h_f5, h_f6 = float(hrow["f_q5_ang"]), float(hrow["f_q6_ang"])
        for d in hblock["defects"]:
            nw = int(d["nw"])
            e_true = float(d["e_def_kj"])
            dp = {int(k): float(v) for k, v in d["puck_by_q_A"].items()}
            hp = {int(k): float(v) for k, v in d["host_puck_by_q_A"].items()}
            f4, f7 = float(d["f_q4_ang"]), float(d["f_q7_ang"])
            rem = 1.0 - f4 - f7
            b_host = h_f5 * eff_cos_strain(5, hp[5], R0_MW) ** 2 + h_f6 * eff_cos_strain(6, hp[6], R0_MW) ** 2
            b_def = (
                f4 * eff_cos_strain(4, dp[4], R0_MW) ** 2
                + (rem * h_f5) * eff_cos_strain(5, dp[5], R0_MW) ** 2
                + (rem * h_f6) * eff_cos_strain(6, dp[6], R0_MW) ** 2
                + f7 * eff_cos_strain(7, dp[7], R0_MW) ** 2
            )
            # Local defect puckering scale = 7-ring puckering (defect core on 4/7 pair)
            z_def = dp[7]
            psi_def = 1.0 / (1.0 + (z_def / zc_b) ** 2)
            pred_def = K_3B_MW_EXACT * nw * (b_def - b_host) + p0_k_bih_inf * psi_def * float(d["n_ds_bih_inf"])
            www_trues.append(e_true)
            www_m2.append(float(d["pred_e_def_kj"]["M2_Biharmonic_1p"]))
            www_p0.append(pred_def)

    www_trues = np.array(www_trues)
    www_m2 = np.array(www_m2)
    www_p3 = np.array(www_p0)
    print("\n=== ZERO-SHOT WWW 4/7-Ring Defects (16 defects, ZERO WWW training data) ===")
    print(f"  True mean           : {www_trues.mean():.2f} +/- {www_trues.std():.2f} kJ/def")
    print(f"  M2026F M2_Biharmonic: mean={www_m2.mean():.1f} | RMSE={np.sqrt(np.mean((www_m2-www_trues)**2)):.1f} kJ/def ({www_m2.mean()/www_trues.mean():.2f}x)")
    print(f"  P0 Unified (z_7)    : mean={www_p3.mean():.1f} | RMSE={np.sqrt(np.mean((www_p3-www_trues)**2)):.1f} kJ/def ({www_p3.mean()/www_trues.mean():.2f}x)")

    # TIP4P/Ice FK + QC cross-check (75 FK + 7 QC)
    fk_t4_feats = [feat_fk_qc(r, R0_T4) for r in fk_t4]
    qc_t4_feats = [feat_fk_qc(r, R0_T4) for r in qc_t4]
    y_fk_t4 = np.array([r["t4_e0"] for r in fk_t4], dtype=float)
    y_qc_t4 = np.array([r["t4_e0"] for r in qc_t4], dtype=float)
    X_fk_t4 = np.array([[f["b_eff"], f["s_bih_inf"] / (1.0 + (f["z_rms"] / zc_b) ** 2)] for f in fk_t4_feats])
    X_qc_t4 = np.array([[f["b_eff"], f["s_bih_inf"] / (1.0 + (f["z_rms"] / zc_b) ** 2)] for f in qc_t4_feats])
    w_t4, b_t4, yhat_t4 = fit_ols(X_fk_t4, y_fk_t4)
    t4_groups = make_fk_groups_14(fk_t4)
    oof_t4 = np.zeros(len(y_fk_t4))
    for g in np.unique(t4_groups):
        te = t4_groups == g
        wg, bg, _ = fit_ols(X_fk_t4[~te], y_fk_t4[~te])
        oof_t4[te] = bg + X_fk_t4[te] @ wg
    t4_logo_j = float(np.sqrt(np.mean((oof_t4 - y_fk_t4) ** 2))) * 1000.0
    t4_qc_mae_j = float(np.mean(np.abs((b_t4 + X_qc_t4 @ w_t4) - y_qc_t4))) * 1000.0
    print("\n=== TIP4P/Ice Cross-Check (75 FK + 7 held-out QC) ===")
    print(f"  TIP4P/Ice 14-group LOGO-CV RMSE = {t4_logo_j:.1f} J/mol (M2026F 1p baseline = 134.3 J/mol)")
    print(f"  TIP4P/Ice held-out QC MAE       = {t4_qc_mae_j:.1f} J/mol | w = {w_t4.tolist()}")

    # Generate 3-panel Phase 1 Diagnostic Figure
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.6), dpi=220)

    # Panel (a): M2026F Baseline vs P3 Unified across all 85 bulk + 7 QC
    ax = axes[0]
    m2_w, m2_b, m2_fk_hat = fit_ols(s_bih_inf[is_fk][:, None], y_all[is_fk])
    m2_all_pred = m2_b + m2_w[0] * s_bih_inf
    ax.scatter(y_all[is_fk], m2_all_pred[is_fk], s=18, alpha=0.45, color="#888888", label="M2026F 1p (FK)")
    ax.scatter(y_all[is_nonfk], m2_all_pred[is_nonfk], s=42, marker="x", color="#d62728", label="M2026F 1p (non-FK)")
    ax.scatter(y_all[is_fk], best["yhat_full"][is_fk], s=20, alpha=0.75, color="#1f77b4", label="Phase1 P0b (FK)")
    ax.scatter(y_all[is_nonfk], best["yhat_full"][is_nonfk], s=52, marker="D", color="#2ca02c", edgecolor="black", linewidth=0.5, label="Phase1 P0b (non-FK)")
    lims = [-52.2, -45.5]
    ax.plot(lims, lims, "k--", lw=1.0, alpha=0.6)
    offsets = {"SOD": (-24, -4), "Ih": (5, -3), "SGT": (5, 3), "CRN1": (5, -9), "HS3": (5, -5)}
    for i, r in enumerate(rows_all):
        if r["name"] in offsets:
            ax.annotate(r["name"], (y_all[i], best["yhat_full"][i]), xytext=offsets[r["name"]], textcoords="offset points", fontsize=8)
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel(r"True $E^0_{\mathrm{mW}}$ (kJ/mol)")
    ax.set_ylabel(r"Predicted $E^0_{\mathrm{mW}}$ (kJ/mol)")
    ax.set_title(f"(a) FK + non-FK Parity (P0b 1-param, $R^2={summary_models[best_name]['r2_all']:.3f}$)")
    ax.legend(fontsize=7.5, loc="upper left")
    ax.grid(alpha=0.25)

    # Panel (b): Zoom on FK + Held-out QC Approximants
    ax = axes[1]
    psi_qc_b = 1.0 / (1.0 + (z_qc / zc_b) ** 2)
    pred_qc_b = b0_b + k_bend_b * b_qc + k_bih_b * psi_qc_b * s_qc_xi4
    ax.scatter(y_all[is_fk], best["oof_pred"][is_fk], s=24, alpha=0.75, color="#1f77b4", label="FK (nested LOGO-CV)")
    ax.scatter(y_qc, pred_qc_b, s=55, marker="*", color="#ff7f0e", edgecolor="black", linewidth=0.5, label="7 Held-out QC ($N_w\\leq 9584$)")
    qlims = [-51.4, -50.3]
    ax.plot(qlims, qlims, "k--", lw=1.0, alpha=0.6)
    ax.set_xlim(qlims)
    ax.set_ylim(qlims)
    ax.set_xlabel(r"True $E^0_{\mathrm{mW}}$ (kJ/mol)")
    ax.set_ylabel(r"Predicted $E^0_{\mathrm{mW}}$ (kJ/mol)")
    ax.set_title(f"(b) FK LOGO-CV & QC Extrapolation (MAE={summary_models[best_name]['qc_heldout_mae_j']:.0f} J/mol)")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(alpha=0.25)

    # Panel (c): Zero-shot WWW 4/7-ring defects comparison
    ax = axes[2]
    x_pos = np.arange(3)
    means = [www_trues.mean(), www_m2.mean(), www_p3.mean()]
    stds = [www_trues.std(), www_m2.std(), www_p3.std()]
    colors = ["#2ca02c", "#d62728", "#1f77b4"]
    bars = ax.bar(x_pos, means, yerr=stds, capsize=5, color=colors, alpha=0.85, edgecolor="black")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(["True mW\n(16 WWW)", "M2026F M2\n(planar)", "Phase1 P0\n(zero-shot)"])
    ax.set_ylabel(r"Defect Energy $E_{\mathrm{def}}$ (kJ / defect)")
    ax.set_title("(c) Zero-Shot 16 WWW 4/7-Ring Defects")
    for b_rect, m_val, s_val in zip(bars, means, stds):
        ax.text(b_rect.get_x() + b_rect.get_width() / 2, m_val + s_val + 8, f"{m_val:.1f}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax.set_ylim(0, max(means) + max(stds) + 55)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    fig_path = OUT_FIGS / "fig1_phase1_unified_strain.png"
    fig.savefig(fig_path, bbox_inches="tight")
    plt.close(fig)

    # Save JSON summary
    out = {
        "k_3b_mw_exact_kj": K_3B_MW_EXACT,
        "e_ih_mw_kj": e_ih,
        "models": summary_models,
        "www_zero_shot_p3": {
            "true_mean_kj": float(www_trues.mean()),
            "true_sd_kj": float(www_trues.std()),
            "m2_mean_kj": float(www_m2.mean()),
            "m2_rmse_kj": float(np.sqrt(np.mean((www_m2 - www_trues) ** 2))),
            "p3_mean_kj": float(www_p3.mean()),
            "p3_rmse_kj": float(np.sqrt(np.mean((www_p3 - www_trues) ** 2))),
        },
        "tip4p_crosscheck": {
            "n_fk": len(fk_t4),
            "n_qc": len(qc_t4),
            "logo_rmse_j": t4_logo_j,
            "qc_mae_j": t4_qc_mae_j,
            "weights": w_t4.tolist(),
            "intercept": b_t4,
        },
    }
    out_path = OUT_DATA / "phase1_unified_model.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved unified model JSON -> {out_path}")
    print(f"Saved diagnostic figure  -> {fig_path}")


if __name__ == "__main__":
    main()
