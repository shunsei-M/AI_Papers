"""Automated verification suite for AI_Paper_01 scientific claims (C1-C6) and EN/JA manuscript sync.

Uses Python 3 standard library only (optional PyYAML enables full YAML parsing).
Run from the AI_Paper_01 directory or repository root:
    python3 -m unittest discover -s tests -v
"""

from __future__ import annotations

import json
import math
import pathlib
import re
import unittest

try:
    import yaml
except ImportError:
    yaml = None

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
MANUSCRIPT_FILES = [
    REPO_ROOT / "paper" / "AI_Paper_01-en.tex",
    REPO_ROOT / "paper" / "AI_Paper_01-ja.tex",
]


class TestAIPaper01Claims(unittest.TestCase):
    """Verify Agent-Native metadata, EN/JA code-vs-LaTeX sync, and quantitative claims C1-C6."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.p1a = json.loads((DATA_DIR / "phase1_unified_model.json").read_text(encoding="utf-8"))
        cls.p1b = json.loads((DATA_DIR / "phase1b_expanded_nonfk.json").read_text(encoding="utf-8"))
        cls.p2 = json.loads((DATA_DIR / "phase2_master_catalog.json").read_text(encoding="utf-8"))
        cls.p3 = json.loads((DATA_DIR / "phase3_inverse_design_results.json").read_text(encoding="utf-8"))

    def test_00_metadata_and_manuscript_sync(self) -> None:
        """Ensure UTF-8 Agent-Native metadata parses cleanly and key numbers match EN & JA TeX."""
        required_files = [
            "AGENTS.md",
            "claims.yaml",
            "EXPLORATION.md",
            "CITATION.cff",
            "codemeta.json",
            "LICENSE",
            "README.md",
            "Makefile",
            ".github/ISSUE_TEMPLATE/peer-review.yml",
            ".github/ISSUE_TEMPLATE/config.yml",
            "paper/references.bib",
            "paper/AI_Paper_01-en.tex",
            "paper/AI_Paper_01-ja.tex",
            "figures/fig1_phase1_unified_strain.png",
            "figures/fig2_phase1b_external_and_www.png",
            "figures/fig3_phase2_3d_qc_landscape.png",
            "figures/fig4_phase3_yk_nogo_and_bergman.png",
            "figures/fig5_phase3_nonfk_inverse_design.png",
        ]
        for rel in required_files:
            fpath = REPO_ROOT / rel
            self.assertTrue(fpath.exists(), f"Missing required file: {rel}")
            if not rel.endswith(".png"):
                raw = fpath.read_text(encoding="utf-8")
                self.assertTrue(raw.strip(), f"Empty file: {rel}")
                placeholders = re.findall(r"\{\{[A-Z0-9_]+\}\}", raw)
                self.assertEqual(placeholders, [], f"Unfilled placeholders in {rel}: {placeholders}")

        # Validate codemeta.json
        cm = json.loads((REPO_ROOT / "codemeta.json").read_text(encoding="utf-8"))
        self.assertEqual(cm.get("@type"), "SoftwareSourceCode")
        self.assertIn("agent-native-paper", cm.get("keywords", []))

        if yaml is not None:
            for fname in ("claims.yaml", "CITATION.cff"):
                parsed = yaml.safe_load((REPO_ROOT / fname).read_text(encoding="utf-8"))
                self.assertIsInstance(parsed, dict, f"{fname} did not parse as YAML mapping")
            cdoc = yaml.safe_load((REPO_ROOT / "claims.yaml").read_text(encoding="utf-8"))
            self.assertEqual(len(cdoc["assumptions"]), 6)
            self.assertEqual(len(cdoc["claims"]), 6)
            self.assertEqual(len(cdoc["non_claims"]), 6)

        # Verify synchronized key quantitative invariants appear in BOTH EN and JA manuscripts
        must_appear = [
            r"104\.12",       # K_3b^mW exact analytic stiffness
            r"0\.44758",      # z_c = r_0 / 6 chair amplitude
            r"69\.98",        # k_bih P0
            r"90\.08",        # k_bih P0b
            r"0\.205",        # P0 20-group LOGO-CV RMSE
            r"0\.190",        # P0b 20-group LOGO-CV RMSE
            r"122\.5",        # P0b FK 14-group LOGO-CV (J/mol)
            r"133\.8",        # P0 FK 14-group LOGO-CV (J/mol)
            r"20\.4",         # P0 held-out 7-QC MAE (J/mol)
            r"135\.4",        # TIP4P/Ice 14-group LOGO-CV (J/mol)
            r"5\.685",        # M2026F planar RMSE on 21 external GenIce3 non-FK
            r"0\.789",        # Pre-relaxation Raw P0 Spearman rho
            r"50\.8739",      # Bergman_1_1_FK E^0
            r"0\.438",        # Bergman Delta E^0 vs CS2
            r"0\.035",        # Bergman zero-refit P0 error
            r"48\.4930",      # Icos21_F_r1.35_2S E^0
            r"47\.8702",      # Mackay_1_1_2S E^0
            r"0\.356",        # Bergman YK chord penalty
            r"0\.566",        # VDIM_L3.4 Wyckoff splitting gain
            r"0\.195",        # Bergman best virtual gap
            r"0\.325",        # Bergman best real binary gap
            r"0\.424",        # HS3 Ar+adamantane gap
            r"0\.459",        # NON pure 22DMB 2000 bar gap
            r"0\.231",        # NON 1500 bar gap
            r"0\.538",        # NON 250 K gap
            r"1\.310",        # SGT virtual gap
            r"0\.026",        # SGT 250 K gap
            r"1\.533",        # Icos21 virtual No-Go
            r"2\.460",        # Icos21 real No-Go
            r"3\.222",        # Mackay real No-Go
        ]
        for tex_path in MANUSCRIPT_FILES:
            txt = tex_path.read_text(encoding="utf-8")
            self.assertNotIn("**", txt, f"Stray Markdown bold '**' found in {tex_path.name}")
            self.assertNotIn("`", txt, f"Stray Markdown backtick found in {tex_path.name}")
            for pat in must_appear:
                self.assertRegex(txt, pat, f"Missing synchronized invariant /{pat}/ in {tex_path.name}")

    def test_01_c1_unified_strain_law(self) -> None:
        """C1: Analytic mW bending + softened biharmonic elasticity (P0/P0b) & TIP4P/Ice."""
        self.assertAlmostEqual(self.p1a["k_3b_mw_exact_kj"], 104.1193, places=3)
        self.assertAlmostEqual(self.p1a["e_ih_mw_kj"], -51.7896, places=3)

        p0 = self.p1a["models"]["P0_GeomZc_AnalyticBend_BihInf_1p"]
        p0b = self.p1a["models"]["P0b_GeomZc_AnalyticBend_BihXi4_1p"]
        self.assertAlmostEqual(p0["zc_full_A"], 0.447583, places=5)
        self.assertAlmostEqual(p0["w_full_kj"][0], 69.9826, places=3)
        self.assertAlmostEqual(p0b["w_full_kj"][0], 90.0792, places=3)

        self.assertAlmostEqual(p0["nested_logo_all_kj"], 0.2053, places=3)
        self.assertAlmostEqual(p0b["nested_logo_all_kj"], 0.1901, places=3)
        self.assertGreater(p0["r2_all"], 0.915)
        self.assertGreater(p0b["r2_all"], 0.928)
        self.assertLess(p0["nested_logo_fk_j"], 138.3)
        self.assertLess(p0b["nested_logo_fk_j"], 125.0)
        self.assertAlmostEqual(p0["qc_heldout_mae_j"], 20.38, places=1)
        self.assertTrue(p0["laves_monotonic"] and p0["stampfli_order_exact"])
        self.assertTrue(p0b["laves_monotonic"] and p0b["stampfli_order_exact"])

        t4 = self.p1a["tip4p_crosscheck"]
        self.assertEqual(t4["n_fk"], 75)
        self.assertEqual(t4["n_qc"], 7)
        self.assertAlmostEqual(t4["logo_rmse_j"], 135.38, places=1)
        self.assertAlmostEqual(t4["qc_mae_j"], 25.00, places=1)

    def test_02_c2_external_validation_and_www_falsification(self) -> None:
        """C2: 21 deduplicated GenIce3 non-FK frameworks + WWW PerRing falsification."""
        self.assertEqual(self.p1b["external_genice3_count"], 21)
        em = self.p1b["external_metrics"]
        self.assertAlmostEqual(em["M2026F_planar_1p"]["rmse_kj"], 5.6853, places=3)
        self.assertLess(em["M2026F_planar_1p"]["spearman_rho"], 0.0)
        self.assertGreater(em["Phase1A_P0_zero_refit"]["spearman_rho"], 0.70)
        self.assertAlmostEqual(em["PreRelax_Raw_P0"]["spearman_rho"], 0.7892, places=3)
        self.assertEqual(em["top5_overlap_raw"], 4)

        www = self.p1b["www_direct_per_ring"]
        self.assertEqual(len(www), 4)
        for row in www:
            ratio_scalar = row["pred_p0_scalar_kj"] / row["e_def_true_kj"]
            ratio_ring = row["pred_ring_total_kj"] / row["e_def_true_kj"]
            self.assertLess(ratio_scalar, 2.20)
            self.assertGreater(ratio_ring, 2.85)
            self.assertLess(ratio_scalar, ratio_ring, "PerRing must be strictly worse than P0_scalar")

    def test_03_c3_3d_icosahedral_catalog(self) -> None:
        """C3: 6 intact zero-dipole 3D icosahedral frameworks & Bergman 1/1 exact YK cages."""
        v3d = self.p2["viable_3d_icosahedral"]
        self.assertEqual(len(v3d), 6)
        by_name = {r["name"]: r for r in v3d}

        berg = by_name["Bergman_1_1_FK"]
        self.assertTrue(berg["is_pure_fk"])
        self.assertEqual(berg["nw"], 460)
        self.assertEqual(berg["n_cages"], 81)
        self.assertEqual(berg["cage_types"], {"5^12": 49, "5^12.6^4": 20, "5^12.6^2": 6, "5^12.6^3": 6})
        self.assertAlmostEqual(berg["mw_e0"], -50.8739, places=3)
        self.assertAlmostEqual(berg["p0_err_kj"], 0.0347, places=3)

        for r in v3d:
            self.assertTrue(r["ice_rule_ok"], f"{r['name']} failed ice rule")
            self.assertLess(r["dipole_per_mol"], 1e-3, f"{r['name']} non-zero dipole")
            self.assertGreaterEqual(r["cage_radii"]["r_inscribed_min_A"], 3.20)
            self.assertLessEqual(r["cage_radii"]["r_inscribed_max_A"], 4.35)

        self.assertAlmostEqual(by_name["Icos21_F_r1.35_2S"]["mw_e0"], -48.4930, places=3)
        self.assertAlmostEqual(by_name["Mackay_1_1_2S"]["mw_e0"], -47.8702, places=3)

    def test_04_c4_yk_nogo_and_anisotropic_splitting(self) -> None:
        """C4: Exact YK barycentric chord identity & anisotropic prolate-dimer splitting."""
        aud = self.p3["bergman_yk_audit"]
        self.assertAlmostEqual(aud["yk_weights"]["CS2"], 17.0 / 23.0, places=8)
        self.assertAlmostEqual(aud["yk_weights"]["HS1"], 6.0 / 23.0, places=8)
        self.assertAlmostEqual(aud["chord_penalty_kj"], 0.3560, places=3)

        # Verify exact algebraic YK cage-ratio identity: 340/460 * CS2 + 120/460 * HS1 = Bergman
        self.assertEqual(340 + 120, 460)
        self.assertAlmostEqual(340 * (16 / 136) + 120 * (6 / 80), 49.0, places=10)
        self.assertAlmostEqual(120 * (4 / 80), 6.0, places=10)
        self.assertAlmostEqual(340 * (8 / 136), 20.0, places=10)

        top_pure = aud["best_pure_records"][0]
        self.assertEqual(top_pure["guest"], "VDIM_L3.4")
        self.assertAlmostEqual(top_pure["min_split_vs_chord_kj"], -0.5658, places=3)
        self.assertAlmostEqual(aud["best_binary_unconstrained"]["gap_kj"], 0.1949, places=3)

        # Real-molecule binary best remains strictly metastable (No-Go)
        berg_real = self.p3["real_binary_best_gap"]["Bergman_1_1_FK"]
        self.assertAlmostEqual(berg_real["gap_kj"], 0.3247, places=3)
        self.assertGreater(self.p3["sensitivity_audit"]["Bergman_1_1_FK"]["gap_mu_minus_020_kj"], 0.0)

    def test_05_c5_nonfk_escape_windows(self) -> None:
        """C5: 7 ground states in virtual map; HS3, helper-free NON, and SGT stability."""
        vm = self.p3["virtual_inverse_design"]
        self.assertEqual(len(vm["present_ground_states_in_map"]), 7)
        for p in ("CS1", "CS2", "HS1", "sV", "HS3", "NON", "SGT"):
            self.assertIn(p, vm["present_ground_states_in_map"])

        # HS3: helper-required stabilization
        hs3_v = vm["min_gaps_by_framework"]["HS3"]
        self.assertGreater(hs3_v["min_gap_pure_kj"], 0.0)
        self.assertLess(hs3_v["min_gap_bin_kj"], -0.70)
        self.assertAlmostEqual(self.p3["real_binary_best_gap"]["HS3"]["gap_kj"], -0.4237, places=3)
        self.assertLess(self.p3["sensitivity_audit"]["HS3"]["gap_mu_plus_020_kj"], 0.0)

        # NON: helper-free pure liquid 22DMB stabilization
        self.assertAlmostEqual(self.p3["real_pure_best_gap"]["NON"]["gap_kj"], -0.4593, places=3)
        self.assertEqual(self.p3["real_pure_best_gap"]["NON"]["guest"], "22DMB")
        self.assertAlmostEqual(self.p3["real_binary_best_gap"]["NON"]["gap_kj"], -0.2305, places=3)
        self.assertLess(self.p3["sensitivity_audit"]["NON"]["gap_mu_plus_020_kj"], 0.0)
        self.assertAlmostEqual(self.p3["sensitivity_audit"]["NON"]["gap_250K_kj"], -0.5377, places=3)

        # SGT: ultra-large-cage virtual stability & 250 K threshold
        self.assertAlmostEqual(vm["min_gaps_by_framework"]["SGT"]["min_gap_pure_kj"], -1.3103, places=3)
        self.assertAlmostEqual(self.p3["sensitivity_audit"]["SGT"]["gap_250K_kj"], -0.0263, places=3)

    def test_06_c6_nonfk_3d_qc_nogo_rule(self) -> None:
        """C6: Quantitative No-Go barrier for medium-cage non-FK 3D icosahedral QC."""
        vm = self.p3["virtual_inverse_design"]["min_gaps_by_framework"]
        self.assertAlmostEqual(vm["Icos21_F_r1.35_2S"]["min_gap_pure_kj"], 1.5330, places=3)
        self.assertAlmostEqual(vm["Mackay_1_1_2S"]["min_gap_pure_kj"], 2.1234, places=3)
        self.assertAlmostEqual(self.p3["real_binary_best_gap"]["Icos21_F_r1.35_2S"]["gap_kj"], 2.4600, places=3)
        self.assertAlmostEqual(self.p3["real_binary_best_gap"]["Mackay_1_1_2S"]["gap_kj"], 3.2221, places=3)
        self.assertGreater(self.p3["sensitivity_audit"]["Icos21_F_r1.35_2S"]["gap_mu_minus_020_kj"], 2.0)
        self.assertGreater(self.p3["sensitivity_audit"]["Mackay_1_1_2S"]["gap_mu_minus_020_kj"], 2.8)


if __name__ == "__main__":
    unittest.main()
