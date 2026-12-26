"""Automated verification suite for AI_Paper_01 (v2.0.0 — full C1-C5 + Reinforcements A & B).

Uses Python 3 standard library only (optional PyYAML enables full YAML parsing).
Run from the repository root:
    python3 -m unittest discover -s AI_Paper_01/tests -v
"""

from __future__ import annotations

import json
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
    """Verify Agent-Native metadata, EN/JA code-vs-LaTeX sync, and v2.0.0 claims C1-C5."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.p1a = json.loads((DATA_DIR / "phase1_unified_model.json").read_text(encoding="utf-8"))
        cls.p1b = json.loads((DATA_DIR / "phase1b_expanded_nonfk.json").read_text(encoding="utf-8"))
        cls.p3_6d = json.loads((DATA_DIR / "phase3_cage_free_energies_6d.json").read_text(encoding="utf-8"))
        cls.p3 = json.loads((DATA_DIR / "phase3_inverse_design_results.json").read_text(encoding="utf-8"))
        cls.ra = json.loads((DATA_DIR / "reinforcement_a_tip4pice_md.json").read_text(encoding="utf-8"))
        cls.rb1 = json.loads((DATA_DIR / "reinforcement_b_sgt_liquids.json").read_text(encoding="utf-8"))
        cls.rb2 = json.loads((DATA_DIR / "reinforcement_b_sgt_spherical.json").read_text(encoding="utf-8"))

    def test_00_metadata_and_manuscript_sync(self) -> None:
        """Ensure UTF-8 Agent-Native metadata parses cleanly and key v2.0 numbers match EN & JA TeX."""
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
            "figures/fig3_nonfk_design_rule.png",
            "figures/fig4_nonfk_real_margins.png",
            "data/reinforcement_a_tip4pice_md.json",
            "data/reinforcement_b_sgt_liquids.json",
            "data/reinforcement_b_sgt_spherical.json",
        ]
        for rel in required_files:
            fpath = REPO_ROOT / rel
            self.assertTrue(fpath.exists(), f"Missing required file: {rel}")
            if not rel.endswith(".png"):
                raw = fpath.read_text(encoding="utf-8")
                self.assertTrue(raw.strip(), f"Empty file: {rel}")
                placeholders = re.findall(r"\{\{[A-Z0-9_]+\}\}", raw)
                self.assertEqual(placeholders, [], f"Unfilled placeholders in {rel}: {placeholders}")

        cm = json.loads((REPO_ROOT / "codemeta.json").read_text(encoding="utf-8"))
        self.assertEqual(cm.get("@type"), "SoftwareSourceCode")
        self.assertEqual(cm.get("version"), "2.0.1")
        self.assertIn("agent-native-paper", cm.get("keywords", []))

        if yaml is not None:
            for fname in ("claims.yaml", "CITATION.cff"):
                parsed = yaml.safe_load((REPO_ROOT / fname).read_text(encoding="utf-8"))
                self.assertIsInstance(parsed, dict, f"{fname} did not parse as YAML mapping")
            cdoc = yaml.safe_load((REPO_ROOT / "claims.yaml").read_text(encoding="utf-8"))
            self.assertEqual(cdoc["artifact"]["version"], "2.0.1")
            self.assertEqual(len(cdoc["assumptions"]), 5)
            self.assertEqual(len(cdoc["claims"]), 5)
            self.assertEqual(len(cdoc["non_claims"]), 3)
            self.assertEqual(len(cdoc["artifact"]["completed_v2_reinforcements"]), 2)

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
            r"0\.947",        # Direct TIP4P/Ice dU0(NON)
            r"1\.830",        # Direct TIP4P/Ice dU0(SGT)
            r"0\.756",        # Direct TIP4P/Ice dU0(HS3)
            r"0\.0455",       # Corrected NON alpha_giant = 4/88
            r"0\.0625",       # SGT alpha_giant = 4/64
            r"1\.018",        # SGT spherical ratio R_shell/R_inscr
            r"1\.814",        # SGT direct TIP4P/Ice virtual gap
            r"0\.252",        # SGT + PF223TMB 250 K true liquid gap
            r"0\.048",        # SGT + 2233TMP 273 K gap
            r"0\.307",        # SGT + 2233TMP 250 K gap
            r"0\.590",        # HS3 + Ar+2244TMP 273 K true liquid gap
            r"0\.471",        # HS3 + Ar+11DMCH 273 K true liquid gap
            r"87\.7",         # SGT+2233TMP 273 K 2000 bar 4-coord %
            r"0\.633",        # SGT+2233TMP 273 K 2000 bar O-RMSD
            r"4\.22",         # SGT+2233TMP volume swelling % vs 50 bar empty
            r"97\.4",         # NON+22DMB 273 K 1500 bar 4-coord %
            r"0\.956",        # NON+22DMB 273 K 1500 bar O-RMSD
            r"0\.810",        # NON P0 residual candidly disclosed (Issue #2)
            r"0\.789",        # DDR P0 residual / Raw P0 rho
            r"3\.03",         # NON 4-ring angle fraction %
            r"5\.88",         # HS3 4-ring angle fraction %
        ]
        for tex_path in MANUSCRIPT_FILES:
            txt = tex_path.read_text(encoding="utf-8")
            self.assertNotIn("**", txt, f"Stray Markdown bold '**' found in {tex_path.name}")
            self.assertNotIn("`", txt, f"Stray Markdown backtick found in {tex_path.name}")
            self.assertNotIn("Exception-Free", txt, f"Overclaiming phrase 'Exception-Free' in {tex_path.name}")
            self.assertNotIn("exception-free", txt, f"Overclaiming phrase 'exception-free' in {tex_path.name}")
            self.assertNotIn("例外なき", txt, f"Overclaiming phrase '例外なき' in {tex_path.name}")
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
            self.assertLess(ratio_scalar, ratio_ring)

    def test_03_c3_nonfk_escape_and_liquids(self) -> None:
        """C3: 6 virtual ground states; true-liquid HS3 champions and helper-free SGT."""
        vm = self.p3["virtual_inverse_design"]
        self.assertEqual(len(vm["present_ground_states_in_map"]), 6)
        for p in ("CS1", "CS2", "HS1", "sV", "HS3", "SGT"):
            self.assertIn(p, vm["present_ground_states_in_map"])
        self.assertNotIn("NON", vm["present_ground_states_in_map"])

        # HS3 helper-required + true 273 K liquid champions
        hs3_v = vm["min_gaps_by_framework"]["HS3"]
        self.assertGreater(hs3_v["min_gap_pure_kj"], 0.0)
        self.assertLess(hs3_v["min_gap_bin_kj"], -0.70)
        hs3_r2_t4 = self.rb2["competition"]["direct_t4"]["273.15"]["hs3_bin_top10"][0]
        self.assertEqual(hs3_r2_t4["pair"], "Ar+2244TMP")
        self.assertAlmostEqual(hs3_r2_t4["gap_kj"], -0.590, places=2)

        # SGT helper-free true-liquid winners under direct TIP4P/Ice
        r3 = self.rb2["round3_ultralow_tm_4guests"]["sgt_direct_t4_250K_best"]
        self.assertAlmostEqual(r3["PF223TMB"]["gap_kj"], -0.2519, places=3)
        self.assertAlmostEqual(r3["2233TMP"]["gap_kj"], -0.3067, places=3)
        self.assertAlmostEqual(r3["2233TMP"]["gap_273K_kj"], 0.0483, places=3)
        self.assertAlmostEqual(vm["min_gaps_by_framework"]["SGT"]["min_gap_pure_kj"], -1.3103, places=3)

    def test_04_c4_giant_cage_design_rule(self) -> None:
        """C4: Empirical giant-cage density & sphericity heuristic with exact 4-cage NON."""
        fws = {fw["name"]: fw for fw in self.p3_6d["frameworks"]}
        self.assertEqual(fws["NON"]["n_cages"], 4)
        self.assertEqual(fws["NON"]["orbits"][0]["z_wall"], 38)
        self.assertAlmostEqual(fws["NON"]["orbits"][0]["alpha_per_water"], 4.0 / 88.0, places=5)
        self.assertAlmostEqual(fws["SGT"]["orbits"][-1]["alpha_per_water"], 16.0 / 256.0, places=5)
        self.assertAlmostEqual(fws["DDR"]["orbits"][-1]["alpha_per_water"], 6.0 / 120.0, places=5)

        vm = self.p3["virtual_inverse_design"]["min_gaps_by_framework"]
        self.assertAlmostEqual(vm["NON"]["min_gap_pure_kj"], 1.1362, places=3)
        self.assertAlmostEqual(vm["DDR"]["min_gap_bin_kj"], 0.7913, places=3)
        self.assertAlmostEqual(vm["SGT"]["min_gap_pure_kj"], -1.3103, places=3)

    def test_05_c5_direct_tip4pice_and_gromacs_md(self) -> None:
        """C5: Direct GROMACS TIP4P/Ice 4-ring softening & flexible-lattice NPT-MD stability."""
        a1 = self.ra["part_a1_direct_tip4pice_empty"]
        self.assertAlmostEqual(a1["CS1"]["dU0_t4_vs_cs2_kj"], 0.1114, places=3)
        self.assertAlmostEqual(a1["HS3"]["dU0_t4_vs_cs2_kj"], 0.7561, places=3)
        self.assertAlmostEqual(a1["NON"]["dU0_t4_vs_cs2_kj"], 0.9470, places=3)
        self.assertAlmostEqual(a1["SGT"]["dU0_t4_vs_cs2_kj"], 1.8301, places=3)
        self.assertLess(a1["NON"]["diff_t4_0k_minus_mw_kj"], -0.75)
        self.assertLess(a1["SGT"]["diff_t4_0k_minus_mw_kj"], -0.45)

        sgt_md = self.ra["part_a2a_sgt_2233tmp_npt_md"]
        self.assertLess(sgt_md["empty_273K_2000bar"]["network_final"]["frac_4_coord"], 0.30)
        self.assertGreater(sgt_md["filled_273K_2000bar"]["network_final"]["frac_4_coord"], 0.85)
        self.assertLess(sgt_md["filled_273K_2000bar"]["network_final"]["o_rmsd_aa"], 0.75)
        self.assertLess(sgt_md["filled_273K_2000bar"]["guest_max_disp_A"], 1.0)
        self.assertAlmostEqual(self.ra["sgt_swelling_vs_empty_50bar"]["dV_pct"], 4.22, places=1)

        non_md = self.ra["part_a2b_non16_22dmb_npt_md"]
        self.assertLess(non_md["empty_273K_1500bar"]["network_final"]["frac_4_coord"], 0.35)
        self.assertGreater(non_md["filled_273K_1500bar"]["network_final"]["frac_4_coord"], 0.95)
        self.assertLess(non_md["filled_273K_1500bar"]["network_final"]["o_rmsd_aa"], 1.10)


if __name__ == "__main__":
    unittest.main()
