"""Automated verification suite for AI_Paper_02 baseline scientific claims (C1-C3).

Uses Python 3 standard library only (optional PyYAML enables full YAML parsing).
Run from repository root:
    python3 -m unittest discover -s AI_Paper_02/tests -v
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


class TestAIPaper02Claims(unittest.TestCase):
    """Verify Agent-Native metadata and 3D icosahedral QC claims C1-C3."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.p2 = json.loads((DATA_DIR / "phase2_master_catalog.json").read_text(encoding="utf-8"))
        cls.p3 = json.loads((DATA_DIR / "phase3_inverse_design_results.json").read_text(encoding="utf-8"))

    def test_00_metadata_integrity(self) -> None:
        required_files = [
            "AGENTS.md",
            "claims.yaml",
            "EXPLORATION.md",
            "CITATION.cff",
            "codemeta.json",
            "LICENSE",
            "README.md",
            "Main/THEORY_CORE.md",
            ".github/ISSUE_TEMPLATE/peer-review.yml",
            ".github/ISSUE_TEMPLATE/config.yml",
            "figures/fig1_3d_qc_landscape.png",
            "figures/fig2_yk_nogo_and_anisotropic_splitting.png",
        ]
        for rel in required_files:
            fpath = REPO_ROOT / rel
            self.assertTrue(fpath.exists(), f"Missing required file: {rel}")
            if not rel.endswith(".png"):
                raw = fpath.read_text(encoding="utf-8")
                self.assertTrue(raw.strip(), f"Empty file: {rel}")
                self.assertEqual(re.findall(r"\{\{[A-Z0-9_]+\}\}", raw), [], f"Placeholder in {rel}")

        cm = json.loads((REPO_ROOT / "codemeta.json").read_text(encoding="utf-8"))
        self.assertEqual(cm.get("@type"), "SoftwareSourceCode")
        self.assertIn("agent-native-paper", cm.get("keywords", []))

        if yaml is not None:
            cdoc = yaml.safe_load((REPO_ROOT / "claims.yaml").read_text(encoding="utf-8"))
            self.assertEqual(len(cdoc["assumptions"]), 3)
            self.assertEqual(len(cdoc["claims"]), 3)
            self.assertEqual(len(cdoc["non_claims"]), 3)

    def test_01_c1_3d_icosahedral_catalog(self) -> None:
        """C1: 6 intact zero-dipole 3D icosahedral frameworks & Bergman 1/1 exact YK cages."""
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
            self.assertTrue(r["ice_rule_ok"])
            self.assertLess(r["dipole_per_mol"], 1e-3)

    def test_02_c2_yk_nogo_and_anisotropic_splitting(self) -> None:
        """C2: Exact YK chord identity & anisotropic prolate-dimer Wyckoff splitting."""
        aud = self.p3["bergman_yk_audit"]
        self.assertAlmostEqual(aud["yk_weights"]["CS2"], 17.0 / 23.0, places=8)
        self.assertAlmostEqual(aud["yk_weights"]["HS1"], 6.0 / 23.0, places=8)
        self.assertAlmostEqual(aud["chord_penalty_kj"], 0.3560, places=3)
        self.assertEqual(aud["best_pure_records"][0]["guest"], "VDIM_L3.4")
        self.assertAlmostEqual(aud["best_pure_records"][0]["min_split_vs_chord_kj"], -0.5658, places=3)
        self.assertAlmostEqual(aud["best_binary_unconstrained"]["gap_kj"], 0.1949, places=3)
        self.assertAlmostEqual(self.p3["real_binary_best_gap"]["Bergman_1_1_FK"]["gap_kj"], 0.3247, places=3)

    def test_03_c3_nonfk_3d_qc_nogo_barrier(self) -> None:
        """C3: Quantitative No-Go barrier for medium-cage non-FK 3D icosahedral QC."""
        vm = self.p3["virtual_inverse_design"]["min_gaps_by_framework"]
        self.assertAlmostEqual(vm["Icos21_F_r1.35_2S"]["min_gap_pure_kj"], 1.5330, places=3)
        self.assertAlmostEqual(vm["Mackay_1_1_2S"]["min_gap_pure_kj"], 2.1234, places=3)
        self.assertAlmostEqual(self.p3["real_binary_best_gap"]["Icos21_F_r1.35_2S"]["gap_kj"], 2.4600, places=3)
        self.assertAlmostEqual(self.p3["real_binary_best_gap"]["Mackay_1_1_2S"]["gap_kj"], 3.2221, places=3)


if __name__ == "__main__":
    unittest.main()
