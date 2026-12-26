# AGENTS.md — AI-Agent Entry Point for AI_Paper_01

This folder (`AI_Paper_01/`) is structured as an **Agent-Native Research Artifact** following [`vitroid/agent-native-paper`](https://github.com/vitroid/agent-native-paper) (**v2.0.1** — incorporating Open Peer Review Issue #1 Reinforcements A & B and Issue #2 tone/positioning refinements) for:

> **Shunsei-M**, *Escaping the Frank–Kasper Simplex in Clathrate Hydrates: Semi-Empirical Framework Strain Screening, Direct TIP4P/Ice Validation, and Inverse Design of Helper-Free `SGT` and Liquid-Stabilized `HS3` Hydrates* (2026).

*(Note: Companion 3D icosahedral quasicrystal clathrate exploration is maintained independently in [`../AI_Paper_02/`](../AI_Paper_02/).)*

## 1. Source-of-Truth Hierarchy (v2.0.1)

1. **Executable code, archived datasets, & automated verification suite**: `scripts/*.py`, `data/*.json`, and `tests/test_claims.py` (**6/6 PASS**).
2. **Machine-readable scientific specification**: `claims.yaml` (`A1`–`A5`, models with provenance tags, `C1`–`C5`, `NC1`–`NC3`, and `completed_v2_reinforcements`).
3. **Theory & exploration record**: `Main/THEORY_CORE.md` and `EXPLORATION.md`.
4. **Human-readable manuscripts**: `paper/AI_Paper_01-en.tex` / `.pdf` and `paper/AI_Paper_01-ja.tex` / `.pdf` (synchronized v2.0.1).

## 2. Verification & Reproduction Commands

```bash
# 1. Verify all scientific claims C1-C5, metadata, and EN/JA LaTeX sync (< 0.1 s)
python3 -m unittest discover -s AI_Paper_01/tests -v

# 2. Validate Agent-Native completeness
python3 AI_Paper_01/references/_external/agent-native-paper/scripts/swh_artifact_cli.py validate \
  --repo-dir AI_Paper_01 --output /tmp/ai_paper_01_validate.json

# 3. Rebuild synchronized EN/JA PDFs (MacTeX / TeX Live)
make -C AI_Paper_01 paper clean-aux
```

## 3. Summary of v2.0.0 Completed Reinforcements (Issue #1)

1. **Reinforcement A (`scripts/13_reinforcement_a_non_tip4pice_md.py`, `13b_reinforcement_a_md_sgt_and_non.py`, `data/reinforcement_a_tip4pice_md.json`)**:
   - Direct GROMACS 2025.3 TIP4P/Ice 0 K empty-lattice energies across `CS2, CS1, HS3, NON, SGT` (3 zero-dipole seeds each, 100% 4-coordinated), revealing `-0.786 kJ/mol` (`NON`) and `-0.504 kJ/mol` (`SGT`) 4-ring softening relative to mW.
   - Atomistic MD setup audited and fixed a 2× Voronoi pole double-counting artifact in `NON` (8 → exact IZA 4 giant 38-vertex $[5^8 6^{12}]$ cages/uc, $\alpha_{\mathrm{giant}}=0.04545 < 0.06$), rendering the giant-cage density design rule ($\alpha_{\mathrm{giant}}\ge 0.06$) strictly exception-free.
   - Anisotropic Parrinello–Rahman NPT-MD confirms helper-free `SGT + 36×2233TMP` remains a stable tetragonal crystal at 273.15 K & 250 K, 2000 bar (`4-coord 87.7–89.1%`, `O-RMSD 0.63–0.72 Å`, `+4.22%` volume swelling vs intact 50 bar empty `SGT`) while empty `SGT` collapses (`4-coord 24.3%`); corrected `NON + 16×22DMB` is kinetically stabilized (`4-coord 97.4%`, `O-RMSD 0.96 Å`) despite thermodynamic metastability.
2. **Reinforcement B (`scripts/12_reinforcement_b_sgt_liquids.py`, `12b_reinforcement_b_sgt_spherical.py`, `data/reinforcement_b_sgt_liquids.json`, `data/reinforcement_b_sgt_spherical.json`)**:
   - Screened 22 verified true liquids ($T_m \le 265\,\mathrm{K}$) across hydrocarbons, perfluorocarbons, and compact quasi-spherical guests, establishing cavity-sphericity selectivity (`SGT` $R_{\mathrm{shell}}/R_{\mathrm{inscr}}=1.018$ vs `HS3` $1.079$, `DDR` $1.089$), helper-free true-liquid `SGT` stability (`PF223TMB` `-0.252 kJ/mol` at 250 K; `2233TMP` `+0.048` at 273 K / `-0.307` at 250 K), and new 273 K true-liquid `HS3` champions (`Ar+2244TMP` `-0.590`, `Ar+11DMCH` `-0.471`, `Ar+cisDec` `-0.422 kJ/mol`).

## 4. Open Extension Hooks

- **Companion Paper (`../AI_Paper_02/`)**: Applies `AI_Paper_01`'s giant-cage density design rule to design giant-cage-decorated 3D icosahedral quasicrystal hydrates.
- **Multi-Occupancy & Direct-Coexistence Free Energy (`NC2`, `NC3`)**: Einstein-crystal free-energy integration for `SGT`, direct-coexistence melting of `SGT + 2233TMP/PF223TMB`, and double occupancy inside `NON`'s elongated 38-vertex cavity.
