# AGENTS.md — AI-Agent Entry Point for AI_Paper_02

This folder (`AI_Paper_02/`) is an **Agent-Native Research Artifact** (migrated from `AI_Paper_01` v1.0 following Open Peer Review Issue #1) dedicated to **Three-Dimensional Icosahedral Quasicrystal Clathrate Hydrates**.

## 1. Source-of-Truth Hierarchy (Current Status: Phase 2B Baseline + Active Reinforcement Planning)

1. **Executable code, datasets, & verification suite**: `scripts/*.py`, `data/*.json`, `data/phase2_structures/*.json`, `tests/test_claims.py`.
2. **Machine-readable baseline specification**: `claims.yaml` (`A1`–`A3`, `C1`–`C3`, `NC1`–`NC3`).
3. **Theory & exploration log**: `Main/THEORY_CORE.md` and `EXPLORATION.md`.
4. **Companion foundation**: `../AI_Paper_01/` (provides unified strain law $P_0/P_{0\mathrm{b}}$ and the giant-cage density design rule $R_{\mathrm{inscr}}\ge 4.6\text{–}5.3\,\text{\AA}, \alpha_{\mathrm{giant}}\ge 0.06$).

## 2. Verification Command

```bash
python3 -m unittest discover -s AI_Paper_02/tests -v
```

## 3. Planned Reinforcements (Before Drafting AI_Paper_02 v1.0 Manuscript)

1. **Reinforcement 1 — Giant-Cage-Decorated 3D Icosahedral Approximant Design (Core Positive Breakthrough)**:
   - Apply `AI_Paper_01`'s giant-cage density design rule ($R_{\mathrm{inscr}}\ge 4.6\text{–}5.3\,\text{\AA}, \alpha_{\mathrm{giant}}\ge 0.06$) directly to 3D icosahedral cluster tilings (weighted Laguerre / Power-diagram duals with multi-radius icosahedral shells, controlled vacancy/mega-cage decoration avoiding cospherical `2a` collapse, and Two-Stage Pachner cleanup).
   - Target: construct intact, zero-dipole 3D icosahedral frameworks possessing true giant cavities ($R_{\mathrm{inscr}}\ge 4.8\,\text{\AA}$) that sterically exclude all FK competitors and achieve $\Delta\Phi_{\mathrm{comp}} < 0$!
2. **Reinforcement 2 — Real Anisotropic / Prolate Guest Inverse Design for `Bergman_1_1_FK`**:
   - Current baseline proved prolate virtual dimer `VDIM_L3.4` breaks the `CS2`–`HS1` chord by `-0.566 kJ/mol` (`gap = +0.195 kJ/mol`). Screen real prolate/rod-like low-$T_c$ molecules (e.g., `n-C4H10`, `n-C3F8`, `CF3-C#C-CF3`, `C2N2`, `OCS`, `CS2`, `C4F10`, linear/prolate hydrofluoroethers) + ternary mixtures to test whether any real prolate guest closes the remaining `+0.195 kJ/mol` gap.
3. **Reinforcement 3 — Direct TIP4P/Ice Empty-Lattice Energy & Phason-Entropy Estimate**:
   - Compute direct TIP4P/Ice 0 K / 273 K energies for `Bergman_1_1_FK` ($N_w=460$) and new giant-cage 3D QC candidates, plus estimate configurational phason entropy contributions for $1/1 \to 2/1 \to 3/2$ approximant series.
