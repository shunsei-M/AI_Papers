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

## 3. Revised Roadmap (v0.5.0-dev -> v1.0.0; Dual-Route Strategy with Decision Gates)

See `claims.yaml` (`planned_v1_reinforcements`), `EXPLORATION.md`, and GitHub Sub-Issue #3 for full details.

0. **R0 (P0 Immediate — T-Phase Naming & `M2026F` Integration; Sub-Issue #3)**:
   - Standardize `Bergman_1_1_FK` as **T phase (Bergman 1/1; $D8_e$, `cI162`, $Im\bar{3}$, $\mathrm{Mg_{32}(Al,Zn)_{49}}$)**, anchor its pure-FK empty-framework strain strictly to `M2026F`'s 6-ring disclination $S_{\mathrm{bih}}$ (Major Skeleton: 13-cage disclination-free core $\to 10^3 S_{\mathrm{bih}}(\infty)=7.94 > \text{HS-I } 6.50$), and directly incorporate `M2026F`'s existing T-phase direct TIP4P/Ice energy (`-67.3623 ± 0.0044 kJ/mol`, direct `CS2–HS1` chord penalty **`+0.3702 kJ/mol`** vs mW `+0.3560`), eliminating redundant T-phase TIP4P/Ice recomputation from R3.
1. **R1 (P1 Core — Non-FK Giant-Cage Route; resolves `NC1`)**:
   - Apply `AI_Paper_01`'s giant-cage density design rule ($R_{\mathrm{inscr}}\ge 4.6\text{–}5.3\,\text{\AA}, \alpha_{\mathrm{giant}}\ge 0.06$) to 3D icosahedral cluster tilings via weighted Laguerre (Power-diagram) expansion of `Bergman` `2a`, `Tsai` center, and 6D high-coordination sites (avoiding cospherical collapse) + multi-shell cluster decoration + Two-Stage Pachner cleanup + $P_0$ pre-screening + 6D `vdwp.cage` / PR-EOS+VLE competition.
   - *Gate*: Route A (positive breakthrough, $\Delta\Phi_{\mathrm{comp}} < 0$) vs Route B (exact icosahedral $(R_{\mathrm{inscr}}, \alpha_{\mathrm{giant}}, \Delta E^0)$ Pareto bound).
2. **R2 (P2 Fast-Turnaround — Pure-FK Anisotropic Route; resolves `NC1`)**:
   - Translate `Bergman_1_1_FK`'s prolate-dimer Wyckoff splitting (`+0.195 kJ/mol` virtual gap) to real anisotropic low-$T_c$ guests (`n-C4H10`, `n-C5H12`, `n-C3F8`, `n-C4F10`, `CF3-C#C-CF3`, `C2N2`, `OCS`, `CS2`, `CO2`, `N2O`, `C2H2`, linear hydrofluoroethers) across all 7 $Im\bar{3}$ orbits, optimize **ternary mixtures** (Small + Medium + Prolate Large) exploiting all 4 cage types, and map the minimum anisotropy window ($L/\sigma, \varepsilon$).
   - *Gate*: Test whether real binary/ternary mixtures reach $\Delta\Phi_{\mathrm{comp}} < 0$ or enter the $\le +0.10\,\mathrm{kJ/mol}$ phason/TIP4P compensation window.
3. **R3 (P3 Rigor — Direct TIP4P/Ice, Phason Entropy, & NPT-MD; resolves `NC2`, `NC3`)**:
   - Direct TIP4P/Ice 0 K relaxation/energetics for `Bergman_1_1_FK` ($N_w=460$) and top R1 candidates (testing whether the `+0.356 kJ/mol` chord penalty persists or shrinks), configurational phason-entropy upper bound ($-T\Delta S_{\mathrm{phason}}$ per $\mathrm{H_2O}$) across $1/1 \to 2/1$ approximants, and GROMACS 250–273 K flexible-lattice NPT-MD on leading candidates.
4. **R4 (P4 Release — v1.0 Manuscript & Verification)**:
   - Update `claims.yaml` (`C4+`), extend `tests/test_claims.py`, and compile synchronized EN/JA manuscripts (`AI_Paper_02-en.pdf`, `AI_Paper_02-ja.pdf`) passing `swh_artifact_cli.py validate`.
