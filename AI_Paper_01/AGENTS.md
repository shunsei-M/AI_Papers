# AGENTS.md — AI-Agent Entry Point for AI_Paper_01

This repository folder (`AI_Paper_01/`) is structured as an **Agent-Native Research Artifact** following [`vitroid/agent-native-paper`](https://github.com/vitroid/agent-native-paper) (**Native-First Mode**, Phase 2A → 2B → 2C) for:

> **Shunsei-M**, *Framework Strain, Icosahedral Quasicrystal Approximants, and Guest Inverse Design Beyond the Frank–Kasper Simplex in Clathrate Hydrates* (2026).

## 1. Source-of-Truth Hierarchy

Treat files in the following authority order when inspecting, auditing, or extending this study:

1. **Executable code, archived datasets, & automated verification suite**: `scripts/*.py`, `data/*.json`, `data/phase2_structures/*.json`, and `tests/test_claims.py`.
2. **Machine-readable scientific specification**: `claims.yaml` (assumptions `A1`–`A6`, models with provenance tags, quantitative claims `C1`–`C6`, and explicit `non_claims` `NC1`–`NC6`).
3. **Theory & exploration record**: `Main/THEORY_CORE.md` (exact mathematical formalism) and `EXPLORATION.md` / `Main/EXPLORATION.md` (hypotheses, dead ends, falsified models, numerical pitfalls, and adversarial audit log).
4. **Human-readable manuscripts**: `paper/AI_Paper_01-en.tex` (English) and `paper/AI_Paper_01-ja.tex` (synchronized Japanese), plus `paper/references.bib`.

If any numerical discrepancy is detected between a manuscript and `claims.yaml` / `data/*.json`, **treat it as a bug** and open a `peer-review` Issue.

## 2. Verification & Reproduction Commands

`tests/test_claims.py` uses Python 3 standard library only and verifies all archived quantitative claims (`C1`–`C6`), metadata integrity, and EN/JA code-vs-LaTeX synchronization in `< 2 s`:

```bash
# 1. Verify all scientific claims C1-C6, metadata, and EN/JA LaTeX sync (< 2 s)
python3 -m unittest discover -s AI_Paper_01/tests -v

# 2. Fetch pinned external reference repositories (M2026F, vdwp, M2026D, GenIce3, etc.)
bash AI_Paper_01/references/fetch_refs.sh

# 3. Reproduce Phase 1 -> Phase 3 pipeline (optional; outputs are archived in data/ and figures/)
python3 AI_Paper_01/scripts/02_phase1_unified_model.py
python3 AI_Paper_01/scripts/03_phase1b_expanded_and_www.py
python3 AI_Paper_01/scripts/09_phase2_twostage_and_catalog.py
python3 AI_Paper_01/scripts/10_phase3_cage_library_6d.py
python3 AI_Paper_01/scripts/11_phase3_inverse_design.py
```

## 3. Core Assumptions & Explicit Non-Claims

Read `claims.yaml` (`assumptions` `A1`–`A6` and `non_claims` `NC1`–`NC6`) before extrapolating:
- `P0`/`P0b` does **not** apply to high-density ices with non-H-bonded 2nd neighbors inside `4.3065 A` or D4R cube zeolites (`NC1`).
- `Bergman 1/1` is **not** claimed to be thermodynamically stable under any real guest in our 26-molecule library (`NC2`).
- Solid `adamantane` ($T_m = 543\,\mathrm{K}$) suffers solid-liquid fugacity depression at 250–273 K; `22DMB` ($T_m = 174\,\mathrm{K}$) for `NON` and `22DMB`/`MCH` for `HS3` are true liquids (`NC3`).
- Phase 3 empty-lattice chemical potentials for new frameworks are mapped from 0 K mW to TIP4P/Ice with $\pm 0.20\,\mathrm{kJ/mol}$ sensitivity checks (`NC4`), assuming single occupancy (`NC5`) and periodic approximants (`NC6`).

## 4. Open Extension Hooks

1. **Direct TIP4P/Ice NPT-MD Verification (Phase 4B)**: Run flexible-lattice GROMACS NPT-MD on `NON + pure liquid 22DMB` (150–200 MPa, 250–273 K) and empty `Bergman_1_1_FK` to measure direct finite-temperature TIP4P/Ice free-energy differences and guest-induced swelling.
2. **Low-Melting Liquid Ultra-Large Guests for `SGT`**: Screen liquid spherical analogs with $\sigma \approx 6.5\text{–}6.8\,\text{\AA}$ (e.g., perfluorinated branched alkanes, low-$T_m$ bicyclic/adamantane derivatives) to unlock the `-1.31 kJ/mol` `SGT` virtual stability window without solid-phase fugacity loss.
3. **Giant-Cage Non-FK 3D Quasicrystals**: Apply our Phase 3 design rule ($R_{\mathrm{inscr}} \ge 4.6\text{–}5.3\,\text{\AA}, \alpha_{\mathrm{giant}} \ge 0.06$) to design weighted Laguerre / cluster-decorated 3D icosahedral packings containing giant $5^{12}6^8$-like cavities.
4. **Multi-Occupancy Helper-Gas Extension**: Use `vdwp.cage.multi_occupancy` (`double_occupancy_fft` / `multi_occupancy_sis`) to quantify multiple $\mathrm{Ar/N_2/H_2}$ occupancy in `HS3`, `NON`, `DDR`, and `SGT` above 50 MPa.
