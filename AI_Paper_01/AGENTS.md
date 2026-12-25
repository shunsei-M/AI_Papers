# AGENTS.md — AI-Agent Entry Point for AI_Paper_01

This folder (`AI_Paper_01/`) is structured as an **Agent-Native Research Artifact** following [`vitroid/agent-native-paper`](https://github.com/vitroid/agent-native-paper) (**v1.1.0-dev restructured scope**, pending v2.0 reinforcements A & B) for:

> **Shunsei-M**, *Escaping the Frank–Kasper Simplex in Clathrate Hydrates: Unified Framework Strain Theory and Inverse Design of Helper-Free `NON` and Ultra-Large-Cage `SGT` Hydrates* (2026).

*(Note: Following Open Peer Review Issue #1 by `@vitroid`, the 3D icosahedral quasicrystal approximant generation & YK No-Go study originally bundled in v1.0 has been cleanly split into companion artifact [`../AI_Paper_02/`](../AI_Paper_02/).)*

## 1. Source-of-Truth Hierarchy

1. **Executable code, archived datasets, & automated verification suite**: `scripts/*.py`, `data/*.json`, and `tests/test_claims.py`.
2. **Machine-readable scientific specification**: `claims.yaml` (`A1`–`A5`, models with provenance tags, `C1`–`C4`, `NC1`–`NC4`, and `planned_v2_reinforcements`).
3. **Theory & exploration record**: `Main/THEORY_CORE.md` and `EXPLORATION.md` / `Main/EXPLORATION.md`.
4. **Human-readable manuscripts**: `paper/AI_Paper_01-en.tex` / `.pdf` and `paper/AI_Paper_01-ja.tex` / `.pdf` (synchronized v1.1.0 restructured pre-v2.0 draft).

## 2. Verification & Reproduction Commands

```bash
# 1. Verify all scientific claims C1-C4, metadata, and EN/JA LaTeX sync (< 0.1 s)
python3 -m unittest discover -s AI_Paper_01/tests -v

# 2. Validate Agent-Native completeness
python3 AI_Paper_01/references/_external/agent-native-paper/scripts/swh_artifact_cli.py validate \
  --repo-dir AI_Paper_01 --output /tmp/ai_paper_01_validate.json

# 3. Rebuild synchronized EN/JA PDFs (MacTeX / TeX Live)
make -C AI_Paper_01 paper clean-aux
```

## 3. Planned v2.0 Reinforcements (Required Before Tagging v2.0 Release)

Following Open Peer Review Issue #1, two targeted reinforcements are scheduled before locking `AI_Paper_01` v2.0:

1. **Reinforcement A — Direct TIP4P/Ice Verification of `NON + pure liquid 22DMB` (Resolves `NC3`)**:
   - Compute direct TIP4P/Ice 0 K empty-lattice energy for `NON` ($N_w = 88$) relative to `CS2`/`CS1`/`HS3` without relying solely on 0 K mW mapping, and run flexible-lattice GROMACS (`gmx`) NPT-MD of `NON + pure 22DMB` (150–200 MPa, 250–273 K) to confirm host stability and quantify guest-induced lattice swelling.
2. **Reinforcement B — True Liquid Ultra-Large Guest Screening for `SGT` (Resolves `NC2`)**:
   - Screen 273 K liquid bulky guests ($\sigma \approx 6.5\text{–}6.8\,\text{\AA}$, $T_m < 273\,\mathrm{K}$: e.g., `1,3-dimethyladamantane` [$T_m=247\,\mathrm{K}$], `1-ethyladamantane` [$T_m=217\,\mathrm{K}$], `perfluoromethylcyclohexane` [$T_m=236\,\mathrm{K}$], `tert-butylcyclohexane` [$T_m=232\,\mathrm{K}$], `cis-decalin` [$T_m=230\,\mathrm{K}$], branched perfluoroalkanes) in `vdwp.cage` + PR-EOS/VLE to establish whether a true liquid guest achieves $\Delta\Phi_{\mathrm{comp}} < 0$ for `SGT`.

## 4. Open Extension Hooks

- **Companion Paper (`../AI_Paper_02/`)**: Applies `AI_Paper_01`'s giant-cage density design rule ($R_{\mathrm{inscr}}\ge 4.6\text{–}5.3\,\text{\AA}, \alpha_{\mathrm{giant}}\ge 0.06$) to design giant-cage-decorated 3D icosahedral quasicrystal hydrates.
- **Multi-Occupancy Helper Gases (`NC4`)**: Quantify multiple `Ar/N2/H2` occupancy in `HS3`, `NON`, `DDR`, and `SGT` above 50 MPa via `vdwp.cage.multi_occupancy`.
