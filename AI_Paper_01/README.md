# AI_Paper_01: Frank–Kasper 単体を超えた包接水和物の統一骨格歪み理論とゲスト逆設計：ヘルパー不要 `NON` および超大型ケージ `SGT` 水和物の発見

*Escaping the Frank–Kasper Simplex in Clathrate Hydrates: Unified Framework Strain Theory and Inverse Design of Helper-Free `NON` and Ultra-Large-Cage `SGT` Hydrates*

- **ステータス**: **v1.1.0-dev（Issue #1 に基づく 2 報分離構成改訂完了・自動検証 5/5 PASS → 下記補強 A・B 実施後に `v2.0` 確定予定）** / `agent-native-paper` Native-First Mode
- **姉妹プロジェクト**: 3 次元正 20 面体準結晶クラスレート探索（v1.0 の `C3/C4/C6`）は [`../AI_Paper_02/`](../AI_Paper_02/) へ独立・昇格済み。

---

## 本論文の 3 つの柱（v1.1.0 改訂スコープ）

1. **統一空骨格歪み理論（`C1`, `C2`）**: 解析的 mW 3 体角曲げ剛性（$K_{3b}^{\mathrm{mW}}=104.12\,\mathrm{kJ/mol}$, 幾何定数 $z_c \equiv r_0/6 = 0.44758\,\text{\AA}$）＋幾何軟化双調和弾性の 1 係数式 $P_0/P_{0\mathrm{b}}$ により、85 構造 20 群 LOGO-CV RMSE を 3 倍超改善（`0.190–0.205 kJ/mol`）し、未学習 `GenIce3` 非 FK 21 構造でゼロ再フィット検証（`Raw P0` $\rho=0.789$）および WWW 欠陥での `PerRing` 反証を完遂。
2. **非 FK 安定ウィンドウの発見（`C3`）**: 全原子 6D `vdwp.cage`＋PR-EOS/下凸包 VLE 逆設計により、1 枚の仮想相図上で 7 相（`CS1, CS2, HS1, sV, HS3, NON, SGT`）の基底状態を描出。実在分子系では `HS3`（sH）のヘルパー必須性を再現し、**純液体 `22DMB` による非 FK `NON` のヘルパー不要安定化**（2000 bar `-0.459`, 1500 bar `-0.231`［$\pm 0.20$ 感度全域安定］, 250 K `-0.538 kJ/mol`）および超大型 20 面体ケージ `SGT` の安定ウィンドウ（仮想 `-1.310`, 250 K `-0.026 kJ/mol`）を発見。
3. **FK 単体脱出の巨大ケージ密度設計則（`C4`）**: `NON`（$R=4.56\,\text{\AA}, \alpha=0.0909$）・`SGT`（$R=5.28\,\text{\AA}, \alpha=0.0625$）と準安定 `DDR`（$R=5.00\,\text{\AA}, \alpha=0.0500$）の対比から、4 員環歪み税を回収する定量条件 **$R_{\mathrm{inscr}} \ge 4.6\text{–}5.3\,\text{\AA}$ かつ $\alpha_{\mathrm{giant}} \ge 0.06\,\text{cages}/\mathrm{H_2O}$** を確立。

---

## 今後の予定：v2.0 確定に向けた 2 大補強項目（Issue #1 対応）

> **方針**: v2.0 の正式 PDF／タグリリースは、以下の補強 A・B を実施・検証したうえで作成します。

| ID | 解消する非主張 | 補強内容 |
|---|---|---|
| **補強 A** | `NC3`（空骨格写像・剛体格子） | **`NON + 純液体 22DMB` の直接 TIP4P/Ice 検証**：`NON` ($N_w=88$) の直接 TIP4P/Ice 空骨格エネルギー評価およびローカル GROMACS (`gmx`) による柔軟格子 NPT-MD 安定性（ゲスト包接時の格子膨張含む）を検証。 |
| **補強 B** | `NC2`（固体 `adamantane`） | **`SGT` 向け 273 K 実在「液状」超大型ゲスト追加探索**：$\sigma\approx 6.5\text{–}6.8\,\text{\AA}$ かつ $T_m < 273\,\mathrm{K}$ の液状嵩高分子（`1,3-dimethyladamantane` [$247\,\mathrm{K}$], `1-ethyladamantane` [$217\,\mathrm{K}$], `perfluoromethylcyclohexane` [$236\,\mathrm{K}$], `tert-butylcyclohexane` [$232\,\mathrm{K}$], `cis-decalin` [$230\,\mathrm{K}$] 等）を `vdwp.cage` + PR-EOS/VLE で追加検証し、実在液体での `SGT` $\Delta\Phi_{\mathrm{comp}}<0$ 達成を検証。 |

---

## ディレクトリ構成

| パス | 役割 |
|---|---|
| [`AGENTS.md`](AGENTS.md) / [`claims.yaml`](claims.yaml) | **Agent-Native 中核仕様**：仮定 `A1`–`A5`、モデル、定量主張 `C1`–`C4`、明示的非主張 `NC1`–`NC4`、v2.0 補強計画 |
| [`tests/test_claims.py`](tests/test_claims.py) | **自動検証スイート（5/5 PASS）**：`C1`–`C4`・メタデータ・日英 LaTeX 同期・構文衛生を検証 |
| [`paper/AI_Paper_01-en.pdf`](paper/AI_Paper_01-en.pdf) / [`paper/AI_Paper_01-ja.pdf`](paper/AI_Paper_01-ja.pdf) | **v1.1.0 構成改訂済み日英同期 PDF**（v2.0 補強前の現行改訂版） |
| [`paper/AI_Paper_01-en.tex`](paper/AI_Paper_01-en.tex) / [`paper/AI_Paper_01-ja.tex`](paper/AI_Paper_01-ja.tex) | **日英同期 LaTeX ソース**（[`paper/references.bib`](paper/references.bib), [`Makefile`](Makefile)） |
| [`Main/THEORY_CORE.md`](Main/THEORY_CORE.md) / [`EXPLORATION.md`](EXPLORATION.md) | 核数式集および Phase 0〜4・Issue #1 改訂の一次探索ログ |
| [`scripts/`](scripts/) & [`data/`](data/) | Phase 1〜3 全解析スクリプトおよびアーカイブ JSON データ |
| [`figures/`](figures/) | 論文図（`fig1_phase1_unified_strain.png`, `fig2_phase1b_external_and_www.png`, `fig3_nonfk_design_rule.png`, `fig4_nonfk_real_margins.png`） |

## クイック検証

```bash
python3 -m unittest discover -s AI_Paper_01/tests -v
```
