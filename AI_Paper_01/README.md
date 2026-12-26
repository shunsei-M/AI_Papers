# AI_Paper_01: Frank–Kasper 単体を超えた包接水和物の半経験的骨格歪みスクリーニング・直接 TIP4P/Ice 検証およびヘルパー不要 `SGT`・液体安定化 `HS3` 水和物の逆設計

*Escaping the Frank–Kasper Simplex in Clathrate Hydrates: Semi-Empirical Framework Strain Screening, Direct TIP4P/Ice Validation, and Inverse Design of Helper-Free `SGT` and Liquid-Stabilized `HS3` Hydrates*

- **ステータス**: **v2.0.1（Issue #1 補強 A・B 全完了 ＋ Issue #2 表現穏健化反映・自動検証 6/6 PASS・日英同期 PDF ビルド完了）** / `agent-native-paper` Native-First Mode
- **姉妹プロジェクト**: 3 次元正 20 面体準結晶クラスレート探索は [`../AI_Paper_02/`](../AI_Paper_02/)（v0.5.0-dev, Sub-Issue [#3](https://github.com/shunsei-M/AI_Papers/issues/3)＋Dual-Route ロードマップ R0–R4）へ独立・昇格済み。

---

## 本論文の 4 つの柱（v2.0.1）

1. **半経験的空骨格歪みスクリーニングモデル（`C1`, `C2`）**: 解析的 mW 3 体角曲げ剛性（$K_{3b}^{\mathrm{mW}}=104.12\,\mathrm{kJ/mol}$, $z_c \equiv r_0/6 = 0.44758\,\text{\AA}$）＋全体スカラー幾何軟化双調和弾性の 1 係数式 $P_0/P_{0\mathrm{b}}$ により、85 構造 20 群 LOGO-CV RMSE を 3 倍超改善（`0.190–0.205 kJ/mol`）し、未学習 `GenIce3` 非 FK 21 構造の未緩和一次スクリーニング（`Raw P0` $\rho=0.789$）および WWW 4/7 員環欠陥での `PerRing` 反証を完遂（ただし 3D パッカリング座標入力を要し、`NON` `-0.810`・`DDR` `-0.789 kJ/mol` 等の残差があるため、Phase 3 相競合には直接 mW／TIP4P/Ice 値を使用）。
2. **直接 TIP4P/Ice 4 員環軟化と柔軟格子 GROMACS NPT-MD 実証（`C5` — 補強 A 完了）**:
   - GROMACS 2025.3 による直接 TIP4P/Ice 0 K 空骨格緩和（各 3 無分極シード, 4 配位 100.0%）は `CS1-CS2` 文献値（`+0.1114` vs `+0.112 kJ/mol`）および `HS3`（`+0.756` vs mW `+0.743`）を厳密再現しつつ、4 員環含有非 FK 骨格では全原子 TIP4P/Ice が mW より大幅に軟化すること（`NON`: `+0.947` vs `+1.733` [`-0.786`], `SGT`: `+1.830` vs `+2.334` [`-0.504 kJ/mol`]）を発見。
   - **原子論 MD 監査によるトポロジー修正**: 細長い 38 頂点 $[5^8 6^{12}]$ ケージを持つ `NON` の 2 極二重計上（$8 \to$ IZA 正確値 4 ケージ／単位胞, $\alpha_{\mathrm{giant}}=0.04545$）を MD 初期配置時に検出・修正し、他 11 骨格の完全正確性を確認。
   - 異方性 Parrinello–Rahman NPT-MD により、**空 `SGT` が 273.15 K・2000 bar で完全崩壊（4 配位 `24.3%`, O-RMSD `4.28 Å`）**するのに対し、**ヘルパー不要 `SGT + 36×2233TMP` は正方晶完全保持（$a=b=9.275\,\text{\AA}$, 4 配位 `87.7%` [250 K: `89.1%`], O-RMSD `0.633 Å`, 全 36 ゲスト捕捉 `max_disp=0.68 Å`, 空 50 bar 比膨潤 $\Delta V/V=+4.22\%$）**を実証。また `NON + 16×22DMB`（273.15 K・1500 bar）は速度論的に結晶保持（4 配位 `97.4%`, O-RMSD `0.956 Å`）される一方、熱力学的には準安定であることを明確に分離。
3. **非 FK 安定ウィンドウと 22 種完全液体ゲスト逆設計（`C3` — 補強 B 完了）**:
   - 正確なケージ化学量論と直接 TIP4P/Ice 基準のもと、1 枚の仮想相図上で **6 結晶相（`CS1, CS2, HS1, sV, HS3, SGT`）** が基底状態として出現。
   - **ヘルパー必須 `HS3` (sH)**: 273 K 完全液体 **`Ar + 2244TMP` (`-0.590 kJ/mol` @ 273 K, `-0.720` @ 250 K)**・**`Ar + 11DMCH` (`-0.471`)**・**`Ar + cis-decalin` (`-0.422`)** が固体アダマンタン系を上回る新記録を達成。
   - **唯一のヘルパー不要非 FK 基底状態 `SGT`（$4^3 5^6 6^{11}$ 型真球 20 面体, $R_{\mathrm{inscr}}=5.28\,\text{\AA}$）**: 仮想 `-1.814 kJ/mol`（直接 TIP4P/Ice）、完全液体 **`PF223TMB` ($T_m \approx 180\,\mathrm{K}$) 単独で 250 K・2000 bar `-0.252 kJ/mol`**、コンパクト液体 **`2233TMP` ($T_m=263.4\,\mathrm{K}$) 単独で 273 K `+0.048`（相境界直上）／250 K `-0.307 kJ/mol`**、純アダマンタンで 273 K `-0.388`／250 K `-0.712 kJ/mol` を達成。
4. **ヘルパー非依存・非 FK クラスラシルに対する経験的設計指針（`C4`）**:
   - 空骨格歪みは単純な 4 員環比率では決まらない（`NON` は 4 員環角比率 `3.03%` と `HS3` `5.88%` の半分だが mW 歪みは 2.3 倍）一方、本検討 4 結晶（$\Delta U^0 \sim 1\text{–}2\,\mathrm{kJ/mol}$）の対比から、ヘルパー非依存脱出の経験的目安（empirical heuristic）として **$R_{\mathrm{inscr}}\ge 4.7\,\text{\AA}$ かつ $\alpha_{\mathrm{giant}}\ge 0.06\,\text{cages}/\mathrm{H_2O}$**、および真球度 $R_{\mathrm{shell}}/R_{\mathrm{inscr}}$（`SGT`: $1.018$ vs `HS3`: $1.079$, `DDR`: $1.089$）による形状選択指針を整理。

---

## ディレクトリ構成

| パス | 役割 |
|---|---|
| [`AGENTS.md`](AGENTS.md) / [`claims.yaml`](claims.yaml) | **Agent-Native 中核仕様（v2.0.0）**：仮定 `A1`–`A5`、モデル、定量主張 `C1`–`C5`、非主張 `NC1`–`NC3` |
| [`tests/test_claims.py`](tests/test_claims.py) | **自動検証スイート（6/6 PASS）**：`C1`–`C5`・メタデータ・日英 LaTeX 同期・構文衛生を検証 |
| [`paper/AI_Paper_01-en.pdf`](paper/AI_Paper_01-en.pdf) / [`paper/AI_Paper_01-ja.pdf`](paper/AI_Paper_01-ja.pdf) | **v2.0.0 正式日英同期 PDF** |
| [`paper/AI_Paper_01-en.tex`](paper/AI_Paper_01-en.tex) / [`paper/AI_Paper_01-ja.tex`](paper/AI_Paper_01-ja.tex) | **日英同期 LaTeX ソース**（[`paper/references.bib`](paper/references.bib), [`Makefile`](Makefile)） |
| [`scripts/`](scripts/) & [`data/`](data/) | Phase 1–3 および v2.0 補強 A・B（`12`, `12b`, `13`, `13b`, `14`）全スクリプト・アーカイブ JSON |
| [`figures/`](figures/) | 論文図 4 枚（`fig1`–`fig4`、v2.0 更新済み） |

## クイック検証

```bash
python3 -m unittest discover -s AI_Paper_01/tests -v
```
