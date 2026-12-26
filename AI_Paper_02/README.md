# AI_Paper_02: 3次元正20面体準結晶クラスレートハイドレート：二段階 Pachner 双対創製・YK 重心 No-Go 境界および巨大ケージ安定化経路

- **ステータス**: **v0.5.0-dev（ベースライン `C1`–`C3` 固定・自動テスト 4/4 PASS → 次段階：巨大ケージ内蔵型 3D 準結晶設計＆実在棒状ゲスト探索へ）** / `agent-native-paper` Native-First Mode (Phase 2B)
- **経緯**: Open Peer Review Issue #1（`@vitroid`）の 2 報分離提案を受け、[`AI_Paper_01`](../AI_Paper_01/)（非 FK 統一歪み理論＋`NON`/`SGT` 逆設計＋巨大ケージ密度設計則）から **3D 正20面体準結晶パート** を独立プロジェクトとして分離・昇格。

---

## 確立済みベースライン成果（検証済み）

1. **完全 4 配位・厳密無分極（`Dip/N < 1e-4`）3D 正20面体クラスレート 6 骨格の創製（`C1`）**:
   - 純 FK `Bergman_1_1_FK`（$Im\bar{3}$, $N_w=460$, 81 ケージ, $E^0=-50.8739\,\mathrm{kJ/mol}$, `CS2` 比 `+0.438 kJ/mol`, $P_0$ 誤差 `+0.035 kJ/mol`）
   - 新規非 FK 5 骨格（`Icos21_F_r1.35_2S`, `Icos21_F_r1.50_2S`, `Mackay_1_1_2S`, `Icos21_P_r1.05_2S`, `Tsai_1_1_2S`）
2. **`Bergman 1/1` の YK 重心 No-Go 定理と棒状異方ダイマー分裂（`C2`）**:
   - $\boldsymbol{\alpha}(\mathrm{Bergman}) = \frac{17}{23}\boldsymbol{\alpha}(\mathrm{CS2}) + \frac{6}{23}\boldsymbol{\alpha}(\mathrm{HS1})$（弦ペナルティ `+0.356 kJ/mol`）。
   - 等方球では分裂利得零（厳密 No-Go）だが、棒状ダイマー `VDIM_L3.4` は `-0.566 kJ/mol` の Wyckoff 分裂でギャップを `+0.195 kJ/mol` まで半減（実在最良 `Ar+cC6H12`: `+0.325 kJ/mol`）。
3. **中径ケージ非 FK 3D 準結晶の No-Go 障壁（`C3`）**:
   - `Icos21_F_r1.35_2S` (`+1.533` / `+2.460 kJ/mol`), `Mackay_1_1_2S` (`+2.123` / `+3.222 kJ/mol`)。

---

## 今後の補強ロードマップ（v0.5.0-dev → v1.0.0：Dual-Route 設計）

詳細は [`EXPLORATION.md`](EXPLORATION.md)・[`claims.yaml`](claims.yaml)（`planned_v1_reinforcements`）および Sub-Issue [#3](https://github.com/shunsei-M/AI_Papers/issues/3) を参照。

0. **R0（着手時最優先 / Sub-Issue #3）**:
   - `Bergman_1_1_FK` の **T 相（Bergman 1/1; $D8_e$, `cI162`, $Im\bar{3}$）** 命名統一、`M2026F` 純トポロジカル転傾線理論 $S_{\mathrm{bih}}$（Major Skeleton, $10^3 S_{\mathrm{bih}}(\infty)=7.94$）の直接接続、および `M2026F` 既存 T 相直接 TIP4P/Ice 値（`-67.3623 kJ/mol`・弦ペナルティ `+0.3702 kJ/mol`）の取り込み（`R3` の重複作業回避）。
1. **R1（最優先・核心 / Non-FK Giant-Cage Route, `NC1` 解消）**:
   - `AI_Paper_01` の巨大ケージ密度設計則（$R_{\mathrm{inscr}}\ge 4.6\text{–}5.3\,\text{\AA}, \alpha_{\mathrm{giant}}\ge 0.06$）を重み付きラゲール（Power diagram）膨張・多殻クラスター装飾＋二段階 Pachner へ適用し、$\Delta\Phi_{\mathrm{comp}} < 0$ を達成する 3D 正20面体準結晶骨格を設計（未達の場合も正20面体対称性下の幾何学的パレート限界を定量証明）。
2. **R2（高効率・短期 / Pure-FK Anisotropic Route, `NC1` 解消）**:
   - `Bergman_1_1_FK` の全 7 Wyckoff 軌道で実在棒状・偏長／扁平低 $T_c$ 分子（`n-C4H10`, `n-C5H12`, `n-C3F8`, `n-C4F10`, `CF3-C#C-CF3`, `C2N2`, `OCS`, `CS2`, `CO2`, `N2O`, `C2H2`, 直鎖フルオロエーテル等）と **三成分混合**（4 種ケージ同時選択占有）を検証し、`+0.195 kJ/mol` ギャップの突破可否と最小必要異方性ウィンドウを確定。
3. **R3（厳密検証 / `NC2`・`NC3` 解消）**:
   - `Bergman_1_1_FK` ($N_w=460$) および R1 最良候補の直接 TIP4P/Ice 0 K エネルギー評価（弦ペナルティ `+0.356 kJ/mol` の水モデル依存性確認）、$1/1 \to 2/1$ 近似列でのフェイゾンエントロピー上限（$-T\Delta S_{\mathrm{phason}}$）見積り、および有望候補の GROMACS 250–273 K 柔軟格子 NPT-MD 検証。
4. **R4（v1.0 論文化・公開準備）**:
   - R1–R3 を反映した `claims.yaml`・`tests/test_claims.py` 拡張および日英 LaTeX/PDF 執筆（`swh_artifact_cli.py validate` 通過）。

---

## クイック検証

```bash
python3 -m unittest discover -s AI_Paper_02/tests -v
```
