# EXPLORATION.md — AI_Paper_02 探索ログ・死路・補強計画

本ファイルは [`AI_Paper_01`](../AI_Paper_01/) の v1.0（Issue #1 オープン査読による 2 報分離合意）から **3次元正20面体準結晶クラスレートハイドレート** パートを独立・昇格させた探索記録である。

---

## 1. 確立済みベースライン知見（`AI_Paper_01` v1.0 から移管・検証済み）

1. **二段階 Pachner 双対生成パイプラインの確立 (`C1`)**:
   - 生の 6D カット＆射影や LJ 充填のボロノイ双対は（i）短すぎるボロノイ辺（$0.2\text{–}1.8\,\text{\AA}$）の斥力爆発と（ii）$q=3$ 三角水環の混入により mW で全滅する。
   - **Stage A（$q\le 4$ TCP 指向アニーリング）→ Stage B（純 $q=3$ 消去＋フォールバック）→ Stage 0 調和双対プリインフレーション**により、完全 4 配位・厳密無分極（`Dip/N < 1e-4`）の **3D 正20面体準結晶クラスレート 6 骨格** を創製した：
     - 純 FK `Bergman_1_1_FK` ($Im\bar{3}$, $N_w=460$, 81 ケージ, YK 厳密比 $5^{12}:49, 5^{12}6^2:6, 5^{12}6^3:6, 5^{12}6^4:20$, $E^0=-50.8739\,\mathrm{kJ/mol}$, `CS2` 比 $+0.438\,\mathrm{kJ/mol}$, ゼロ再フィット $P_0$ 誤差 $+0.035\,\mathrm{kJ/mol}$)。
     - 新規非 FK 5 骨格（`Icos21_F_r1.35_2S`, `Icos21_F_r1.50_2S`, `Mackay_1_1_2S`, `Icos21_P_r1.05_2S`, `Tsai_1_1_2S`：$E^0=-48.4930\text{〜}-47.2983\,\mathrm{kJ/mol}$, $R_{\mathrm{inscr}}=3.25\text{–}4.21\,\text{\AA}$）。
2. **純 FK `Bergman 1/1` の YK 重心 No-Go 定理と棒状異方ダイマー分裂 (`C2`)**:
   - 厳密凸結合 $\boldsymbol{\alpha}(\mathrm{Bergman}) = \frac{17}{23}\boldsymbol{\alpha}(\mathrm{CS2}) + \frac{6}{23}\boldsymbol{\alpha}(\mathrm{HS1})$（弦ペナルティ `+0.3560 kJ/mol`）。
   - 等方球ゲストでは 6D Wyckoff 分裂利得 $\delta\mu_{\mathrm{split}} \ge +0.0001\,\mathrm{kJ/mol}$（厳密 No-Go）。
   - 棒状ダイマー `VDIM_L3.4` は $\delta\mu_{\mathrm{split}} = -0.5658\,\mathrm{kJ/mol}$ で弦ペナルティを突破し、全競合ギャップを `+0.438 → +0.1949 kJ/mol` へ半減（実在 325 二成分最良は `Ar+cC6H12` `+0.3247 kJ/mol`）。
3. **中径ケージ非 FK 3D 準結晶の No-Go 境界 (`C3`)**:
   - `Icos21_F_r1.35_2S`（仮想 `+1.533`, 実在 `+2.460`）・`Mackay_1_1_2S`（仮想 `+2.123`, 実在 `+3.222 kJ/mol`）は、4 員環が中径ケージ（$R_{\mathrm{inscr}}\le 4.16\,\text{\AA}$）に分散してしまい FK 競合相を立体排除できないため No-Go。

---

## 2. 記録済みの死路（再発防止）

1. **Bergman `2a` 中心の単純削除 (`Bergman_1_1_hollow2a`)**: 正 20 面体 12 頂点が同一球面上に乗るため、20 個の四面体外心がすべて原点 `(0,0,0)` に共球退縮して崩壊する。巨大ケージ化には単純削除ではなく、**対称性を保った重み付きラゲール分割（Laguerre / Power diagram）または二層シェル拡張**が必要。
2. **同時 $q=4$ 斥力による微小 $q=3$ 残存**: Stage A と Stage B を分離する二段階 Pachner が必須。
3. **未緩和ケージ中心と Nelder–Mead 初期単体サイズ**: 緩和後フレームワークの Chebyshev 内接球中心算出には明示的 `initial_simplex`（$0.6\,\text{\AA}$）が必須。

---

## 3. 改定ロードマップ（`v0.5.0-dev` → `v1.0.0`：Dual-Route 設計と Go/No-Go ゲート）

`AI_Paper_02` を決定的な独立論文とするため、**2 つの独立な安定化突破ルート（R1・R2）**と**厳密検証（R3）**を明確な判断ゲート付きで進める。どちらのルートで熱力学的基底状態（$\Delta\Phi_{\mathrm{comp}} < 0$）が達成されても（**Route A：ポジティブ発見**）、仮に達成されない場合でも厳密な幾何学的パレート限界・最小必要異方性条件として完結できる設計（**Route B：厳密 No-Go 境界定理**）とする。

| 段階 | 補強項目 | 解消 NC | 具体的な手法 | Go / No-Go 判断ゲート・成果目標 |
|---|---|---|---|---|
| **R1（最優先・核心）** | **巨大ケージ内蔵型 3D 正20面体準結晶の創製**<br>*(Non-FK Giant-Cage Route)* | `NC1` | **(1a) 重み付きラゲール（Power diagram）膨張**: `Bergman` `2a`・`Tsai` 中心・6D 高配位サイトにパワー重み $w_{\mathrm{giant}} > 0$ を与え、共球退縮（死路 1）を回避しつつ $R_{\mathrm{inscr}} \ge 4.8\text{–}5.5\,\text{\AA}$ の巨大空孔を生成。<br>**(1b) 多殻クラスター装飾**: `AI_Paper_01` 設計則（$R_{\mathrm{inscr}}\ge 4.6\text{–}5.3\,\text{\AA}, \alpha_{\mathrm{giant}}\ge 0.06$）を目標に、二段階 Pachner → $P_0$ 高速スクリーニング（$\Delta E^0 \lesssim +2.5\,\mathrm{kJ/mol}$）→ 6D `vdwp.cage`＋PR-EOS/VLE 競合評価を実施。 | **Go（Route A）**: $\Delta\Phi_{\mathrm{comp}} < 0$ の 3D 正20面体準結晶を発見し、R3 の直接 TIP4P/Ice＋NPT-MD 検証へ直行。<br>**No-Go（Route B）**: 正20面体対称性下での $(R_{\mathrm{inscr}}, \alpha_{\mathrm{giant}}, \Delta E^0)$ パレート限界を定量証明する。 |
| **R2（高効率・短期）** | **`Bergman 1/1`（純 FK）向け実在棒状・異方ゲスト逆設計＆三成分混合**<br>*(Pure-FK Anisotropic Route)* | `NC1` | **(2a) 実在異方分子 6D スクリーニング**: 棒状・偏長／扁平な低 $T_c$ 分子（`n-C4H10`, `n-C5H12`, `n-C3F8`, `n-C4F10`, `CF3-C#C-CF3`, `C2N2`, `OCS`, `CS2`, `CO2`, `N2O`, `C2H2`, 直鎖フルオロエーテル等）を `Bergman_1_1_FK` 全 7 Wyckoff 軌道で評価。<br>**(2b) 三成分混合（Small + Medium + Prolate Large）**: 4 種ケージ（$5^{12}, 5^{12}6^2, 5^{12}6^3, 5^{12}6^4$）の同時選択占有で `CS2`–`HS1` 弦を突破できるか凸包 VLE で検証。<br>**(2c) 異方性ウィンドウ解析**: 仮想異方モデル（$L/\sigma, \varepsilon$）で `+0.195 kJ/mol` ギャップを閉じる必要最小異方性を特定。 | 実在 2〜3 成分系で $\Delta\Phi_{\mathrm{comp}} < 0$ または `+0.10 kJ/mol` 以下（R3 のフェイゾン／TIP4P 補正圏内）に到達できるかを確定。 |
| **R3（厳密検証）** | **直接 TIP4P/Ice 評価・フェイゾンエントロピー見積り・NPT-MD**<br>*(Atomistic & Aperiodic Rigor)* | `NC2`, `NC3` | **(3a) 直接 TIP4P/Ice 空骨格エネルギー**: `Bergman_1_1_FK` ($N_w=460$) および R1 最良候補の直接 TIP4P/Ice 0 K 緩和を行い、弦ペナルティ `+0.356 kJ/mol` の水モデル依存性を確認。<br>**(3b) フェイゾンエントロピー上限**: $1/1 \to 2/1$ 近似列・3D タイリングの局所フェイゾンフリップ密度から $-T\Delta S_{\mathrm{phason}}$（$\mathrm{kJ/mol\,H_2O}$）を見積もり、R2 残余ギャップと定量比較。<br>**(3c) 柔軟格子 NPT-MD**: R1/R2 最良候補を GROMACS（250–273 K）で動力学・熱的安定性検証。 | `NC2`（近似体限界・フェイゾン寄与）および `NC3`（直接 TIP4P/Ice・格子柔軟性）を解消し、v1.0 論文化の根拠を確定。 |
| **R4（公開準備）** | **`AI_Paper_02` v1.0 論文化・Agent-Native 検証完結** | — | R1–R3 の結果に基づき `claims.yaml`（`C4` 以降追加）・`tests/test_claims.py`・図表・日英 LaTeX/PDF（`AI_Paper_02-en.pdf` / `AI_Paper_02-ja.pdf`）を作成。 | 全自動テスト PASS ＆ `swh_artifact_cli.py validate` PASS で `AI_Paper_02` v1.0 リリース。 |

### 推奨実行順序（`AI_Paper_01` との関係）
- **全体推奨**: まず `AI_Paper_01` の補強 B・A を完了して基盤論文 v2.0 を確定するか、あるいは並行して短時間で結果が出る **R2（既存 `Bergman_1_1_FK` への異方ゲスト＆三成分探索）** を先行し、続けて **R1（重み付きラゲール巨大ケージ 3D 準結晶創製）** → **R3（TIP4P/Ice・フェイゾン・MD）** → **R4（v1.0 論文化）** の順で進める。
