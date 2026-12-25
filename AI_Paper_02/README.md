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

## 今後の補強ロードマップ（v1.0 論文執筆前の必須・重点項目）

1. **補強 1（核心）— 巨大ケージ内蔵型 3D 正20面体準結晶の創製**: `AI_Paper_01` の巨大ケージ密度設計則（$R_{\mathrm{inscr}}\ge 4.6\text{–}5.3\,\text{\AA}, \alpha_{\mathrm{giant}}\ge 0.06$）を重み付きラゲール双対・クラスター空孔装飾へ直接適用し、$\Delta\Phi_{\mathrm{comp}} < 0$ を達成する 3D 正20面体準結晶骨格を設計。
2. **補強 2 — `Bergman 1/1` 向け実在棒状・異方ゲスト逆設計**: 直鎖／棒状低 $T_c$ 分子（`n-C4H10`, `n-C3F8`, `CF3-C#C-CF3`, `OCS`, `CS2` 等）および三成分混合で `+0.195 kJ/mol` ギャップの突破可否を検証。
3. **補強 3 — 直接 TIP4P/Ice 評価およびフェイゾンエントロピー見積り**: `Bergman_1_1_FK` と新規巨大ケージ 3D 準結晶の直接 TIP4P/Ice 評価・$1/1 \to 2/1 \to 3/2$ 近似列でのエントロピー評価。

---

## クイック検証

```bash
python3 -m unittest discover -s AI_Paper_02/tests -v
```
