# AI_Papers

AI駆動研究（Agent-Native Research Artifact ワークフロー）による理論化学・計算化学研究プロジェクトの集積リポジトリ。

## 収録プロジェクト

*(Open Peer Review [Issue #1](https://github.com/shunsei-M/AI_Papers/issues/1) の構成見直し提案に基づき、2026-12-25 に 2 報体制へ整理しました。)*

| ID | フォルダ | タイトル | ステータス | 主要成果物 |
|---|---|---|---|---|
| **01** | [`AI_Paper_01/`](AI_Paper_01/) | Frank–Kasper 単体を超えた包接水和物の半経験的骨格歪みスクリーニング・直接 TIP4P/Ice 検証およびヘルパー不要 `SGT`・液体安定化 `HS3` 水和物の逆設計<br>*Escaping the Frank–Kasper Simplex in Clathrate Hydrates: Semi-Empirical Framework Strain Screening, Direct TIP4P/Ice Validation, and Inverse Design of Helper-Free `SGT` and Liquid-Stabilized `HS3` Hydrates* | **v2.0.1（Issue #1 補強 A・B 全完了 ＋ Issue #2 表現穏健化反映・自動検証 6/6 PASS）** | [EN PDF](AI_Paper_01/paper/AI_Paper_01-en.pdf) / [JA PDF](AI_Paper_01/paper/AI_Paper_01-ja.pdf) / [`claims.yaml`](AI_Paper_01/claims.yaml) / [`tests/test_claims.py`](AI_Paper_01/tests/test_claims.py) |
| **02** | [`AI_Paper_02/`](AI_Paper_02/) | 3次元正20面体準結晶クラスレートハイドレート：二段階 Pachner 双対創製・YK 重心 No-Go 境界および巨大ケージ安定化経路<br>*Three-Dimensional Icosahedral Quasicrystal Clathrate Hydrates: Two-Stage Pachner Dual Generation, YK Barycentric No-Go Bounds, and Giant-Cage Stabilization Pathways* | **v0.5.0-dev（ベースライン `C1`–`C3` 分離・自動検証 4/4 PASS；Sub-Issue [#3](https://github.com/shunsei-M/AI_Papers/issues/3)＋Dual-Route R0–R4 へ進行予定）** | [`AGENTS.md`](AI_Paper_02/AGENTS.md) / [`claims.yaml`](AI_Paper_02/claims.yaml) / [`EXPLORATION.md`](AI_Paper_02/EXPLORATION.md) / [`tests/test_claims.py`](AI_Paper_02/tests/test_claims.py) |

---

### 進捗および今後の補強ロードマップ

- **`AI_Paper_01`（v2.0.0 完了 — Issue #1 の 2 大補強を完遂）**:
  - ✅ **補強 A（`NC3` 解消）**: GROMACS 2025.3 直接 TIP4P/Ice 空骨格エネルギー（`CS2, CS1, HS3, NON, SGT`；4 員環軟化 `-0.786` / `-0.504 kJ/mol` 発見）、`NON` 2 極二重計上（$8\to 4$ ケージ/uc）の検出・修正、および異方性 NPT-MD によるヘルパー不要 `SGT + 36×2233TMP` 結晶保持・膨潤（`+4.22%`）＆ `NON + 16×22DMB` 速度論的保持を実証。
  - ✅ **補強 B（`NC2` 解消）**: 22 種の 273 K 完全液体超大型ゲストを 3 ラウンド検証し、`SGT` 真球形状選択則（$R_{\mathrm{shell}}/R_{\mathrm{inscr}}=1.018$）、`SGT` 完全液体安定化（`PF223TMB` `-0.252 kJ/mol` @ 250 K、`2233TMP` `+0.048` @ 273 K / `-0.307` @ 250 K）、および `HS3` 液体新記録（`Ar+2244TMP` `-0.590 kJ/mol` @ 273 K）を確立。
- **`AI_Paper_02`（v0.5.0-dev → v1.0.0：Sub-Issue [#3](https://github.com/shunsei-M/AI_Papers/issues/3)＋Dual-Route 補強ロードマップ）**:
  - **R0（着手時最優先 / Sub-Issue #3）**: `Bergman_1_1_FK` の **T 相（Bergman 1/1; $D8_e$, `cI162`, $Im\bar{3}$）** 命名統一、`M2026F` 純トポロジカル転傾線理論 $S_{\mathrm{bih}}$（Major Skeleton, $10^3 S_{\mathrm{bih}}(\infty)=7.94$）の直接接続、および `M2026F` 既存 T 相直接 TIP4P/Ice 値（`-67.3623 kJ/mol`・弦 `+0.3702 kJ/mol`）の取り込み（`R3` の重複作業回避）。
  - **R1（最優先・Non-FK Giant-Cage Route / `NC1`）**: 重み付きラゲール膨張・多殻クラスター装飾＋二段階 Pachner で `AI_Paper_01` 経験的設計指針（$R_{\mathrm{inscr}}\ge 4.7\,\text{\AA}, \alpha_{\mathrm{giant}}\ge 0.06$）を満たす 3D 正20面体準結晶を創製（$\Delta\Phi_{\mathrm{comp}} < 0$ 突破、または正20面体幾何パレート限界の定量証明）。
  - **R2（短期・Pure-FK Anisotropic Route / `NC1`）**: T 相（`Bergman 1/1`）全 7 Wyckoff 軌道での実在棒状・異方ゲスト逆設計＋三成分混合最適化、および `+0.195 kJ/mol` ギャップ突破の最小異方性ウィンドウ確定。
  - **R3（厳密検証 / `NC2`・`NC3`）**: 新規 R1 巨大ケージ 3D QC の直接 TIP4P/Ice 空骨格エネルギー評価（T 相は R0 の `M2026F` 既存値を活用）、$1/1 \to 2/1$ フェイゾンエントロピー上限見積り、および有望候補の GROMACS 250–273 K 柔軟格子 NPT-MD。
  - **R4（v1.0 論文化）**: `claims.yaml`・`tests/test_claims.py` 拡張および日英 PDF 作成。

---

## クイック検証

```bash
python3 -m unittest discover -s AI_Paper_01/tests -v
python3 -m unittest discover -s AI_Paper_02/tests -v
```

## 設計方針
- 松本正和准教授の [`vitroid/agent-native-paper`](https://github.com/vitroid/agent-native-paper) における **Native-First Mode（Phase 2A → 2B → 2C）** に準拠。
- 各論文フォルダは `AGENTS.md`・`claims.yaml`・`EXPLORATION.md`・`tests/test_claims.py`・`CITATION.cff`・`codemeta.json`・デュアル `LICENSE`（MIT / CC-BY-4.0）を備えた独立した Agent-Native Research Artifact として管理する。
