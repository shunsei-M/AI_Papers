# AI_Papers

AI駆動研究（Agent-Native Research Artifact ワークフロー）による理論化学・計算化学研究プロジェクトの集積リポジトリ。

## 収録プロジェクト

*(Open Peer Review [Issue #1](https://github.com/shunsei-M/AI_Papers/issues/1) の構成見直し提案に基づき、2026-12-25 に 2 報体制へ整理しました。)*

| ID | フォルダ | タイトル | ステータス | 主要成果物 |
|---|---|---|---|---|
| **01** | [`AI_Paper_01/`](AI_Paper_01/) | Frank–Kasper 単体を超えた包接水和物の統一骨格歪み理論とゲスト逆設計：ヘルパー不要 `NON` および超大型ケージ `SGT` 水和物の発見<br>*Escaping the Frank–Kasper Simplex in Clathrate Hydrates: Unified Framework Strain Theory and Inverse Design of Helper-Free `NON` and Ultra-Large-Cage `SGT` Hydrates* | **v1.1.0-dev（構成改訂・自動検証 5/5 PASS；補強 A・B 後に v2.0 確定予定）** | [EN PDF](AI_Paper_01/paper/AI_Paper_01-en.pdf) / [JA PDF](AI_Paper_01/paper/AI_Paper_01-ja.pdf) / [`claims.yaml`](AI_Paper_01/claims.yaml) / [`tests/test_claims.py`](AI_Paper_01/tests/test_claims.py) |
| **02** | [`AI_Paper_02/`](AI_Paper_02/) | 3次元正20面体準結晶クラスレートハイドレート：二段階 Pachner 双対創製・YK 重心 No-Go 境界および巨大ケージ安定化経路<br>*Three-Dimensional Icosahedral Quasicrystal Clathrate Hydrates: Two-Stage Pachner Dual Generation, YK Barycentric No-Go Bounds, and Giant-Cage Stabilization Pathways* | **v0.5.0-dev（ベースライン `C1`–`C3` 分離・自動検証 4/4 PASS；巨大ケージ 3D 準結晶設計へ進行中）** | [`AGENTS.md`](AI_Paper_02/AGENTS.md) / [`claims.yaml`](AI_Paper_02/claims.yaml) / [`EXPLORATION.md`](AI_Paper_02/EXPLORATION.md) / [`tests/test_claims.py`](AI_Paper_02/tests/test_claims.py) |

---

### 今後の補強ロードマップ

- **`AI_Paper_01`（v2.0 確定に向けた 2 大補強）**:
  - **補強 A（`NC3` 解消）**: `NON` ($N_w=88$) の直接 TIP4P/Ice 空骨格エネルギー評価および GROMACS による `NON + 純液体 22DMB` 柔軟格子 NPT-MD 安定性検証。
  - **補強 B（`NC2` 解消）**: `SGT` 向けに 273 K で完全な液体となる超大型ゲスト（`1,3-dimethyladamantane`, `1-ethyladamantane`, `perfluoromethylcyclohexane`, `tert-butylcyclohexane`, `cis-decalin` 等）の 6D `vdwp.cage`＋PR-EOS/VLE 追加スクリーニング。
- **`AI_Paper_02`（v0.5.0-dev → v1.0.0：Dual-Route 補強ロードマップ）**:
  - **R1（最優先・Non-FK Giant-Cage Route / `NC1`）**: 重み付きラゲール膨張・多殻クラスター装飾＋二段階 Pachner で `AI_Paper_01` 設計則（$R_{\mathrm{inscr}}\ge 4.6\text{–}5.3\,\text{\AA}, \alpha_{\mathrm{giant}}\ge 0.06$）を満たす 3D 正20面体準結晶を創製（$\Delta\Phi_{\mathrm{comp}} < 0$ 突破、または正20面体幾何パレート限界の定量証明）。
  - **R2（短期・Pure-FK Anisotropic Route / `NC1`）**: `Bergman_1_1_FK` 全 7 Wyckoff 軌道での実在棒状・異方ゲスト逆設計＋三成分混合最適化、および `+0.195 kJ/mol` ギャップ突破の最小異方性ウィンドウ確定。
  - **R3（厳密検証 / `NC2`・`NC3`）**: 直接 TIP4P/Ice 空骨格エネルギー評価（弦ペナルティの水モデル依存性確認）、$1/1 \to 2/1$ フェイゾンエントロピー上限見積り、および有望候補の GROMACS 250–273 K 柔軟格子 NPT-MD。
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
