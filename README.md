# AI_Papers

AI駆動研究（Agent-Native Research Artifact ワークフロー）による理論化学・計算化学研究プロジェクトの集積リポジトリ。

## 収録プロジェクト

| ID | フォルダ | タイトル | ステータス | 主要成果物 |
|---|---|---|---|---|
| **01** | [`AI_Paper_01/`](AI_Paper_01/) | 包接水和物における非 Frank–Kasper 骨格歪み理論・3次元正20面体準結晶近似の創製およびゲスト逆設計<br>*Framework Strain, Icosahedral Quasicrystal Approximants, and Guest Inverse Design Beyond the Frank–Kasper Simplex in Clathrate Hydrates* | **Phase 4 完了（v1.0 内部版 PDF 完成・自動検証 7/7 PASS）** | [EN PDF](AI_Paper_01/paper/AI_Paper_01-en.pdf) / [JA PDF](AI_Paper_01/paper/AI_Paper_01-ja.pdf) / [`claims.yaml`](AI_Paper_01/claims.yaml) / [`tests/test_claims.py`](AI_Paper_01/tests/test_claims.py) |

### AI_Paper_01 進捗サマリ（Phase 0 → Phase 4 完遂）
- **Phase 0**: 研究基盤・核数式（[`Main/THEORY_CORE.md`](AI_Paper_01/Main/THEORY_CORE.md)）・参照リポジトリ取得（[`references/fetch_refs.sh`](AI_Paper_01/references/fetch_refs.sh)）整備。
- **Phase 1（1A＋1B）**: 零ハイパーパラメータ・1係数統一空骨格歪み理論（$P_0/P_{0\mathrm{b}}$：20群 LOGO-CV RMSE `0.190–0.205 kJ/mol`）の確立、純Python mW 0 K 緩和器（`mw_relax.py`：LAMMPS と `0.0000 kJ/mol` 一致）、未学習 `GenIce3` 非FK 21 構造ゼロ再フィット検証、WWW 4/7 員環欠陥での `PerRing` 反証。
- **Phase 2**: 二段階ビステラー Pachner アニーリング＋調和双対プリインフレーションによる完全4配位・厳密無分極（`Dip/N < 1e-4`）3D 正20面体準結晶クラスレート 6 骨格（純FK `Bergman_1_1_FK`＋非FK 6D 2/1 / Mackay / Tsai 5 骨格）の創製とカタログ化。
- **Phase 3**: 全原子 6D `vdwp.cage`（12 骨格×42 対称軌道×50 ゲスト×4 温度）＋PR-EOS・厳密下凸包 VLE 逆設計により、純FK `Bergman 1/1` の **YK 重心 No-Go 定理と棒状異方ダイマー分裂**、純液体 `22DMB` による非FK **`NON` のヘルパー不要安定化**、および FK 単体脱出のための **巨大ケージ密度設計則**（$R_{\mathrm{inscr}} \ge 4.6\text{–}5.3\,\text{\AA}, \alpha_{\mathrm{giant}} \ge 0.06$）を定量確定。
- **Phase 4（v1.0 内部向け版）**: `claims.yaml`・`CITATION.cff`・`codemeta.json`・デュアル `LICENSE`（MIT / CC-BY-4.0）・`tests/test_claims.py`（**7/7 PASS**）・公式 `agent-native-paper` バリデーション通過、および日英同期 PDF（[EN 11頁](AI_Paper_01/paper/AI_Paper_01-en.pdf) / [JA 10頁](AI_Paper_01/paper/AI_Paper_01-ja.pdf)）のビルド・目視検証を完了。

## クイック検証

```bash
python3 -m unittest discover -s AI_Paper_01/tests -v
```

## 設計方針
- 松本正和准教授の [`vitroid/agent-native-paper`](https://github.com/vitroid/agent-native-paper) における **Native-First Mode（Phase 2A → 2B → 2C）** に準拠。
- 各論文フォルダでは、研究の核となる数式・探索ログを `Main/` に、引用文献・参照リポジトリ・再現取得スクリプトを `references/` に整理し、主要発見が結晶化した段階で `claims.yaml`・`tests/test_claims.py`・日英同期 LaTeX/PDF へ固定化する。
