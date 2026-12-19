# EXPLORATION.md — 探索ログ・仮説・死路・検証ロードマップ

本ファイルは [`vitroid/agent-native-paper`](https://github.com/vitroid/agent-native-paper) の **Native-First Mode (Phase 2A)** に従い、研究開始時から仮説・試行錯誤・死路（dead ends）・数値的落とし穴・パラメータ閾値を逐次記録する一次ログである。

> **Native-First 運用ルール**: 探索初期（Phase 2A）では `claims.yaml` や `CITATION.cff` を早まって固定しない。主要な定量的発見が2〜5件結晶化した段階（Phase 2B）で `claims.yaml` と `tests/test_claims.py` へ昇格させ、敵対的AI査読を通したうえで論文執筆（Phase 2C）へ進む。

---

## 1. 初期仮説（Phase 0 時点）

- **H1（非FK歪み理論）**: `M2026F` の双調和グラフ弾性 $S_{\mathrm{bih}}(\infty)$ が非FK骨格で破綻する2要因——①頂点内4/6員環の符号相殺（`SOD` 型過小評価）と②6/7員環の3次元パッカリング（`Ih`/WWW欠陥型過大評価）——を、角度平均局所分散 $\langle \mathrm{Var}_{\mathrm{intra}} \rangle$ とパッカリング緩和項（またはトポロジカル非平面性指標）で補正すれば、FK 75構造の精度を保ちつつ非FK・4/7員環・3D準結晶近似まで統一予測できる。
- **H2（3D正20面体準結晶近似の低歪み領域）**: 6次元超立方格子 $\mathbb{Z}^6 \to \mathbb{R}^3$ カット＆射影や Bergman/Mackay クラスター充填の双対から生成される 3D 準結晶クラスレート近似骨格の中に、FK 近似（2D Stampfli/Cockayne）と同等あるいは競合しうる低歪み骨格が存在する（あるいは存在する下界を定量化できる）。
- **H3（多成分ゲスト逆設計による安定化ウィンドウ）**: 複数サイズの非等価ケージを持つ3D準結晶近似または非FK骨格に対し、大ポテンシャル $\Phi^\alpha$ を最小化する多成分ゲスト組（例：大型主ゲスト＋中/小ケージ選択的ヘルパーガス）を `vdwp.cage` で逆設計することで、sI/sII/sH/TS-I すべてに競合する安定（または到達可能な準安定）相ウィンドウを同定できる。

---

## 2. 先行研究（`M2026F` / `M2026` / `M2026C` / `M2026D`）から引き継いだ既知の死路・落とし穴

*(同じ轍を踏まないため、Phase 0 時点で先行リポジトリの `EXPLORATION.md` から引き継ぐ重要事項)*

1. **大域的 5/6 員環比や 30-VOP 回帰の採用は NG (`M2026F`)**: 30-VOP は YK 制約による 8–9 本の厳密線形従属を含み、Group LOGO-CV で $349\text{–}402\,\mathrm{J\,mol^{-1}}$ へ崩壊する。多変量ブラックボックス回帰ではなく低パラメータ物理記述子＋Group LOGO-CV を必須とする。
2. **多パラメータ FK フィットモデルをパッカリング領域へ外挿しない (`M2026F`)**: `M7_ReggeGreen_5p` は $q_{\mathrm{diff}}$ と $S_{\mathrm{glob}}$ の逆符号大係数が氷 Ih で発散する。非FK・パッカリング領域の評価は必ず外挿安定な物理項で行う。
3. **角度平均 vs 環平均の混同に注意 (`M2026F`)**: 局所角欠損の2次モーメントは必ず各頂点の 6 つの $\mathrm{O\text{--}O\text{--}O}$ 結合角に基づく角度平均 $\langle \delta_q^2 \rangle_{\mathrm{ang}}$ で定義する。
4. **重複構造・崩壊構造の事前除外 (`M2026F`)**: `GenIce3` の `HS2` は `C14` とトポロジカル同一。`Struct52`, `ice16`, `MEP` は mW で4配位崩壊する（`ok_4coord` 検証を必須化）。
5. **大単位胞での密行列固有値分解を避ける (`M2026F`)**: $N_w \sim 10^3\text{–}10^4$ の準結晶近似では `scipy.sparse.linalg.spsolve` によるピン止め疎解法 $(L+\mathbf{e}_1\mathbf{e}_1^\top)\mathbf{u}=\boldsymbol{\kappa}_c$ を使用する。
6. **球対称 LJD のみで非等価・異方ケージを判定しない (`M2026D`)**: Wyckoff 分裂（TS-I の `8i`/`8j` 等）や非球対称ケージは `vdwp.cage` の全原子 6D Sobol QMC＋3D Ewald＋プロトン無秩序アンサンブルで必ず確認する。
7. **macOS/Linux のロケール依存 (`agent-native-paper`)**: YAML/JSON/TeX の読み書きには常に `encoding="utf-8"` を明示する。

---

## 3. フェーズ別マイルストーンと検証ゲート

| Phase | 目標 | 完了・移行ゲート |
|---|---|---|
| **Phase 0（現在）** | `AI_Paper_01` 立ち上げ、核数式・引用リンク集約、先行リポジトリ（`M2026F`, `vdwp`, `M2026C/D`）の手元再現 | `M2026F` & `M2026C` の `unittest` 全パス、2D準結晶生成コード＆Drive文献の確認完了 |
| **Phase 1** | 非FK・4/7員環・パッカリングを含む拡張空骨格ベンチマーク構築と一般化グラフ弾性モデル確立 | FK 75種の精度維持＋未学習非FK・WWW欠陥・準結晶近似での Group LOGO-CV 優位性確認 |
| **Phase 2** | 3D正20面体準結晶近似骨格（6Dカット＆射影 / クラスター双対）＆新規非FK骨格の自動生成・選抜 | 4配位完全・`GenIce3` 無分極化・`MYT2026` 均質性通過・非等価ケージ分類済み候補カタログ完成 |
| **Phase 3** | `vdwp.cage` による6Dケージ自由エネルギー計算・仮想＆実在ゲスト逆設計・全競合相との大ポテンシャル比較 | PR-EOS VLE 込みで安定ウィンドウ候補（または厳密な No-Go 境界）を定量確定 |
| **Phase 4** | 最有望候補の NPT-MD 安定性検証 → `claims.yaml`＋`tests/test_claims.py` 固定 → 敵対的AI査読 → 論文レンダリング＆SWHIDアーカイブ | 全自動テスト通過・日英TeX同期・異種AI査読指摘全件解決 |

---

## 4. 実験・検討ログ（時系列）

- **2026-12-19 (Phase 0 初期化)**:
  - `shunsei-M/AI_Papers` 配下に `AI_Paper_01/` を作成。
  - `Main/THEORY_CORE.md` に `M2026F`・`M2026`・`M2026C`・`M2026D` の核数式と本研究の拡張方針を整理。
  - `references/` に全引用リンク集（`LINKS.md`）、BibTeX（`references.bib`）、リポジトリ固定マニフェスト（`REPOS_MANIFEST.yaml`）、一括取得スクリプト（`fetch_refs.sh`）を整備。
  - *Next action*: `fetch_refs.sh` 実行後、`M2026F` の `data/nonyk_puckering_defects_full.json` を精査し、Phase 1 の非FK誤差分解スクリプトをプロトタイプする。
