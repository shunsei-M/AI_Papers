# 引用・参考成果物リンク集（AI_Paper_01）

**テーマ**: 3次元準結晶ハイドレート・非 Frank–Kasper 骨格の安定性予測とゲスト逆設計  
本ファイルは、研究の直接的基盤となる公開リポジトリ・プレプリント・ソフトウェア・古典文献・研究室内資料へワンクリックでアクセスできるよう集約したリファレンスハブである。

---

## 1. 最重要基盤：松本研 2026年公開 Agent-Native 論文リポジトリ群（`@vitroid`）

| ID | 論文タイトル | GitHub / プレプリント (DOI) | 永続アーカイブ (SWHID) | 本研究（AI_Paper_01）での役割 |
|---|---|---|---|---|
| **`M2026F`** | *Topological Origin of Framework Strain in Empty Clathrate Hydrates: Biharmonic Graph Elasticity of Six-Ring Disclinations* | [GitHub](https://github.com/vitroid/M2026F) | [`swh:1:rel:2159c4f4...`](https://archive.softwareheritage.org/swh:1:rel:2159c4f4ad8c895d075e160499e010546800db25/) | **Phase 1 の直接出発点**。75 FK＋7準結晶近似カタログ、重調和弾性 $S_{\mathrm{bih}}$、および非FK 12構造・WWW 16欠陥の診断データ (`nonyk_puckering_defects_full.json`) を提供 |
| **`M2026C`** | *Fast and Accurate Atomistic Cage Free-Energy Integration for van der Waals–Platteeuw Theory* | [GitHub](https://github.com/vitroid/M2026C) / [ChemRxiv v2](https://chemrxiv.org/doi/full/10.26434/chemrxiv.15013782/v2) | [`swh:1:rel:fc2d0ce9...`](https://archive.softwareheritage.org/swh:1:rel:fc2d0ce927dea5610b9c4bccc38ad083e002f915/) | **Phase 3 の計算エンジン解説**。`vdwp.cage` の3D B-スプライン場、6D Sobol QMC、3D Ewald、プロトン無秩序アンサンブル、多重占有（3D FFT / SIS） |
| **`M2026D`** | *Design Rules for Real Low-Reactivity Guest Molecules Forming Tetragonal Structure I (TS-I) Clathrate Hydrates* | [GitHub](https://github.com/vitroid/M2026D) / [ChemRxiv](https://chemrxiv.org/doi/full/10.26434/chemrxiv.15013871) | [`swh:1:rel:0eb2b96d...`](https://archive.softwareheritage.org/swh:1:rel:0eb2b96d641238bc0f205ffdf8aab5956cc0750f/) | **Phase 3 ゲスト逆設計の直接お手本**。46種実在低反応性分子ライブラリ、Wyckoff 非等価ケージ分解、PR-EOS VLE 包、設計則抽出手法 |
| **`M2026`** | *Grand-Potential Formulation of Phase Diagrams and sI/sII Coexistence in Mixed-Gas Clathrate Hydrates* | [GitHub](https://github.com/vitroid/M2026) / [ChemRxiv v2](https://doi.org/10.26434/chemrxiv.15013513/v2) | [`swh:1:rel:6eb5f45a...`](https://archive.softwareheritage.org/swh:1:rel:6eb5f45a55b3f566c2617568c5ba24257053b047/) | 多成分大ポテンシャル定式化、PR-EOS VLE 下凸包、敵対的AI査読（Claude 5.5）と `claims.yaml` 設計の規範 |
| **`M2026B`** | *Complete Topological Classification of Structural Transitions in Binary Clathrate Hydrate Phase Diagrams* | [GitHub](https://github.com/vitroid/M2026B) / [ChemRxiv](https://chemrxiv.org/doi/full/10.26434/chemrxiv.15013681) | [`swh:1:rel:98c9f8af...`](https://archive.softwareheritage.org/swh:1:rel:98c9f8afaac38c10a6c44356ce72e23a47b7c055/) | 二成分相図トポロジー分類（6族10亜型）および大ポテンシャル凸性定理の参照 |
| **`MYT2026B`** | *GenIce3: Redesigned generator for hydrogen-disordered ices and clathrate hydrates* | [GitHub](https://github.com/vitroid/MYT2026B) / [ChemRxiv v2](https://doi.org/10.26434/chemrxiv.15013523/v2) | [`swh:1:rel:25ec3744...`](https://archive.softwareheritage.org/swh:1:rel:25ec374422b923c18849c7bf2e810cf5a04c7a28/) | **Phase 1–2 の構造生成基盤**（`genice-dev/GenIce3` tag `3.1.3`）。非FK骨格・準結晶近似への無分極プロトン配置 |
| **`MYT2026`** | *Homogeneity Tests for Hydrogen-Disordered Ice* | [GitHub](https://github.com/vitroid/MYT2026) | [`swh:1:rel:cbea3487...`](https://archive.softwareheritage.org/swh:1:rel:cbea3487162c42d44e53171c11922039b9bf20c7/) | 生成した大単位胞準結晶近似の水素無秩序均質性検証（`bernalstat`, `multipole`, `dipole_Sq`） |
| **`M2026G`** | *Evidence for Strictly Higher Residual Entropy in Hexagonal than Cubic Ice and Certified Deterministic Bounds* | [GitHub](https://github.com/vitroid/M2026G) / [ChemRxiv v1](https://chemrxiv.org/doi/full/10.26434/chemrxiv.15013629/v1) | [`swh:1:rel:7ab4badd...`](https://archive.softwareheritage.org/swh:1:rel:7ab4badd3100fe4499404db8f1192c53b56f0718/) | 残余エントロピー差 $\Delta s^0$ の厳密評価・形式検証（Lean 4 / 100bit整数区間演算）の参照 |

---

## 2. 依存・関連ソフトウェア＆AI研究ワークフロー

| ツール | リンク | 用途 |
|---|---|---|
| **`agent-native-paper`** | https://github.com/vitroid/agent-native-paper | 本研究の進行規約（Native-First Mode 2A→2B→2C）、`swh_artifact_cli.py`、テンプレート群 |
| **`vdwp`** | https://github.com/vitroid/vdwp | `vdwp.cage`, `vdwp.eos`, `vdwp.equilibrium`, `vdwp.ljd`, `vdwp.reference`（推奨固定タグ: `M2026C-v3` / `v0.3.1`） |
| **`GenIce3`** | https://github.com/genice-dev/GenIce3 | 氷・クラスレート・非FK骨格生成（固定タグ `3.1.3`） |
| **`cycless`** | https://github.com/vitroid/cycless | 水素結合グラフからの最短経路環（King環）・中空多面体（ケージ）自動抽出 |
| **`iceorbit`** | https://github.com/vitroid/iceorbit | 対称群を考慮したケージ・ネットワークの水素結合配向網羅探索 |
| **`BernalAtlas`** | https://github.com/vitroid/BernalAtlas | 局所水素結合断片の理想配向分布基準 |
| **`easy-voro` / `pyvoro`** | https://github.com/vitroid/easy-voro / https://github.com/vitroid/pyvoro | 3次元点配置からの周期ボロノイ分割・双対4配位ネットワーク構築（Phase 2 で重要） |
| **`Yaplot`** | https://github.com/vitroid/Yaplot | 3次元クラスレート骨格・転傾線・ケージの軽量可視化 |

---

## 3. 関連論文・古典文献（準結晶・構造選択則・骨格安定性・vdWP）

| 文献 | 出典・アクセス先 | 関連ポイント |
|---|---|---|
| **Kawahara, Matsumoto & Tanaka (2026)** [`KMT2026`] | *低温科学 (Low Temperature Science)* **84**, 155–164 (2026) | 混合ガスハイドレートの構造選択則、MT/YK則、VOP記述子、一般化準安定相図、2D準結晶への応用 |
| **Yagasaki, Matsumoto & Tanaka (2026)** [`YMT2026`] | 2026年1月公開展望論文（研究室Web `posts/2026/`） | クラスレートハイドレート熱力学安定性の統計力学・計算研究総覧 |
| **Cockayne (1995)** | *Phys. Rev. B* **51**, 14958 (1995) — *"Dense quasiperiodic decagonal disc packing"* / [研究室Drive PDF](https://drive.google.com/file/d/1GO2qoabAeYAXtBUJvIJ38ueH-88jA0KA/view) | 10回対称準結晶充填の古典論文（`M2026F` 準結晶近似テストセットの原点） |
| **Mihalkovič & Widom (2003)** | *Phys. Rev. B* **68**, 180201(R) (2003) — *"Quasicrystal approximants with novel compositions and structures"* / [研究室Drive PDF](https://drive.google.com/file/d/1ZSBESntSQgmfsqx2i4fCIghPdrR7Nl7m/view) | 3次元正20面体準結晶近似（Bergman/Mackay クラスター・FK 近似）の設計指針 |
| **Jacobson, Matsumoto & Molinero (2011)** | *J. Chem. Phys.* **135**, 074501 (2011) | 局所 VOP による空クラスレート骨格安定性モデル（`M2026F` の `Baseline_VOP30` 原典） |
| **Nguyen & Molinero (2013)** | *J. Phys. Chem. B* **117**, 14906 (2013) | 大域的環比だけでは空骨格多型競合を説明できないことの実証 |
| **King (1967)** | *Nature* **213**, 1112 (1967) | 4配位ネットワークの6結合角最短経路環（King環）の定義 |
| **Abascal et al. (2005)** | *J. Chem. Phys.* **122**, 234511 (2005) | TIP4P/Ice 剛体4サイト水分子モデル（`M2026F`・`M2026C` の標準力場） |
| **Molinero & Moore (2009)** | *J. Phys. Chem. B* **113**, 4008 (2009) | 単原子 Stillinger–Weber mW 水モデル（高速骨格スクリーニング用） |

---

## 4. 研究室内ナレッジベース・整理資料への直接リンク

- **Scrapbox `theochem-up`（未解決問題）**: https://scrapbox.io/theochem-up/
  - 主な関連ページ：`準結晶ハイドレート`, `正20面体相の準結晶クラスレートハイドレート`, `包接水和物の骨格構造の安定性`, `包接水和物の一般化準安定相図`, `クラスレートハイドレートのVOPと歪みの関係`, `Frank-Kasper相にPhasonは存在するか`, `炭素族クラスレートの構造選択則`, `ゼオライト`, `M2026F`, `M2026C`, `M2026D`
- **Notion (`理論化学研究室`)**: https://app.notion.com/p/63f74b06f47245c5963531982b924be3
  - 関連セクション：`作文/低温科学(2025)`, `学生の研究/河原進捗`, `学生の研究/内藤進捗`
- **Google Drive 共有フォルダ (`TheoChem`)**: https://drive.google.com/drive/u/0/folders/1kTP2_ziLWh3xD_eWY3_0qzPSH-BpZuqV
- **Google Drive 詳細まとめフォルダ (`26_12_18`)**: https://drive.google.com/drive/u/0/folders/1LujbSQcrOKXgoab40wZ-qo6b1mbYFuxz
  - 特に参照：`02_包接水和物・構造選択則・準結晶（詳細）.md`, `08_AI駆動研究（Agent-Native論文群・vitroid_M2026等）（詳細）.md`, `09_AI検証で進展しうる研究テーマ分析・個人AI目標.md`
