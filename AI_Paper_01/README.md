# AI_Paper_01: 3次元準結晶ハイドレート・非 Frank–Kasper 骨格の安定性予測とゲスト逆設計

- **ステータス**: **Phase 4 完了（`v1.0.0` Agent-Native Research Artifact 仕様固定・自動検証スイート 7/7 PASS・日英同期 LaTeX 論文ドラフト完成）** / `agent-native-paper` Native-First Mode (Phase 2A→2B→2C 完遂)
- **目的**:
  1. 松本研の最新理論 [`M2026F`](https://github.com/vitroid/M2026F)（6員環転傾線の双調和グラフ弾性）が明示した **非 Frank–Kasper（非FK）骨格および 4/7 員環・パッカリング領域の限界** を突破し、一般4配位クラスレート骨格の歪みエネルギー予測理論を構築する。
  2. 未踏課題である **3次元正20面体準結晶ハイドレート近似結晶** および新規非FK骨格を自動生成・高速選抜する。
  3. [`vdwp`](https://github.com/vitroid/vdwp)（[`M2026`](https://github.com/vitroid/M2026) 大ポテンシャル定式化・[`M2026C`](https://github.com/vitroid/M2026C) 全原子6Dケージ自由エネルギー積分・[`M2026D`](https://github.com/vitroid/M2026D) 実在ゲスト設計則）を直結し、**すべての競合結晶相（sI, sII, sH, TS-I, 氷多型）に対して安定化または最小ギャップを与えるゲスト分子と熱力学条件を逆設計**する。

---

## ディレクトリ構成

| パス | 役割 |
|---|---|
| [`AGENTS.md`](AGENTS.md) / [`claims.yaml`](claims.yaml) | **Agent-Native 中核仕様**：Source-of-Truth 階層、仮定 `A1`–`A6`、モデル出処、定量主張 `C1`–`C6`、明示的非主張 `NC1`–`NC6` |
| [`tests/test_claims.py`](tests/test_claims.py) | **自動検証スイート（7/7 PASS, 0.04 s）**：Python 標準ライブラリのみで `C1`–`C6`・メタデータ・日英 LaTeX 数値同期・LaTeX 構文衛生を検証 |
| [`paper/AI_Paper_01-en.pdf`](paper/AI_Paper_01-en.pdf) / [`paper/AI_Paper_01-ja.pdf`](paper/AI_Paper_01-ja.pdf) | **v1.0 内部向け完成 PDF（日英同期）**：MacTeX 2026 ビルド・全ページ目視検証済み（英語 11 頁 / 日本語 10 頁） |
| [`paper/AI_Paper_01-en.tex`](paper/AI_Paper_01-en.tex) & [`paper/AI_Paper_01-ja.tex`](paper/AI_Paper_01-ja.tex) | **日英同期 LaTeX ソース**（[`paper/references.bib`](paper/references.bib), [`Makefile`](Makefile) 付き） |
| [`CITATION.cff`](CITATION.cff), [`codemeta.json`](codemeta.json), [`LICENSE`](LICENSE) | **引用・索引・ライセンス仕様**：CFF 1.2.0、CodeMeta 3.0、MIT / CC-BY-4.0 デュアルライセンス、`.github/ISSUE_TEMPLATE/` オープン査読テンプレート |
| [`Main/THEORY_CORE.md`](Main/THEORY_CORE.md) | **研究の核となる数式集**：離散 Regge 曲率、パッカリング角・幾何軟化双調和弾性 $P_0/P_{0\mathrm{b}}$、二段階 Pachner 双対、YK 重心 No-Go 定理、大ポテンシャル逆設計 |
| [`Main/EXPLORATION.md`](Main/EXPLORATION.md) | **探索ログ・ロードマップ（Phase 0〜4）**：検証仮説、既知の死路（`M2026F`/`M2026` からの引き継ぎ）、数値的注意点、フェーズごとの検証ゲート |
| [`Main/AGENTS.md`](Main/AGENTS.md) | **AIエージェント向け入口**：Source-of-Truth 階層、Native-First 進行ルール、拡張フック |
| [`references/LINKS.md`](references/LINKS.md) | **引用・参考成果物リンク集**：GitHub リポジトリ、ChemRxiv DOI、Software Heritage SWHID、準結晶古典論文、研究室 Drive / Scrapbox / Notion リンク一覧 |
| [`references/references.bib`](references/references.bib) | **BibTeX データベース**：本論文で引用・参照する主要論文・ソフトウェアの BibTeX 一式 |
| [`references/REPOS_MANIFEST.yaml`](references/REPOS_MANIFEST.yaml) | **参照リポジトリ固定マニフェスト**：依存コードの URL・推奨タグ・コミット・SWHID・インストール手順 |
| [`references/fetch_refs.sh`](references/fetch_refs.sh) | **ローカル参照取得スクリプト**：`references/_external/`（`.gitignore` 対象）へ主要公開リポジトリを shallow clone する補助スクリプト |
| [`scripts/01_phase1_nonfk_diagnostics.py`](scripts/01_phase1_nonfk_diagnostics.py) | **Phase 1 初期診断**：非FK 11構造・WWW 16欠陥・FK 74構造の特徴量比較とモデル探索 |
| [`scripts/02_phase1_unified_model.py`](scripts/02_phase1_unified_model.py) | **Phase 1A 統一モデル検証**：解析的 mW 曲げ剛性＋幾何軟化双調和弾性（`P0`/`P0b`）の厳密20群 LOGO-CV、TIP4P/Ice 検証、診断図生成 |
| [`scripts/mw_relax.py`](scripts/mw_relax.py) | **純Python mW 0 K 緩和器**：解析的力・ビリアル勾配による `L-BFGS-B` 三斜晶緩和（LAMMPS 10構造と `0.0000 kJ/mol` 一致、$E_{2b}/E_{3b}$ 正確分解） |
| [`scripts/03_phase1b_expanded_and_www.py`](scripts/03_phase1b_expanded_and_www.py) | **Phase 1B 外部検証＆WWW反証**：重複除外済み新規21 `GenIce3` 非FK 骨格へのゼロ再フィット検証、WWW 4/7欠陥での `PerRing` 反証、Phase 2 未緩和スクリーニング検証 |
| [`scripts/04_phase2_3d_qc_generator.py`](scripts/04_phase2_3d_qc_generator.py) 〜 [`08_phase2_tcp_icosahedral_discovery.py`](scripts/08_phase2_tcp_icosahedral_discovery.py) | **Phase 2 探索パイプライン**：6Dカット＆射影、LJ充填＋ラゲール双対、Stage 0 調和双対プリインフレーション、Pachner $3\to 2$ フリップ、Steinhardt $Q_6$ ＆氷則検証 |
| [`scripts/09_phase2_twostage_and_catalog.py`](scripts/09_phase2_twostage_and_catalog.py) | **Phase 2 マスターカタログ生成**：二段階 Pachner アニーリング、Chebyshev 最大内接ケージ半径算出、無分極氷則検証、Phase 3 競合結晶プール統合 |
| [`scripts/10_phase3_cage_library_6d.py`](scripts/10_phase3_cage_library_6d.py) | **Phase 3A 全原子6Dケージ積分**：12骨格×42対称ケージ軌道×50ゲスト（仮想24種＋実在26種）×4温度の `vdwp.cage` 3D Ewald + Sobol QMC 自由エネルギー行列構築 |
| [`scripts/11_phase3_inverse_design.py`](scripts/11_phase3_inverse_design.py) | **Phase 3B 逆設計＆相競合解析**：`Bergman_1_1_FK` YK重心No-Go検証、連続仮想ゲスト相図、全325実在二成分 PR-EOS＋下凸包VLE 探索、$\pm 0.20$ kJ/mol 感度解析 |
| [`data/phase2_master_catalog.json`](data/phase2_master_catalog.json) & `data/phase2_structures/` | **Phase 2 確定カタログ＆構造JSON**：4配位完全・無分極（`Dip/N=0.0000`）3D正20面体準結晶近似6骨格＋Phase 3 結晶競合プール10骨格 |
| [`data/phase3_cage_free_energies_6d.json`](data/phase3_cage_free_energies_6d.json) & [`phase3_inverse_design_results.json`](data/phase3_inverse_design_results.json) | **Phase 3 確定データ**：6D ケージ自由エネルギー行列（12骨格×42軌道×50ゲスト×4温度）および逆設計・PR-EOS+VLE 探索・感度検証結果 |
| [`figures/fig1_phase1_unified_strain.png`](figures/fig1_phase1_unified_strain.png) | Phase 1A 3パネル診断図（FK+non-FKパリティ、LOGO-CV＆QC外挿、ゼロショットWWW欠陥比較） |
| [`figures/fig2_phase1b_external_and_www.png`](figures/fig2_phase1b_external_and_www.png) | Phase 1B 2パネル診断図（新規21非FK骨格ゼロ再フィット外部検証、Phase 2 未緩和 vs 緩和スクリーニング） |
| [`figures/fig3_phase2_3d_qc_landscape.png`](figures/fig3_phase2_3d_qc_landscape.png) | Phase 2 2パネル診断図（3D正20面体準結晶＆上位非FK骨格のエネルギー・体積ランドスケープ、ゼロ再フィット `P0` パリティ検証） |
| [`figures/fig4_phase3_yk_nogo_and_bergman.png`](figures/fig4_phase3_yk_nogo_and_bergman.png) | Phase 3 診断図1（`Bergman 1/1` 等方No-Go vs 棒状ダイマー分裂、全標的骨格の歪みペナルティ対最小安定性ギャップ） |
| [`figures/fig5_phase3_nonfk_inverse_design.png`](figures/fig5_phase3_nonfk_inverse_design.png) | Phase 3 診断図2（連続仮想ゲスト逆設計7相基底状態マップ、実在二成分 PR-EOS+VLE 勝者＆No-Go マージン感度棒グラフ） |

---

## クイックスタート（検証・再現コマンド）

```bash
# 1. 全定量主張 C1-C6・メタデータ・日英 LaTeX 同期を一括検証（< 0.1 s、標準ライブラリのみ）
python3 -m unittest discover -s AI_Paper_01/tests -v

# 2. 参照用公開リポジトリ（M2026F, vdwp, M2026C, M2026D, agent-native-paper 等）を取得
bash AI_Paper_01/references/fetch_refs.sh

# 3. agent-native-paper 公式バリデータで完全性チェック
python3 AI_Paper_01/references/_external/agent-native-paper/scripts/swh_artifact_cli.py validate \
  --repo-dir AI_Paper_01 --output /tmp/ai_paper_01_validate.json

# 4. 日英 PDF ビルド（TeX Live / MacTeX 環境）
make -C AI_Paper_01 paper
```
