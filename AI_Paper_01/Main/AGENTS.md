# AGENTS.md — AI_Paper_01 エージェント向けエントリーポイント

本リポジトリフォルダ `AI_Paper_01/` は、岡山大学 理論化学研究室の [`vitroid/agent-native-paper`](https://github.com/vitroid/agent-native-paper) 規約（**Native-First Mode**）に従って開発する研究プロジェクトである。

## 1. Source-of-Truth 階層（現在：Phase 2A 探索フェーズ）

1. **実行可能コード・検証テスト**（今後 `scripts/`・`tests/` に追加）＝ 計算的真実
2. **`Main/THEORY_CORE.md`** ＝ 核となる数式・記号定義・物理仮定の基準文書
3. **`Main/EXPLORATION.md`** ＝ 仮説・死路・数値的落とし穴・実験ログの一次記録
4. **`references/REPOS_MANIFEST.yaml` & `references/LINKS.md`** ＝ 依存コード・固定タグ・SWHID・参照文献カタログ
5. *(Phase 2B で追加予定)* `claims.yaml` & `tests/test_claims.py` ＝ 機械可読な主張・非主張・自動検証スイート
6. *(Phase 2C で追加予定)* `paper/` ＝ 検証済み仕様から生成される日英 LaTeX / PDF 原稿

## 2. エージェント行動規約

- **数式・記号の一貫性**: 新しいスクリプトや解析を追加する際は、必ず `Main/THEORY_CORE.md` の記号（$\delta_q, \kappa_i, \kappa_{c,i}, S^{(m)}, \Phi^\alpha, \Delta\Phi_{\mathrm{comp}}$ 等）と単位（$\mathrm{J\,mol^{-1}}$, $\mathrm{kJ\,mol^{-1}}$, $\text{\AA}$, $\mathrm{K}$, $\mathrm{MPa}/\mathrm{atm}$）に従うこと。
- **負の知見の即時記録**: 試して失敗した 3D タイリング、崩壊した骨格（`ok_4coord=False`）、不適なゲスト組合せ、数値不安定性は必ず `Main/EXPLORATION.md` に追記し、将来のセッションでの重複探索を防ぐこと。
- **参照コードのピン留め**: `vitroid/M2026F`・`vitroid/vdwp`・`genice-dev/GenIce3` 等を引用・利用する際は、`references/REPOS_MANIFEST.yaml` に記載された固定タグ／コミット／SWHID を基準とすること。
- **UTF-8 明示**: Python スクリプトで YAML/JSON/Markdown/TeX を扱う際は必ず `encoding="utf-8"` を指定すること。

## 3. 拡張フック（次フェーズの主要タスク）

- **Phase 1 Hook（完了）**: `scripts/01_phase1_nonfk_diagnostics.py`, `02_phase1_unified_model.py`, `mw_relax.py`, `03_phase1b_expanded_and_www.py` により `P0`/`P0b` 統一式と適用限界を確定。
- **Phase 2 Hook（完了）**: `scripts/04`〜`09_phase2_twostage_and_catalog.py` により 3D 正20面体準結晶近似（Bergman 1/1 純 FK ＋ 6D C&P 2/1 / Mackay / Tsai 非 FK）および Phase 3 結晶競合プールを `data/phase2_master_catalog.json`・`data/phase2_structures/*.json` へカタログ化。
- **Phase 3 Hook（完了）**: `scripts/10_phase3_cage_library_6d.py`・`11_phase3_inverse_design.py` により 12骨格×42対称ケージ軌道×50ゲストの6D `vdwp.cage` 自由エネルギー行列、YK重心No-Go定理、仮想＆実在325二成分 PR-EOS+VLE 逆設計を完了（`data/phase3_cage_free_energies_6d.json`, `data/phase3_inverse_design_results.json`）。
- **Phase 4 Hook（次フェーズ — Native-First Phase 2B→2C）**: Phase 1〜3 の確定発見（統一空骨格歪み理論 `P0`/`P0b`、3D正20面体双対生成＋二段階Pachner、YK重心No-Go定理＆異方ダイマー分裂、非FK超大型ケージ設計則と `NON+22DMB`/`HS3`/`SGT` 安定ウィンドウ）を `claims.yaml` と `tests/test_claims.py` へ固定し、必要に応じて `NON+22DMB` 等の NPT-MD 検証を経て日英論文レンダリングへ進む。
