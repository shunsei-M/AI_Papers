# AI_Papers

AI駆動研究（Agent-Native Research Artifact ワークフロー）による理論化学・計算化学研究プロジェクトの集積リポジトリ。

## 収録プロジェクト

| ID | フォルダ | テーマ（仮題） | ステータス |
|---|---|---|---|
| **01** | [`AI_Paper_01/`](AI_Paper_01/) | 3次元準結晶ハイドレート・非 Frank–Kasper 骨格の安定性予測とゲスト分子逆設計 | **Phase 0（基盤・数式・引用リンク整備完了）** |

## 設計方針
- 松本正和准教授の [`vitroid/agent-native-paper`](https://github.com/vitroid/agent-native-paper) における **Native-First Mode** に準拠。
- 各論文フォルダでは、研究の核となる数式・探索ログを `Main/` に、引用文献・参照リポジトリ・SWHID・再現取得スクリプトを `references/` に整理する。
- **Phase 2A（初期探索）** では `Main/THEORY_CORE.md` と `Main/EXPLORATION.md` を育て、主要な定量的知見が固まった **Phase 2B** で `claims.yaml` と `tests/test_claims.py` を固定化する。
