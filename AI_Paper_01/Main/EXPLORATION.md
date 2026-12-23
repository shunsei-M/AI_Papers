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
| **Phase 0（完了）** | `AI_Paper_01` 立ち上げ、核数式・引用リンク集約、先行リポジトリ（`M2026F`, `vdwp`, `M2026C/D`）の手元再現 | ✅ `fetch_refs.sh` 全10リポジトリ取得完了、`M2026F` `unittest` 7/7 PASS (0.059 s) |
| **Phase 1（完了 — 1A＋1B 停止線到達）** | 非FK・4/7員環・パッカリングを含む拡張空骨格ベンチマーク構築と一般化グラフ弾性モデル確立 | ✅ `P0`/`P0b`（1係数・零ハイパラ）で20群LOGO-CV 3.4倍改善＋新規21非FK骨格ゼロ再フィット外部検証完了＋`mw_relax.py` (0.0000 kJ/mol一致, 0.1–0.7 s/構造)＋Phase 2 スクリーニングゲート($\rho=0.789\text{–}0.919$)確認。これ以上の Phase 1 深掘りは行わず Phase 2 へ移行 |
| **Phase 2** | 3D正20面体準結晶近似骨格（6Dカット＆射影 / クラスター双対）＆新規非FK骨格の自動生成・選抜 | 4配位完全・`GenIce3` 無分極化・`MYT2026` 均質性通過・非等価ケージ分類済み候補カタログ完成 |
| **Phase 3** | `vdwp.cage` による6Dケージ自由エネルギー計算・仮想＆実在ゲスト逆設計・全競合相との大ポテンシャル比較 | PR-EOS VLE 込みで安定ウィンドウ候補（または厳密な No-Go 境界）を定量確定 |
| **Phase 4** | 最有望候補の NPT-MD 安定性検証 → `claims.yaml`＋`tests/test_claims.py` 固定 → 敵対的AI査読 → 論文レンダリング＆SWHIDアーカイブ | 全自動テスト通過・日英TeX同期・異種AI査読指摘全件解決 |

---

## 4. 実験・検討ログ（時系列）

- **2026-12-19 (Phase 0 初期化)**:
  - `shunsei-M/AI_Papers` 配下に `AI_Paper_01/` を作成。
  - `Main/THEORY_CORE.md` に `M2026F`・`M2026`・`M2026C`・`M2026D` の核数式と本研究の拡張方針を整理。
  - `references/` に全引用リンク集（`LINKS.md`）、BibTeX（`references.bib`）、リポジトリ固定マニフェスト（`REPOS_MANIFEST.yaml`）、一括取得スクリプト（`fetch_refs.sh`）を整備。
- **2026-12-19 (Phase 0 完了 → Phase 1 初回突破)**:
  - `fetch_refs.sh` で全10リポジトリを取得し、`M2026F` の `tests/test_claims.py` が **7/7 PASS (0.059 s)** であることを確認。
  - `scripts/01_phase1_nonfk_diagnostics.py` および `scripts/02_phase1_unified_model.py` を実装・実行（結果：`data/phase1_nonfk_analysis.json`, `data/phase1_unified_model.json`, `figures/fig1_phase1_unified_strain.png`）。
  - **発見1（第一原理パッカリング角と解析的 mW 剛性の一致）**: $q$ 員環のパッカリング角公式 $\cos\alpha_q^{\mathrm{eff}}(z_q) = -\cos(2\pi/q) + \frac{4z_q^2}{r_0^2}(1+\cos(2\pi/q))$ により、理想いす6員環振幅 $r_0/6 = 0.44758\,\text{\AA}$ が mW `Ic` 実測（$0.44758\,\text{\AA}$）と5桁一致。さらに $B_{\mathrm{eff}}$ の経験傾き（$98.3\text{–}99.2\,\mathrm{kJ/mol}$）が Stillinger–Weber mW の解析的3体剛性 $K_{3b}^{\mathrm{mW}} = 104.12\,\mathrm{kJ/mol}$ と 5% 以内で一致した。
  - **発見2（零ハイパーパラメータ・1フィット係数統一式 `P0`/`P0b`）**: 軟化特性長を自由パラメータ零の幾何定数 $z_c \equiv r_0/6$ に固定した $E^0 = E_{\mathrm{Ih}} + K_{3b}^{\mathrm{mW}} B_{\mathrm{eff}} + k_{\mathrm{bih}} S_{\mathrm{bih}} / [1 + (z_{\mathrm{rms}}/(r_0/6))^2]$ により、厳密な20群 LOGO-CV（14 FK群＋6 non-FK群）で全85構造 RMSE が `0.652 → 0.190 kJ/mol`（`P0b`）/ `0.205 kJ/mol`（`P0`）、non-FK 6群 LOGO-CV が `1.699 → 0.422 kJ/mol` へ4倍改善。同時に FK 14群 LOGO-CV (`122.5–133.8 J/mol` vs `M2026F` `138.3`)、未学習7準結晶近似 MAE (`20.4–35.8 J/mol`)、Laves 5多型単調性、Stampfli 12回対称順序をすべて保持。TIP4P/Ice (75 FK + 7 QC) でも 14群 LOGO-CV `135.4 J/mol`・QC MAE `25.0 J/mol` を確認。
  - **死路・負の知見（重要）**:
    1. **$\phi_{\ge 6}^2$ による $S_{\mathrm{bih}}$ の完全遮断は NG (`U2`)**: `CRN1`/`CRN2` では $\phi_{\ge 6} = 0$ となり長距離不均一歪みを過度に消し去るため $-1.8\,\mathrm{kJ/mol}$ 過小評価する。平均曲率緩和は $B_{\mathrm{eff}}$ が担い、長距離不均一歪みは $1/[1+(z_{\mathrm{rms}}/z_c)^2]$ の連続軟化とすべき。
    2. **$z_c$ のデータ駆動選択は `Amorphous_CRN` ホールドアウト時に不安定 (`P1`/`P3`)**: 平面FK群だけでは $z_c$ が拘束されず $z_c \to \infty$ へ逃げる。幾何定数 $z_c \equiv r_0/6$ の理論固定が不可欠。
    3. **残存誤差の所在（Phase 1B 課題）**:
       - `ice17`（5/8員環, $S_{\mathrm{bih}}=0$, 残差 $+0.84\,\mathrm{kJ/mol}$）および `DDR`/`NON`（7/8員環含む, 残差 $+0.52\text{–}0.72\,\mathrm{kJ/mol}$）に多孔・大環特有の結合伸縮／ねじれ残差が残る。
       - 16 WWW 4/7員環欠陥へのゼロショット外挿では過大評価が `6.02x → 2.98x`（RMSE `291 → 122 kJ/def`）へ半減したものの、依然約3倍残存。原因は `M2026F` 保存値の平面 `n_ds_bih_inf` を流用した点にあり、7員環の曲率源自体をパッカリング緩和してグラフ上で $\tilde{S}_{\mathrm{bih}}$ を直接再計算する必要がある。
  - *Next action*: ①（Phase 1B）大環残差の検証＋新規非FK骨格（ゼオライトIZA等）の追加検証、または② **Phase 2（3D正20面体準結晶ハイドレート近似骨格の6Dカット＆射影＋ボロノイ双対生成パイプライン）** へ進む。

- **2026-12-23 (Phase 1B 完了・停止線確定 → Phase 2 移行準備完了)**:
  - **ツール開発・検証 (`scripts/mw_relax.py`)**: 純 Python/NumPy/SciPy (`L-BFGS-B`＋解析的原子力＆ボックスビリアル勾配) による Stillinger–Weber mW 0 K 緩和器を構築。`M2026F` の LAMMPS 基準10構造（`Ih, Ic, CS2, CS1, HS3, SOD, ice17, DDR, SGT, NON`）すべてと **`0.0000 kJ/mol`** で厳密一致（0.1–0.7 秒/構造）。
  - **発見3（$E_{2b}$ vs $E_{3b}$ 正確分解と `ice17` 残差の正体）**: 通常クラスレート・ゼオライトでは $E_{2b} \approx -51.75\text{–}-51.85\,\mathrm{kJ/mol}$ でほぼ不変であり、`ice17`（$E_{2b}=-51.755, E_{3b}=1.130$）の `+0.84 kJ/mol` 残差は結合伸縮ではなく、8員環チャネル内の個別結合角分散（平均角 $\theta_{\mathrm{tet}}$ 付近でのピンチ／伸び）に由来することを実証。
  - **発見4（重複除外済み新規21 `GenIce3` 非FK 骨格へのゼロ再フィット外部検証）**: `scripts/03_phase1b_expanded_and_www.py` を実行（`sH==DOH==HS3`, `MTN==CS2==ice16`, `MEP==CS1`, `sIII==TS1`, `sIV==HS1`, `CS4==sVII==SOD` のエイリアスを除外）。クラスレート適合非FK・単4員環ゼオライト（`sV, dtc, IWV, c2te, MAR, LTA`）で `P0b` 誤差 `-0.008`〜`-0.533 kJ/mol` を確認（`M2026F` 平面1pは全21構造 RMSE `5.685 kJ/mol`, $\rho=-0.108$）。また未緩和 `Raw P0` で $\rho=0.789$（エイリアス含む32種では $\rho=0.919$, Top-5 5/5一致）を達成し、Phase 2 用の高速二段階スクリーニング（`Raw P0` 一次選抜 → `mw_relax.py` 0.2秒精密評価）を確定。
  - **重要な反証・死路（Phase 1B で棄却）**:
    1. **グラフ上個別環パッカリング曲率 `S_bih_ring` (`PerRing`) は WWW 4/7員環欠陥で反証**: `CS2` ($N=1088$)・`CS1` ($N=368$) の直接 WWW 緩和欠陥で、`P0_scalar` が `1.13–2.15x` と良好なのに対し、`PerRing` は `2.89–5.62x` へ悪化。理由：4/7員環のトポロジカル双極子から7員環曲率のみを減衰させると**非遮蔽正モノポール**が生まれ、周期系 $(L^+)^2$ が発散的に増大するため。`PerRing` を正式棄却し、スカラー幾何軟化 `P0`/`P0b` を確定モデルとする。
    2. **明確な適用限界の切り分け（深掘り停止線）**: 高密度氷（`ice2, ice12, c1te, PCOD`）での mW 第2近接侵入（$r < 4.31\,\text{\AA}$）および D4R 立方体ゼオライト（`FAU, EMT, RHO, BSV, ACO`：4員環対角 $\sqrt{2}r_0=3.80\,\text{\AA} < 4.31\,\text{\AA}$ が3本集積し `Ih` より $+8\text{〜}+13\,\mathrm{kJ/mol}$ 高エネルギー）は、いずれもハイドレート形成圏外であるため Phase 1 では深掘りせず `non_claims` として明記する。
  - *Next action*: **Phase 2（3次元正20面体準結晶ハイドレート近似骨格＆新規低歪み非FK骨格の生成・選抜パイプライン）** へ移行。具体的には `easy-voro` / `scipy.spatial.Voronoi`＋6Dカット＆射影（3D Ammann–Kramer–Neri / Bergman / Mackay 近似）→ 双対4配位水骨格化 → `Raw P0` 一次選抜 → `mw_relax.py` 精密緩和 → `cycless` ケージカタログ化。
